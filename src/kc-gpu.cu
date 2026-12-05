// Shared driver for the revised experiments. The GPU side (hash function, insert, count and
// histogram kernels, 1024-thread blocks, table size) is patched/cuda-fast.cu (V0) unchanged,
// except that the count kernel takes the read count and length as arguments instead of reading
// them from the shared HashTable (needed once batches arrive). Only host input preparation differs.
//
// Usage: kc-gpu [-s ll|pack] [-B threads] [-w out.txt] k p in.fa
//   -s ll    R-STD-LL: per-read node + sequence malloc into a linked list, then flatten (V0's structure)
//   -s pack  S-BULK:   append reads directly into one contiguous buffer (default)
//   -B n     threads per block of the count kernel (default 1024, as V0; the histogram kernel keeps 1024)
//   -w out   write the prepared reads, one per line, to `out` and exit before any CUDA call (testing)
// Input: uncompressed FASTA, single- or multi-line records, all reads the same length.
#include <cuda.h>

#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include "../patched/bench.h"

static void die(const char *msg) { fprintf(stderr, "kc-gpu: %s\n", msg); exit(1); }

// ---------------------------------------------------------------- input parsing

struct Input { const char *buf; size_t size; int fd; };

static Input map_input(const char *fn)
{
	Input in;
	struct stat st;
	if ((in.fd = open(fn, O_RDONLY)) < 0 || fstat(in.fd, &st) < 0) die("cannot open input");
	if (st.st_size == 0) die("empty input");
	in.size = st.st_size;
	in.buf = (const char*)mmap(NULL, in.size, PROT_READ, MAP_PRIVATE, in.fd, 0);
	if (in.buf == MAP_FAILED) die("mmap failed");
	madvise((void*)in.buf, in.size, MADV_SEQUENTIAL);
	return in;
}

static void unmap_input(Input &in) { munmap((void*)in.buf, in.size); close(in.fd); }

static inline size_t next_line(const char *b, size_t size, size_t pos)
{
	const char *nl = (const char*)memchr(b + pos, '\n', size - pos);
	return nl ? (size_t)(nl - b) + 1 : size;
}

// Offset of the first header line ('>' at the start of a line) at or after `from`.
static size_t first_header(const char *b, size_t size, size_t from)
{
	size_t pos = from;
	if (pos > 0 && b[pos - 1] != '\n') pos = next_line(b, size, pos); // mid-line: skip to next line
	while (pos < size && b[pos] != '>') pos = next_line(b, size, pos);
	return pos;
}

// Parse every record whose header line starts in [start, end). The last record is finished even
// if its sequence runs past `end`, so disjoint ranges own disjoint records and cover the file.
template <class Sink>
static void parse_range(const char *b, size_t size, size_t start, size_t end, Sink &sink)
{
	size_t pos = first_header(b, size, start);
	while (pos < end && pos < size) {
		pos = next_line(b, size, pos);                // skip the header
		while (pos < size && b[pos] != '>') {         // sequence lines up to the next header
			size_t nxt = next_line(b, size, pos);
			size_t n = nxt - pos;
			if (n && b[pos + n - 1] == '\n') --n;
			if (n && b[pos + n - 1] == '\r') --n;
			sink.append(b + pos, n);
			pos = nxt;
		}
		sink.end_record();
	}
}

// All reads must have the length of the first one: the GPU layout is reads[i * len + j].
static inline void check_length(unsigned &len, unsigned n, size_t got)
{
	if (got == 0) die("record without sequence");
	if (n == 0) len = (unsigned)got;
	else if (got != len) {
		fprintf(stderr, "kc-gpu: read %u has length %zu, expected %u (fixed-length reads only)\n", n, got, len);
		exit(1);
	}
}

// S-BULK: bases go straight into one growable contiguous buffer.
struct PackSink {
	char *buf;
	size_t cap, used, rec_start;
	unsigned n, len;
	explicit PackSink(size_t initial) : cap(initial), used(0), rec_start(0), n(0), len(0)
	{
		if (!(buf = (char*)malloc(cap))) die("out of memory");
	}
	void append(const char *s, size_t m)
	{
		if (used + m > cap) {
			while (used + m > cap) cap *= 2;
			if (!(buf = (char*)realloc(buf, cap))) die("out of memory");
		}
		memcpy(buf + used, s, m);
		used += m;
	}
	void end_record() { check_length(len, n, used - rec_start); rec_start = used; ++n; }
};

// R-STD-LL: V0's host structure. One node and one sequence allocation per read, flattened later.
typedef struct __ReadSeqList {
	char* sequence;
	unsigned int length;
	struct __ReadSeqList* next;
} ReadSeqList;

struct ListSink {
	ReadSeqList *head, *tail;
	char *scratch;
	size_t scap, sused;
	unsigned n, len;
	ListSink() : head(NULL), tail(NULL), scap(256), sused(0), n(0), len(0)
	{
		if (!(scratch = (char*)malloc(scap))) die("out of memory");
	}
	void append(const char *s, size_t m)
	{
		if (sused + m > scap) {
			while (sused + m > scap) scap *= 2;
			if (!(scratch = (char*)realloc(scratch, scap))) die("out of memory");
		}
		memcpy(scratch + sused, s, m);
		sused += m;
	}
	void end_record()
	{
		check_length(len, n, sused);
		ReadSeqList *node = (ReadSeqList*)malloc(sizeof(ReadSeqList));
		node->sequence = (char*)malloc(sused + 1);
		memcpy(node->sequence, scratch, sused);
		node->sequence[sused] = 0;
		node->length = (unsigned)sused;
		node->next = NULL;
		if (head == NULL) head = tail = node;
		else tail = tail->next = node;
		sused = 0;
		++n;
	}
	char *flatten() const
	{
		char *reads = (char*)malloc((size_t)len * n);
		if (!reads) die("out of memory");
		size_t i = 0;
		for (ReadSeqList *cur = head; cur; cur = cur->next, ++i)
			memcpy(reads + i * len, cur->sequence, len);
		return reads;
	}
	void destroy()
	{
		for (ReadSeqList *cur = head; cur; cur = head) {
			head = cur->next;
			free(cur->sequence);
			free(cur);
		}
		free(scratch);
	}
};

// ---------------------------------------------------------------- GPU side (from V0)

typedef struct HashTable {
	unsigned int bits;
	unsigned int count;
	unsigned int read_count;
	unsigned int read_length;
	unsigned long long int *keys;
	unsigned int *values;
} HashTable;

__device__ const unsigned char seq_nt4_table[256] = { // translate ACGT to 0123
	0, 1, 2, 3,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  3, 3, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  3, 3, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4
};

__device__ unsigned int hash_uint64(unsigned long long int key)
{
	key = ~key + (key << 21);
	key = key ^ key >> 24;
	key = (key + (key << 3)) + (key << 8);
	key = key ^ key >> 14;
	key = (key + (key << 2)) + (key << 4);
	key = key ^ key >> 28;
	key = key + (key << 31);
	return (unsigned int)key;
}

__device__ unsigned int h2b(unsigned int hash, unsigned int bits)
{
	return hash * 2654435769U >> (32 - bits);
}

__device__ void hash_insert(HashTable *ht, unsigned long long int kmer)
{
	unsigned int iKey, last;
	bool end = false;

	iKey = last = h2b(hash_uint64(kmer), ht->bits);

	while (true) {
		unsigned long long int prev = atomicCAS(&(ht->keys[iKey]), 0ULL, kmer);
		if (prev == 0ULL || prev == kmer) {
			atomicAdd(&(ht->values[iKey]), 1U);
			return;
		}
		if (end) return;
		iKey = (iKey + 1U) & ((1U << ht->bits) - 1); // open addressing
		end = (iKey == last);
	}
}

// insert the k-mers of reads[0 .. n_reads) (each `len` bases) into $ht
__global__ void kernel_count_seq_kmers(HashTable *ht, int k, const char *d_reads,
                                       unsigned int n_reads, unsigned int len)
{
	unsigned int tid = blockIdx.x * blockDim.x + threadIdx.x;
	if (tid < n_reads) {
		unsigned int i, l;
		unsigned long long int x[2], mask = (1ULL<<k*2) - 1, shift = (k - 1) * 2;

		for (i = l = 0, x[0] = x[1] = 0; i < len; ++i) {
			int c = seq_nt4_table[(unsigned char)d_reads[((size_t)tid*len)+i]];
			if (c < 4) { // not an "N" base
				x[0] = (x[0] << 2 | c) & mask;                  // forward strand
				x[1] = x[1] >> 2 | (unsigned long long int)(3 - c) << shift;  // reverse strand
				if (++l >= k) { // we find a k-mer
					unsigned long long int kmer = x[0] < x[1]? x[0] : x[1];
					hash_insert(ht, kmer); // only add one strand!
				}
			} else l = 0, x[0] = x[1] = 0; // if there is an "N", restart
		}
	}
}

__global__ void kernel_print_hist(const HashTable *ht, unsigned int *cnt_d)
{
	unsigned int tid = blockIdx.x * blockDim.x + threadIdx.x;
	unsigned int pos;

	if (tid < (1U << ht->bits)) {
		if (ht->values[tid] > 0) {
			pos = ht->values[tid] < 256U ? ht->values[tid] : 255;
			atomicAdd(&(cnt_d[pos]), 1U);
		}
	}
}

// ---------------------------------------------------------------- driver

enum Structure { S_LIST, S_PACK };

struct Options {
	Structure structure;
	unsigned int count_block;  // threads per block, count kernel
	const char *write_reads;   // -w: dump prepared reads and exit
};

static int count_file(const char *fn, int k, unsigned int p, const Options &opt)
{
	const Structure structure = opt.structure;
	const unsigned int thr = 1024, cthr = opt.count_block;
	unsigned int capacity = 1U << p;
	unsigned int cnt[256];
	unsigned int read_count, read_length;
	char *reads;
	ListSink list;
	PackSink *pack = NULL;

	double t0 = bench_now(), t1, t2, t3, t5, t6, t7;
	Input in = map_input(fn);
	if (structure == S_LIST) {
		parse_range(in.buf, in.size, 0, in.size, list);
		read_count = list.n, read_length = list.len;
		reads = list.flatten();
	} else {
		pack = new PackSink(in.size); // the file size bounds the sequence bytes of one range
		parse_range(in.buf, in.size, 0, in.size, *pack);
		read_count = pack->n, read_length = pack->len;
		reads = pack->buf;
	}
	if (read_count == 0) die("no records");
	size_t bytes = (size_t)read_count * read_length;
	if (opt.write_reads) {
		FILE *fo = fopen(opt.write_reads, "w");
		if (!fo) die("cannot open -w output");
		for (size_t i = 0; i < read_count; ++i) {
			fwrite(reads + i * read_length, 1, read_length, fo);
			fputc('\n', fo);
		}
		fclose(fo);
		return 0;
	}

	HashTable host_ht = { p, 0, read_count, read_length, NULL, NULL };
	printf("read count: %u\t read length: %u\t avg. length: %u\n", read_count, read_length, read_length);

	t1 = bench_now();
	CK(cudaFree(0)); // force context creation so it is timed separately
	double ti = bench_now();
	HashTable *ht_d;
	char *reads_d;
	unsigned int *cnt_d;
	unsigned long long int *keys_d;
	unsigned int *values_d;
	CK(cudaMalloc((void **)&ht_d, sizeof(HashTable)));
	CK(cudaMalloc((void **)&reads_d, bytes));
	CK(cudaMalloc((void **)&keys_d, capacity * sizeof(unsigned long long int)));
	CK(cudaMalloc((void **)&values_d, capacity * sizeof(unsigned int)));
	CK(cudaMalloc((void **)&cnt_d, 256 * sizeof(unsigned int)));
	CK(cudaMemset(keys_d, 0, capacity * sizeof(unsigned long long int)));
	CK(cudaMemset(values_d, 0, capacity * sizeof(unsigned int)));
	CK(cudaMemset(cnt_d, 0, 256 * sizeof(unsigned int)));
	CK(cudaDeviceSynchronize()); // memsets are async; attribute them to alloc
	t2 = bench_now();

	host_ht.keys = keys_d;
	host_ht.values = values_d;
	CK(cudaMemcpy(ht_d, &host_ht, sizeof(HashTable), cudaMemcpyHostToDevice));
	CK(cudaMemcpy(reads_d, reads, bytes, cudaMemcpyHostToDevice));
	t3 = bench_now();

	cudaEvent_t e0, e1, e2;
	float ms_count, ms_hist;
	CK(cudaEventCreate(&e0)); CK(cudaEventCreate(&e1)); CK(cudaEventCreate(&e2));
	CK(cudaEventRecord(e0));
	kernel_count_seq_kmers<<<(read_count + cthr - 1) / cthr, cthr>>>(ht_d, k, reads_d, read_count, read_length);
	CK(cudaEventRecord(e1));
	CK_LAUNCH();
	kernel_print_hist<<<(capacity + thr - 1) / thr, thr>>>(ht_d, cnt_d);
	CK(cudaEventRecord(e2));
	CK_LAUNCH();
	CK(cudaEventElapsedTime(&ms_count, e0, e1));
	CK(cudaEventElapsedTime(&ms_hist, e1, e2));
	t5 = bench_now();

	CK(cudaMemcpy(&host_ht, ht_d, sizeof(HashTable), cudaMemcpyDeviceToHost));
	CK(cudaMemcpy(cnt, cnt_d, 256 * sizeof(unsigned int), cudaMemcpyDeviceToHost));
	t6 = bench_now();
	bench_dump_table(keys_d, values_d, capacity); // untimed, only with KC_DUMP

	printf("read count: %u\t read length: %u\t avg. length: %u\n", read_count, read_length, read_length);
	printf("COUNT: %u\n\n", host_ht.count);
	for (unsigned int i = 1; i < 256; ++i)
		printf("%u\t%u\n", i, cnt[i]);

	CK(cudaFree(reads_d));
	CK(cudaFree(ht_d));
	CK(cudaFree(cnt_d));
	CK(cudaFree(keys_d));
	CK(cudaFree(values_d));
	if (structure == S_LIST) {
		list.destroy();
		free(reads);
	} else {
		free(pack->buf);
		delete pack;
		free(list.scratch);
	}
	unmap_input(in);
	t7 = bench_now();
	fprintf(stderr, "TIMING host_read=%.6f cuda_init=%.6f alloc=%.6f h2d=%.6f count_kernel=%.6f hist_kernel=%.6f d2h=%.6f cleanup=%.6f total_in_prog=%.6f\n",
	        t1 - t0, ti - t1, t2 - ti, t3 - t2, ms_count / 1000.0, ms_hist / 1000.0, t6 - t5, t7 - t6, t7 - t0);
	return 0;
}

int main(int argc, char *argv[])
{
	const char *usage = "usage: kc-gpu [-s ll|pack] [-B threads] [-w out.txt] k p in.fa";
	Options opt = { S_PACK, 1024, NULL };
	int c;
	while ((c = getopt(argc, argv, "s:B:w:")) >= 0) {
		if (c == 's' && strcmp(optarg, "ll") == 0) opt.structure = S_LIST;
		else if (c == 's' && strcmp(optarg, "pack") == 0) opt.structure = S_PACK;
		else if (c == 'B') opt.count_block = (unsigned int)strtoul(optarg, NULL, 10);
		else if (c == 'w') opt.write_reads = optarg;
		else die(usage);
	}
	if (argc - optind != 3) die(usage);
	if (opt.count_block == 0 || opt.count_block > 1024 || opt.count_block % 32) die("-B must be a multiple of 32 in [32, 1024]");
	int k = (int)strtol(argv[optind], NULL, 10);
	unsigned int p = (unsigned int)strtol(argv[optind + 1], NULL, 10);
	return count_file(argv[optind + 2], k, p, opt);
}

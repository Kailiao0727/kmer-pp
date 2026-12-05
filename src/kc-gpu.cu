// Shared driver for the revised experiments. The GPU side (hash function, insert, count and
// histogram kernels, 1024-thread blocks, table size) is patched/cuda-fast.cu (V0) unchanged,
// except that the count kernel takes the read count and length as arguments instead of reading
// them from the shared HashTable (needed once batches arrive). Only host input preparation differs,
// plus the optional table layout below.
//
// Usage: kc-gpu [-s ll|pack] [-t workers [-g]] [-H] [-I] [-B threads] [-L soa|aos] [-w out.txt] k p in.fa
//        kc-gpu -b reads [-S streams] [-N buffers] [-z] [-t parsers] [-L soa|aos] k p in.fa
//   -s ll    R-STD-LL: per-read node + sequence malloc into a linked list, then flatten (V0's structure)
//   -s pack  S-BULK:   append reads directly into one contiguous buffer (default)
//   -t n     P-BULK:   n Pthreads each parse one byte range of the file into a private buffer. The
//            buffers are copied to their offsets of the (contiguous) device buffer, one cudaMemcpy
//            each, so the host never builds one big buffer. Needs -s pack. A PARSE line on stderr
//            splits host_read into parse and gather.
//   -g       with -t: gather the private buffers into one host buffer first (in parallel, timed as
//            host_read), then copy it with one cudaMemcpy as S-BULK does
//   -H       ask for transparent huge pages (madvise) on the host read buffers: fewer page faults
//   -I       create the CUDA context (cudaFree(0)) in a separate Pthread while the input is parsed;
//            cuda_init then times only the wait for that thread after parsing, and an INIT line on
//            stderr gives the thread's own duration
//   -B n     threads per block of the count kernel (default 1024, as V0; the histogram kernel keeps 1024)
//   -L soa   V0's table: separate keys[] (8 B) and values[] (4 B) arrays (default)
//   -L aos   one 16-byte slot {key, count, pad} per entry, so the CAS on the key and the add on the
//            count touch the same 32-byte DRAM sector (same hash, probing and atomics otherwise)
//   -w out   write the prepared reads, one per line, to `out` and exit before any CUDA call (testing)
// Batched modes (count_batched below):
//   -b n     S-PIPE: parser thread(s) fill a pool of host buffers of n reads each and pass full ones
//            through a bounded queue; the main thread copies each batch (cudaMemcpyAsync) and launches
//            the count kernel on it, round-robin over the streams. A buffer returns to the pool when
//            its copy has finished (stream callback). Buffers are pinned (cudaHostRegister) the first
//            time the GPU side sees them, so parsing starts before the CUDA context exists. The CUDA
//            context is always created in a separate thread, as -I.
//   -S n     number of streams and of device read buffers (default 2)
//   -N n     number of host buffers in the pool (default 2 * streams)
//   -t n     with -b: P-PIPE, n parser threads over byte ranges, all feeding the same queue
//   -z       S-BATCH (serialised control): one stream, one host buffer, released only after the
//            batch's kernel finished, so parse, copy and count never overlap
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
#include <pthread.h>
#include <limits.h>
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

// -H: back [p, p + n) with 2 MiB pages where possible (THP is in madvise mode on the test machine)
static bool g_huge = false;
static void want_huge(void *p, size_t n)
{
	if (!g_huge) return;
	uintptr_t a = ((uintptr_t)p + 4095) & ~(uintptr_t)4095, e = ((uintptr_t)p + n) & ~(uintptr_t)4095;
	if (e > a) madvise((void*)a, e - a, MADV_HUGEPAGE);
}

// S-BULK: bases go straight into one growable contiguous buffer.
struct PackSink {
	char *buf;
	size_t cap, used, rec_start;
	unsigned n, len;
	explicit PackSink(size_t initial) : cap(initial), used(0), rec_start(0), n(0), len(0)
	{
		if (!(buf = (char*)malloc(cap))) die("out of memory");
		want_huge(buf, cap);
	}
	void append(const char *s, size_t m)
	{
		if (used + m > cap) {
			while (used + m > cap) cap *= 2;
			if (!(buf = (char*)realloc(buf, cap))) die("out of memory");
			want_huge(buf, cap);
		}
		memcpy(buf + used, s, m);
		used += m;
	}
	void end_record() { check_length(len, n, used - rec_start); rec_start = used; ++n; }
};

// P-BULK: one worker per byte range [start, end) of the file parses into a private PackSink. With -g,
// phase 2 (once every worker's size is known) copies each one to its offset in a shared host buffer.
// Ranges are in file order and own whole records, so the concatenated parts are byte-identical to
// S-BULK's buffer.
struct Worker {
	const Input *in;
	size_t start, end;
	PackSink *sink;
	char *dst;
};

static void *parse_worker(void *arg)
{
	Worker *w = (Worker*)arg;
	w->sink = new PackSink(w->end - w->start + (1 << 20)); // + slack: the last record may cross `end`
	parse_range(w->in->buf, w->in->size, w->start, w->end, *w->sink);
	return NULL;
}

static void *gather_worker(void *arg)
{
	Worker *w = (Worker*)arg;
	memcpy(w->dst, w->sink->buf, w->sink->used);
	return NULL;
}

static void run_workers(Worker *ws, int n, void *(*fn)(void *))
{
	pthread_t *tid = (pthread_t*)malloc(n * sizeof(pthread_t));
	for (int i = 0; i < n; ++i)
		if (pthread_create(&tid[i], NULL, fn, &ws[i])) die("pthread_create failed");
	for (int i = 0; i < n; ++i) pthread_join(tid[i], NULL);
	free(tid);
}

// Returns the gathered host buffer (gather) or NULL; ws[] (n entries) must be freed with free_workers.
static char *parse_parallel(const Input &in, Worker *ws, int n, bool gather, unsigned &read_count,
                            unsigned &read_length)
{
	double t0 = bench_now();
	for (int i = 0; i < n; ++i) {
		ws[i].in = &in;
		ws[i].start = in.size * i / n;
		ws[i].end = in.size * (i + 1) / n;
	}
	run_workers(ws, n, parse_worker);
	double t1 = bench_now();

	size_t total = 0, reads = 0;
	unsigned len = 0;
	for (int i = 0; i < n; ++i) {
		const PackSink *k = ws[i].sink;
		if (k->n == 0) continue;
		if (len == 0) len = k->len;
		else if (k->len != len) {
			fprintf(stderr, "kc-gpu: range %d has reads of length %u, expected %u (fixed-length reads only)\n", i, k->len, len);
			exit(1);
		}
		total += k->used;
		reads += k->n;
	}
	if (reads > UINT_MAX) die("too many reads");
	char *buf = NULL;
	if (gather) {
		if (!(buf = (char*)malloc(total ? total : 1))) die("out of memory");
		want_huge(buf, total);
		size_t off = 0;
		for (int i = 0; i < n; off += ws[i].sink->used, ++i) ws[i].dst = buf + off;
		run_workers(ws, n, gather_worker);
	}
	double t2 = bench_now();

	read_count = (unsigned)reads, read_length = len;
	fprintf(stderr, "PARSE workers=%d parse=%.6f gather=%.6f\n", n, t1 - t0, t2 - t1);
	return buf;
}

static void free_workers(Worker *ws, int n)
{
	for (int i = 0; i < n; ++i) {
		free(ws[i].sink->buf);
		delete ws[i].sink;
	}
	free(ws);
}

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

// -L aos: key and count share one 16-byte, 16-byte-aligned slot (never straddles a 32 B sector)
struct __align__(16) Slot {
	unsigned long long int key;
	unsigned int count;
	unsigned int pad;
};

typedef struct AosTable {
	unsigned int bits;
	Slot *slots;
} AosTable;

__device__ __forceinline__ unsigned int slot_value(const HashTable *ht, unsigned int i) { return ht->values[i]; }
__device__ __forceinline__ unsigned int slot_value(const AosTable *ht, unsigned int i) { return ht->slots[i].count; }

__device__ void hash_insert(AosTable *ht, unsigned long long int kmer)
{
	unsigned int iKey, last;
	bool end = false;

	iKey = last = h2b(hash_uint64(kmer), ht->bits);

	while (true) {
		unsigned long long int prev = atomicCAS(&(ht->slots[iKey].key), 0ULL, kmer);
		if (prev == 0ULL || prev == kmer) {
			atomicAdd(&(ht->slots[iKey].count), 1U);
			return;
		}
		if (end) return;
		iKey = (iKey + 1U) & ((1U << ht->bits) - 1); // open addressing
		end = (iKey == last);
	}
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
template <class Table>
__global__ void kernel_count_seq_kmers(Table *ht, int k, const char *d_reads,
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

template <class Table>
__global__ void kernel_print_hist(const Table *ht, unsigned int *cnt_d)
{
	unsigned int tid = blockIdx.x * blockDim.x + threadIdx.x;
	unsigned int pos;

	if (tid < (1U << ht->bits)) {
		unsigned int v = slot_value(ht, tid);
		if (v > 0) {
			pos = v < 256U ? v : 255;
			atomicAdd(&(cnt_d[pos]), 1U);
		}
	}
}

// -L aos counterpart of bench_dump_table: same "slot\tkey\tvalue" lines, so tools/dumpsum applies
static void dump_slots(const Slot *slots_d, unsigned int capacity)
{
	const char *fn = getenv("KC_DUMP");
	if (!fn) return;
	Slot *slots = (Slot*)malloc((size_t)capacity * sizeof(Slot));
	if (!slots) die("out of memory");
	CK(cudaMemcpy(slots, slots_d, (size_t)capacity * sizeof(Slot), cudaMemcpyDeviceToHost));
	FILE *fp = fopen(fn, "w");
	if (!fp) { perror(fn); exit(3); }
	unsigned int occupied = 0;
	for (unsigned int i = 0; i < capacity; ++i)
		if (slots[i].key != 0 || slots[i].count != 0) {
			fprintf(fp, "%u\t%llu\t%u\n", i, slots[i].key, slots[i].count);
			++occupied;
		}
	fclose(fp);
	fprintf(stderr, "DUMP occupied=%u capacity=%u\n", occupied, capacity);
	free(slots);
}

// ---------------------------------------------------------------- driver

enum Structure { S_LIST, S_PACK };
enum Layout { L_SOA, L_AOS };

struct Options {
	Structure structure;
	int workers;               // -t: P-BULK worker threads (0 = serial S-BULK)
	unsigned int count_block;  // threads per block, count kernel
	Layout layout;             // hash table layout
	bool gather;               // -g: with -t, build one contiguous host buffer
	bool huge;                 // -H: huge pages for the host read buffers
	bool init_async;           // -I: CUDA context creation overlapped with parsing
	const char *write_reads;   // -w: dump prepared reads and exit
	unsigned int batch;        // -b: reads per batch (0 = not batched)
	int streams, buffers;      // -S, -N
	bool serialize;            // -z: S-BATCH
};

struct Segment { const char *p; size_t n; }; // host pieces of the read buffer, in order

struct InitJob { cudaError_t err; double secs; };

static void *init_thread(void *arg)
{
	InitJob *j = (InitJob*)arg;
	double a = bench_now();
	j->err = cudaFree(0); // the runtime's primary context is shared by all host threads
	j->secs = bench_now() - a;
	return NULL;
}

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
	Worker *ws = NULL;
	Segment *segs;
	int nsegs = 1;

	double t0 = bench_now(), t1, t2, t3, t5, t6, t7;
	pthread_t init_tid;
	InitJob init_job = { cudaSuccess, 0 };
	if (opt.init_async && !opt.write_reads && pthread_create(&init_tid, NULL, init_thread, &init_job))
		die("pthread_create failed");
	Input in = map_input(fn);
	if (structure == S_LIST) {
		parse_range(in.buf, in.size, 0, in.size, list);
		read_count = list.n, read_length = list.len;
		reads = list.flatten();
	} else if (opt.workers > 0) {
		ws = (Worker*)calloc(opt.workers, sizeof(Worker));
		reads = parse_parallel(in, ws, opt.workers, opt.gather, read_count, read_length);
		if (!reads) nsegs = opt.workers;
	} else {
		pack = new PackSink(in.size); // the file size bounds the sequence bytes of one range
		parse_range(in.buf, in.size, 0, in.size, *pack);
		read_count = pack->n, read_length = pack->len;
		reads = pack->buf;
	}
	if (read_count == 0) die("no records");
	size_t bytes = (size_t)read_count * read_length;
	segs = (Segment*)malloc(nsegs * sizeof(Segment));
	if (reads) segs[0].p = reads, segs[0].n = bytes;           // one host buffer
	else for (int i = 0; i < nsegs; ++i) segs[i].p = ws[i].sink->buf, segs[i].n = ws[i].sink->used;
	if (opt.write_reads) {
		FILE *fo = fopen(opt.write_reads, "w");
		if (!fo) die("cannot open -w output");
		for (int s = 0; s < nsegs; ++s)
			for (size_t i = 0; i < segs[s].n; i += read_length) {
				fwrite(segs[s].p + i, 1, read_length, fo);
				fputc('\n', fo);
			}
		fclose(fo);
		return 0;
	}

	const bool aos = opt.layout == L_AOS;
	HashTable host_ht = { p, 0, read_count, read_length, NULL, NULL };
	AosTable host_at = { p, NULL };
	printf("read count: %u\t read length: %u\t avg. length: %u\n", read_count, read_length, read_length);

	t1 = bench_now();
	if (opt.init_async) {
		pthread_join(init_tid, NULL);
		CK(init_job.err);
	} else {
		CK(cudaFree(0)); // force context creation so it is timed separately
	}
	double ti = bench_now();
	if (opt.init_async) fprintf(stderr, "INIT thread=%.6f wait=%.6f\n", init_job.secs, ti - t1);
	HashTable *ht_d = NULL;
	AosTable *at_d = NULL;
	char *reads_d;
	unsigned int *cnt_d;
	unsigned long long int *keys_d = NULL;
	unsigned int *values_d = NULL;
	Slot *slots_d = NULL;
	CK(cudaMalloc((void **)&reads_d, bytes));
	if (aos) {
		CK(cudaMalloc((void **)&at_d, sizeof(AosTable)));
		CK(cudaMalloc((void **)&slots_d, (size_t)capacity * sizeof(Slot)));
	} else {
		CK(cudaMalloc((void **)&ht_d, sizeof(HashTable)));
		CK(cudaMalloc((void **)&keys_d, capacity * sizeof(unsigned long long int)));
		CK(cudaMalloc((void **)&values_d, capacity * sizeof(unsigned int)));
	}
	CK(cudaMalloc((void **)&cnt_d, 256 * sizeof(unsigned int)));
	if (aos) {
		CK(cudaMemset(slots_d, 0, (size_t)capacity * sizeof(Slot)));
	} else {
		CK(cudaMemset(keys_d, 0, capacity * sizeof(unsigned long long int)));
		CK(cudaMemset(values_d, 0, capacity * sizeof(unsigned int)));
	}
	CK(cudaMemset(cnt_d, 0, 256 * sizeof(unsigned int)));
	CK(cudaDeviceSynchronize()); // memsets are async; attribute them to alloc
	t2 = bench_now();

	if (aos) {
		host_at.slots = slots_d;
		CK(cudaMemcpy(at_d, &host_at, sizeof(AosTable), cudaMemcpyHostToDevice));
	} else {
		host_ht.keys = keys_d;
		host_ht.values = values_d;
		CK(cudaMemcpy(ht_d, &host_ht, sizeof(HashTable), cudaMemcpyHostToDevice));
	}
	size_t off = 0;
	for (int s = 0; s < nsegs; off += segs[s].n, ++s) // S-BULK and -g: a single copy
		CK(cudaMemcpy(reads_d + off, segs[s].p, segs[s].n, cudaMemcpyHostToDevice));
	t3 = bench_now();

	cudaEvent_t e0, e1, e2;
	float ms_count, ms_hist;
	CK(cudaEventCreate(&e0)); CK(cudaEventCreate(&e1)); CK(cudaEventCreate(&e2));
	CK(cudaEventRecord(e0));
	if (aos) kernel_count_seq_kmers<<<(read_count + cthr - 1) / cthr, cthr>>>(at_d, k, reads_d, read_count, read_length);
	else     kernel_count_seq_kmers<<<(read_count + cthr - 1) / cthr, cthr>>>(ht_d, k, reads_d, read_count, read_length);
	CK(cudaEventRecord(e1));
	CK_LAUNCH();
	if (aos) kernel_print_hist<<<(capacity + thr - 1) / thr, thr>>>(at_d, cnt_d);
	else     kernel_print_hist<<<(capacity + thr - 1) / thr, thr>>>(ht_d, cnt_d);
	CK(cudaEventRecord(e2));
	CK_LAUNCH();
	CK(cudaEventElapsedTime(&ms_count, e0, e1));
	CK(cudaEventElapsedTime(&ms_hist, e1, e2));
	t5 = bench_now();

	if (!aos) CK(cudaMemcpy(&host_ht, ht_d, sizeof(HashTable), cudaMemcpyDeviceToHost));
	CK(cudaMemcpy(cnt, cnt_d, 256 * sizeof(unsigned int), cudaMemcpyDeviceToHost));
	t6 = bench_now();
	if (aos) dump_slots(slots_d, capacity);          // untimed, only with KC_DUMP
	else     bench_dump_table(keys_d, values_d, capacity);

	printf("read count: %u\t read length: %u\t avg. length: %u\n", read_count, read_length, read_length);
	printf("COUNT: %u\n\n", host_ht.count);
	for (unsigned int i = 1; i < 256; ++i)
		printf("%u\t%u\n", i, cnt[i]);

	CK(cudaFree(reads_d));
	CK(cudaFree(cnt_d));
	if (aos) {
		CK(cudaFree(at_d));
		CK(cudaFree(slots_d));
	} else {
		CK(cudaFree(ht_d));
		CK(cudaFree(keys_d));
		CK(cudaFree(values_d));
	}
	if (structure == S_LIST) {
		list.destroy();
		free(reads);
	} else if (ws) {
		free(reads); // NULL without -g
		free_workers(ws, opt.workers);
		free(list.scratch);
	} else {
		free(pack->buf);
		delete pack;
		free(list.scratch);
	}
	free(segs);
	unmap_input(in);
	t7 = bench_now();
	fprintf(stderr, "TIMING host_read=%.6f cuda_init=%.6f alloc=%.6f h2d=%.6f count_kernel=%.6f hist_kernel=%.6f d2h=%.6f cleanup=%.6f total_in_prog=%.6f\n",
	        t1 - t0, ti - t1, t2 - ti, t3 - t2, ms_count / 1000.0, ms_hist / 1000.0, t6 - t5, t7 - t6, t7 - t0);
	return 0;
}

// ---------------------------------------------------------------- batched pipeline (S-BATCH, S-PIPE, P-PIPE)

// Length of the first record: every batch buffer holds exactly `reads * len` bytes.
static unsigned probe_length(const char *b, size_t size)
{
	size_t pos = first_header(b, size, 0), n = 0;
	if (pos >= size) return 0;
	pos = next_line(b, size, pos);
	while (pos < size && b[pos] != '>') {
		size_t nxt = next_line(b, size, pos), m = nxt - pos;
		if (m && b[pos + m - 1] == '\n') --m;
		if (m && b[pos + m - 1] == '\r') --m;
		n += m;
		pos = nxt;
	}
	return (unsigned)n;
}

struct Batch { int id; char *p; unsigned n; };

// Bounded pool of free host buffers, and the queue of full batches. Mutex + condition variables.
struct BatchQueue {
	pthread_mutex_t mu;
	pthread_cond_t cv;
	Batch *items;
	int head, count, cap;
	int producers;            // full queue only: parsers still running
	double wait;              // seconds callers spent blocked in pop()
	void init(int capacity, int nproducers)
	{
		pthread_mutex_init(&mu, NULL);
		pthread_cond_init(&cv, NULL);
		items = (Batch*)malloc(capacity * sizeof(Batch));
		head = count = 0, cap = capacity, producers = nproducers, wait = 0;
	}
	void push(const Batch &b)
	{
		pthread_mutex_lock(&mu);
		items[(head + count) % cap] = b; // never full: at most `cap` buffers exist
		++count;
		pthread_cond_signal(&cv);
		pthread_mutex_unlock(&mu);
	}
	bool pop(Batch &b) // false once empty and no producer is left
	{
		pthread_mutex_lock(&mu);
		if (count == 0 && producers > 0) {
			double a = bench_now();
			while (count == 0 && producers > 0) pthread_cond_wait(&cv, &mu);
			wait += bench_now() - a;
		}
		bool ok = count > 0;
		if (ok) b = items[head], head = (head + 1) % cap, --count;
		pthread_mutex_unlock(&mu);
		return ok;
	}
	void producer_done()
	{
		pthread_mutex_lock(&mu);
		--producers;
		pthread_cond_broadcast(&cv);
		pthread_mutex_unlock(&mu);
	}
};

struct Pipe {
	BatchQueue free_bufs, full;
	unsigned batch_reads, len;
};

// Parser-side sink: fills the current pool buffer; a full one goes to the queue.
struct BatchSink {
	Pipe *pp;
	Batch cur;
	size_t used, rec_start;
	unsigned nrec;            // records this sink parsed (for check_length's message)
	double wait;              // seconds spent waiting for a free buffer
	explicit BatchSink(Pipe *p) : pp(p), used(0), rec_start(0), nrec(0), wait(0) { cur.p = NULL; }
	void ensure()
	{
		if (!cur.p) {
			double a = bench_now();
			if (!pp->free_bufs.pop(cur)) die("buffer pool closed");
			wait += bench_now() - a;
			cur.n = 0, used = rec_start = 0;
		}
	}
	void append(const char *s, size_t m)
	{
		ensure();
		if (used - rec_start + m > pp->len) {
			fprintf(stderr, "kc-gpu: a read is longer than %u (fixed-length reads only)\n", pp->len);
			exit(1);
		}
		memcpy(cur.p + used, s, m);
		used += m;
	}
	void end_record()
	{
		ensure();
		unsigned len = pp->len;
		check_length(len, 1, used - rec_start); // n = 1: compare against the probed length
		rec_start = used;
		++nrec;
		if (++cur.n == pp->batch_reads) flush();
	}
	void flush()
	{
		if (cur.p && cur.n) pp->full.push(cur);
		else if (cur.p) pp->free_bufs.push(cur);
		cur.p = NULL;
	}
};

struct Parser { const Input *in; size_t start, end; Pipe *pp; double secs, wait; };

static void *parser_thread(void *arg)
{
	Parser *w = (Parser*)arg;
	double a = bench_now();
	BatchSink sink(w->pp);
	parse_range(w->in->buf, w->in->size, w->start, w->end, sink);
	sink.flush();
	w->secs = bench_now() - a;
	w->wait = sink.wait;
	w->pp->full.producer_done();
	return NULL;
}

struct Release { Pipe *pp; Batch b; };

static void CUDART_CB release_cb(void *arg) // runs on a CUDA callback thread: no CUDA calls here
{
	Release *r = (Release*)arg;
	r->pp->free_bufs.push(r->b);
}

template <class Table>
static void launch_count(Table *t, int k, const char *d, unsigned n, unsigned len, unsigned thr, cudaStream_t st)
{
	kernel_count_seq_kmers<<<(n + thr - 1) / thr, thr, 0, st>>>(t, k, d, n, len);
}

static int count_batched(const char *fn, int k, unsigned int p, const Options &opt)
{
	const bool aos = opt.layout == L_AOS, serial = opt.serialize;
	const int S = serial ? 1 : opt.streams, NB = serial ? 1 : opt.buffers, NP = opt.workers > 0 ? opt.workers : 1;
	const unsigned thr = 1024, cthr = opt.count_block, capacity = 1U << p;
	unsigned int cnt[256];

	double t0 = bench_now();
	pthread_t init_tid;
	InitJob init_job = { cudaSuccess, 0 };
	if (pthread_create(&init_tid, NULL, init_thread, &init_job)) die("pthread_create failed");
	Input in = map_input(fn);
	Pipe pp;
	pp.len = probe_length(in.buf, in.size);
	if (pp.len == 0) die("no records");
	pp.batch_reads = opt.batch;
	const size_t bbytes = (size_t)pp.batch_reads * pp.len;
	pp.free_bufs.init(NB, 1);  // never closed: parsers block until a buffer comes back
	pp.full.init(NB, NP);
	Release *rel = (Release*)calloc(NB, sizeof(Release));
	bool *pinned = (bool*)calloc(NB, sizeof(bool));
	char **hbuf = (char**)malloc(NB * sizeof(char*));
	for (int i = 0; i < NB; ++i) {
		if (!(hbuf[i] = (char*)aligned_alloc(4096, (bbytes + 4095) & ~(size_t)4095))) die("out of memory");
		Batch b = { i, hbuf[i], 0 };
		pp.free_bufs.push(b);
	}
	Parser *ps = (Parser*)calloc(NP, sizeof(Parser));
	pthread_t *ptid = (pthread_t*)malloc(NP * sizeof(pthread_t));
	for (int i = 0; i < NP; ++i) {
		ps[i].in = &in, ps[i].pp = &pp;
		ps[i].start = in.size * i / NP, ps[i].end = in.size * (i + 1) / NP;
		if (pthread_create(&ptid[i], NULL, parser_thread, &ps[i])) die("pthread_create failed");
	}

	pthread_join(init_tid, NULL);
	CK(init_job.err);
	double t1 = bench_now();
	HashTable host_ht = { p, 0, 0, pp.len, NULL, NULL };
	AosTable host_at = { p, NULL };
	HashTable *ht_d = NULL;
	AosTable *at_d = NULL;
	unsigned long long int *keys_d = NULL;
	unsigned int *values_d = NULL, *cnt_d;
	Slot *slots_d = NULL;
	char **reads_d = (char**)malloc(S * sizeof(char*));
	cudaStream_t *st = (cudaStream_t*)malloc(S * sizeof(cudaStream_t));
	for (int s = 0; s < S; ++s) {
		CK(cudaMalloc((void **)&reads_d[s], bbytes));
		CK(cudaStreamCreateWithFlags(&st[s], cudaStreamNonBlocking));
	}
	if (aos) {
		CK(cudaMalloc((void **)&at_d, sizeof(AosTable)));
		CK(cudaMalloc((void **)&slots_d, (size_t)capacity * sizeof(Slot)));
		CK(cudaMemset(slots_d, 0, (size_t)capacity * sizeof(Slot)));
		host_at.slots = slots_d;
		CK(cudaMemcpy(at_d, &host_at, sizeof(AosTable), cudaMemcpyHostToDevice));
	} else {
		CK(cudaMalloc((void **)&ht_d, sizeof(HashTable)));
		CK(cudaMalloc((void **)&keys_d, capacity * sizeof(unsigned long long int)));
		CK(cudaMalloc((void **)&values_d, capacity * sizeof(unsigned int)));
		CK(cudaMemset(keys_d, 0, capacity * sizeof(unsigned long long int)));
		CK(cudaMemset(values_d, 0, capacity * sizeof(unsigned int)));
		host_ht.keys = keys_d, host_ht.values = values_d;
		CK(cudaMemcpy(ht_d, &host_ht, sizeof(HashTable), cudaMemcpyHostToDevice));
	}
	CK(cudaMalloc((void **)&cnt_d, 256 * sizeof(unsigned int)));
	CK(cudaMemset(cnt_d, 0, 256 * sizeof(unsigned int)));
	CK(cudaDeviceSynchronize());
	double t2 = bench_now(), t_pin = 0;

	// feed the GPU: batch i goes to stream i % S
	size_t read_count = 0;
	unsigned nbatches = 0;
	Batch b;
	while (pp.full.pop(b)) {
		int s = nbatches++ % S;
		if (!pinned[b.id]) {
			double a = bench_now();
			CK(cudaHostRegister(b.p, bbytes, cudaHostRegisterDefault));
			t_pin += bench_now() - a;
			pinned[b.id] = true;
		}
		size_t nb = (size_t)b.n * pp.len;
		rel[b.id].pp = &pp, rel[b.id].b = b;
		CK(cudaMemcpyAsync(reads_d[s], b.p, nb, cudaMemcpyHostToDevice, st[s]));
		if (!serial) CK(cudaLaunchHostFunc(st[s], release_cb, &rel[b.id])); // reuse once copied
		if (aos) launch_count(at_d, k, reads_d[s], b.n, pp.len, cthr, st[s]);
		else     launch_count(ht_d, k, reads_d[s], b.n, pp.len, cthr, st[s]);
		CK(cudaGetLastError());
		if (serial) {
			CK(cudaStreamSynchronize(st[s]));
			release_cb(&rel[b.id]);
		}
		read_count += b.n;
	}
	CK(cudaDeviceSynchronize());
	double t3 = bench_now(), parse_max = 0, busy_max = 0, busy_sum = 0;
	for (int i = 0; i < NP; ++i) {
		pthread_join(ptid[i], NULL);
		double busy = ps[i].secs - ps[i].wait;
		if (ps[i].secs > parse_max) parse_max = ps[i].secs;
		if (busy > busy_max) busy_max = busy;
		busy_sum += busy;
	}
	if (read_count == 0) die("no records");
	if (read_count > UINT_MAX) die("too many reads");

	cudaEvent_t e1, e2;
	float ms_hist;
	CK(cudaEventCreate(&e1)); CK(cudaEventCreate(&e2));
	CK(cudaEventRecord(e1));
	if (aos) kernel_print_hist<<<(capacity + thr - 1) / thr, thr>>>(at_d, cnt_d);
	else     kernel_print_hist<<<(capacity + thr - 1) / thr, thr>>>(ht_d, cnt_d);
	CK(cudaEventRecord(e2));
	CK_LAUNCH();
	CK(cudaEventElapsedTime(&ms_hist, e1, e2));
	double t5 = bench_now();
	CK(cudaMemcpy(cnt, cnt_d, 256 * sizeof(unsigned int), cudaMemcpyDeviceToHost));
	double t6 = bench_now();
	if (aos) dump_slots(slots_d, capacity); // untimed, only with KC_DUMP
	else     bench_dump_table(keys_d, values_d, capacity);

	printf("read count: %u\t read length: %u\t avg. length: %u\n", (unsigned)read_count, pp.len, pp.len);
	printf("COUNT: %u\n\n", 0U);
	for (unsigned int i = 1; i < 256; ++i)
		printf("%u\t%u\n", i, cnt[i]);

	for (int s = 0; s < S; ++s) {
		CK(cudaFree(reads_d[s]));
		CK(cudaStreamDestroy(st[s]));
	}
	CK(cudaFree(cnt_d));
	if (aos) { CK(cudaFree(at_d)); CK(cudaFree(slots_d)); }
	else     { CK(cudaFree(ht_d)); CK(cudaFree(keys_d)); CK(cudaFree(values_d)); }
	for (int i = 0; i < NB; ++i) {
		if (pinned[i]) CK(cudaHostUnregister(hbuf[i]));
		free(hbuf[i]);
	}
	free(hbuf); free(pinned); free(rel); free(ps); free(ptid); free(reads_d); free(st);
	unmap_input(in);
	double t7 = bench_now();
	// host_read: parsers' span from t0 (overlaps everything after it, includes waiting for buffers);
	// parse_busy: the busiest parser's span minus its waits for a free buffer; cuda_init: init thread;
	// alloc: from the init join to the start of feeding; pipeline: feeding until all batch kernels
	// finished (contains every copy and count kernel, and any wait for the parsers)
	fprintf(stderr, "PIPE batch=%u streams=%d buffers=%d parsers=%d serial=%d batches=%u parse_max=%.6f "
	        "feeder_wait=%.6f parser_wait=%.6f parse_busy_sum=%.6f pin=%.6f\n", pp.batch_reads, S, NB, NP,
	        (int)serial, nbatches, parse_max, pp.full.wait, pp.free_bufs.wait, busy_sum, t_pin);
	fprintf(stderr, "TIMING host_read=%.6f parse_busy=%.6f cuda_init=%.6f alloc=%.6f pipeline=%.6f hist_kernel=%.6f d2h=%.6f cleanup=%.6f total_in_prog=%.6f\n",
	        parse_max, busy_max, init_job.secs, t2 - t1, t3 - t2, ms_hist / 1000.0, t6 - t5, t7 - t6, t7 - t0);
	return 0;
}

int main(int argc, char *argv[])
{
	const char *usage = "usage: kc-gpu [-s ll|pack] [-t workers [-g]] [-H] [-I] [-B threads] [-L soa|aos] [-w out.txt] k p in.fa\n"
	                    "       kc-gpu -b reads [-S streams] [-N buffers] [-z] [-t parsers] [-B threads] [-L soa|aos] k p in.fa";
	Options opt = { S_PACK, 0, 1024, L_SOA, false, false, false, NULL, 0, 2, 0, false };
	int c;
	while ((c = getopt(argc, argv, "s:t:gHIB:L:w:b:S:N:z")) >= 0) {
		if (c == 's' && strcmp(optarg, "ll") == 0) opt.structure = S_LIST;
		else if (c == 's' && strcmp(optarg, "pack") == 0) opt.structure = S_PACK;
		else if (c == 'L' && strcmp(optarg, "soa") == 0) opt.layout = L_SOA;
		else if (c == 'L' && strcmp(optarg, "aos") == 0) opt.layout = L_AOS;
		else if (c == 't') opt.workers = (int)strtol(optarg, NULL, 10);
		else if (c == 'g') opt.gather = true;
		else if (c == 'H') opt.huge = true;
		else if (c == 'I') opt.init_async = true;
		else if (c == 'B') opt.count_block = (unsigned int)strtoul(optarg, NULL, 10);
		else if (c == 'w') opt.write_reads = optarg;
		else if (c == 'b') opt.batch = (unsigned int)strtoul(optarg, NULL, 10);
		else if (c == 'S') opt.streams = (int)strtol(optarg, NULL, 10);
		else if (c == 'N') opt.buffers = (int)strtol(optarg, NULL, 10);
		else if (c == 'z') opt.serialize = true;
		else die(usage);
	}
	if (argc - optind != 3) die(usage);
	if (opt.workers < 0 || opt.workers > 256) die("-t must be in [1, 256]");
	if (opt.workers && opt.structure != S_PACK) die("-t needs -s pack");
	if (opt.gather && !opt.workers) die("-g needs -t");
	g_huge = opt.huge;
	if (opt.count_block == 0 || opt.count_block > 1024 || opt.count_block % 32) die("-B must be a multiple of 32 in [32, 1024]");
	int k = (int)strtol(argv[optind], NULL, 10);
	unsigned int p = (unsigned int)strtol(argv[optind + 1], NULL, 10);
	if (opt.batch) {
		if (opt.structure != S_PACK || opt.gather || opt.huge || opt.init_async || opt.write_reads)
			die("-b cannot be combined with -s ll, -g, -H, -I or -w");
		if (opt.streams < 1 || opt.streams > 64) die("-S must be in [1, 64]");
		if (opt.buffers == 0) opt.buffers = 2 * opt.streams;
		if (opt.buffers < 1 || opt.buffers > 256) die("-N must be in [1, 256]");
		return count_batched(argv[optind + 2], k, p, opt);
	}
	if (opt.streams != 2 || opt.buffers || opt.serialize) die("-S, -N and -z need -b");
	return count_file(argv[optind + 2], k, p, opt);
}

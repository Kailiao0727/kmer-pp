// Parse-only timing with kmer-cnt's kseq (same parser as kc-c1..c4); no k-mer counting.
// Usage: parse_only <0|1> <in.fa[.gz]>   mode 0: parse only; mode 1: parse + copy seqs into one contiguous buffer
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <zlib.h>
#include "kseq.h"
KSEQ_INIT(gzFile, gzread)

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + t.tv_nsec * 1e-9; }

int main(int argc, char *argv[])
{
	if (argc < 3) { fprintf(stderr, "Usage: parse_only <0|1> <in.fa>\n"); return 1; }
	int mode = atoi(argv[1]);
	double t0 = now();
	gzFile fp = gzopen(argv[2], "r");
	if (!fp) return 2;
	kseq_t *ks = kseq_init(fp);
	size_t n = 0, sum = 0, cap = 1 << 20;
	char *buf = mode ? malloc(cap) : 0;
	while (kseq_read(ks) >= 0) {
		if (mode) {
			while (sum + ks->seq.l > cap) cap <<= 1, buf = realloc(buf, cap);
			memcpy(buf + sum, ks->seq.s, ks->seq.l);
		}
		sum += ks->seq.l, ++n;
	}
	kseq_destroy(ks);
	gzclose(fp);
	double t1 = now();
	unsigned long x = 0; // touch buffer so the copy can't be elided
	if (mode) for (size_t i = 0; i < sum; i += 4096) x += buf[i];
	printf("reads=%zu bases=%zu parse_s=%.6f chk=%lu\n", n, sum, t1 - t0, x);
	free(buf);
	return 0;
}

// Benchmark instrumentation shared by patched cuda-{fast,slow,dumb}.cu.
// Adds CUDA error checks, stage timers (stderr) and an untimed table dump (KC_DUMP=file).
#pragma once
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { \
	fprintf(stderr, "CUDA error: %s at %s:%d: %s\n", #x, __FILE__, __LINE__, cudaGetErrorString(e_)); \
	exit(2); } } while (0)
#define CK_LAUNCH() do { CK(cudaGetLastError()); CK(cudaDeviceSynchronize()); } while (0)

static double bench_now(void) {
	struct timespec t;
	clock_gettime(CLOCK_MONOTONIC, &t);
	return t.tv_sec + t.tv_nsec * 1e-9;
}

// Copy the whole table to host and write "slot\tkey\tvalue" for every occupied slot.
static void bench_dump_table(const unsigned long long *keys_d, const unsigned int *values_d, unsigned int capacity) {
	const char *fn = getenv("KC_DUMP");
	if (!fn) return;
	unsigned long long *keys = (unsigned long long*)malloc(capacity * sizeof(unsigned long long));
	unsigned int *values = (unsigned int*)malloc(capacity * sizeof(unsigned int));
	CK(cudaMemcpy(keys, keys_d, capacity * sizeof(unsigned long long), cudaMemcpyDeviceToHost));
	CK(cudaMemcpy(values, values_d, capacity * sizeof(unsigned int), cudaMemcpyDeviceToHost));
	FILE *fp = fopen(fn, "w");
	if (!fp) { perror(fn); exit(3); }
	unsigned int occupied = 0;
	for (unsigned int i = 0; i < capacity; ++i)
		if (keys[i] != 0 || values[i] != 0) {
			fprintf(fp, "%u\t%llu\t%u\n", i, keys[i], values[i]);
			++occupied;
		}
	fclose(fp);
	fprintf(stderr, "DUMP occupied=%u capacity=%u\n", occupied, capacity);
	free(keys);
	free(values);
}

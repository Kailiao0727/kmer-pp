// Order-independent fingerprint of a KC_DUMP table ("slot\tkey\tvalue" per occupied slot).
// Slot positions are ignored, so two runs agree iff they store the same multiset of (key, count)
// pairs (up to 64-bit hash collisions). Reads a file or stdin; used through a pipe so the
// multi-GB dump never touches disk:  KC_DUMP=>(dumpsum) prog ...
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

static uint64_t mix(uint64_t x) // splitmix64 finalizer
{
	x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
	x ^= x >> 27; x *= 0x94d049bb133111ebULL;
	return x ^ (x >> 31);
}

int main(int argc, char *argv[])
{
	FILE *fp = argc > 1 ? fopen(argv[1], "r") : stdin;
	if (!fp) { perror(argv[1]); return 1; }
	unsigned long slot, value;
	unsigned long long key;
	uint64_t slots = 0, total = 0, sum = 0, x = 0;
	while (fscanf(fp, "%lu\t%llu\t%lu", &slot, &key, &value) == 3) {
		uint64_t h = mix(key ^ mix(value + 0x9e3779b97f4a7c15ULL));
		++slots, total += value, sum += h, x ^= h;
	}
	printf("slots=%llu total=%llu sum=%016llx xor=%016llx\n", (unsigned long long)slots,
	       (unsigned long long)total, (unsigned long long)sum, (unsigned long long)x);
	return 0;
}

#!/usr/bin/env python3
"""Minimal build/run fixes + instrumentation for upstream cuda-*.cu (in place, on copies in patched/)."""
import re
import sys


def sub1(s, old, new):
    n = s.count(old)
    assert n == 1, f"expected 1 match, got {n}: {old!r}"
    return s.replace(old, new)


def common(s):
    s = sub1(s, "#include <limits.h>\n", "#include <limits.h>\n#include \"bench.h\"\n")
    # wrap CUDA runtime calls with error checks
    s = re.sub(r"(?<![\w(])(cuda(?:Malloc|Memset|Memcpy|Free)\s*\([^;]*\));", r"CK(\1);", s)
    s = sub1(s, "    fp = fopen(fn, \"r\");",
             "    double t0 = bench_now(), t1, t2, t3, t5, t6, t7;\n    fp = fopen(fn, \"r\");")
    # FIX: linked-list free used `current` after free()
    s = sub1(s, "for(current = head; current; current=current->next){",
             "for(current = head; current; current=head){\n        head = current->next;")
    return s


TIMING = ('    t7 = bench_now();\n'
          '    fprintf(stderr, "TIMING host_read=%.6f cuda_init=%.6f alloc=%.6f h2d=%.6f '
          'count_kernel=%.6f hist_kernel=%.6f d2h=%.6f cleanup=%.6f total_in_prog=%.6f\\n",\n'
          '            t1 - t0, ti - t1, t2 - ti, t3 - t2, ms_count / 1000.0, ms_hist / 1000.0, t6 - t5, t7 - t6, t7 - t0);\n')

EVENTS_DECL = ('    cudaEvent_t e0, e1, e2;\n'
               '    float ms_count, ms_hist;\n'
               '    CK(cudaEventCreate(&e0)); CK(cudaEventCreate(&e1)); CK(cudaEventCreate(&e2));\n')

EVENTS_END = ('    CK(cudaEventElapsedTime(&ms_count, e0, e1));\n'
              '    CK(cudaEventElapsedTime(&ms_hist, e1, e2));\n')


def patch_contiguous(s):
    """cuda-fast.cu / cuda-dumb.cu (contiguous reads array)."""
    s = common(s)
    # FIX: strcpy needs strlen+1 bytes
    s = sub1(s, "node->sequence = (char*)malloc(strlen(line));", "node->sequence = (char*)malloc(strlen(line) + 1);")
    s = sub1(s, "\t// allocate memory in device\n",
             "    t1 = bench_now();\n    CK(cudaFree(0)); // force context creation so it is timed separately\n"
             "    double ti = bench_now();\n\t// allocate memory in device\n")
    s = sub1(s, "\t// copy data to device\n", "    t2 = bench_now();\n\t// copy data to device\n")
    s = sub1(s, "    // invocar kernels\n", "    t3 = bench_now();\n    // invocar kernels\n" + EVENTS_DECL)
    s = sub1(s,
             "\tkernel_count_seq_kmers<<<ceil(read_count/(float)thr), thr>>>(ht_d, k, reads_d);\n    cudaDeviceSynchronize();\n",
             "\tCK(cudaEventRecord(e0));\n"
             "\tkernel_count_seq_kmers<<<ceil(read_count/(float)thr), thr>>>(ht_d, k, reads_d);\n"
             "\tCK(cudaEventRecord(e1));\n    CK_LAUNCH();\n")
    s = sub1(s,
             "\tkernel_print_hist<<<ceil(capacity/(float)thr), thr>>>(ht_d, cnt_d);\n    cudaDeviceSynchronize();\n",
             "\tkernel_print_hist<<<ceil(capacity/(float)thr), thr>>>(ht_d, cnt_d);\n"
             "\tCK(cudaEventRecord(e2));\n    CK_LAUNCH();\n" + EVENTS_END + "    t5 = bench_now();\n")
    # FIX: these two copies used a device pointer (ht->keys/values == keys_d/values_d) as the host
    # destination; their results were never used. Removed; KC_DUMP does a correct copy instead.
    s = sub1(s, "\tCK(cudaMemcpy(ht->keys, keys_d, capacity * sizeof(unsigned long long int), cudaMemcpyDeviceToHost));\n", "")
    s = sub1(s, "\tCK(cudaMemcpy(ht->values, values_d, capacity * sizeof(unsigned int), cudaMemcpyDeviceToHost));\n", "")
    s = sub1(s, "\tCK(cudaMemcpy(cnt, cnt_d, 256 * sizeof(unsigned int), cudaMemcpyDeviceToHost));\n",
             "\tCK(cudaMemcpy(cnt, cnt_d, 256 * sizeof(unsigned int), cudaMemcpyDeviceToHost));\n"
             "    t6 = bench_now();\n    bench_dump_table(keys_d, values_d, capacity); // untimed, only with KC_DUMP\n")
    s = sub1(s, "    free(reads);\n\tHashTable_destory(ht);\n", "    free(reads);\n\tHashTable_destory(ht);\n" + TIMING)
    return s


if __name__ == "__main__":
    for fn in sys.argv[1:]:
        with open(fn) as f:
            src = f.read()
        with open(fn, "w") as f:
            f.write(patch_contiguous(src))

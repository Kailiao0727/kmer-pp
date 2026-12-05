#!/bin/bash
# Reproduce everything: build, data subsets, benchmark, race experiment, summary.
# Expects sources/ (kmer-cnt @ e2574719, gpu-kmer-counter @ b1c7d21) and data/M_abscessus_HiSeq_10M.fa.gz.
set -euo pipefail
cd "$(dirname "$0")"
NVCC=/usr/local/cuda-12.3/bin/nvcc
S=sources/kmer-cnt G=sources/gpu-kmer-counter
mkdir -p bin patched logs results
for i in 1 2; do gcc -g -Wall -O2 -o bin/kc-c$i $S/kc-c$i.c -lz; done                 # upstream Makefile flags
for i in 3 4; do gcc -g -Wall -O2 -o bin/kc-c$i $S/kc-c$i.c $S/kthread.c -lz -lpthread; done
gcc -g -Wall -Ofast -o bin/parse-data $G/parse-data.c -lz
$NVCC -O3 --ptxas-options=-O3 -arch=sm_89 -o bin/kc-gpu src/kc-gpu.cu    # revised versions (scripts/versions.py)
gcc -O2 -Wall -o bin/dumpsum tools/dumpsum.c
# patched/ = upstream + patches/*.diff (see REPORT.md); bench.h is new
for f in fast slow dumb; do
  cp $G/cuda-$f.cu patched/ && chmod u+w patched/cuda-$f.cu && patch -s patched/cuda-$f.cu patches/cuda-$f.diff
  $NVCC -O3 --ptxas-options=-O3 -arch=sm_89 -o bin/cuda-$f patched/cuda-$f.cu -lz
done
python3 scripts/make_subsets.py
rm -f results/runs.csv results/race_runs.csv
python3 scripts/bench.py 10240 102400 1024000 | tee logs/bench_console.log
python3 scripts/race.py 1 8192 20 cuda-fast cuda-dumb | tee logs/race_console_seed1.log
python3 scripts/race.py 2 65536 5 cuda-fast  | tee logs/race_console_seed2.log
python3 scripts/race.py 2 65536 20 cuda-dumb | tee -a logs/race_console_seed2.log
python3 scripts/race.py 3 8192 5 cuda-fast   | tee logs/race_console_seed3.log
python3 scripts/race.py 3 8192 20 cuda-dumb  | tee -a logs/race_console_seed3.log
python3 scripts/summarize.py | tee results/summary_tables.md

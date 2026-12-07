#!/bin/bash
# Build all programs for this machine, create the datasets if missing, and write the kc-c1 reference
# histograms that scripts/versions.py checks every run against.
#   NVCC (default: nvcc on PATH)   ARCH (default sm_120)   KC_DATA, KC_OUT (see cluster/env.sh)
set -euo pipefail
cd "$(dirname "$0")/.."
source cluster/env.sh
S=sources/kmer-cnt
mkdir -p bin "$KC_OUT/ref"
LOG="$KC_OUT/build.log"; : > "$LOG"
for i in 1 2; do gcc -g -Wall -O2 -o bin/kc-c$i $S/kc-c$i.c -lz; done                 # upstream Makefile flags
for i in 3 4; do gcc -g -Wall -O2 -o bin/kc-c$i $S/kc-c$i.c $S/kthread.c -lz -lpthread; done
gcc -O2 -Wall -o bin/dumpsum tools/dumpsum.c
# --resource-usage: registers per kernel go to build.log (they were 26 for both count kernels on sm_89)
"$NVCC" -O3 --ptxas-options=-O3 -arch="$ARCH" --resource-usage -o bin/kc-gpu src/kc-gpu.cu 2>&1 | tee -a "$LOG"
"$NVCC" -O3 --ptxas-options=-O3 -arch="$ARCH" -o bin/cuda-fast patched/cuda-fast.cu -lz 2>&1 | tee -a "$LOG"   # = V0

# datasets (same filters and reads as on the development machine)
if [ ! -f "$KC_DATA/full.fa" ]; then
  [ -f data/full.fa ] || { python3 scripts/make_full.py; python3 scripts/make_subsets.py; }
  if [ "$(realpath "$KC_DATA")" != "$(realpath data)" ]; then
    mkdir -p "$KC_DATA" && cp data/full.fa data/full.txt data/sub*.fa data/sub*.txt "$KC_DATA/"
  fi
fi
md5sum "$KC_DATA"/full.fa "$KC_DATA"/sub*.fa | tee -a "$LOG"

# kc-c1 reference histograms (input-only property; compared with the development machine's if present)
for ds in 10240 102400 1024000 full; do
  f="$KC_DATA/$([ $ds = full ] && echo full || echo sub$ds).fa"
  ref="$KC_OUT/ref/kc-c1.$ds.out"
  [ -s "$ref" ] || bin/kc-c1 -k 31 "$f" > "$ref"
  old=$([ $ds = full ] && echo logs/full/kc-c1.run1.out || echo logs/bench/$ds/kc-c1.run1.out)
  if [ -f "$old" ]; then
    cmp -s <(tail -255 "$ref") <(tail -255 "$old") && echo "ref $ds: same histogram as dev machine" \
      || echo "ref $ds: DIFFERS from dev machine ($old)"
  fi
done | tee -a "$LOG"
echo "build done -> bin/, refs in $KC_OUT/ref"

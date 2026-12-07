#!/bin/bash
# Pack the repo for another machine: sources, scripts, git history, dev-machine logs and the raw input
# (data/M_abscessus_HiSeq_10M.fa.gz; build.sh recreates full.fa / sub*.fa from it). No binaries.
#   cluster/pack.sh [OUT.tar.gz]      (default ../kmer-bench-cluster.tar.gz)
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=${1:-../kmer-bench-cluster.tar.gz}
tar czf "$OUT" --exclude=./bin --exclude='./data/full.*' --exclude='./data/sub*' --exclude='./out-*' \
    --exclude=__pycache__ .
ls -lh "$OUT"

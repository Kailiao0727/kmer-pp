#!/usr/bin/env python3
"""Full official dataset with the same filters as make_subsets.py (100 bp, ACGT only, no A{31}/T{31}),
truncated to a multiple of 1024 reads. Writes data/full.fa and data/full.txt (same reads)."""
import gzip, re
bad = re.compile(r"[^ACGT]|A{31}|T{31}")
reads = []
with gzip.open("data/M_abscessus_HiSeq_10M.fa.gz", "rt") as f:
    scanned = 0
    for hdr in f:
        seq = next(f).rstrip("\n"); scanned += 1
        if len(seq) == 100 and not bad.search(seq): reads.append((hdr, seq))
n = len(reads) // 1024 * 1024
with open("data/full.fa", "w") as fa, open("data/full.txt", "w") as txt:
    for hdr, seq in reads[:n]: fa.write(hdr + seq + "\n"); txt.write(seq + "\n")
print(f"scanned={scanned} passed={len(reads)} written={n}")

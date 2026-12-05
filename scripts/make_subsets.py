#!/usr/bin/env python3
"""Fixed subsets of the official FASTA: first N reads (file order) that are exactly 100 bp,
ACGT-only, and contain no run of 31 A or 31 T (=> no canonical key 0 at k=31).
Writes data/subN.fa (CPU input) and data/subN.txt (GPU input, one read per line), same reads."""
import gzip, re, sys
sizes = [10240, 102400, 1024000]
bad = re.compile(r"[^ACGT]|A{31}|T{31}")
src = "data/M_abscessus_HiSeq_10M.fa.gz"
out = {n: (open(f"data/sub{n}.fa", "w"), open(f"data/sub{n}.txt", "w")) for n in sizes}
kept = scanned = 0
with gzip.open(src, "rt") as f:
    for hdr in f:
        seq = next(f).rstrip("\n"); scanned += 1
        if len(seq) != 100 or bad.search(seq): continue
        kept += 1
        for n, (fa, txt) in out.items():
            if kept <= n: fa.write(hdr + seq + "\n"); txt.write(seq + "\n")
        if kept == max(sizes): break
for fa, txt in out.values(): fa.close(); txt.close()
print(f"scanned={scanned} kept={kept}")

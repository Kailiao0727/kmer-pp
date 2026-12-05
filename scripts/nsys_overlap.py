#!/usr/bin/env python3
"""Overlap of H2D copies and count kernels in an nsys sqlite export (nsys export --type sqlite).
usage: nsys_overlap.py file.sqlite ...
Prints, over the window from the first read copy to the last count kernel: total copy time, total
kernel time, how much copy time ran while some count kernel was running, GPU idle time (neither a copy
nor a kernel active), and how much time two or more count kernels ran at once."""
import sqlite3, sys

def union(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out

def length(iv): return sum(e - s for s, e in iv)

def intersect(a, b):
    i = j = 0; out = []
    while i < len(a) and j < len(b):
        s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if s < e: out.append([s, e])
        if a[i][1] < b[j][1]: i += 1
        else: j += 1
    return out

for path in sys.argv[1:]:
    db = sqlite3.connect(path)
    k = db.execute("""select k.start, k.end from CUPTI_ACTIVITY_KIND_KERNEL k join StringIds s on k.shortName = s.id
                      where s.value like '%count_seq_kmers%'""").fetchall()
    c = db.execute("select start, end, bytes from CUPTI_ACTIVITY_KIND_MEMCPY where copyKind = 1 and bytes > 4096").fetchall()
    lo, hi = min(x[0] for x in c + k), max(x[1] for x in k)
    ku, cu = union([[s, e] for s, e in k]), union([[s, e] for s, e, _ in c])
    both = length(intersect(cu, ku))
    busy = length(union([[s, e] for s, e in k] + [[s, e] for s, e, _ in c]))
    # time with >= 2 kernels running
    ev = sorted([(s, 1) for s, _ in k] + [(e, -1) for _, e in k])
    cur = multi = 0; prev = None
    for t, d in ev:
        if prev is not None and cur >= 2: multi += t - prev
        cur += d; prev = t
    ms = lambda x: x / 1e6
    gb = sum(b for _, _, b in c) / 1e9
    print(f"{path.split('/')[-1]:<28} window {ms(hi - lo):6.1f} ms | copies {len(c):3d} {ms(length(cu)):6.1f} ms "
          f"({gb / (length(cu) / 1e9):.1f} GB/s) | kernels {len(k):3d} busy {ms(length(ku)):6.1f} ms | "
          f"copy under kernel {ms(both):5.1f} ms ({100 * both / length(cu):3.0f}%) | GPU idle {ms(hi - lo - busy):5.1f} ms | "
          f">=2 kernels {ms(multi):5.1f} ms")

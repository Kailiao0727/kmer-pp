#!/usr/bin/env python3
"""results/runs.csv -> results/results.csv (median/min/max of runs 1..5, warm-up excluded) + markdown tables."""
import csv, collections, statistics as st
rows = [r for r in csv.DictReader(open("results/runs.csv")) if r["run"] != "0"]
g = collections.defaultdict(list)
for r in rows:
    assert r["exit"] == "0", r
    g[(int(r["reads"]), r["program"])].append(r)
STAGES = ["host_read", "cuda_init", "alloc", "h2d", "count_kernel", "hist_kernel", "d2h", "cleanup", "total_in_prog"]
out = []
for (n, p), rs in sorted(g.items()):
    w = [float(r["wall_s"]) for r in rs]
    d = {"reads": n, "program": p, "runs": len(rs), "wall_median_s": st.median(w), "wall_min_s": min(w), "wall_max_s": max(w),
         "hist_matches_c1": "/".join([str(sum(r["hist_matches_c1"] == "1" for r in rs)), str(len(rs))]) if p != "parse-data" else ""}
    if rs[0]["timing"]:
        t = [dict(kv.split("=") for kv in r["timing"].split()) for r in rs]
        for s in STAGES: d[s + "_median_s"] = st.median(float(x[s]) for x in t)
    out.append(d)
med = {(d["reads"], d["program"]): d for d in out}
for d in out:
    fast = med[(d["reads"], "cuda-fast")]["wall_median_s"]
    d["speedup_fast_vs_this"] = d["wall_median_s"] / fast   # baseline / candidate(fast)
keys = list(dict.fromkeys(k for d in out for k in d))
with open("results/results.csv", "w", newline="") as f:
    w = csv.DictWriter(f, keys); w.writeheader(); w.writerows(out)
print("| reads | program | wall median (s) | min–max (s) | hist=c1 | fast speedup vs this |")
print("|---|---|---|---|---|---|")
for d in out:
    print(f"| {d['reads']:,} | {d['program']} | {d['wall_median_s']:.4f} | {d['wall_min_s']:.4f}–{d['wall_max_s']:.4f} | {d['hist_matches_c1']} | {d['speedup_fast_vs_this']:.2f}× |")
print()
print("| reads | program | " + " | ".join(STAGES) + " |"); print("|---" * (len(STAGES) + 2) + "|")
for d in out:
    if "alloc_median_s" in d:
        print(f"| {d['reads']:,} | {d['program']} | " + " | ".join(f"{d[s + '_median_s'] * 1000:.2f}" for s in STAGES) + " |")
for n in sorted({d["reads"] for d in out}):
    s, f = med[(n, "cuda-slow")], med[(n, "cuda-fast")]
    print(f"{n}: slow/fast wall={s['wall_median_s']/f['wall_median_s']:.2f}  count_kernel={s['count_kernel_median_s']/f['count_kernel_median_s']:.2f} "
          f"kernels(count+hist)={(s['count_kernel_median_s']+s['hist_kernel_median_s'])/(f['count_kernel_median_s']+f['hist_kernel_median_s']):.2f} "
          f"alloc+h2d slow={1000*(s['alloc_median_s']+s['h2d_median_s']):.1f}ms fast={1000*(f['alloc_median_s']+f['h2d_median_s']):.1f}ms")

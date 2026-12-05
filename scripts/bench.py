#!/usr/bin/env python3
"""Small CPU/GPU k-mer benchmark. Each config: 1 warm-up + 5 timed runs, each a fresh process,
run sequentially. stdout -> file (histogram), stderr -> file (TIMING line for GPU programs).
Usage: bench.py SIZE [SIZE ...]   (writes logs/bench/SIZE/*, appends results/runs.csv)"""
import csv, os, re, subprocess, sys, tempfile, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
K, GPU_P, RUNS = 31, 27, 5


def configs(n):
    fa, txt = f"{ROOT}/data/sub{n}.fa", f"{ROOT}/data/sub{n}.txt"
    b = f"{ROOT}/bin"
    return [
        ("kc-c1", [f"{b}/kc-c1", "-k", str(K), fa]),
        ("kc-c2", [f"{b}/kc-c2", "-k", str(K), fa]),               # p = default 10 (partition bits)
        ("kc-c3", [f"{b}/kc-c3", "-k", str(K), fa]),
        ("kc-c4", [f"{b}/kc-c4", "-k", str(K), fa]),               # default -t 4
        ("cuda-fast", [f"{b}/cuda-fast", str(K), str(GPU_P), txt]),
        ("cuda-slow", [f"{b}/cuda-slow", str(K), str(GPU_P), txt]),
        ("cuda-dumb", [f"{b}/cuda-dumb", str(K), str(GPU_P), txt]),
        ("parse-data", [f"{b}/parse-data", fa]),                   # one-time FASTA -> text conversion
    ]


def hist(path):
    with open(path) as f:
        rows = [l.split() for l in f]
    return [r for r in rows if len(r) == 2 and r[0].isdigit()][-255:]


def main():
    os.makedirs(f"{ROOT}/results", exist_ok=True)
    csv_path = f"{ROOT}/results/runs.csv"
    new = not os.path.exists(csv_path)
    out = open(csv_path, "a", newline="")
    w = csv.writer(out)
    if new:
        w.writerow(["reads", "program", "run", "wall_s", "exit", "hist_matches_c1", "timing"])
    for n in map(int, sys.argv[1:]):
        d = f"{ROOT}/logs/bench/{n}"
        os.makedirs(d, exist_ok=True)
        ref = None
        for name, cmd in configs(n):
            # parse-data writes a fixed filename into cwd -> run it in a scratch dir
            cwd = tempfile.mkdtemp(dir=d) if name == "parse-data" else d
            for run in range(RUNS + 1):          # run 0 = warm-up (logged, not in stats)
                so, se = f"{d}/{name}.run{run}.out", f"{d}/{name}.run{run}.err"
                with open(so, "w") as fo, open(se, "w") as fe:
                    t0 = time.perf_counter()
                    rc = subprocess.run(cmd, stdout=fo, stderr=fe, cwd=cwd).returncode
                    wall = time.perf_counter() - t0
                timing = ""
                with open(se) as f:
                    m = re.search(r"^TIMING (.*)$", f.read(), re.M)
                    if m: timing = m.group(1)
                if name == "parse-data":
                    match = ""
                else:
                    h = hist(so)
                    if name == "kc-c1" and run == 0: ref = h
                    match = int(h == ref and len(h) == 255)
                w.writerow([n, name, run, f"{wall:.6f}", rc, match, timing]); out.flush()
                print(f"{n:>8} {name:<10} run{run} {wall:9.4f}s rc={rc} match={match}", flush=True)
            if name == "parse-data":
                with open(f"{cwd}/M_abscessus_HiSeq_10M.txt") as a, open(f"{ROOT}/data/sub{n}.txt") as b:
                    print(f"parse-data output identical to sub{n}.txt: {a.read() == b.read()}")
                os.remove(f"{cwd}/M_abscessus_HiSeq_10M.txt")


if __name__ == "__main__":
    main()

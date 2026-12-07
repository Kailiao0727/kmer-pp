#!/usr/bin/env python3
"""Correctness checks and benchmark for the revised versions (V0 reference + bin/kc-gpu variants).

  versions.py verify [SET]           exact key->count vs an independent oracle on sub10240 (+ multi-line FASTA
                                     for the base set), then a full-table fingerprint (tools/dumpsum) of every
                                     version vs V0 on full
  versions.py bench SET DATASET ...  1 warm-up round + 5 measured rounds; each round runs every version of SET
                                     once (interleaved, fresh process each, sequential). DATASET is full or a
                                     subset size. Writes logs/versions/DATASET/*, appends
                                     results/versions_runs.csv, prints stage medians
SETS: base (V0, R-STD-LL, S-BULK), blocks (S-BULK with count-kernel block size 1024/512/256/128),
      layout (S-BULK with V0's split keys[]/values[] table vs one 16-byte {key, count} slot per entry),
      workers (S-BULK vs P-BULK with 1/2/4/6/12 Pthreads, each with and without huge pages (-H), plus
               P-BULK with a host-side gather (-g) at 6 and 12 workers),
      combo (the AoS table with the serial and the best parallel host preparation),
      init (CUDA context creation overlapped with parsing, -I),
      pipe (S-BATCH vs S-PIPE: batch size 16K/64K/256K/1M reads x 1/2/4 streams, S-BATCH at each batch size),
      ppipe (P-PIPE: 1/2/4/6/12 parser threads, SoA and AoS, at the batch/stream setting given by PIPE_B/PIPE_S),
      pool (S-PIPE-64K-S2 with 4/8/16/80 host buffers: does back-pressure on the parser cost time?),
      final (Phase 6 ablation chain V0 -> ... -> P-PIPE-2-AOS, plus the CPU references kc-c1 and kc-c4;
             verify skips the CPU programs, whose histograms bench still checks against kc-c1's)

Environment (defaults reproduce the RTX 4070 SUPER / Ryzen 5 8500G runs exactly):
  KC_THREADS  thread counts swept by workers/ppipe, comma-separated (default 1,2,4,6,12). The largest one
              replaces "12" and half of it replaces "6" in the combo/init/final sets (e.g. 1,2,3,6 on a
              6-CPU Slurm allocation gives P-BULK-6-AOS and kc-c4-t6)
  KC_DATA     directory with full.{fa,txt} and subN.{fa,txt} (default: repo data/; on a cluster use node-local disk)
  KC_OUT      where logs/versions/, results/ and the kc-c1 reference histograms (ref/) go (default: repo root)
  PIPE_B, PIPE_S        batch reads / streams of the ppipe and final sets (default 65536 / 2)
  FINAL_BULK_T          workers of the best non-batched version in final (default 4: P-BULK-4-H-AOS-I)
  FINAL_PIPE_T          parsers of the final pipelined version (default 2: P-PIPE-2-AOS)
"""
import csv, os, re, statistics as st, subprocess, sys, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, f"{ROOT}/scripts")
from race import compare  # dump file vs expected key->count dict

K, P, RUNS = 31, 27, 5
BIN = f"{ROOT}/bin"
OUT = os.environ.get("KC_OUT", ROOT)
THREADS = [int(t) for t in os.environ.get("KC_THREADS", "1,2,4,6,12").split(",")]
TMAX, THALF = max(THREADS), max(THREADS) // 2
STAGES = ["host_read", "parse_busy", "cuda_init", "alloc", "h2d", "count_kernel", "pipeline", "hist_kernel", "d2h", "cleanup",
          "total_in_prog"]  # batched versions report `pipeline` instead of h2d + count_kernel, and
                            # `parse_busy` (parsing without the waits for a free buffer)


def data(ds, ext):
    d = os.environ.get("KC_DATA", f"{ROOT}/data")
    return f"{d}/full.{ext}" if ds == "full" else f"{d}/sub{ds}.{ext}"


def v0(ds):
    return ("V0", [f"{BIN}/cuda-fast", str(K), str(P), data(ds, "txt")])     # = R-TXT


def kc_gpu(name, ds, *opts):
    return (name, [f"{BIN}/kc-gpu", *opts, str(K), str(P), data(ds, "fa")])


def versions(set_name, ds):
    if set_name == "base":
        return [v0(ds), kc_gpu("R-STD-LL", ds, "-s", "ll"), kc_gpu("S-BULK", ds, "-s", "pack")]
    if set_name == "blocks":
        return [kc_gpu(f"S-BULK-B{b}", ds, "-s", "pack", "-B", str(b)) for b in (1024, 512, 256, 128)]
    if set_name == "layout":
        return [kc_gpu("S-BULK", ds, "-s", "pack", "-L", "soa"), kc_gpu("S-BULK-AOS", ds, "-s", "pack", "-L", "aos")]
    if set_name == "workers":
        vs = [kc_gpu("S-BULK", ds, "-s", "pack"), kc_gpu("S-BULK-H", ds, "-s", "pack", "-H")]
        for t in THREADS:
            vs += [kc_gpu(f"P-BULK-{t}", ds, "-t", str(t)), kc_gpu(f"P-BULK-{t}-H", ds, "-t", str(t), "-H")]
        return vs + [kc_gpu(f"P-BULK-{t}-G", ds, "-t", str(t), "-g") for t in (THALF, TMAX)]
    if set_name == "combo":
        return [kc_gpu("S-BULK", ds, "-s", "pack"), kc_gpu("S-BULK-AOS", ds, "-s", "pack", "-L", "aos"),
                kc_gpu(f"P-BULK-{THALF}-H", ds, "-t", str(THALF), "-H"), kc_gpu(f"P-BULK-{TMAX}", ds, "-t", str(TMAX)),
                kc_gpu(f"P-BULK-{THALF}-H-AOS", ds, "-t", str(THALF), "-H", "-L", "aos"),
                kc_gpu(f"P-BULK-{TMAX}-AOS", ds, "-t", str(TMAX), "-L", "aos")]
    if set_name == "init":
        return [kc_gpu("S-BULK", ds, "-s", "pack"), kc_gpu("S-BULK-I", ds, "-s", "pack", "-I"),
                kc_gpu("S-BULK-AOS-I", ds, "-s", "pack", "-L", "aos", "-I"),
                kc_gpu(f"P-BULK-{TMAX}-AOS", ds, "-t", str(TMAX), "-L", "aos"),
                kc_gpu(f"P-BULK-{TMAX}-AOS-I", ds, "-t", str(TMAX), "-L", "aos", "-I"),
                kc_gpu(f"P-BULK-{THALF}-H-AOS-I", ds, "-t", str(THALF), "-H", "-L", "aos", "-I"),
                kc_gpu("P-BULK-4-H-AOS-I", ds, "-t", "4", "-H", "-L", "aos", "-I")]
    if set_name == "pipe":
        vs = [kc_gpu("S-BULK", ds, "-s", "pack"), kc_gpu("S-BULK-I", ds, "-s", "pack", "-I")]
        for b, tag in ((16384, "16K"), (65536, "64K"), (262144, "256K"), (1048576, "1M")):
            vs.append(kc_gpu(f"S-BATCH-{tag}", ds, "-b", str(b), "-z"))
            vs += [kc_gpu(f"S-PIPE-{tag}-S{n}", ds, "-b", str(b), "-S", str(n)) for n in (1, 2, 4)]
        return vs
    if set_name == "ppipe":
        b, n = os.environ.get("PIPE_B", "65536"), os.environ.get("PIPE_S", "2")
        vs = [kc_gpu("P-BULK-4-H-AOS-I", ds, "-t", "4", "-H", "-L", "aos", "-I")]
        for lay in ("soa", "aos"):
            sfx = "-AOS" if lay == "aos" else ""
            vs += [kc_gpu(f"P-PIPE-{t}{sfx}", ds, "-b", b, "-S", n, "-t", str(t), "-L", lay) for t in THREADS]
        return vs
    if set_name == "pool":
        return [kc_gpu(f"S-PIPE-64K-S2-N{n}", ds, "-b", "65536", "-S", "2", "-N", str(n)) for n in (4, 8, 16, 80)]
    if set_name == "final":
        pipe = ["-b", os.environ.get("PIPE_B", "65536"), "-S", os.environ.get("PIPE_S", "2")]
        bt, pt = os.environ.get("FINAL_BULK_T", "4"), os.environ.get("FINAL_PIPE_T", "2")
        return [v0(ds), kc_gpu("R-STD-LL", ds, "-s", "ll"), kc_gpu("S-BULK", ds, "-s", "pack"),
                kc_gpu("S-BULK-AOS", ds, "-L", "aos"), kc_gpu(f"P-BULK-{TMAX}-AOS", ds, "-t", str(TMAX), "-L", "aos"),
                kc_gpu(f"P-BULK-{bt}-H-AOS-I", ds, "-t", bt, "-H", "-L", "aos", "-I"),
                kc_gpu("S-PIPE", ds, *pipe), kc_gpu("S-PIPE-AOS", ds, *pipe, "-L", "aos"),
                kc_gpu(f"P-PIPE-{pt}-AOS", ds, *pipe, "-t", pt, "-L", "aos"),
                ("kc-c1", [f"{BIN}/kc-c1", "-k", str(K), data(ds, "fa")]),
                ("kc-c4-t4", [f"{BIN}/kc-c4", "-t", "4", "-k", str(K), data(ds, "fa")]),
                (f"kc-c4-t{TMAX}", [f"{BIN}/kc-c4", "-t", str(TMAX), "-k", str(K), data(ds, "fa")])]
    sys.exit(f"unknown set {set_name}")


def c1_hist(ds):
    ref = f"{OUT}/ref/kc-c1.{ds}.out"               # written by cluster/build.sh on a new machine
    if os.path.exists(ref):
        return hist(ref)
    path = f"{ROOT}/logs/full/kc-c1.run1.out" if ds == "full" else f"{ROOT}/logs/bench/{ds}/kc-c1.run1.out"
    return hist(path)


def hist(path):
    with open(path) as f:
        rows = [l.split() for l in f]
    return [r for r in rows if len(r) == 2 and r[0].isdigit()][-255:]


def run_with_dump(cmd, out_path, sink):
    """Run cmd with KC_DUMP pointing at a pipe; sink = file object (exact dump) or None (-> dumpsum)."""
    r, w = os.pipe()
    if sink is None:
        reader = subprocess.Popen([f"{BIN}/dumpsum"], stdin=r, stdout=subprocess.PIPE, text=True)
    else:
        reader = subprocess.Popen(["cat"], stdin=r, stdout=sink)
    os.close(r)
    env = dict(os.environ, KC_DUMP=f"/dev/fd/{w}")
    with open(out_path, "w") as fo, open(out_path[:-4] + ".err", "w") as fe:
        rc = subprocess.run(cmd, stdout=fo, stderr=fe, env=env, pass_fds=(w,)).returncode
    os.close(w)
    got = reader.communicate()[0]
    return rc, (got.strip() if sink is None else None)


def exact_oracle(txt):
    enc, rc = {"A": 0, "C": 1, "G": 2, "T": 3}, str.maketrans("ACGT", "TGCA")
    c = {}
    for read in open(txt):
        read = read.strip()
        for i in range(len(read) - K + 1):
            w = read[i:i + K]
            if set(w) - set("ACGT"): continue
            m = min(w, w.translate(rc)[::-1])
            key = int("".join(str(enc[b]) for b in m), 4)
            c[key] = c.get(key, 0) + 1
    return c


def verify(set_name):
    d = f"{OUT}/logs/versions/verify"
    os.makedirs(d, exist_ok=True)
    ok = True

    # 1. exact key -> count on a small set, against an independent Python oracle
    exp = exact_oracle(data(10240, "txt"))
    multi = f"{d}/sub10240.multiline.fa"           # same reads, 60-column multi-line records
    with open(data(10240, "fa")) as f, open(multi, "w") as o:
        for h in f:
            s = next(f).rstrip("\n")
            o.write(h + "".join(s[i:i + 60] + "\n" for i in range(0, len(s), 60)))
    cases = [c for c in versions(set_name, 10240) if not c[0].startswith("kc-c")]
    if set_name == "base":
        cases += [(n + "-multiline", c[:-1] + [multi]) for n, c in cases if n != "V0"]
    for name, cmd in cases:
        dump = f"{d}/{name}.sub10240.dump"
        with open(dump, "w") as sink:
            rc, _ = run_with_dump(cmd, f"{d}/{name}.sub10240.out", sink)
        got, dup, wrong = compare(dump, exp)
        good = rc == 0 and not wrong and not dup
        ok &= good
        print(f"exact  sub10240 {name:<20} rc={rc} keys={len(got)}/{len(exp)} wrong={len(wrong)} dup={dup} "
              f"{'OK' if good else 'FAIL'}", flush=True)
        os.remove(dump)

    # 2. full dataset: whole-table fingerprint must equal V0's, histogram must equal kc-c1's
    ref_h, ref_sum = c1_hist("full"), None
    full = [c for c in versions(set_name, "full") if not c[0].startswith("kc-c")]
    for name, cmd in ([v0("full")] if full[0][0] != "V0" else []) + full:
        out = f"{d}/{name}.full.out"
        rc, fp = run_with_dump(cmd, out, None)
        ref_sum = ref_sum or fp
        good = rc == 0 and fp == ref_sum and hist(out) == ref_h
        ok &= good
        print(f"table  full     {name:<20} rc={rc} {fp} hist==c1:{hist(out) == ref_h} {'OK' if good else 'FAIL'}",
              flush=True)
    print("ALL OK" if ok else "SOME CHECKS FAILED")
    return 0 if ok else 1


def bench(set_name, datasets):
    os.makedirs(f"{OUT}/results", exist_ok=True)
    csv_path = f"{OUT}/results/versions_runs.csv"
    new = not os.path.exists(csv_path)
    out = open(csv_path, "a", newline="")
    w = csv.writer(out)
    if new:
        w.writerow(["date", "dataset", "version", "run", "wall_s", "exit", "hist_matches_c1", "timing"])
    date = time.strftime("%Y-%m-%d %H:%M")
    for ds in datasets:
        d = f"{OUT}/logs/versions/{ds}"
        os.makedirs(d, exist_ok=True)
        ref = c1_hist(ds)
        rows = {}
        for run in range(RUNS + 1):                  # round 0 = warm-up (logged, not in stats)
            for name, cmd in versions(set_name, ds):
                so, se = f"{d}/{name}.run{run}.out", f"{d}/{name}.run{run}.err"
                with open(so, "w") as fo, open(se, "w") as fe:
                    t0 = time.perf_counter()
                    rc = subprocess.run(cmd, stdout=fo, stderr=fe).returncode
                    wall = time.perf_counter() - t0
                m = re.search(r"^TIMING (.*)$", open(se).read(), re.M)
                timing = m.group(1) if m else ""
                match = int(hist(so) == ref)
                w.writerow([date, ds, name, run, f"{wall:.6f}", rc, match, timing]); out.flush()
                print(f"{ds:>8} {name:<13} run{run} {wall:8.4f}s rc={rc} match={match}", flush=True)
                if run and rc == 0 and match:
                    t = dict(kv.split("=") for kv in timing.split())
                    rows.setdefault(name, []).append([wall] + [float(t.get(s, "nan")) for s in STAGES])
        print(f"\n{ds}: medians in ms over {RUNS} runs (valid runs only)")
        print(f"{'version':<20} {'n':>2} {'wall':>7} " + " ".join(f"{s[:12]:>12}" for s in STAGES))
        for name, rs in rows.items():
            med = [st.median(col) * 1000 for col in zip(*rs)]
            print(f"{name:<20} {len(rs):>2} {med[0]:7.1f} " + " ".join(f"{v:12.1f}" if v == v else f"{'-':>12}"
                                                                     for v in med[1:]))


if __name__ == "__main__":
    if sys.argv[1:2] == ["verify"]:
        sys.exit(verify(sys.argv[2] if len(sys.argv) > 2 else "base"))
    elif sys.argv[1:2] == ["bench"] and len(sys.argv) > 3:
        bench(sys.argv[2], sys.argv[3:])
    else:
        sys.exit(__doc__)

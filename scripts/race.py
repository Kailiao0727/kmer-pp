#!/usr/bin/env python3
"""cuda-dumb race experiment.
One fixed-seed 100 bp ACGT read, duplicated COPIES times -> heavy contention on the same 70 k-mers.
Oracle: independent string computation, min(window, revcomp) per k=31 window, exact counts.
Each GPU run uses KC_DUMP (untimed) to copy the full table back; we compare key->count exactly.
Usage: race.py SEED COPIES RUNS PROGRAM... (appends results/race_runs.csv)"""
import collections, csv, os, random, subprocess, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
K, P = 31, 20                       # 2^20 slots for ~70 distinct keys: no table pressure
ENC = {"A": 0, "C": 1, "G": 2, "T": 3}
RC = str.maketrans("ACGT", "TGCA")


def make_read(seed):
    rng = random.Random(seed)
    while True:
        s = "".join(rng.choice("ACGT") for _ in range(100))
        if set(s) - {"A", "T"}:      # not all A/T
            return s


def oracle(read, copies):
    c = collections.Counter()
    for i in range(len(read) - K + 1):
        w = read[i:i + K]
        c[min(w, w.translate(RC)[::-1])] += copies   # lexicographic ACGT order == 2-bit numeric order
    return {int("".join(str(ENC[b]) for b in w), 4): n for w, n in c.items()}


def compare(dump, exp):
    slots = collections.defaultdict(list)
    with open(dump) as f:
        for line in f:
            _, key, val = map(int, line.split())
            slots[key].append(val)
    got = {k: sum(v) for k, v in slots.items()}
    dup = sum(1 for v in slots.values() if len(v) > 1)
    wrong = [(k, exp.get(k, 0), got.get(k, 0)) for k in set(exp) | set(got) if exp.get(k, 0) != got.get(k, 0)]
    return got, dup, sorted(wrong, key=lambda t: t[1] - t[2], reverse=True)


def main():
    seed, copies, runs = map(int, sys.argv[1:4])
    progs = sys.argv[4:]
    read = make_read(seed)
    exp = oracle(read, copies)
    assert 0 not in exp, "canonical key 0 present"
    d = f"{ROOT}/logs/race/seed{seed}_n{copies}"
    os.makedirs(d, exist_ok=True)
    txt = f"{d}/reads.txt"
    with open(txt, "w") as f:
        f.write((read + "\n") * copies)
    with open(f"{d}/oracle.tsv", "w") as f:
        for k in sorted(exp): f.write(f"{k}\t{exp[k]}\n")
    print(f"seed={seed} copies={copies} read={read} distinct_kmers={len(exp)} "
          f"expected_total={sum(exp.values())} blocks={copies // 1024}")
    path = f"{ROOT}/results/race_runs.csv"
    new = not os.path.exists(path)
    with open(path, "a", newline="") as fo:
        w = csv.writer(fo)
        if new:
            w.writerow(["seed", "copies", "program", "run", "exit", "occupied_slots", "distinct_expected",
                        "total_expected", "total_got", "keys_wrong", "dup_key_slots", "max_abs_err",
                        "example_key", "example_expected", "example_got"])
        for prog in progs:
            for r in range(1, runs + 1):
                dump = f"{d}/{prog}.run{r}.dump"
                env = dict(os.environ, KC_DUMP=dump)
                with open(f"{d}/{prog}.run{r}.out", "w") as so, open(f"{d}/{prog}.run{r}.err", "w") as se:
                    rc = subprocess.run([f"{ROOT}/bin/{prog}", str(K), str(P), txt], stdout=so, stderr=se, env=env).returncode
                if rc != 0:
                    w.writerow([seed, copies, prog, r, rc] + [""] * 10); print(f"{prog} run{r} FAILED rc={rc}"); continue
                got, dup, wrong = compare(dump, exp)
                occ = sum(1 for _ in open(dump))
                ex = wrong[0] if wrong else ("", "", "")
                mx = max((abs(e - g) for _, e, g in wrong), default=0)
                w.writerow([seed, copies, prog, r, rc, occ, len(exp), sum(exp.values()), sum(got.values()),
                            len(wrong), dup, mx, *ex])
                print(f"{prog:<10} run{r:>2} wrong_keys={len(wrong):>3} dup={dup} total={sum(got.values())}"
                      f"/{sum(exp.values())} example={ex}")


if __name__ == "__main__":
    main()

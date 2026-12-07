#!/usr/bin/env python3
"""Peak memory of every version of a versions.py set on one dataset (one run each, not timed).

  memory.py SET DATASET

Host: peak resident set size from /usr/bin/time (%M). It includes the pages of the mmap'd input file
that the program touched (file-backed, shared with the page cache), so it is not only private memory.
GPU: largest `used_memory` that nvidia-smi reports for the process, polled while it runs. The
polling interval is ~20-50 ms (the nvidia-smi call itself), so short-lived peaks can be missed.
Appends to results/memory.csv.
"""
import csv, os, subprocess, sys, threading, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import versions as V


def gpu_peak(pid_box, stop, out):
    peak = 0
    while not stop.is_set():
        r = subprocess.run(["nvidia-smi", "--query-compute-apps=pid,used_memory", "--format=csv,noheader,nounits"],
                           capture_output=True, text=True).stdout
        for line in r.splitlines():
            p, m = [x.strip() for x in line.split(",")]
            if pid_box and p.isdigit() and int(p) in pid_box and m.isdigit():
                peak = max(peak, int(m))
    out.append(peak)


def main(set_name, ds):
    os.makedirs(f"{V.OUT}/results", exist_ok=True)
    path = f"{V.OUT}/results/memory.csv"
    new = not os.path.exists(path)
    with open(path, "a", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(["date", "dataset", "version", "host_max_rss_mib", "gpu_peak_mib", "exit"])
        for name, cmd in V.versions(set_name, ds):
            pid_box, stop, out = set(), threading.Event(), []
            t = threading.Thread(target=gpu_peak, args=(pid_box, stop, out))
            t.start()
            p = subprocess.Popen(["/usr/bin/time", "-f", "MAXRSS %M"] + cmd, stdout=subprocess.DEVNULL,
                                 stderr=subprocess.PIPE, text=True)
            time.sleep(0.01)
            # /usr/bin/time forks the program: watch its children too
            kids = subprocess.run(["pgrep", "-P", str(p.pid)], capture_output=True, text=True).stdout.split()
            pid_box.update(int(k) for k in kids)
            err = p.communicate()[1]
            stop.set(); t.join()
            rss = next(int(l.split()[1]) for l in err.splitlines() if l.startswith("MAXRSS"))
            row = [time.strftime("%Y-%m-%d %H:%M"), ds, name, f"{rss / 1024:.0f}", out[0], p.returncode]
            w.writerow(row); f.flush()
            print(f"{ds:>8} {name:<18} host {rss / 1024:7.0f} MiB  gpu {out[0]:6d} MiB  rc={p.returncode}", flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])

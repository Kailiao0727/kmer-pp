#!/usr/bin/env python3
"""Key count-kernel numbers from `ncu --metrics ... --csv` outputs (the *.atomics.csv files of cluster/suite.sh ncu).
usage: ncu_summary.py N_KMERS file.atomics.csv ...   (full dataset: 4,963,328 reads x 70 = 347432960 k-mers)"""
import csv, sys

TIME_UNIT = {"nsecond": 1e-9, "usecond": 1e-6, "msecond": 1e-3, "second": 1.0}
n_kmers = int(sys.argv[1])
print(f"{'file':<28} {'ms':>7} {'L2 atom req':>12} {'L2 atom miss':>13} {'DRAM r+w sect':>14} "
      f"{'sect/k-mer':>10} {'G sect/s':>9} {'DRAM %':>7}")
for path in sys.argv[2:]:
    m = {}
    for r in csv.reader(open(path)):
        if len(r) == 15 and r[0] != "ID":
            m[r[12]] = (r[13], float(r[14].replace(",", "")) if r[14] not in ("", "n/a") else float("nan"))
    get = lambda k: m.get(k, ("", float("nan")))[1]
    unit, t = m.get("gpu__time_duration.sum", ("nsecond", float("nan")))
    secs = t * TIME_UNIT.get(unit, float("nan"))
    req, miss = get("lts__t_requests_op_atom.sum"), get("lts__t_sectors_op_atom_lookup_miss.sum")
    sect = get("dram__sectors_read.sum") + get("dram__sectors_write.sum")
    name = path.rsplit("/", 1)[-1].replace(".atomics.csv", "")
    print(f"{name:<28} {secs * 1e3:7.1f} {req / 1e6:11.1f}M {miss / 1e6:8.1f}M({miss / req:4.0%}) {sect / 1e6:13.1f}M "
          f"{sect / n_kmers:10.2f} {sect / secs / 1e9:9.2f} "
          f"{get('dram__cycles_active.avg.pct_of_peak_sustained_elapsed'):7.1f}")
    missing = [k for k in ("gpu__time_duration.sum", "lts__t_requests_op_atom.sum", "dram__sectors_read.sum") if k not in m]
    if missing:
        print(f"  missing metrics (not available on this GPU/ncu?): {missing}")

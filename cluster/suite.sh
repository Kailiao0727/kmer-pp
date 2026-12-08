#!/bin/bash
#SBATCH -J kmer-bench
#SBATCH -p class_nodes
#SBATCH -w cmpt046
#SBATCH -c 6
#SBATCH --gres=gpu:1
#SBATCH -t 00:30:00
#SBATCH -o kmer-bench-%j.log
# Partition, node and GPU request were checked with a test job on cmpt046 (2026-12-07). srun from the
# login node failed there ("Communication connection failure"), so submit with sbatch, FROM THE REPO
# DIRECTORY (the job cds to $SLURM_SUBMIT_DIR). If -t is above the partition limit, the job stays pending
# with reason PartitionTimeLimit. The QOS pp_qos allows at most 30 min per job (sacctmgr show qos).
#
# Runs the experiment stages in the order given, all inside one allocation:
#   sbatch cluster/suite.sh probe build verify base layout workers init pipe
#   PIPE_B=... PIPE_S=... FINAL_BULK_T=... FINAL_PIPE_T=... sbatch cluster/suite.sh ppipe final memory nsys ncu
# Stages: probe build verify base blocks layout workers init pipe ppipe pool final memory nsys ncu
# Output: $KC_OUT (default out-<hostname>/): env.txt, build.log, logs/, results/, nsys/, ncu/
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")/..}"
[ -f cluster/env.sh ] || cd "$(dirname "$0")/.."
source cluster/env.sh
: "${PIPE_B:=65536}" "${PIPE_S:=2}" "${FINAL_PIPE_T:=2}"
export PIPE_B PIPE_S FINAL_PIPE_T
mkdir -p "$KC_OUT"
CON="$KC_OUT/console"; mkdir -p "$CON"
# KC_DATA on node-local disk: copy the datasets there from data/ if they are not there yet (data/ may be NFS)
if [ ! -f "$KC_DATA/full.fa" ] && [ -f data/full.fa ] && [ "$(realpath -m "$KC_DATA")" != "$(realpath data)" ]; then
  mkdir -p "$KC_DATA" && cp data/full.fa data/full.txt data/sub*.fa data/sub*.txt "$KC_DATA/" && echo "copied datasets to $KC_DATA"
fi
V="python3 scripts/versions.py"
: "${SETS_VERIFY:=base layout workers init pipe ppipe final}"
FA="$KC_DATA/full.fa"

stage() {
  case "$1" in
    probe) cluster/probe.sh ;;
    build) cluster/build.sh ;;
    verify) for s in $SETS_VERIFY; do $V verify $s || echo "VERIFY FAILED: $s"; done ;;
    final)  $V bench final full 1024000 102400 10240 ;;
    base|blocks|layout|workers|combo|init|pipe|ppipe|pool) $V bench "$1" full ;;
    memory) python3 scripts/memory.py final full ;;
    nsys)
      d="$KC_OUT/nsys"; mkdir -p "$d"
      for v in "S-BATCH:-b $PIPE_B -z" "S-PIPE-S1:-b $PIPE_B -S 1" "S-PIPE-S$PIPE_S:-b $PIPE_B -S $PIPE_S" \
               "P-PIPE-$FINAL_PIPE_T-AOS:-b $PIPE_B -S $PIPE_S -t $FINAL_PIPE_T -L aos"; do
        n=full_${v%%:*}; opts=${v#*:}
        "$NSYS" profile -t cuda -f true -o "$d/$n" bin/kc-gpu $opts 31 27 "$FA" > "$d/$n.log" 2>&1
        "$NSYS" export --type sqlite -f true -o "$d/$n.sqlite" "$d/$n.nsys-rep" >> "$d/$n.log" 2>&1
      done
      python3 scripts/nsys_overlap.py "$d"/*.sqlite ;;
    ncu)
      d="$KC_OUT/ncu"; mkdir -p "$d"
      M=gpu__time_duration.sum,lts__d_atomic_input_cycles_active.avg.pct_of_peak_sustained_elapsed,lts__t_requests_op_atom.sum,lts__t_requests_op_red.sum,lts__t_sectors_op_atom_lookup_miss.sum,lts__t_sectors_op_atom.sum,lts__t_sectors_op_red.sum,dram__cycles_active.avg.pct_of_peak_sustained_elapsed,dram__sectors_read.sum,dram__sectors_write.sum,smsp__warp_issue_stalled_long_scoreboard_per_warp_active.pct,smsp__warp_issue_stalled_lg_throughput_per_warp_active.pct,smsp__warp_issue_stalled_drain_per_warp_active.pct,smsp__warp_issue_stalled_membar_per_warp_active.pct,smsp__inst_executed_op_global_atom.sum,smsp__inst_executed_op_global_red.sum,smsp__inst_executed_op_global_ld.sum,lts__t_sectors_srcunit_tex_op_read.sum,lts__t_sector_hit_rate.pct
      K="--kernel-name regex:kernel_count_seq_kmers --launch-count 1"
      for lay in soa aos; do
        n=full_S-BULK-$lay
        # same sections as on the development machine (logs/ncu/full_S-BULK-*.details.csv)
        "$NCU" $K --section SpeedOfLight --section LaunchStats --section Occupancy --section SchedulerStats \
            --section WarpStateStats --section MemoryWorkloadAnalysis -f -o "$d/$n" \
            bin/kc-gpu -L $lay 31 27 "$FA" > "$d/$n.log" 2>&1
        "$NCU" -i "$d/$n.ncu-rep" --page details --csv > "$d/$n.details.csv" 2>>"$d/$n.log"
        if ! "$NCU" $K --metrics $M --csv bin/kc-gpu -L $lay 31 27 "$FA" 2>>"$d/$n.log" | grep kernel_count > "$d/$n.atomics.csv"; then
          echo "metric list rejected on this GPU; collecting one metric at a time" | tee -a "$d/$n.log"
          : > "$d/$n.atomics.csv"
          for m in ${M//,/ }; do
            "$NCU" $K --metrics $m --csv bin/kc-gpu -L $lay 31 27 "$FA" 2>>"$d/$n.log" | grep kernel_count >> "$d/$n.atomics.csv"
          done
        fi
      done
      python3 scripts/ncu_summary.py 347432960 "$d"/*.atomics.csv ;;
    *) echo "unknown stage $1"; return 1 ;;
  esac
}

[ $# -gt 0 ] || { sed -n "/^# Runs/,/^# Output/p" "$0"; exit 1; }
for s in "$@"; do
  echo "##### $s  $(date -Is)  host=$(hostname -s)  data=$KC_DATA"
  squeue -w "$(hostname -s)" -h -o "#####   job on node: %i %u cpus=%C %b" 2>/dev/null
  t0=$SECONDS
  stage "$s" 2>&1 | tee "$CON/$s.log"
  echo "##### $s done in $((SECONDS - t0)) s"
done

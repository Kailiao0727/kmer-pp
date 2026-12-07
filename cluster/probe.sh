#!/bin/bash
# Record the facts about this machine that the results depend on -> $KC_OUT/env.txt.
# Run it inside the same kind of allocation as the benchmark (e.g. the Slurm job), not on the login node.
cd "$(dirname "$0")/.."
source cluster/env.sh
mkdir -p "$KC_OUT"
OUTF="$KC_OUT/env.txt"
sec() { echo; echo "=== $1"; }
{
sec "host / date"; hostname; date -Is; uname -r
sec "Slurm"; env | grep -E '^SLURM_(JOB_ID|JOB_NODELIST|CPUS|MEM|GPUS|JOB_GPUS|STEP_GPUS)' | sort
sec "CPUs this process may use (6 cores, or 3 cores x 2 hyperthreads?)"
nproc; grep Cpus_allowed_list /proc/self/status
lscpu | grep -E 'Model name|^CPU\(s\)|Thread\(s\) per core|Core\(s\) per socket|MHz|L3'
lscpu -e=CPU,CORE,ONLINE 2>/dev/null
sec "memory limit (cgroup) and RAM"; free -m
cg=$(sed -n 's/^0:://p' /proc/self/cgroup)
for f in /sys/fs/cgroup$cg/memory.max /sys/fs/cgroup/memory$(grep -m1 ':memory:' /proc/self/cgroup | cut -d: -f3)/memory.limit_in_bytes; do
  [ -f "$f" ] && echo "$f: $(cat "$f")"
done
sec "transparent huge pages (-H needs madvise or always)"
cat /sys/kernel/mm/transparent_hugepage/enabled /sys/kernel/mm/transparent_hugepage/defrag
sec "data location (NFS => copy to node-local disk)"; findmnt -T "$KC_DATA" -o TARGET,FSTYPE,SOURCE; df -h "$KC_DATA"
sec "tools"; gcc --version | head -1; "$NVCC" --version | tail -2; python3 --version
for t in /usr/bin/time "$NSYS" "$NCU"; do printf '%-14s %s\n' "$t" "$(command -v $t || echo MISSING)"; done
echo '#include <zlib.h>' | gcc -E - >/dev/null 2>&1 && echo "zlib.h        ok" || echo "zlib.h        MISSING"
sec "GPU"; nvidia-smi
nvidia-smi --query-gpu=name,memory.total,persistence_mode,clocks.max.sm,clocks.max.mem --format=csv
echo "PCIe link: 'Host Max' gen and 'Current' width are what the slot gives (Current gen drops while idle)"
nvidia-smi -q | grep -A13 'GPU Link Info' 
nvidia-smi -q | grep -A3 -E 'Compute Mode|MIG Mode' | head -12
sec "other processes on the GPU right now"; nvidia-smi --query-compute-apps=pid,process_name,used_memory --format=csv
sec "ncu permission to read GPU counters"
"$NCU" --version | tail -1; "$NSYS" --version
if [ -x bin/kc-gpu ]; then
  "$NCU" --kernel-name regex:kernel_count_seq_kmers --launch-count 1 --metrics dram__sectors_read.sum \
      bin/kc-gpu 31 27 "$KC_DATA/sub10240.fa" 2>&1 | grep -E 'ERR_|dram__sectors_read|==ERROR==|error' | head -5
else echo "skipped (no ncu or bin/kc-gpu not built yet)"; fi
} > "$OUTF" 2>&1
echo "wrote $OUTF"

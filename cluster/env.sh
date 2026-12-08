# Settings for running the benchmark on another machine (sourced by the other cluster/*.sh scripts).
# Override any of them in the environment before calling a script.
: "${NVCC:=$(command -v nvcc || echo /usr/local/cuda/bin/nvcc)}"
: "${ARCH:=sm_120}"                                  # RTX 5050 (Blackwell); the dev machine used sm_89
: "${KC_THREADS:=1,2,3,6}"                           # Slurm -c 6 gives 6 CPUs
: "${KC_DATA:=$PWD/data}"                            # put this on node-local disk if data/ is on NFS
: "${KC_OUT:=$PWD/out-$(hostname -s)}"               # logs/, results/, ref/, env.txt of this machine
# profilers: prefer the ones shipped with this CUDA (an old /usr/bin/ncu may not support the driver)
# (not every node has them: cluster/probe.sh lists what it finds)
CUDA_BIN=$(dirname "$NVCC")
_find() { for c in "$CUDA_BIN/$1" $(command -v "$1") $(ls -d "$CUDA_BIN"/../nsight-*/"$1" /opt/nvidia/nsight-*/"$1" \
              /opt/nvidia/nsight-*/bin/"$1" /opt/nvidia/nsight-*/target-linux-x64/"$1" 2>/dev/null | sort -r); do
            [ -x "$c" ] && { echo "$c"; return; }; done; echo "$1"; }
: "${NCU:=$(_find ncu)}"
: "${NSYS:=$(_find nsys)}"
export NVCC ARCH NCU NSYS KC_THREADS KC_DATA KC_OUT

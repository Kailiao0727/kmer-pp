# Settings for running the benchmark on another machine (sourced by the other cluster/*.sh scripts).
# Override any of them in the environment before calling a script.
: "${NVCC:=$(command -v nvcc || echo /usr/local/cuda/bin/nvcc)}"
: "${ARCH:=sm_120}"                                  # RTX 5050 (Blackwell); the dev machine used sm_89
: "${KC_THREADS:=1,2,3,6}"                           # Slurm -c 6 gives 6 CPUs
: "${KC_DATA:=$PWD/data}"                            # put this on node-local disk if data/ is on NFS
: "${KC_OUT:=$PWD/out-$(hostname -s)}"               # logs/, results/, ref/, env.txt of this machine
# profilers: prefer the ones shipped with this CUDA (an old /usr/bin/ncu may not support the driver)
CUDA_BIN=$(dirname "$NVCC")
: "${NCU:=$([ -x "$CUDA_BIN/ncu" ] && echo "$CUDA_BIN/ncu" || command -v ncu || echo ncu)}"
: "${NSYS:=$(command -v nsys || echo "$CUDA_BIN/nsys")}"
export NVCC ARCH NCU NSYS KC_THREADS KC_DATA KC_OUT

# Sourced by setup.sh and run.sh in the work directory, with DIR (this benchmark folder) and
# REPO (its repository) set.
#
# BENCH_GPU: the GPU packages to precompile and benchmark: CUDA if nvidia-smi is found,
# AMDGPU if rocminfo or rocm-smi is found. Set it (e.g. CUDA, AMDGPU, "CUDA AMDGPU", or ""
# for none) to choose. Both are installed everywhere, so every machine has the same versions.
if [ -z "${BENCH_GPU+x}" ]; then
    BENCH_GPU=""
    command -v nvidia-smi > /dev/null && BENCH_GPU="CUDA"
    { command -v rocminfo || command -v rocm-smi; } > /dev/null && BENCH_GPU="$BENCH_GPU AMDGPU"
fi
export BENCH_GPU
# Precompile once at the end instead of after each Pkg operation. This also avoids a bug in
# Julia 1.13, where the precompile after adding CUDA fails with "Unknown package: cuFFT".
export JULIA_PKG_PRECOMPILE_AUTO=0

# Install the locked package versions (manifests/) in env-baseline and env-current, check
# that they fit the Subzero versions, and precompile. Needs internet access only for
# packages that aren't installed yet.
install_envs() {
    mkdir -p env-baseline env-current
    julia --project=env-baseline "$DIR/lib/install_env.jl" baseline subzero-baseline
    # shellcheck disable=SC2086  # BENCH_GPU is a list
    julia --project=env-current "$DIR/lib/install_env.jl" current "$REPO" $BENCH_GPU
}

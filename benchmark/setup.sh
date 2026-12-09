#!/bin/bash
# Create the work directory: a shallow clone of the baseline commit and one Julia
# environment per Subzero version. Usage: setup.sh <workdir> [baseline-ref]
# The baseline is BENCH_BASELINE, or by default the commit in baseline-commit: main before
# the GPU work.
# The GPU package for the current environment is CUDA if nvidia-smi is found, AMDGPU if
# rocminfo or rocm-smi is found. Set BENCH_GPU (e.g. CUDA, AMDGPU, or "CUDA AMDGPU") to choose.
set -e
# Precompile once at the end instead of after each Pkg.add. This also avoids a bug in
# Julia 1.13, where the precompile after adding CUDA fails with "Unknown package: cuFFT".
export JULIA_PKG_PRECOMPILE_AUTO=0
if [ -z "${BENCH_GPU+x}" ]; then
    BENCH_GPU=""
    command -v nvidia-smi > /dev/null && BENCH_GPU="CUDA"
    { command -v rocminfo || command -v rocm-smi; } > /dev/null && BENCH_GPU="$BENCH_GPU AMDGPU"
fi
GPU_PKGS=$(for p in $BENCH_GPU; do printf '"%s", ' "$p"; done)
ADD_GPU=""
[ -n "$GPU_PKGS" ] && ADD_GPU="Pkg.add([$GPU_PKGS]);"
DIR=$(dirname "$(realpath "$0")")
REPO=$(git -C "$DIR" rev-parse --show-toplevel)
WORK=$1; REF=${2:-${BENCH_BASELINE:-$(cat "$DIR/baseline-commit")}}
mkdir -p "$WORK/env-baseline" "$WORK/env-current" && cd "$WORK"
# A shallow clone of only the baseline commit (about 10 MB; a full clone of the repository
# is about 3 GB), rather than a worktree, so that removing the work directory is all the
# cleanup. file:// makes git fetch only that commit instead of copying the whole repository.
SHA=$(git -C "$REPO" rev-parse --verify "$REF^{commit}")
git init --quiet subzero-baseline
git -C subzero-baseline fetch --quiet --depth 1 "file://$REPO" "$SHA"
git -C subzero-baseline checkout --quiet --detach "$SHA"
cp "$DIR/Project.toml" env-baseline/
cp "$DIR/Project.toml" env-current/
julia --project=env-current -e "using Pkg; Pkg.develop(path=\"$REPO\"); $ADD_GPU Pkg.instantiate(); Pkg.precompile()"
julia --project=env-baseline -e "using Pkg; Pkg.develop(path=\"$PWD/subzero-baseline\"); Pkg.instantiate(); Pkg.precompile()"
# Written last, so a work directory without it is incomplete (snellius.sh checks for it)
touch setup-done

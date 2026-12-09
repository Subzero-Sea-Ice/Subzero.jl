#!/bin/bash
# Make the locked package versions of the benchmark environments for the Julia version that
# `julia` runs (e.g. `juliaup default 1.13` first), with the newest versions that fit:
#
#     benchmark/update-manifests.sh
#
# Writes manifests/<env>/Project.toml and manifests/<env>/Manifest-v<major.minor>.toml for
# env-baseline (the commit in baseline-commit) and env-current (this checkout, with CUDA.jl
# and AMDGPU.jl, so that every machine gets the same versions). Commit them: results record
# which lock they were made with, and results of another lock aren't directly comparable.
# Run it when Subzero's dependencies change (run.sh stops then), to update packages, or for
# another Julia version. Dependencies of the benchmarks go in Project.toml in this folder.
set -eo pipefail
export JULIA_PKG_PRECOMPILE_AUTO=0
DIR=$(dirname "$(realpath "$0")")
REPO=$(git -C "$DIR" rev-parse --show-toplevel)
BASELINE=${BENCH_BASELINE:-$(cat "$DIR/baseline-commit")}
SHA=$(git -C "$REPO" rev-parse --verify "$BASELINE^{commit}")
MINOR=$(julia --startup-file=no -e 'print(VERSION.major, ".", VERSION.minor)')
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
git init --quiet "$TMP/subzero-baseline"
git -C "$TMP/subzero-baseline" fetch --quiet --depth 1 "file://$REPO" "$SHA"
git -C "$TMP/subzero-baseline" checkout --quiet --detach "$SHA"
lock() {  # lock <env> <subzero path> [packages to add...]
    local env=$1 subzero=$2
    shift 2
    local add
    add=$(for p in "$@"; do printf '"%s", ' "$p"; done)
    mkdir -p "$TMP/env-$env" "$DIR/manifests/$env"
    cp "$DIR/Project.toml" "$TMP/env-$env/"
    julia --startup-file=no --project="$TMP/env-$env" -e "using Pkg
        Pkg.develop(path = \"$subzero\")
        isempty([$add]) || Pkg.add([$add])"
    # Subzero's path differs per work directory: install_env.jl replaces it
    sed "s#path = \"[^\"]*\"#path = \"../subzero-$env\"#" "$TMP/env-$env/Project.toml" > "$DIR/manifests/$env/Project.toml"
    sed "s#path = \"[^\"]*\"#path = \"../subzero-$env\"#" "$TMP/env-$env/Manifest.toml" > "$DIR/manifests/$env/Manifest-v$MINOR.toml"
}
lock baseline "$TMP/subzero-baseline"
lock current "$REPO" CUDA AMDGPU
echo "Updated the locked package versions for Julia $MINOR in $DIR/manifests:"
git -C "$REPO" status --short -- "$DIR/manifests"

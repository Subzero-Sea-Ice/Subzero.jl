#!/bin/bash
# Create the work directory: a shallow clone of the baseline commit and one Julia
# environment per Subzero version, with the locked package versions in manifests/ (see
# lib/install_env.jl). Usage: setup.sh <workdir> [baseline-ref]
# The baseline is BENCH_BASELINE, or by default the commit in baseline-commit: main before
# the GPU work. BENCH_GPU chooses the GPU packages to precompile (see lib/envs.sh).
set -eo pipefail
DIR=$(dirname "$(realpath "$0")")
REPO=$(git -C "$DIR" rev-parse --show-toplevel)
WORK=$1; REF=${2:-${BENCH_BASELINE:-$(cat "$DIR/baseline-commit")}}
mkdir -p "$WORK" && cd "$WORK"
source "$DIR/lib/envs.sh"
# A shallow clone of only the baseline commit (about 10 MB; a full clone of the repository
# is about 3 GB), rather than a worktree, so that removing the work directory is all the
# cleanup. file:// makes git fetch only that commit instead of copying the whole repository.
SHA=$(git -C "$REPO" rev-parse --verify "$REF^{commit}")
git init --quiet subzero-baseline
git -C subzero-baseline fetch --quiet --depth 1 "file://$REPO" "$SHA"
git -C subzero-baseline checkout --quiet --detach "$SHA"
install_envs
# Written last, so a work directory without it is incomplete (snellius.sh checks for it)
touch setup-done

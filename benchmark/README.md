# Benchmarks: `timestep_sim!` on the GPU vs the CPU baseline

`timestep_sim!` is being ported to KernelAbstractions kernels one step at a time (see
`AGENTS.md`). These benchmarks measure every step of a timestep with:

- **baseline**: Subzero before the GPU work (`main` at 017ecf2), on the CPU with Julia threads.
  It doesn't change, so it runs once per machine.
- **current**: the checked-out Subzero, on the CPU backend and on NVIDIA (CUDA.jl) or AMD
  (AMDGPU.jl) GPUs. Steps that aren't ported run the same CPU code as the baseline.

Each step is a file in [`steps/`](steps/) with notes in `steps/NN_<name>.md`; results are in
`results/<machine>/`.

## Overview

The reference machine is `snellius-gpu_a100-18c` (see [Machines](#machines)). Every machine
has its own table in `results/<machine>/README.md`.

<!-- overview:start -->
| step | ported | baseline 1 thread | baseline 18 threads | current CPU 1 thread | current CPU 18 threads | current CUDA Float64 | current CUDA Float32 | speedup | share of timestep | check | measured |
|---|:-:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|---|
| [`timestep_sim!` (whole timestep)](steps/00_timestep_sim.md) | partly | 75,780 | 29,930 | 78,500 | 30,400 | 30,420 | – | 0.985× | 100% | ✓ | 2026-12-09 `88fb00a` |
| [`add_ghosts!` and removing the ghosts](steps/10_ghosts.md) | yes | 27.0 | 27.7 | 4.78 | 0.85 | 0.47 | 0.47 | 58.8× | <1% | ✓ | 2026-12-09 `88fb00a` |
| [`timestep_collisions!`](steps/20_collisions.md) | no | 52,730 | 6,275 | 54,560 | 6,059 | – | – | – | 21% | ✓ | 2026-12-09 `88fb00a` |
| [`timestep_ridging_rafting!`](steps/30_ridging_rafting.md) | no | 4,144 | 6,930 | 4,203 | 7,049 | – | – | – | 23% | ✓ | 2026-12-09 `88fb00a` |
| [`timestep_coupling!`](steps/40_coupling.md) | no | 16,480 | 16,280 | 16,180 | 16,100 | – | – | – | 54% | ✓ | 2026-12-09 `88fb00a` |
| [`timestep_floe_properties!`](steps/50_floe_properties.md) | yes | 534 | 137 | 178 | 10.9 | 0.39 | 0.32 | 348× | <1% | ✓ | 2026-12-09 `88fb00a` |
| [fracture check (`determine_fractures`, part of `fracture_floes!`)](steps/60_fracture_check.md) | no | 192 | 198 | 193 | 194 | – | – | – | 1% | ✓ | 2026-12-09 `88fb00a` |
| [`fracture_floes!` (including the fracture check)](steps/70_fracture_floes.md) | no | 241 | 243 | 230 | 230 | – | – | – | 1% | – | 2026-12-09 `88fb00a` |
| [`timestep_welding!`](steps/80_welding.md) | no | 1,493 | 1,451 | 1,546 | 1,300 | – | – | – | 5% | ✓ | 2026-12-09 `88fb00a` |
| [`simplify_floes!`](steps/90_simplify.md) | no | 6.24 | 5.69 | 5.11 | 6.38 | – | – | – | <1% | ✓ | 2026-12-09 `88fb00a` |
| [host ↔ device: `FixedWidthFloes`, `adapt`, `update_floes!`](steps/95_transfer.md) | yes | – | – | 110 | 118 | 143 | – | – | – | – | 2026-12-09 `88fb00a` |

Median time of one call in ms for 100,000 floes. ≈: extrapolated from fewer floes as t ∝ nᵇ, with the exponent b.

Machine `snellius-gpu_a100-18c`: Intel(R) Xeon(R) Platinum 8360Y CPU @ 2.40GHz, 1 socket, hyperthreading off, run on CPUs 54-71; GPU: NVIDIA A100-SXM4-40GB; Julia 1.13.4; the locked package versions; the reference input `d128dc5fe6a2`.
<!-- overview:end -->

- **baseline / current**: median time of one call in ms. The GPU columns show the ported
  kernels only; the current CPU columns show the kernels on the CPU backend for ported steps,
  and the baseline code otherwise.
- **speedup**: baseline with all threads / the fastest current Float64 (ported steps only).
- **share of timestep**: baseline with all threads / the baseline of
  [`00_timestep_sim`](steps/00_timestep_sim.md), which runs every step once except welding,
  so the other shares add up to roughly 100% (ridging/rafting is overestimated, see its
  notes; `70_fracture_floes` includes `60_fracture_check`).
- **check**: the current code gives the baseline's result on every backend (✓), see
  [What is measured](#what-is-measured).
- **measured**: date and Subzero commit of the current results.

## Input

`make_input.jl` builds the docs example `docs/literate/examples/shear_flow.jl` on a larger
domain with the same settings (periodic boundaries, shear ocean flow, `Δgrid = 2e3`,
`Float64`, `rng = Xoshiro(1)`; collisions, coupling and simplification on, fractures,
ridging/rafting and welding off): `nfloes = 10_000` on 1.416e6 × 1.416e6 m, the same floe
density, which gives **9,985 floes** with 7.0 vertices on average (with Julia 1.13). It runs
100 timesteps so that velocities, forces and interactions are realistic (2.4 interactions per
floe on average), and saves the floes as plain arrays in `floes_10k.jld2`, so both Subzero
versions load the same floes.

The default size is **100,000 floes**: that field copied 10 times, each shifted by `Lx` in x,
with the grid, domain and ocean copied the same way (`make_model` in `lib/input.jl`). Set
`BENCH_SIZES` for other sizes; typical simulations have 100,000 to 1,000,000 floes.

**Reproducibility.** `run.sh` makes the input with 1 thread and the baseline, because with
more threads the spin-up depends on which thread gets a lock first, and with the current code
it would change with every commit that changes round-off. With the same Julia major.minor
and the locked packages (see [How to run](#how-to-run)), every machine makes the same input
(checked on an i7-12700H and a Xeon 8360Y); Julia 1.12 and 1.13 make different floe fields.
Results record a checksum of the input's contents (`input`) and the Julia version, and the
tables say if they aren't the reference's (`REFERENCE_INPUT` and `REFERENCE_JULIA` in
`summarize.jl`). The file is 90 MB and not committed.

## What is measured

BenchmarkTools, 20 samples per benchmark (`evals = 1`, at most 60 s). The garbage collector
runs before every sample, and setup (e.g. a `deepcopy` of floes that a step changes) isn't
timed. Every step's notes say what it measures. The baseline's per-event `@info` logging is
silenced with a `NullLogger`.

**Extrapolation.** Some baseline steps are too slow for 1,000,000 floes (collisions are
O(n²)). Above `extrapolate_above`, they run on the sizes in `extrapolate_from`, fit
`t = a nᵇ`, and the table shows `≈` with `b`. The same applies to the current code of
unported steps. Ported code must run at the sizes in `BENCH_SIZES`.

**Correctness check.** The baseline saves its result on 1,000 floes (or `check_n`) in the
work directory. The current code compares its result on every backend with it: the maximum
difference relative to the largest value of each field, and whether all fields are
`isapprox`. Steps that use the rng in a threaded loop can't be checked.

**Memory.** A run of all steps with 100,000 floes peaks at 7–9 GB of host memory (max RSS)
and 0.8 GB on the GPU (Snellius, 2026-12-09). For 1,000,000 floes the grid alone has 50
million cells, so run those on an HPC node. `bench.jl` prints its peak memory use at the end.

## Machines

Results of different machines can't be compared, so each has its own folder
`results/<machine>/` (`BENCH_MACHINE`, default: the host name). The results files record the
date, Subzero commit, Julia version, package lock, CPU, the CPUs used, hyperthreading,
sockets and GPU.

The reference machine (`REFERENCE` in `summarize.jl`) is `snellius-gpu_a100-18c`, a quarter
of a `gpu_a100` node of Snellius (SURF), which many people working on Subzero can use:
18 cores of one Intel Xeon Platinum 8360Y (2.4 GHz, no hyperthreading) and one NVIDIA A100
40 GB. Other jobs can run on the rest of the node and share the socket's memory bandwidth.
The A100 runs Float64 at half its Float32 speed; consumer GPUs run it at 1/32 to 1/64, so on
those, check correctness in Float64 and look at Float32 for speed.

Other machines: `laptop-i7-12700H` (the reference before, with an RTX 3050 Ti) and
`thinkpad-p14s` (Ryzen AI 9 HX PRO 470 with a Radeon 890M, older results that aren't
directly comparable).

**CPUs.** `run.sh` runs on all CPUs the process may use (in Slurm, the job's), one thread
each, and the 1-thread runs on the same CPUs. On Intel CPUs with P-cores and E-cores it uses
the P-cores only: an E-core is up to 2× slower, and mixing them makes runs less comparable.
It warns if other CPUs have cores with different maximum frequencies (AMD Zen 5 + Zen 5c, ARM
big.LITTLE) or span more than one socket; set `BENCH_CPUS` (a `taskset` list) then. On macOS
there's no `taskset`, so no pinning.

## How to run

```sh
REPO=/path/to/Subzero.jl            # checked out at the commit to benchmark
WORK=$(mktemp -d)                   # work directory for environments, input, and logs
$REPO/benchmark/setup.sh "$WORK"    # clone at the baseline + env-baseline and env-current
cd "$WORK" && BENCH_MACHINE=<name> $REPO/benchmark/run.sh
rm -rf "$WORK"                      # clean up afterwards
```

On Snellius, `sbatch benchmark/snellius.sh` does all of this; see the comments in the script.
All steps take about 80 minutes there.

`run.sh` installs the locked package versions, makes the input unless `floes_10k.jld2` is in
the work directory (a few minutes), runs `bench.jl baseline` and `bench.jl current` with 1
and `BENCH_THREADS` threads (the 1-thread current run on the CPU only), and updates the
overview tables with `summarize.jl`. It skips baseline steps that already have results for
that number of threads, input, baseline commit, Julia major.minor and lock. Results go to
`results/<machine>/NN_<name>.toml` here, the output to `logs/` in the work directory. To run
some steps only, e.g. after porting one: `BENCH_STEPS=collisions run.sh`.

**Package versions are locked.** `manifests/<env>/` has the project and one manifest per
Julia version (`Manifest-v1.13.toml`) of each environment, made by `update-manifests.sh`.
`setup.sh` and `run.sh` install exactly those versions, and stop if the Julia version has no
manifest or the lock no longer fits the Subzero being benchmarked (a new dependency or compat
bound): run `update-manifests.sh` then and commit the result. Results record the lock
(`manifest`), and baseline results of another lock aren't reused. Every machine installs both
CUDA.jl and AMDGPU.jl, so that all get the same versions, but only uses those in `BENCH_GPU`:
CUDA if `nvidia-smi` is found and AMDGPU if `rocminfo` or `rocm-smi` is (e.g.
`BENCH_GPU=AMDGPU`, or `""` for none).

The baseline commit is `BENCH_BASELINE` or the one in `baseline-commit` (017ecf2). `run.sh`
stops if the work directory's baseline clone is at another commit: make a new work directory
then.

AMDGPU runs use AMDGPU.jl's default memory pool and record its type (`memory_pool`). Since
AMDGPU 2.11, allocating from it is much slower (about 0.2 ms per array on a Radeon 890M,
against 1 µs before), which doubles the time of `adapt to device` with 100,000 floes.

| Variable | Meaning | Default |
|---|---|---|
| `BENCH_MACHINE` | machine name, for the results folder | the host name |
| `BENCH_SIZES` | numbers of floes | `100000` |
| `BENCH_STEPS` | steps to run, with or without their number | all |
| `BENCH_SAMPLES` | samples per benchmark | 20 |
| `BENCH_SECONDS` | maximum time per benchmark in s | 60 |
| `BENCH_BACKENDS` | from `CPU`, `CUDA`, `AMDGPU` | `CPU` + each of CUDA.jl and AMDGPU.jl in the environment with a working GPU |
| `BENCH_FLOES` | input file | `floes_10k.jld2` |
| `BENCH_FORCE=1` | rerun the baseline even if its results exist | |
| `BENCH_BASELINE` (`setup.sh`, `run.sh`) | baseline commit | the one in `baseline-commit` |
| `BENCH_CPUS` (`run.sh`) | CPUs to run on, as a `taskset` list | the P-cores on Intel CPUs with P- and E-cores, else all |
| `BENCH_THREADS` (`run.sh`) | number of threads | the number of CPUs in `BENCH_CPUS` |

Lists are comma-separated.

## Adding or porting a step

A step is a file `steps/NN_<name>.jl` that calls `register_step!` (see `Step` in
`lib/harness.jl`). `bench.jl` runs the files in name order, so there's no list to edit. The
numbers follow `timestep_sim!`, with gaps so that a step can be split later.

```julia
register_step!(;
    title = "`timestep_floe_properties!`",   # for the overview table
    baseline = function (ctx)                # baseline code, CPU
        floes = load_floes(ctx.n)
        trial = @bench(Subzero.timestep_floe_properties!(f, 1, 20, $fs), f = deepcopy($floes))
        record!(ctx, "timestep_floe_properties!", trial; primary = true)
    end,
    current = function (ctx, backend, FT)    # current code; leave out until the step is ported
        ...
        record!(ctx, "kernels", trial; FT, primary = true)
    end,
    baseline_result = n -> Dict(...),        # arrays after one call, for the correctness check
    current_result = (n, backend) -> Dict(...),
    float32 = true,                          # also run `current` in Float32 on GPUs
    extrapolate_above = typemax(Int),        # if the baseline is slow: e.g. 100_000, and
    extrapolate_from = Int[],                # e.g. [25_000, 50_000, 100_000]
)
```

- `record!` keeps a measurement; the one with `primary = true` goes in the overview table,
  others (e.g. parts of the step) only in the results file.
- Step files are loaded in both environments, so functions that only exist in the current
  Subzero can be used in function bodies, not at the top level.
- `lib/input.jl` has the input (`load_floes(n)`, `make_model(floes, n)`, `ghosted_floes(n)`,
  `collided_floes(n)`, `input_simulation(n; kwargs...)`); `lib/backends.jl` has helpers for
  floes on the device (`to_float`, `reset!`, `free!`).

To port a step, add `current` and `current_result`, run `BENCH_STEPS=<step> run.sh`, and write
what you see in `steps/NN_<name>.md`.

### Keeping merge conflicts small

Several steps are ported at the same time, so:

1. A porting PR changes only `steps/NN_<step>.{jl,md}`, `results/<machine>/NN_<step>.toml`
   and that step's row in the overview tables. Helpers start in the step file and move to
   `lib/` in a separate small PR if other steps need them.
2. The tables have a row for every step from the start, so PRs only change rows. Neighbouring
   rows still conflict in git, but the results files never do, so take either side of the
   tables and make them again (`summarize.jl --check` fails if they disagree):

   ```sh
   git checkout --theirs benchmark/README.md benchmark/results/*/README.md
   julia benchmark/summarize.jl && git add benchmark/README.md benchmark/results/*/README.md
   ```

3. The baseline is pinned to 017ecf2 (in `baseline-commit`), not `main`, which gets the GPU
   code. Its results are committed, so a PR only runs the current code of its step on a
   machine with baseline results. Baseline results of another commit aren't reused: to move
   the baseline, change `baseline-commit` and rerun the baseline on every machine.
4. Run the step on the reference machine if you can: `BENCH_STEPS=<step> sbatch
   benchmark/snellius.sh` (Slurm passes the environment variables to the job), and commit
   `results/snellius-gpu_a100-18c/`. Without access to Snellius, run
   `BENCH_MACHINE=<name> BENCH_STEPS=<step> run.sh`, which also runs that step's baseline
   there (5–30 minutes), and commit `results/<name>/`. The reference row is updated later,
   e.g. in a refresh of all steps.
5. Dependencies of the benchmarks go in `Project.toml` in this folder; run
   `update-manifests.sh` after changing it. A PR that updates the lock changes the package
   versions of every step, so do that in a separate PR and rerun all steps.

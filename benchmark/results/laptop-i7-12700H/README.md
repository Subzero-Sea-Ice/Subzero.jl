# Benchmark results: `laptop-i7-12700H`

Made by `summarize.jl` from the results files in this folder: don't edit by hand. See
[the benchmark README](../../README.md) for what the columns mean.

| step | ported | baseline 1 thread | baseline 12 threads | current CPU 1 thread | current CPU 12 threads | current CUDA Float64 | current CUDA Float32 | speedup | share of timestep | check | measured |
|---|:-:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|---|
| [`timestep_sim!` (whole timestep)](../../steps/00_timestep_sim.md) | partly | 37,420 | 19,680 | 43,240 | 19,570 | 20,090 | – | 1.01× | 100% | ✓ | 2026-12-07 `19188a9` |
| [`add_ghosts!` and removing the ghosts](../../steps/10_ghosts.md) | yes | 14.2 | 15.5 | 2.78 | 1.12 | 0.49 | 0.50 | 31.5× | <1% | ✓ | 2026-12-07 `19188a9` |
| [`timestep_collisions!`](../../steps/20_collisions.md) | no | 32,090 | 10,660 | 35,370 | 10,870 | – | – | – | 54% | ✓ | 2026-12-07 `f4df7d5` |
| [`timestep_ridging_rafting!`](../../steps/30_ridging_rafting.md) | no | 2,704 | 4,725 | 3,347 | 4,911 | – | – | – | 24% | ✓ | 2026-12-07 `f4df7d5` |
| [`timestep_coupling!`](../../steps/40_coupling.md) | no | 7,662 | 7,945 | 7,622 | 7,963 | – | – | – | 40% | ✓ | 2026-12-07 `f4df7d5` |
| [`timestep_floe_properties!`](../../steps/50_floe_properties.md) | yes | 254 | 43.5 | 56.7 | 10.1 | 6.65 | 1.89 | 6.53× | <1% | ✓ | 2026-12-07 `19188a9` |
| [fracture check (`determine_fractures`, part of `fracture_floes!`)](../../steps/60_fracture_check.md) | no | 126 | 139 | 129 | 144 | – | – | – | 1% | ✓ | 2026-12-07 `f4df7d5` |
| [`fracture_floes!` (including the fracture check)](../../steps/70_fracture_floes.md) | no | 170 | 160 | 171 | 176 | – | – | – | 1% | – | 2026-12-07 `f4df7d5` |
| [`timestep_welding!`](../../steps/80_welding.md) | no | 794 | 684 | 779 | 669 | – | – | – | 3% | ✓ | 2026-12-07 `f4df7d5` |
| [`simplify_floes!`](../../steps/90_simplify.md) | no | 2.57 | 2.56 | 2.59 | 2.60 | – | – | – | <1% | ✓ | 2026-12-07 `f4df7d5` |
| [host ↔ device: `FixedWidthFloes`, `adapt`, `update_floes!`](../../steps/95_transfer.md) | yes | – | – | 30.9 | 34.7 | 70.3 | – | – | – | – | 2026-12-07 `f4df7d5` |

Median time of one call in ms for 100,000 floes. ≈: extrapolated from fewer floes as t ∝ nᵇ, with the exponent b.

Machine `laptop-i7-12700H`: 12th Gen Intel(R) Core(TM) i7-12700H, 1 socket, hyperthreading on, run on CPUs 0-11; GPU: NVIDIA GeForce RTX 3050 Ti Laptop GPU; Julia 1.12.7 (not the reference Julia 1.13, so not directly comparable); not the locked package versions of `manifests/` (so not directly comparable); input `b3e687377e05` (not the reference input `d128dc5fe6a2`, so not directly comparable).

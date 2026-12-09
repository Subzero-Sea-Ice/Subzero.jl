# Benchmark results: `laptop-i7-12700H`

Made by `summarize.jl` from the results files in this folder: don't edit by hand. See
[the benchmark README](../../README.md) for what the columns mean.

| step | ported | baseline 1 thread | baseline 12 threads | current CPU 1 thread | current CPU 12 threads | current CUDA Float64 | current CUDA Float32 | speedup | share of timestep | check | measured |
|---|:-:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|---|
| [`timestep_sim!` (whole timestep)](../../steps/00_timestep_sim.md) | partly | 41,110 | 18,370 | 41,670 | 20,550 | 27,000 | – | 0.894× | 100% | ✓ | 2026-12-09 `88fb00a` |
| [`add_ghosts!` and removing the ghosts](../../steps/10_ghosts.md) | yes | 13.0 | 14.4 | 2.48 | 0.96 | 0.40 | 0.40 | 36× | <1% | ✓ | 2026-12-09 `88fb00a` |
| [`timestep_collisions!`](../../steps/20_collisions.md) | no | 26,820 | 7,319 | 33,630 | 9,034 | – | – | – | 40% | ✓ | 2026-12-09 `88fb00a` |
| [`timestep_ridging_rafting!`](../../steps/30_ridging_rafting.md) | no | 2,260 | 3,935 | 2,275 | 4,111 | – | – | – | 21% | ✓ | 2026-12-09 `88fb00a` |
| [`timestep_coupling!`](../../steps/40_coupling.md) | no | 7,995 | 7,756 | 7,912 | 8,293 | – | – | – | 42% | ✓ | 2026-12-09 `88fb00a` |
| [`timestep_floe_properties!`](../../steps/50_floe_properties.md) | yes | 255 | 55.5 | 57.6 | 10.2 | 6.72 | 1.84 | 8.26× | <1% | ✓ | 2026-12-09 `88fb00a` |
| [fracture check (`determine_fractures`, part of `fracture_floes!`)](../../steps/60_fracture_check.md) | no | 86.2 | 103 | 87.1 | 104 | – | – | – | 1% | ✓ | 2026-12-09 `88fb00a` |
| [`fracture_floes!` (including the fracture check)](../../steps/70_fracture_floes.md) | no | 112 | 124 | 114 | 116 | – | – | – | 1% | – | 2026-12-09 `88fb00a` |
| [`timestep_welding!`](../../steps/80_welding.md) | no | 787 | 777 | 805 | 676 | – | – | – | 4% | ✓ | 2026-12-09 `88fb00a` |
| [`simplify_floes!`](../../steps/90_simplify.md) | no | 2.57 | 2.64 | 2.60 | 2.59 | – | – | – | <1% | ✓ | 2026-12-09 `88fb00a` |
| [host ↔ device: `FixedWidthFloes`, `adapt`, `update_floes!`](../../steps/95_transfer.md) | yes | – | – | 36.5 | 40.1 | 76.8 | – | – | – | – | 2026-12-09 `88fb00a` |

Median time of one call in ms for 100,000 floes. ≈: extrapolated from fewer floes as t ∝ nᵇ, with the exponent b.

Machine `laptop-i7-12700H`: 12th Gen Intel(R) Core(TM) i7-12700H, 1 socket, hyperthreading on, run on CPUs 0-11; GPU: NVIDIA GeForce RTX 3050 Ti Laptop GPU; Julia 1.13.4; the locked package versions; the reference input `d128dc5fe6a2`.

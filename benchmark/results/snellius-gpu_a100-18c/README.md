# Benchmark results: `snellius-gpu_a100-18c`

Made by `summarize.jl` from the results files in this folder: don't edit by hand. See
[the benchmark README](../../README.md) for what the columns mean.

| step | ported | baseline 1 thread | baseline 18 threads | current CPU 1 thread | current CPU 18 threads | current CUDA Float64 | current CUDA Float32 | speedup | share of timestep | check | measured |
|---|:-:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|---|
| [`timestep_sim!` (whole timestep)](../../steps/00_timestep_sim.md) | partly | 75,780 | 29,930 | 78,500 | 30,400 | 30,420 | – | 0.985× | 100% | ✓ | 2026-12-09 `88fb00a` |
| [`add_ghosts!` and removing the ghosts](../../steps/10_ghosts.md) | yes | 27.0 | 27.7 | 4.78 | 0.85 | 0.47 | 0.47 | 58.8× | <1% | ✓ | 2026-12-09 `88fb00a` |
| [`timestep_collisions!`](../../steps/20_collisions.md) | no | 52,730 | 6,275 | 54,560 | 6,059 | – | – | – | 21% | ✓ | 2026-12-09 `88fb00a` |
| [`timestep_ridging_rafting!`](../../steps/30_ridging_rafting.md) | no | 4,144 | 6,930 | 4,203 | 7,049 | – | – | – | 23% | ✓ | 2026-12-09 `88fb00a` |
| [`timestep_coupling!`](../../steps/40_coupling.md) | no | 16,480 | 16,280 | 16,180 | 16,100 | – | – | – | 54% | ✓ | 2026-12-09 `88fb00a` |
| [`timestep_floe_properties!`](../../steps/50_floe_properties.md) | yes | 534 | 137 | 178 | 10.9 | 0.39 | 0.32 | 348× | <1% | ✓ | 2026-12-09 `88fb00a` |
| [fracture check (`determine_fractures`, part of `fracture_floes!`)](../../steps/60_fracture_check.md) | no | 192 | 198 | 193 | 194 | – | – | – | 1% | ✓ | 2026-12-09 `88fb00a` |
| [`fracture_floes!` (including the fracture check)](../../steps/70_fracture_floes.md) | no | 241 | 243 | 230 | 230 | – | – | – | 1% | – | 2026-12-09 `88fb00a` |
| [`timestep_welding!`](../../steps/80_welding.md) | no | 1,493 | 1,451 | 1,546 | 1,300 | – | – | – | 5% | ✓ | 2026-12-09 `88fb00a` |
| [`simplify_floes!`](../../steps/90_simplify.md) | no | 6.24 | 5.69 | 5.11 | 6.38 | – | – | – | <1% | ✓ | 2026-12-09 `88fb00a` |
| [host ↔ device: `FixedWidthFloes`, `adapt`, `update_floes!`](../../steps/95_transfer.md) | yes | – | – | 110 | 118 | 143 | – | – | – | – | 2026-12-09 `88fb00a` |

Median time of one call in ms for 100,000 floes. ≈: extrapolated from fewer floes as t ∝ nᵇ, with the exponent b.

Machine `snellius-gpu_a100-18c`: Intel(R) Xeon(R) Platinum 8360Y CPU @ 2.40GHz, 1 socket, hyperthreading off, run on CPUs 54-71; GPU: NVIDIA A100-SXM4-40GB; Julia 1.13.4; the locked package versions; the reference input `d128dc5fe6a2`.

# Benchmark results: `snellius-gpu_a100-18c`

Made by `summarize.jl` from the results files in this folder: don't edit by hand. See
[the benchmark README](../../README.md) for what the columns mean.

| step | ported | baseline 1 thread | baseline 18 threads | current CPU 1 thread | current CPU 18 threads | current CUDA Float64 | current CUDA Float32 | speedup | share of timestep | check | measured |
|---|:-:|--:|--:|--:|--:|--:|--:|--:|--:|:-:|---|
| [`timestep_sim!` (whole timestep)](../../steps/00_timestep_sim.md) | partly | 73,420 | 29,300 | 69,750 | 31,040 | 30,740 | – | 0.953× | 100% | ✓ | 2026-12-09 `218f8f3` |
| [`add_ghosts!` and removing the ghosts](../../steps/10_ghosts.md) | yes | 26.2 | 27.3 | 4.74 | 0.85 | 0.46 | 0.46 | 58.8× | <1% | ✓ | 2026-12-09 `218f8f3` |
| [`timestep_collisions!`](../../steps/20_collisions.md) | no | 61,420 | 6,523 | 51,290 | 6,251 | – | – | – | 22% | ✓ | 2026-12-09 `218f8f3` |
| [`timestep_ridging_rafting!`](../../steps/30_ridging_rafting.md) | no | 4,320 | 7,034 | 4,710 | 7,094 | – | – | – | 24% | ✓ | 2026-12-09 `218f8f3` |
| [`timestep_coupling!`](../../steps/40_coupling.md) | no | 15,990 | 15,930 | 15,840 | 16,180 | – | – | – | 54% | ✓ | 2026-12-09 `218f8f3` |
| [`timestep_floe_properties!`](../../steps/50_floe_properties.md) | yes | 507 | 59.2 | 177 | 10.2 | 0.39 | 0.32 | 152× | <1% | ✓ | 2026-12-09 `218f8f3` |
| [fracture check (`determine_fractures`, part of `fracture_floes!`)](../../steps/60_fracture_check.md) | no | 195 | 202 | 197 | 200 | – | – | – | 1% | ✓ | 2026-12-09 `218f8f3` |
| [`fracture_floes!` (including the fracture check)](../../steps/70_fracture_floes.md) | no | 233 | 245 | 233 | 252 | – | – | – | 1% | – | 2026-12-09 `218f8f3` |
| [`timestep_welding!`](../../steps/80_welding.md) | no | 1,495 | 1,416 | 1,502 | 1,292 | – | – | – | 5% | ✓ | 2026-12-09 `218f8f3` |
| [`simplify_floes!`](../../steps/90_simplify.md) | no | 5.00 | 5.04 | 5.03 | 5.30 | – | – | – | <1% | ✓ | 2026-12-09 `218f8f3` |
| [host ↔ device: `FixedWidthFloes`, `adapt`, `update_floes!`](../../steps/95_transfer.md) | yes | – | – | 110 | 110 | 137 | – | – | – | – | 2026-12-09 `218f8f3` |

Median time of one call in ms for 100,000 floes. ≈: extrapolated from fewer floes as t ∝ nᵇ, with the exponent b.

Machine `snellius-gpu_a100-18c`: Intel(R) Xeon(R) Platinum 8360Y CPU @ 2.40GHz, 1 socket, hyperthreading off, run on CPUs 18-35; GPU: NVIDIA A100-SXM4-40GB; Julia 1.13 (not the reference Julia 1.12, so not directly comparable); not the locked package versions of `manifests/` (so not directly comparable); input `d128dc5fe6a2` (not the reference input `b3e687377e05`, so not directly comparable).

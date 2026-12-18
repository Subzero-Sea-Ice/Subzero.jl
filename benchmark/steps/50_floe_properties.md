# `timestep_floe_properties!`

Moves the floes and updates their velocities, stresses and strain from the forces of the
coupling and the collisions. Ported: KernelAbstractions kernels on `FixedWidthFloes`.

- **baseline**: `timestep_floe_properties!(floes, 1, Δt, FloeSettings())`, a
  `Threads.@threads` loop over the floe `StructArray`. Every sample starts from a `deepcopy`
  of the floes (not timed).
- **current**: `timestep_floe_properties!(dev_floes, Δt, FloeSettings(FT); backend)` followed
  by `KernelAbstractions.synchronize(backend)`, with `dev_floes` already on the device. Every
  sample starts by copying the input into `dev_floes` on the device (not timed). Converting
  the floes and copying them between host and device is measured in
  [`95_transfer`](95_transfer.md).
- **current, Float32** (GPU only): the same, with every `Float64` array of the
  `FixedWidthFloes` converted to `Float32` and `FloeSettings(Float32)`.

Correctness check: the centroids, heights, masses, moments, α, velocities, previous-timestep
values, stresses and strain of 1,000 floes after one call, including the copies between host
and device as in `timestep_sim!`.

## Observations

Snellius, 2026-12-09 (`88fb00a`):

- **The kernels on the CPU are 13× faster than the baseline** with 18 threads (10.9 vs
  137 ms) and 3× with 1 thread (178 vs 534 ms), because they don't allocate.
- **The A100 is 28× faster than 18 CPU threads** (0.39 ms), and Float32 is only a little
  faster (0.32 ms). On the laptop's RTX 3050 Ti, which is slow at Float64, Float64 takes
  6.7 ms and Float32 1.8 ms.
- **Copying the floes costs far more than the kernels**: the round trip of
  [`95_transfer`](95_transfer.md) takes 143 ms on CUDA. The GPU only pays off once the floes
  stay on the device between steps.

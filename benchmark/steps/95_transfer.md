# Host ↔ device: `FixedWidthFloes`, `adapt`, `update_floes!`

What `timestep_sim!` does around the ported steps: convert the floe `StructArray` to
`FixedWidthFloes`, copy it to the device with `adapt(backend, …)`, copy it back with
`adapt(Array, …)`, and write the fields back into the `StructArray` with `update_floes!`.
This cost goes away once the floes stay on the device between timesteps. The baseline has
nothing like it.

The primary measurement is the round trip. The parts are measured separately too (in the
results file): `FixedWidthFloes(floes)`, adapt to device, adapt to host, `update_floes!`.
Every sample starts by resetting the floes with `update_floes!` (not timed). On the CPU
backend, `adapt` doesn't copy.

## Observations

Snellius, 2026-12-09 (`88fb00a`), 18 threads, median ms:

| backend | round trip | `FixedWidthFloes` | to device | to host | `update_floes!` |
|---|--:|--:|--:|--:|--:|
| CPU  | 118 | 83.7 | 0    | 0    | 34.4 |
| CUDA | 143 | 81.6 | 14.7 | 12.8 | 33.6 |

The parts are measured separately. Most of the time is spent on the host, in
`FixedWidthFloes` and `update_floes!`, not in the copies. On CUDA, the round trip takes 370×
as long as the `timestep_floe_properties!` kernels (0.39 ms).

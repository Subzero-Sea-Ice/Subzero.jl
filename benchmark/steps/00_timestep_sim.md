# `timestep_sim!` (whole timestep)

One whole timestep of the input simulation, with coupling, fractures (`HiblerYieldCurve`, 3
pieces, no deformation) and ridging/rafting run every timestep (by default, coupling runs
every 10 timesteps and the others are off), so that every step in the overview except welding
is part of it once. Welding is off: welding every timestep merges
most floes within a few timesteps. The time of this step is the denominator of the "share of
timestep" column.

Every sample is the next timestep of the same simulation, as in `run!`, so there is no setup.
The number of floes grows a little between samples because of fractures.

The current code runs with `Simulation(; backend)` on every backend: the ported steps run on
that backend, the others on the CPU. Its time includes copying the floes between host and
device (`95_transfer`).

Correctness check: the number of floes, the total area and mass, and the total momentum after
one timestep of 1,000 floes.

The baseline is extrapolated for more than 100,000 floes, because collisions make it grow
faster than linearly with the number of floes.

## Observations

Snellius, 2026-12-09 (`88fb00a`): a timestep takes 76 s with 1 thread and 30 s with 18.
Coupling is about half of it, collisions and ridging/rafting about a fifth each. The ported
steps are less than 1%, so CUDA (30.4 s) isn't faster than the CPU yet.

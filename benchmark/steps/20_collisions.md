# `timestep_collisions!`

Floe-floe and floe-domain interactions, on the floes with their ghosts. A threaded loop
checks every floe against every later floe (O(n²) bounding-circle tests), and computes the
overlap of the pairs that are close with polygon clipping. A serial pass then copies each
interaction to the other floe, and adds the interactions of the ghosts to their parents.
Every sample starts from a `deepcopy` of the floes with ghosts (not timed).

Correctness check: the collision forces, torques and interactions of 1,000 floes, with a
relative tolerance of 1e-6. The result depends on the number of threads: a floe and its
ghost can both collide with the same floe, and the threaded loop keeps the pair that gets
the lock first, so results can differ by about 1e-7 (relative).

The baseline is extrapolated for more than 100,000 floes, because of the O(n²) pair search.

## Observations

Snellius, 2026-12-09: the baseline takes 53 s with 1 thread and 6.3 s with 18 (8.4×). Every
floe takes the lock of a shared `Dict` for every pair that is close. On the laptop the time
varied a lot between samples with 12 threads (median 8.7 s, minimum 7.0 s); on Snellius it
varies by a few percent.

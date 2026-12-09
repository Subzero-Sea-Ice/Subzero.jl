# `add_ghosts!` and removing the ghosts

`add_ghosts!` adds a copy of every floe that crosses a periodic boundary, for collisions and
ridging/rafting. After those, `timestep_sim!` removes the ghosts again with `deleteat!` on
every field of the floe `StructArray`. Both are measured together. Adding and removing the
ghosts leaves the floes as they were, so there's no setup.

Correctness check: the centroids and the ghost indices of 1,000 floes after `add_ghosts!`.

## Ported

`add_ghosts!(floes::FixedWidthFloes, domain, backend; workspace)` and
`remove_ghosts!(floes, n_init_floes, backend)`. Each of the two passes (east/west, then
north/south) is:

1. a kernel that counts the ghosts of each floe,
2. a scan of the counts with AcceleratedKernels, which gives each floe the rows of its
   ghosts, and a copy of the total to the host,
3. a kernel that plans the ghosts of each floe: source row, ghost id, and shift,
4. a kernel with one thread per value of each ghost, which copies the value from the source
   row (and shifts the centroid and the polygon),
5. a kernel that adds the ghosts to the lists of their parents and swaps parents whose
   centroid is outside of the domain with their last ghost.

Removing the ghosts lowers `n_floes` and empties the parents' lists of ghosts with one
kernel.

`current` measures the kernels only: the floes are already on the device, and one
`GhostWorkspace` is used for all samples, so nothing is allocated on the device. Every sample
starts from the same floes (reset in the setup), because adding ghosts moves floes whose
centroid is outside of the domain. `add_ghosts!` alone is recorded too.

## Observations

Snellius, 2026-12-09 (`88fb00a`), adding and removing the ghosts: 27 ms in the baseline (1 or
18 threads: it isn't threaded), 4.8 ms with the kernels on 1 CPU thread, 0.85 ms with 18, and
0.47 ms on the A100 in both Float64 and Float32. The checks match the baseline exactly.

There is little work: fewer than 1% of the floes get ghosts, almost all in the north/south
pass, because the floe field is copied side by side in x. So most of the GPU time is fixed
costs: each pass launches five kernels, a `fill!` and the scan, and waits for the device
twice.

The ghosts are copied with one thread per value rather than one per floe. On a Radeon 890M
that made adding and removing them 1.5× faster (2026-11-12), but on the CPU backend up to 2×
slower, because every thread first has to find the field of its value. The GPU matters more.

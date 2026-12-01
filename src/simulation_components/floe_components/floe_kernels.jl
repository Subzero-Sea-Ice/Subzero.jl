#=
Run per-floe functions on a KernelAbstractions backend (CPU or GPU).
=#

"""
    per_floe_kernel!(backend, workgroup_size)(f, floes, args; ndrange)

KernelAbstractions kernel that calls `f(floes, i, args...)` for each index `i` in `ndrange`.
Launch it with [`launch_per_floe!`](@ref) rather than directly.

## _Positional arguments_
- `f::Function`: per-floe function with the signature `f(floes, i, args...)`. It must be
    GPU-compatible to run on a GPU backend.
- `floes::FixedWidthFloes`: floes on the device of the kernel's backend
- `args::Tuple`: extra arguments passed on to `f`. They must be isbits.

##  _Returns_
- Nothing. `f` updates `floes` in-place.
"""
@kernel function per_floe_kernel!(f, floes, args)
    i = @index(Global)
    #= Inlined, so that the floes aren't copied into each thread's local memory to pass them
    to f by reference, which made the kernels several times slower on CUDA =#
    @inline f(floes, i, args...)
end

"""
    launch_per_floe!(f, backend, floes, args...; workgroup_size = nothing)

Calls `f(floes, i, args...)` for every floe `i` in use (`1:floes.n_floes`), as a kernel on
`backend`; the spare rows of `floes` are left alone. `f`
is a plain function, so it can also be called and unit-tested on the CPU without
KernelAbstractions. Functions are isbits, so `f` can be passed to the kernel like any other
argument, and the kernel is compiled once for each `f`.

The kernel runs asynchronously: call `KernelAbstractions.synchronize(backend)` before reading
`floes` on the host. Kernels launched on the same backend run in order.

## _Positional arguments_
- `f::Function`: per-floe function with the signature `f(floes, i, args...)`, for example
    [`calc_strain!`](@ref). It must be GPU-compatible to run on a GPU backend.
- `backend::KernelAbstractions.Backend`: backend to run the kernel on, e.g. `CPU()`
- `floes::FixedWidthFloes`: floes, already moved to `backend` with `adapt`
- `args...`: extra arguments passed on to `f`. They must be isbits.

## _Keyword arguments_
- `workgroup_size::Union{Int, Nothing}`: number of floes per workgroup, or `nothing` to let
    KernelAbstractions choose it for the backend and the kernel (Default = `nothing`). A fixed
    size can be more than a backend allows for a large kernel: PoCL limits the workgroup size
    by the kernel's estimated stack use, which depends on the machine (on GitHub CI it allowed
    only 224 for the collision force kernel).

##  _Returns_
- Nothing. `f` updates `floes` in-place.
"""
launch_per_floe!(f, backend, floes, args...; workgroup_size = nothing) =
    launch_per_index!(f, backend, floes, floes.n_floes, args...; workgroup_size)

"""
    launch_per_index!(f, backend, floes, n, args...; workgroup_size = nothing)

Calls `f(floes, k, args...)` for every `k` in `1:n`, as a kernel on `backend`, like
[`launch_per_floe!`](@ref) but for work that isn't one per floe, such as one per pair of
floes that may collide. `k` is then not a floe: `f` gets the floes and the other arrays it
needs to find out what `k` refers to, e.g. a list of pairs as one of `args`. See
`launch_per_floe!` for the arguments and for waiting for the kernel.
"""
function launch_per_index!(f, backend, floes, n, args...; workgroup_size = nothing)
    # Some GPU backends can't launch a kernel without threads
    n == 0 && return
    kernel! = isnothing(workgroup_size) ? per_floe_kernel!(backend) :
        per_floe_kernel!(backend, workgroup_size)
    kernel!(f, floes, args, ndrange = n)
    return
end

#=
Scan the counts per floe that kernels on `backend` wrote into `counts`, into `offsets`
(inclusive), with AcceleratedKernels' scratch memory `scan`, and return the last element: the
total, if the counts after the floes in use are zero. Kernels that add a varying number of
items per floe (ghosts, collision pairs) count them first, so that each floe gets its rows
from the scan, and the host gets the total to check that the items fit. The total is copied
to the host through the buffer `total`, so that this doesn't allocate. This waits for the
kernels to finish first, because the scan may run on the host's threads.
=#
function _scan_total!(offsets, counts, scan, total, backend)
    KernelAbstractions.synchronize(backend)
    AK.accumulate!(+, offsets, counts; workspace = scan)
    copyto!(total, 1, offsets, length(offsets), 1)
    return Int(total[1])
end

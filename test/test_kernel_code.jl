#=
Checks of the compiled code of the kernels. The kernels must not copy the floes into each
thread's memory. If a function that takes the floes, or one of their arrays, isn't inlined
into the kernel, the GPU compiler passes them to it by reference, and so first copies the
whole `FixedWidthFloes` (over 1 kB) into each thread's local memory. That made the kernels
several times slower on CUDA.

The test compiles the kernels for the CPU backend (POCL), which uses the same Julia-level
inlining as the GPU backends, and looks at their optimized Julia IR. So it runs without a GPU.
It doesn't see what LLVM does afterwards: on CUDA, the exact check is that the PTX has no
`__local_depot` (`CUDA.@device_code_ptx`).

With Float32 floes, the kernels must also not compute in Float64 (see `_float64_kernels` in
`test/geometry_ops_gpu_utils.jl`).
=#

# The type of argument `a` of a statement in the optimized code `ci`
_argtype(a::Core.SSAValue, ci) = Core.Compiler.widenconst(ci.ssavaluetypes[a.id])
_argtype(a::Core.Argument, ci) = Core.Compiler.widenconst(ci.slottypes[a.n])
_argtype(a::GlobalRef, ci) = typeof(getglobal(a.mod, a.name))
_argtype(a::QuoteNode, ci) = typeof(a.value)
_argtype(a, ci) = typeof(a)

#= Whether a value of type T is or holds an array, e.g. the floes or a polygon view of them.
`seen` are the types already checked, as some types refer to themselves through their
fields. =#
_holds_array(T, seen = Set{Any}()) = T <: AbstractArray ||
    (isconcretetype(T) && isstructtype(T) && !(T in seen) && (push!(seen, T);
        any(F -> _holds_array(F, seen), fieldtypes(T))))

#=
The calls that weren't inlined into the kernels that `f()` launches on the CPU backend and that
take an array, as a Dict from the kernel (for `per_floe_kernel!`, the per-floe function) to the
names of the called functions. Functions whose names start with `throw` are left out: they are
never inlined, and on the GPU they don't make the kernel copy its arguments.
=#
function _not_inlined_calls(f)
    kernels = Subzero.KernelAbstractions.POCL.@device_code_typed f()
    result = Dict{String, Vector{String}}()
    for (job, codes) in kernels
        calls = _not_inlined_calls(codes)
        isempty(calls) || (result[_kernel_name(job)] = calls)
    end
    return result
end

#= The names of the calls that weren't inlined and take an array, in the typed code `codes`, or
an argument of a type for which `takes` is true =#
function _not_inlined_calls(codes::Vector; takes = _holds_array)
    calls = String[]
    for (ci, _) in codes, stmt in ci.code
        Meta.isexpr(stmt, :invoke) || continue
        mi = stmt.args[1]
        mi isa Core.CodeInstance && (mi = mi.def)
        name = string(mi.def.name)
        startswith(name, "throw") && continue
        any(a -> takes(_argtype(a, ci)), stmt.args[3:end]) && push!(calls, name)
    end
    return unique!(calls)
end

#= The same for the first kernel that `launch()` launches, without compiling it to machine
code, for kernels that POCL takes minutes to compile (see `_first_kernel_job`) =#
_kernel_not_inlined_calls(launch; kwargs...) =
    _not_inlined_calls(Subzero.KernelAbstractions.POCL.GPUCompiler.code_typed(
        _first_kernel_job(launch)); kwargs...)

# Functions that launch every kernel of the floe update and of both ghost passes
_timestep_run(FT, backend) = let floe_settings = FloeSettings(FT)
    floes = Subzero.FixedWidthFloes(_make_timestep_test_floes(FT, floe_settings))
    () -> Subzero.timestep_floe_properties!(floes, 10, floe_settings; backend)
end
function _ghosts_run(FT, backend)
    grid = RegRectilinearGrid(FT; x0 = 0.0, xf = 1e4, y0 = 0.0, yf = 1e4, Δx = 1e3, Δy = 1e3)
    domain = Domain(; north = PeriodicBoundary(North, FT; grid),
        south = PeriodicBoundary(South, FT; grid), east = PeriodicBoundary(East, FT; grid),
        west = PeriodicBoundary(West, FT; grid))
    floes = _ghost_test_floes(FT)
    # with room for the ghosts, so that every kernel of both passes runs
    fwf = Subzero.FixedWidthFloes(floes; capacity = 2length(floes))
    return function ()
        ghosted, _ = Subzero.add_ghosts!(fwf, domain, backend)
        Subzero.remove_ghosts!(ghosted, length(floes), backend)
    end
end
# Function that launches every kernel of finding the collision pairs, on floes with ghosts
function _collision_pairs_run(FT, backend)
    grid = RegRectilinearGrid(FT; x0 = 0.0, xf = 1e4, y0 = 0.0, yf = 1e4, Δx = 1e3, Δy = 1e3)
    domain = Domain(; north = PeriodicBoundary(North, FT; grid),
        south = PeriodicBoundary(South, FT; grid), east = PeriodicBoundary(East, FT; grid),
        west = PeriodicBoundary(West, FT; grid))
    floes = _ghost_test_floes(FT)
    floes.id .= eachindex(floes)
    Subzero.add_ghosts!(floes, domain)
    fwf = Subzero.FixedWidthFloes(floes)
    return () -> Subzero.find_collision_pairs!(fwf, backend)
end
# Function that launches every kernel of finding the floes that may touch a wall
function _wall_contacts_run(FT, backend)
    grid = RegRectilinearGrid(FT; x0 = 0.0, xf = 1e4, y0 = 0.0, yf = 1e4, Δx = 1e3, Δy = 1e3)
    domain = Domain(; north = CollisionBoundary(North, FT; grid),
        south = OpenBoundary(South, FT; grid), east = CollisionBoundary(East, FT; grid),
        west = CollisionBoundary(West, FT; grid))
    fwf = Subzero.FixedWidthFloes(_ghost_test_floes(FT))
    return () -> Subzero.find_wall_contacts!(fwf, domain, backend)
end
#= Function that launches the kernel of the forces of every pair, on floes with ghosts. The
pairs are found first, so that only that kernel is launched. =#
function _floe_floe_interactions_run(FT, backend)
    grid = RegRectilinearGrid(FT; x0 = 0.0, xf = 1e4, y0 = 0.0, yf = 1e4, Δx = 1e3, Δy = 1e3)
    domain = Domain(; north = PeriodicBoundary(North, FT; grid),
        south = PeriodicBoundary(South, FT; grid), east = PeriodicBoundary(East, FT; grid),
        west = PeriodicBoundary(West, FT; grid))
    floes = _ghost_test_floes(FT)
    floes.id .= eachindex(floes)
    Subzero.add_ghosts!(floes, domain)
    fwf = Subzero.FixedWidthFloes(floes)
    pairs, _ = Subzero.find_collision_pairs!(fwf, backend)
    max_overlap = FT(CollisionSettings().floe_floe_max_overlap)
    return () -> Subzero.floe_floe_interactions!(fwf, pairs, Constants{FT}(), 10, max_overlap,
        backend)
end

#= Function that launches every kernel of adding the collision forces to the floes, on floes
with ghosts and walls, with forces computed on the host (see `test_device_gather.jl`) =#
function _gather_run(FT, backend)
    _, floes, domain = only(c for c in _gather_test_cases(FT) if first(c) == :mixed)
    fwf, pairs, pair_results, walls, wall_results = _host_contact_forces(floes, domain,
        Constants{FT}(), CollisionSettings(FT), 10)
    return () -> Subzero.gather_interactions!(fwf, pairs, pair_results, walls, wall_results,
        backend)
end

# Launches the one-way coupling kernel. The type of the east and west boundaries, `ew`, selects
# the interpolation: B-splines if it's open (north and south are open), gridded if it's periodic
function _coupling_run(FT, backend, ew)
    grid = RegRectilinearGrid(FT; x0 = 0.0, xf = 1e4, y0 = 0.0, yf = 1e4, Δx = 1e3, Δy = 1e3)
    ocean = Ocean(FT; grid, u = 0.1, v = 0.0, temp = 0.0)
    atmos = Atmos(FT; grid, u = 1.0, v = 0.0, temp = 0.0)
    domain = Domain(; north = OpenBoundary(North, FT; grid), south = OpenBoundary(South, FT; grid),
        east = ew(East, FT; grid), west = ew(West, FT; grid))
    floes = Subzero.FixedWidthFloes(_make_timestep_test_floes(FT, FloeSettings(FT)))
    dev_grid, dev_domain = Subzero.DeviceRegRectilinearGrid(grid), Subzero.DeviceDomain(domain)
    dev_ocean, dev_atmos = Subzero.DeviceOcean(ocean), Subzero.DeviceAtmos(atmos)
    settings, consts = CouplingSettings(), Subzero.Constants(FT)
    return () -> Subzero.calc_one_way_coupling!(floes, dev_grid, dev_atmos, dev_ocean,
        dev_domain, settings, consts, backend)
end

@testset "Kernels inline the functions that take the floes" begin
    backend = Subzero.KernelAbstractions.CPU()
    #= TODO: timestep_floe! doesn't inline calc_stress!, calc_strain!, limit_collision_force!,
    thermodynamic_growth!, update_ice_coordinates! and update_velocities!, so on CUDA each
    thread copies the floes into local memory. To be fixed in a separate PR. =#
    @testset "timestep_floe_properties! with $FT" for FT in (Float64, Float32)
        @test_broken isempty(_not_inlined_calls(_timestep_run(FT, backend)))
    end
    @testset "add_ghosts! and remove_ghosts! with $FT" for FT in (Float64, Float32)
        @test isempty(_not_inlined_calls(_ghosts_run(FT, backend)))
    end
    @testset "calc_one_way_coupling! with $FT, EW=$ew" for FT in (Float64, Float32),
            ew in (OpenBoundary, PeriodicBoundary)
        @test isempty(_not_inlined_calls(_coupling_run(FT, backend, ew)))
    end
    @testset "find_collision_pairs! with $FT" for FT in (Float64, Float32)
        @test isempty(_not_inlined_calls(_collision_pairs_run(FT, backend)))
    end
    @testset "find_wall_contacts! with $FT" for FT in (Float64, Float32)
        @test isempty(_not_inlined_calls(_wall_contacts_run(FT, backend)))
    end
    @testset "gather_interactions! with $FT" for FT in (Float64, Float32)
        @test isempty(_not_inlined_calls(_gather_run(FT, backend)))
    end
    #= Checked without compiling the kernel to machine code, which takes POCL minutes, and
    only with Float32: the tests of the collision forces compile it with Float64 (see
    `test_device_collisions.jl`). Only for the floes themselves: the kernel calls large
    functions that take polygons and scratch memory, which are small structs of array
    references, and aren't all inlined. Some are `@noinline` on purpose, because of what looks
    like a compiler bug on AMD GPUs (see `GOG.intersection!`), and which of the others are
    inlined depends on the compiler. =#
    @testset "floe_floe_interactions! with Float32" begin
        @test isempty(_kernel_not_inlined_calls(_floe_floe_interactions_run(Float32, backend);
            takes = T -> T <: Subzero.FixedWidthFloes))
    end
end

@testset "Kernels with Float32 floes do no Float64 maths" begin
    backend = Subzero.KernelAbstractions.CPU()
    @test isempty(_float64_kernels(_timestep_run(Float32, backend)))
    @test isempty(_float64_kernels(_ghosts_run(Float32, backend)))
    for ew in (OpenBoundary, PeriodicBoundary)
        @test isempty(_float64_kernels(_coupling_run(Float32, backend, ew)))
    end
    @test isempty(_float64_kernels(_collision_pairs_run(Float32, backend)))
    @test isempty(_float64_kernels(_wall_contacts_run(Float32, backend)))
    @test isempty(_float64_kernels(_gather_run(Float32, backend)))
    # the check finds Float64 maths: with Float64 floes, every kernel that computes has some
    @test "timestep_floe!" in _float64_kernels(_timestep_run(Float64, backend))
end

#=
Finding the pairs of floes that may collide on the device (`find_collision_pairs!`) must give
the pairs for which `timestep_collisions!` calls `floe_floe_interaction!`, in the same order,
when it runs on one thread. (With several threads, which pair of a floe and its ghosts comes
first depends on the order in which the threads get a lock.) The floes are those of the ghost
tests (`_ghost_test_floes` in `test_ghosts.jl`), with their ghosts.
=#

#=
The pairs (i, j) for which `timestep_collisions!` on one thread calls
`floe_floe_interaction!`, in order: a copy of its loops without the calls. Also returns the
number of pairs it leaves out because they're the same collision as an earlier pair, and the
number of such pairs it keeps (because one ghost id is the same).
=#
function _cpu_collision_pairs(floes)
    collide_pairs = Dict{Tuple{Int, Int}, Tuple{Int, Int}}()
    pairs = Tuple{Int, Int}[]
    n_repeats, n_kept_repeats = 0, 0
    for i in eachindex(floes)
        for j in i+1:length(floes)
            id_pair, ghost_id_pair =
                if floes.id[i] > floes.id[j]
                    (floes.id[i], floes.id[j]), (floes.ghost_id[i], floes.ghost_id[j])
                else
                    (floes.id[j], floes.id[i]), (floes.ghost_id[j], floes.ghost_id[i])
                end
            if (id_pair[1] != id_pair[2]) && Subzero._potential_interaction(
                floes.centroid[i],
                floes.centroid[j],
                floes.rmax[i],
                floes.rmax[j],
            )
                is_first = !haskey(collide_pairs, id_pair)
                (g1, g2) = get!(collide_pairs, id_pair, ghost_id_pair)
                if (
                    (ghost_id_pair[1] == g1) && (ghost_id_pair[2] == g2) ||
                    (ghost_id_pair[1] == g1) ⊻ (ghost_id_pair[2] == g2)
                )
                    push!(pairs, (i, j))
                    n_kept_repeats += !is_first
                else
                    n_repeats += 1
                end
            end
        end
    end
    return pairs, n_repeats, n_kept_repeats
end

#=
The floes of the ghost tests, with ids as in a simulation (pairs with the same id are the
same floe), and long floes that cross the east or north boundary, each with a small floe at
its other end. The small floe is close to both the long floe and its ghost on the other side
of the domain, so both pairs of the same two floes are kept.
=#
function _collision_pair_test_floes(::Type{FT}) where FT
    floes = _ghost_test_floes(FT)
    floe_settings = FloeSettings(FT; min_floe_area = 0)
    rng = Xoshiro(3)
    rectangle(x1, x2, y1, y2) = [[[x1, y1], [x2, y1], [x2, y2], [x1, y2], [x1, y1]]]
    for (long, small) in (
        (rectangle(5e2, 1.05e4, 3e3, 3.5e3), rectangle(3e2, 7e2, 3.6e3, 4e3)),
        (rectangle(6e3, 6.5e3, 5e2, 1.05e4), rectangle(6.6e3, 7e3, 3e2, 7e2)),
    )
        push!(floes, Floe{FT}(long, FT(0.5); floe_settings, rng))
        push!(floes, Floe{FT}(small, FT(0.5); floe_settings, rng))
    end
    floes.id .= eachindex(floes)
    return floes
end

# The pairs that find_collision_pairs! returns, as (i, j) on the CPU
_device_pairs(found) = [(Int(i), Int(j)) for (i, j) in eachrow(Subzero.adapt(Array, found))]

#=
The pairs are compared exactly on every backend. The bounding-circle test only adds and
multiplies, but a GPU compiler may fuse a multiplication and an addition, which could change
the result for a pair whose circles just touch; none of the test pairs is that close.
=#
@testset "Collision pairs on the device" begin
    @testset "find_collision_pairs! on $backend with $FT" for backend in test_backends(),
            FT in (Float64, Float32)
        grid = RegRectilinearGrid(FT; x0 = 0.0, xf = 1e4, y0 = 0.0, yf = 1e4, Δx = 1e3, Δy = 1e3)
        periodic(D) = PeriodicBoundary(D, FT; grid)
        collision(D) = CollisionBoundary(D, FT; grid)
        domains = (
            both = Domain(; north = periodic(North), south = periodic(South),
                east = periodic(East), west = periodic(West)),
            east_west = Domain(; north = collision(North), south = collision(South),
                east = periodic(East), west = periodic(West)),
            north_south = Domain(; north = periodic(North), south = periodic(South),
                east = collision(East), west = collision(West)),
            none = Domain(; north = collision(North), south = collision(South),
                east = collision(East), west = collision(West)),
        )
        floes = _collision_pair_test_floes(FT)
        for (name, domain) in pairs(domains)
            cpu = deepcopy(floes)
            Subzero.add_ghosts!(cpu, domain)
            expected, n_repeats, n_kept_repeats = _cpu_collision_pairs(cpu)
            fwf = Subzero.adapt(backend, Subzero.FixedWidthFloes(cpu))
            # with too little room for the pairs, so that it has to grow
            small = Subzero.CollisionPairWorkspace(fwf; max_pairs = 1)
            for workspace in (nothing, small)
                found, ws = Subzero.find_collision_pairs!(fwf, backend; workspace)
                @test _device_pairs(found) == expected
                @test parent(found) === ws.pairs
            end
            @test length(expected) > 100
            if name == :both
                # pairs of ghosts that are left out, and some that are kept
                @test n_repeats > 100
                @test n_kept_repeats > 20
            elseif name == :none
                @test n_repeats == 0
            end
        end
        # A workspace with room for the pairs is reused as it is
        cpu = deepcopy(floes)
        Subzero.add_ghosts!(cpu, domains.both)
        expected = first(_cpu_collision_pairs(cpu))
        fwf = Subzero.adapt(backend, Subzero.FixedWidthFloes(cpu))
        workspace = Subzero.CollisionPairWorkspace(fwf; max_pairs = length(expected))
        for _ in 1:2
            found, ws = Subzero.find_collision_pairs!(fwf, backend; workspace)
            @test ws === workspace
            @test _device_pairs(found) == expected
        end
        # A workspace for floes on another backend is replaced by one on the floes' backend
        other = backend isa typeof(Subzero.KernelAbstractions.CPU()) ? JLArrays.JLBackend() :
            Subzero.KernelAbstractions.CPU()
        other_ws = Subzero.CollisionPairWorkspace(Subzero.adapt(other,
            Subzero.FixedWidthFloes(cpu)))
        found, ws = Subzero.find_collision_pairs!(fwf, backend; workspace = other_ws)
        @test ws.counts isa typeof(fwf.num_ghosts)
        @test _device_pairs(found) == expected
        # The ghosts added on the device give the same pairs
        dev, _ = Subzero.add_ghosts!(
            Subzero.adapt(backend, Subzero.FixedWidthFloes(floes; capacity = 2length(floes))),
            domains.both, backend)
        @test _device_pairs(first(Subzero.find_collision_pairs!(dev, backend))) == expected
        # No floes
        empty_floes = Subzero.adapt(backend, Subzero.FixedWidthFloes(floes[1:0]))
        found, ws = Subzero.find_collision_pairs!(empty_floes, backend)
        @test size(found) == (0, 2)
        @test isnothing(ws)
    end
end

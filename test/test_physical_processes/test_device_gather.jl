#=
Adding the collision forces to the floes on the device (`gather_interactions!`) must give the
floes the rows, overlaps, torques and totals that `timestep_collisions!` gives them on one
thread, given the same forces. Two references:
- the forces of the device functions, computed on the CPU without a kernel, added to a copy of
  the floes by a copy of `timestep_collisions!`'s loops, with `floe_floe_interaction!` and
  `floe_domain_interaction!` replaced by adding those forces (`_cpu_gather!`). This tests the
  gather on its own, on every backend, with Float64 and Float32.
- `timestep_collisions!` itself, on one thread (`_timestep_collisions_one_thread!`), with the
  forces from the device's kernels, with Float64.
On the CPU backends, the results are the same bit for bit, except the totals of floes with 16
rows or more: `timestep_collisions!` adds them with `sum`, which adds 16 values or more with
SIMD, in an order that depends on the CPU. On GPUs, the torques and totals are compared with a
tolerance, because GPU compilers may fuse multiplications and additions; and in the second
test, the rows and overlaps too, because the GPU computes the forces itself.
=#

#= The rows, `overarea`, torques and totals that `timestep_collisions!` (on one thread) gives
the floes if the forces of the pairs and of the contacts with walls are those given, which are
the results of the device functions (`n_forces`, `forces`), on the CPU: a copy of its loops
(without fusing and removing floes), with the forces added with `add_interactions!`. `pairs`
and `walls` are in order of their first floe, as the device's are. =#
function _cpu_gather!(floes, pairs, pair_n, pair_forces, walls, wall_n, wall_forces)
    FT = eltype(floes.area)
    n_init_floes = count(==(0), floes.ghost_id)
    add!(i, idx, f, p, n) = Subzero.add_interactions!(n, Subzero.get_floe(floes, i), idx,
        f.force[p, 1:n, :], f.point[p, 1:n, :], f.overlap[p, 1:n])
    for i in eachindex(floes)
        fill!(floes.collision_force[i], FT(0))
        floes.collision_trq[i] = FT(0.0)
        floes.num_inters[i] = 0
        for p in axes(pairs, 1)
            pairs[p, 1] == i && add!(i, Int(pairs[p, 2]), pair_forces, p, pair_n[p])
        end
        for c in axes(walls, 1)
            walls[c, 1] == i && add!(i, Int(walls[c, 2]), wall_forces, c, wall_n[c])
        end
    end
    for i in eachindex(floes)
        i_inters = floes.interactions[i]
        if floes.num_inters[i] > 0
            for inter_idx in 1:floes.num_inters[i]
                j = i_inters[inter_idx, Subzero.floeidx]
                if j <= length(floes) && j > i
                    jidx = Int(j)
                    Subzero.add_interactions!(1, Subzero.get_floe(floes, jidx), FT(i),
                        i_inters[inter_idx:inter_idx, Subzero.xforce:Subzero.yforce],
                        i_inters[inter_idx:inter_idx, Subzero.xpoint:Subzero.ypoint],
                        i_inters[inter_idx:inter_idx, Subzero.overlap:Subzero.overlap]
                    )
                    j_np = floes.num_inters[jidx]
                    floes.interactions[jidx][j_np, Subzero.xforce:Subzero.yforce] *= -1
                end
            end
        end
    end
    for i in 1:n_init_floes
        if !isempty(floes.ghosts[i])
            for g in floes.ghosts[i]
                gnp = floes.num_inters[g]
                floes.interactions[g][1:gnp, Subzero.xpoint] .-=
                    floes.centroid[g][1] - floes.centroid[i][1]
                floes.interactions[g][1:gnp, Subzero.ypoint] .-=
                    floes.centroid[g][2] - floes.centroid[i][2]
                Subzero.add_interactions!(gnp, Subzero.get_floe(floes, i), i,
                    floes.interactions[g][1:gnp, Subzero.xforce:Subzero.yforce],
                    floes.interactions[g][1:gnp, Subzero.xpoint:Subzero.ypoint],
                    floes.interactions[g][1:gnp, Subzero.overlap]
                )
                inp = floes.num_inters[i]
                floes.interactions[i][(inp - gnp + 1):inp, Subzero.floeidx] .=
                    floes.interactions[g][1:gnp, Subzero.floeidx]
            end
        end
        Subzero._calc_torque!(Subzero.get_floe(floes, i))
        k = floes.num_inters[i]
        floes.collision_force[i][1] += sum(@view floes.interactions[i][1:k, Subzero.xforce])
        floes.collision_force[i][2] += sum(@view floes.interactions[i][1:k, Subzero.yforce])
        floes.collision_trq[i] += sum(@view floes.interactions[i][1:k, Subzero.torque])
    end
    return floes
end

#= A copy of `timestep_collisions!` that runs on one thread, whatever the number of Julia
threads: its first loop is a plain `for` loop instead of `Threads.@threads`, and needs no lock;
the rest is the same.
With several threads, `timestep_collisions!` gives other results when floes have ghosts, which
change from run to run: of the pairs of copies of two floes (a floe or one of its ghosts with
the other floe or one of its ghosts), the first to reach `collide_pairs` decides which of the
others get forces, and with several threads, which is first depends on the threads. This is a
known limitation of the original. The port must give the results of one thread, on every
backend and with any number of threads. =#
function _timestep_collisions_one_thread!(floes::StructArray{<:Floe{FT}}, n_init_floes,
        domain, consts, Δt, collision_settings) where FT
    collide_pairs = Dict{Tuple{Int, Int}, Tuple{Int, Int}}()
    for i in eachindex(floes)
        fill!(floes.collision_force[i], FT(0))
        floes.collision_trq[i] = FT(0.0)
        floes.num_inters[i] = 0
        for j in i+1:length(floes)
            id_pair, ghost_id_pair =
                if floes.id[i] > floes.id[j]
                    (floes.id[i], floes.id[j]), (floes.ghost_id[i], floes.ghost_id[j])
                else
                    (floes.id[j], floes.id[i]), (floes.ghost_id[j], floes.ghost_id[i])
                end
            if (id_pair[1] != id_pair[2]) && Subzero._potential_interaction(
                floes.centroid[i], floes.centroid[j], floes.rmax[i], floes.rmax[j])
                (g1, g2) = get!(collide_pairs, id_pair, ghost_id_pair)
                if (
                    (ghost_id_pair[1] == g1) && (ghost_id_pair[2] == g2) ||
                    (ghost_id_pair[1] == g1) ⊻ (ghost_id_pair[2] == g2)
                )
                    Subzero.floe_floe_interaction!(Subzero.get_floe(floes, i), i,
                        Subzero.get_floe(floes, j), j, consts, Δt,
                        collision_settings.floe_floe_max_overlap)
                end
            end
        end
        Subzero.floe_domain_interaction!(Subzero.get_floe(floes, i), domain, consts, Δt,
            collision_settings.floe_domain_max_overlap)
    end
    Subzero.update_boundaries!(domain, Δt)
    for i in eachindex(floes)
        if floes.status[i].tag == Subzero.fuse
            for idx in floes.status[i].fuse_idx
                floes.status[idx].tag = Subzero.fuse
                push!(floes.status[idx].fuse_idx, i)
            end
        end
        i_inters = floes.interactions[i]
        if floes.num_inters[i] > 0
            for inter_idx in 1:floes.num_inters[i]
                j = i_inters[inter_idx, Subzero.floeidx]
                if j <= length(floes) && j > i
                    jidx = Int(j)
                    Subzero.add_interactions!(1, Subzero.get_floe(floes, jidx), FT(i),
                        i_inters[inter_idx:inter_idx, Subzero.xforce:Subzero.yforce],
                        i_inters[inter_idx:inter_idx, Subzero.xpoint:Subzero.ypoint],
                        i_inters[inter_idx:inter_idx, Subzero.overlap:Subzero.overlap]
                    )
                    j_np = floes.num_inters[jidx]
                    floes.interactions[jidx][j_np, Subzero.xforce:Subzero.yforce] *= -1
                end
            end
        end
    end
    Subzero._pass_ghost_marks_to_parents!(floes, n_init_floes)
    for i in 1:n_init_floes
        if !isempty(floes.ghosts[i])
            for g in floes.ghosts[i]
                gnp = floes.num_inters[g]
                floes.interactions[g][1:gnp, Subzero.xpoint] .-=
                    floes.centroid[g][1] - floes.centroid[i][1]
                floes.interactions[g][1:gnp, Subzero.ypoint] .-=
                    floes.centroid[g][2] - floes.centroid[i][2]
                Subzero.add_interactions!(gnp, Subzero.get_floe(floes, i), i,
                    floes.interactions[g][1:gnp, Subzero.xforce:Subzero.yforce],
                    floes.interactions[g][1:gnp, Subzero.xpoint:Subzero.ypoint],
                    floes.interactions[g][1:gnp, Subzero.overlap]
                )
                inp = floes.num_inters[i]
                floes.interactions[i][(inp - gnp + 1):inp, Subzero.floeidx] .=
                    floes.interactions[g][1:gnp, Subzero.floeidx]
            end
        end
        Subzero._calc_torque!(Subzero.get_floe(floes, i))
        k = floes.num_inters[i]
        floes.collision_force[i][1] += sum(@view floes.interactions[i][1:k, Subzero.xforce])
        floes.collision_force[i][2] += sum(@view floes.interactions[i][1:k, Subzero.yforce])
        floes.collision_trq[i] += sum(@view floes.interactions[i][1:k, Subzero.torque])
    end
    return floes
end

#= Whether two StructArrays of floes have different collision results: rows, `num_inters`,
`overarea`, totals, or fuse and remove marks =#
_collision_results_differ(a, b) = any(eachindex(a)) do i
    k = a.num_inters[i]
    b.num_inters[i] != k || a.interactions[i][1:k, :] != b.interactions[i][1:k, :] ||
        a.overarea[i] != b.overarea[i] || a.collision_force[i] != b.collision_force[i] ||
        a.collision_trq[i] != b.collision_trq[i] || a.status[i].tag != b.status[i].tag ||
        a.status[i].fuse_idx != b.status[i].fuse_idx
end

#= The floes of `got` (a `FixedWidthFloes` on the CPU) whose rows, `num_inters`, `overarea`,
torques or totals differ from those of `expected` (a StructArray), and the number of floes
with 16 rows or more. With `exact`, all but the totals of floes with 16 rows or more must be
the same bit for bit; else the torques and totals may differ by round-off, and with
`approx_rows` the other columns of the rows and `overarea` too (by `rtol`, relative to the
largest value of the column). Totals that aren't compared exactly may differ by `n * eps` of
the sum of the absolute values of the floe's `n` rows, a bound of the round-off of adding them
in any order (by `rtol` of it with `approx_rows`), and torques likewise. =#
function _gather_differences(got, expected; exact, approx_rows = false, rtol = 1e-10)
    FT = eltype(expected.area)
    cols = [1:5; 7]
    close(x, y, values) = abs(x - y) <=
        (approx_rows ? FT(rtol) : length(values) * eps(FT)) * sum(abs, values; init = FT(0))
    n_many = 0
    differing = filter(eachindex(expected)) do i
        k = expected.num_inters[i]
        n_many += k >= 16
        rows, want = got.interactions[i, 1:k, :], expected.interactions[i][1:k, :]
        got.num_inters[i] == k && all(iszero, got.interactions[i, (k + 1):end, :]) ||
            return true
        if approx_rows
            isapprox(got.overarea[i], expected.overarea[i]; rtol) || return true
            for c in cols
                atol = rtol * maximum(abs, want[:, c]; init = FT(0))
                all(isapprox.(rows[:, c], want[:, c]; atol)) || return true
            end
        else
            got.overarea[i] == expected.overarea[i] || return true
        end
        forces = (rows[:, Int(Subzero.xforce)], rows[:, Int(Subzero.yforce)])
        trq = rows[:, Int(Subzero.torque)]
        if exact
            rows == want || return true
        else
            approx_rows || rows[:, cols] == want[:, cols] || return true
            cx, cy = expected.centroid[i]
            for r in 1:k  # the torque's two products, as the bound of its round-off
                xf, yf, x, y = want[r, 2], want[r, 3], want[r, 4], want[r, 5]
                close(trq[r], want[r, 6], [(x - cx) * yf, (y - cy) * xf]) || return true
            end
        end
        totals = (got.collision_force[i, 1], got.collision_force[i, 2], got.collision_trq[i])
        expected_totals = (expected.collision_force[i][1], expected.collision_force[i][2],
            expected.collision_trq[i])
        if exact && k < 16
            totals == expected_totals || return true
        else
            all(close.(totals, expected_totals, (forces..., trq))) || return true
        end
        false
    end
    return differing, n_many
end

_exact_backend(backend) =
    backend isa Union{typeof(Subzero.KernelAbstractions.CPU()), JLArrays.JLBackend}

# The domains of the tests: walls of every kind, and periodic boundaries with ghosts
function _gather_test_domains(::Type{FT}) where FT
    grid = RegRectilinearGrid(FT; x0 = 0.0, xf = 1e4, y0 = 0.0, yf = 1e4, Δx = 1e3, Δy = 1e3)
    B(T, D) = T(D, FT; grid)
    return (
        collision = Domain(; north = B(CollisionBoundary, North),
            south = B(CollisionBoundary, South), east = B(CollisionBoundary, East),
            west = B(CollisionBoundary, West)),
        mixed = Domain(; north = B(CollisionBoundary, North), south = B(OpenBoundary, South),
            east = B(PeriodicBoundary, East), west = B(PeriodicBoundary, West)),
        north_south = Domain(; north = B(CollisionBoundary, North),
            south = B(CollisionBoundary, South), east = B(PeriodicBoundary, East),
            west = B(PeriodicBoundary, West)),
        periodic = Domain(; north = B(PeriodicBoundary, North),
            south = B(PeriodicBoundary, South), east = B(PeriodicBoundary, East),
            west = B(PeriodicBoundary, West)),
    )
end

#= A large floe with 24 small floes along its edges, each overlapping it a little, so that it
has 16 rows or more, in the middle of a domain of 1e4 by 1e4; a small floe inside it, so that
the two should fuse; and a floe that is mostly past the north wall, so that it should be
removed =#
function _crowded_floes(::Type{FT}) where FT
    floe_settings = FloeSettings(FT; min_floe_area = 0)
    rng = Xoshiro(5)
    square(x, y, s) = [[[x, y], [x + s, y], [x + s, y + s], [x, y + s], [x, y]]]
    shapes = [square(3e3, 3e3, 4e3)]
    for k in 0:5, side in 1:4
        t = 3.2e3 + 6e2 * k
        x, y = side == 1 ? (t, 2.8e3) : side == 2 ? (t, 6.8e3) : side == 3 ? (2.8e3, t) :
            (6.8e3, t)
        push!(shapes, square(x, y, 4e2))
    end
    push!(shapes, square(4.5e3, 4.5e3, 4e2))  # inside the large floe
    push!(shapes, square(1e3, 1e4 - 50, 4e2))  # 87.5% past the north wall
    floes = StructArray([Floe{FT}(s, FT(0.5); floe_settings, rng) for s in shapes])
    floes.id .= eachindex(floes)
    return floes
end

#= The test cases: floes with their ghosts in each domain, with velocities (for friction) and
overlap areas from before (which the rows' overlaps are added to) =#
function _gather_test_cases(::Type{FT}) where FT
    cases = Any[]
    for (name, domain) in pairs(_gather_test_domains(FT))
        floes = _collision_pair_test_floes(FT)
        Subzero.add_ghosts!(floes, domain)
        push!(cases, (name, floes, domain))
    end
    push!(cases, (:crowded, _crowded_floes(FT), _gather_test_domains(FT).collision))
    rng = Xoshiro(17)
    for (_, floes, _) in cases
        n = length(floes)
        floes.u .= FT.(0.5 .* randn(rng, n))
        floes.v .= FT.(0.5 .* randn(rng, n))
        floes.ξ .= FT.(1e-4 .* randn(rng, n))
        floes.overarea .= FT.(1e4 .* rand(rng, n))
    end
    return cases
end

#= The pairs and the contacts with walls of the floes (a StructArray) and their forces, from the
device functions on the CPU without a kernel: the pairs for which `timestep_collisions!` calls
`floe_floe_interaction!`, and the contacts with walls that `find_wall_contacts!` finds. =#
function _host_contact_forces(floes, domain, consts, settings, Δt)
    FT = eltype(floes.area)
    fwf = Subzero.FixedWidthFloes(floes)
    pairs = Int32[p[k] for p in first(_cpu_collision_pairs(floes)), k in 1:2]
    kinds, vals = Subzero._walls(domain, FT)
    walls = zeros(Int32, 4 * fwf.n_floes, 2)
    n = Int32(0)
    for i in 1:fwf.n_floes
        n += Subzero._wall_contacts!(walls, fwf, i, kinds, vals, n)
    end
    walls = walls[1:n, :]
    function forces(contacts, kinds, vals, max_overlap)
        ws = Subzero.CollisionForceWorkspace(fwf; batch_size = 1,
            max_contacts = size(contacts, 1) + 1, max_ipoints = 64, max_regions = 8)
        copyto!(ws.walls, Subzero._wall_coords(domain, FT))
        for p in axes(contacts, 1)
            Subzero._interaction!(fwf, 1, 1, ws.ids, p, contacts, ws.walls, kinds, vals,
                ws.scratch.collision, ws.forces, ws.n_forces, ws.flags, consts, Δt,
                FT(max_overlap))
        end
        @assert all(>=(0), ws.n_forces[axes(contacts, 1)])
        return (; forces = ws.forces, n_forces = ws.n_forces[axes(contacts, 1)])
    end
    pair_results = forces(pairs, Subzero._no_walls(FT)..., settings.floe_floe_max_overlap)
    wall_results = forces(walls, kinds, vals, settings.floe_domain_max_overlap)
    return fwf, pairs, pair_results, walls, wall_results
end

# The contacts and results on `backend`, as gather_interactions! takes them
_on(backend, contacts, results) = Subzero.adapt(backend, contacts),
    (; forces = Subzero.adapt(backend, results.forces),
        n_forces = Subzero.adapt(backend, results.n_forces))

@testset "Gathering the collision forces on the device" begin
    Δt = 10

    #= The gather against the copy of `timestep_collisions!`'s loops, given the same forces:
    also the ghosts' rows, which are moved to the parents in place =#
    @testset "gather_interactions! on $backend with $FT" for backend in test_backends(),
            FT in (Float64, Float32)
        consts, settings = Constants{FT}(), CollisionSettings(FT)
        n_many, n_ghost_rows, n_opposite, n_walls = 0, 0, 0, 0
        for (name, floes, domain) in _gather_test_cases(FT)
            fwf, pairs, pair_results, walls, wall_results =
                _host_contact_forces(floes, domain, consts, settings, Δt)
            expected = _cpu_gather!(deepcopy(floes), pairs, pair_results.n_forces,
                pair_results.forces, walls, wall_results.n_forces, wall_results.forces)
            dev_pairs, dev_pair_results = _on(backend, pairs, pair_results)
            dev_walls, dev_wall_results = _on(backend, walls, wall_results)
            got, ws = Subzero.gather_interactions!(Subzero.adapt(backend, fwf), dev_pairs,
                dev_pair_results, dev_walls, dev_wall_results, backend)
            Subzero.KernelAbstractions.synchronize(backend)
            got = Subzero.adapt(Array, got)
            differing, many = _gather_differences(got, expected;
                exact = _exact_backend(backend))
            @test (name, differing) == (name, Int[])
            n_many += many
            n_ghost_rows += sum(i -> expected.ghost_id[i] != 0 ? expected.num_inters[i] : 0,
                eachindex(expected))
            n_opposite += sum(i -> count(j -> 0 < j < i, expected.interactions[i][
                1:expected.num_inters[i], Int(Subzero.floeidx)]), eachindex(expected))
            n_walls += size(walls, 1)
        end
        # the cases have all kinds of rows, and floes with 16 rows or more
        @test n_many > 0
        @test n_ghost_rows > 10
        @test n_opposite > 50
        @test n_walls > 20
    end

    #= Forces that are zero don't get rows, also when only their sign is negative, and the
    opposite rows have the opposite sign, also for zeros =#
    @testset "Zero forces on $backend with $FT" for backend in test_backends(),
            FT in (Float64, Float32)
        floes = _crowded_floes(FT)[1:3]
        floes.overarea .= 0
        pairs = Int32[1 2; 1 3]
        f = Subzero.PairForces(FT, 2, 4)
        f.force[1, :, :] .= FT[1 2; 0 0; -0.0 0; 0 3]
        f.force[2, :, :] .= FT[0 0; 0 0; 0 0; 5 -0.0]
        f.point .= reshape(FT.(1:16), 2, 4, 2)
        f.overlap .= FT[1 2 3 4; 5 6 7 8]
        pair_results = (; forces = f, n_forces = Int32[4, 4])
        walls = zeros(Int32, 0, 2)
        wall_results = (; forces = Subzero.PairForces(FT, 0, 4), n_forces = Int32[])
        expected = _cpu_gather!(deepcopy(floes), pairs, pair_results.n_forces, f, walls,
            wall_results.n_forces, wall_results.forces)
        got, _ = Subzero.gather_interactions!(
            Subzero.adapt(backend, Subzero.FixedWidthFloes(floes)), _on(backend, pairs,
            pair_results)..., _on(backend, walls, wall_results)..., backend)
        Subzero.KernelAbstractions.synchronize(backend)
        got = Subzero.adapt(Array, got)
        @test got.num_inters[1:3] == [3, 2, 1]
        @test got.interactions[2, 2, Int(Subzero.xforce)] === -zero(FT)  # opposite of 0
        @test first(_gather_differences(got, expected; exact = _exact_backend(backend))) ==
            Int[]
        @test got.overarea[1:3] == FT[1 + 4 + 8, 1 + 4, 8]
    end

    @testset "Workspace and room of gather_interactions! on $backend" for backend in
            test_backends()
        FT = Float64
        consts, settings = Constants{FT}(), CollisionSettings(FT)
        name, floes, domain = last(_gather_test_cases(FT))
        fwf, pairs, pair_results, walls, wall_results =
            _host_contact_forces(floes, domain, consts, settings, Δt)
        contacts = (_on(backend, pairs, pair_results)..., _on(backend, walls, wall_results)...)
        expected = _cpu_gather!(deepcopy(floes), pairs, pair_results.n_forces,
            pair_results.forces, walls, wall_results.n_forces, wall_results.forces)
        max_rows = maximum(expected.num_inters)
        # on the CPU backend, the floes on the device share their arrays with fwf
        overarea = copy(fwf.overarea)
        # without room for the rows: a copy of the floes with room for 25% more
        dev = Subzero.adapt(backend, fwf)
        @test size(dev.interactions, 2) == 0
        got, ws = Subzero.gather_interactions!(dev, contacts..., backend)
        @test got !== dev && got.area === dev.area
        @test size(got.interactions, 2) == max_rows + cld(max_rows, 4)
        @test length(ws.keys) == 2 * Subzero.capacity(fwf)
        #= again, with the workspace: the same floes and workspace, and the same results. Each
        call adds the overlaps to `overarea`, so it's set back first. =#
        reset_overarea!(f) = copyto!(f.overarea, Subzero.adapt(backend, copy(overarea)))
        reset_overarea!(got)
        again, ws2 = Subzero.gather_interactions!(got, contacts..., backend; workspace = ws)
        Subzero.KernelAbstractions.synchronize(backend)
        @test again === got && ws2 === ws
        @test first(_gather_differences(Subzero.adapt(Array, again), expected;
            exact = _exact_backend(backend))) == Int[]
        # a workspace without room for the pairs, or for other floes: a new one
        small = Subzero.GatherWorkspace(dev; max_pairs = 1)
        _, ws3 = Subzero.gather_interactions!(got, contacts..., backend; workspace = small)
        @test ws3 !== small && length(ws3.keys) >= size(pairs, 1)
        other = Subzero.adapt(backend, Subzero.FixedWidthFloes(floes; capacity = 100))
        _, ws4 = Subzero.gather_interactions!(other, contacts..., backend; workspace = ws)
        @test ws4 !== ws && length(ws4.rows) == 100
        # no floes: nothing to do
        none = Subzero.set_n_floes(dev, 0)
        @test Subzero.gather_interactions!(none, contacts..., backend; workspace = ws) ===
            (none, ws)
        #= no contacts: no rows, the overlap areas as they were, and zero totals; the rows of
        the floes are zeroed =#
        reset_overarea!(got)
        no_pairs = (; forces = Subzero.PairForces(FT, 0, 4), n_forces = Int32[])
        nothing_found = (_on(backend, zeros(Int32, 0, 2), no_pairs)...,
            _on(backend, zeros(Int32, 0, 2), no_pairs)...)
        empty_floes, _ = Subzero.gather_interactions!(got, nothing_found..., backend)
        Subzero.KernelAbstractions.synchronize(backend)
        h = Subzero.adapt(Array, empty_floes)
        n = length(floes)
        @test all(iszero, h.num_inters[1:n]) && all(iszero, h.interactions[1:n, :, :])
        @test h.overarea[1:n] == floes.overarea
        @test all(iszero, h.collision_force[1:n, :]) && all(iszero, h.collision_trq[1:n])
    end

    #= The whole collision step without fusing and removing floes, against
    `timestep_collisions!` on one thread, with Float64: the pairs, the forces, the contacts
    with walls and their forces from the device's kernels, and the gather. On the backends
    that run the collision force kernel (see `test_device_collisions.jl`). The cases have pairs
    that should fuse, floes that should be removed at open and collision walls, which get no
    rows, and floes with 16 rows or more. The reference is `_timestep_collisions_one_thread!`,
    so that the test passes with any number of Julia threads; it is checked against
    `timestep_collisions!` where their results must be the same: on one thread, and for floes
    without ghosts. =#
    @testset "Collision forces against timestep_collisions! on $backend" for backend in
            filter(b -> !(b isa JLArrays.JLBackend), test_backends())
        FT = Float64
        consts, settings = Constants{FT}(), CollisionSettings(FT)
        n_fuse, n_remove, n_remove_crowded, n_many, n_same = 0, 0, 0, 0, 0
        for (name, floes, domain) in _gather_test_cases(FT)
            n = length(floes)
            n_init_floes = count(==(0), floes.ghost_id)
            expected = _timestep_collisions_one_thread!(deepcopy(floes), n_init_floes, domain,
                consts, Δt, settings)
            if Threads.nthreads() == 1 || n_init_floes == n
                original = deepcopy(floes)
                Subzero.timestep_collisions!(original, n_init_floes, domain, consts, Δt,
                    settings, Threads.SpinLock())
                @test (name, _collision_results_differ(expected, original)) == (name, false)
                n_same += 1
            end
            dev = Subzero.adapt(backend, Subzero.FixedWidthFloes(floes))
            pairs, _ = Subzero.find_collision_pairs!(dev, backend)
            pair_results, pair_ws = Subzero.floe_floe_interactions!(dev, pairs, consts, Δt,
                settings.floe_floe_max_overlap, backend)
            walls, _ = Subzero.find_wall_contacts!(dev, domain, backend)
            wall_results, _ = Subzero.floe_domain_interactions!(dev, walls, domain, consts, Δt,
                settings.floe_domain_max_overlap, backend; workspace =
                Subzero.CollisionForceWorkspace(dev; max_contacts = n,
                scratch = pair_ws.scratch))
            got, _ = Subzero.gather_interactions!(dev, pairs, pair_results, walls,
                wall_results, backend)
            Subzero.KernelAbstractions.synchronize(backend)
            exact = _exact_backend(backend)
            differing, many = _gather_differences(Subzero.adapt(Array, got), expected; exact,
                approx_rows = !exact)
            @test (name, differing) == (name, Int[])
            n_fuse += count(s -> s.tag == Subzero.fuse, expected.status)
            removed = count(s -> s.tag == Subzero.remove, expected.status)
            n_remove += removed
            name == :crowded && (n_remove_crowded += removed)
            n_many += many
        end
        @test n_same >= 2  # the copy is checked on the cases without ghosts at least
        @test n_fuse > 0
        @test n_remove_crowded > 0  # at a collision wall
        @test n_remove > n_remove_crowded  # at an open wall
        @test n_many > 0
    end
end

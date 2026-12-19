#=
The forces between floes and walls on the device (`find_wall_contacts!` and
`floe_domain_interactions!`, and `_floe_interaction!` for a floe and a wall) against
`floe_domain_interaction!` for a StructArray of floes, which `timestep_collisions!` calls for
each floe: bit for bit with Float64 floes.
=#
@testset "Walls on the device" begin
    Δt = 10
    _max_overlap(FT) = FT(CollisionSettings().floe_domain_max_overlap)

    # Domains with the walls that the device handles, in all the combinations that matter
    function _wall_test_domains(::Type{FT}, grid) where FT
        B(T, D) = T(D, FT; grid)
        return (
            collision = Domain(; north = B(CollisionBoundary, North),
                south = B(CollisionBoundary, South), east = B(CollisionBoundary, East),
                west = B(CollisionBoundary, West)),
            open = Domain(; north = B(OpenBoundary, North), south = B(OpenBoundary, South),
                east = B(OpenBoundary, East), west = B(OpenBoundary, West)),
            mixed = Domain(; north = B(CollisionBoundary, North),
                south = B(OpenBoundary, South), east = B(PeriodicBoundary, East),
                west = B(PeriodicBoundary, West)),
            north_south = Domain(; north = B(CollisionBoundary, North),
                south = B(CollisionBoundary, South), east = B(PeriodicBoundary, East),
                west = B(PeriodicBoundary, West)),
        )
    end

    #= Real floe shapes across the walls of a domain large enough for them: every eighth shape
    with up to 300 vertices (so that their edges cross a wall many times), each moved across a
    wall (in turn north, south, east, west) by 20% to 60% of its size, along the wall, and the
    first across the north-east corner =#
    function _shapes_across_walls(::Type{FT}; rng = Xoshiro(11)) where FT
        rings = filter(s -> length(s) <= 300, _floe_shape_rings())[1:8:end]
        size_of(r) = max(-(reverse(extrema(first, r))...), -(reverse(extrema(last, r))...))
        s = maximum(size_of, rings)
        L = s * (length(rings) + 2)
        polys = Vector{Vector{Tuple{Float64, Float64}}}()
        for (k, r) in enumerate(rings)
            (x0, x1), (y0, y1) = extrema(first, r), extrema(last, r)
            depth = 0.2 + 0.4 * rand(rng)
            along = s * (k + 0.5)
            wall = mod1(k, 4)
            # the shape's point closest to the wall goes `depth` of its size past the wall
            Δx, Δy = if k == 1
                L - x1 + depth * (x1 - x0), L - y1 + depth * (y1 - y0)
            elseif wall == 1
                along - (x0 + x1) / 2, L - y1 + depth * (y1 - y0)
            elseif wall == 2
                along - (x0 + x1) / 2, -y0 - depth * (y1 - y0)
            elseif wall == 3
                L - x1 + depth * (x1 - x0), along - (y0 + y1) / 2
            else
                -x0 - depth * (x1 - x0), along - (y0 + y1) / 2
            end
            push!(polys, [(x + Δx, y + Δy) for (x, y) in r])
        end
        fs = FloeSettings(FT; min_floe_area = 0)
        floes = StructArray([Floe{FT}([[[FT(x), FT(y)] for (x, y) in [p; [p[1]]]]],
            FT(0.25 + rand(rng)); floe_settings = fs, rng = Xoshiro(k))
            for (k, p) in enumerate(polys)])
        grid = RegRectilinearGrid(FT; x0 = 0.0, xf = L, y0 = 0.0, yf = L, Δx = L / 10,
            Δy = L / 10)
        return floes, _wall_test_domains(FT, grid).collision
    end

    #= The floes and domains of the tests: the ghost test floes (many of which cross the
    domain's edges, some by a lot) in each test domain, with their ghosts, and the real shapes
    across the walls. The floes move and turn, so that there is friction. =#
    function _wall_test_cases(::Type{FT}) where FT
        grid = RegRectilinearGrid(FT; x0 = 0.0, xf = 1e4, y0 = 0.0, yf = 1e4, Δx = 1e3,
            Δy = 1e3)
        cases = Any[]
        for domain in _wall_test_domains(FT, grid)
            floes = _ghost_test_floes(FT)
            Subzero.add_ghosts!(floes, domain)
            push!(cases, (floes, domain))
        end
        push!(cases, _shapes_across_walls(FT))
        rng = Xoshiro(7)
        for (floes, _) in cases
            n = length(floes)
            floes.u .= FT.(0.5 .* randn(rng, n))
            floes.v .= FT.(0.5 .* randn(rng, n))
            floes.ξ .= FT.(1e-4 .* randn(rng, n))
        end
        return cases
    end

    # The contacts of the floes with walls, from the per-floe function on the CPU
    function _host_contacts(fwf, domain)
        kinds, vals = Subzero._walls(domain, eltype(fwf.area))
        contacts = zeros(Int32, 4 * fwf.n_floes, 2)
        n = Int32(0)
        for i in 1:fwf.n_floes
            n += Subzero._wall_contacts!(contacts, fwf, i, kinds, vals, n)
        end
        return contacts[1:n, :]
    end

    #= The results of `floe_domain_interactions!` for the contacts, from its per-contact
    function called on the CPU without a kernel, with room for the real floe shapes =#
    function _host_wall_interactions(fwf, contacts, domain, consts, max_overlap)
        FT = eltype(fwf.area)
        ws = Subzero.CollisionForceWorkspace(fwf; batch_size = 1,
            max_contacts = size(contacts, 1) + 1, max_ipoints = 128, max_regions = 16)
        copyto!(ws.walls, Subzero._wall_coords(domain, FT))
        kinds, vals = Subzero._walls(domain, FT)
        for p in axes(contacts, 1)
            Subzero._interaction!(fwf, 1, 1, ws.ids, p, contacts, ws.walls, kinds, vals,
                ws.scratch.collision, ws.forces, ws.n_forces, ws.flags, consts, Δt, max_overlap)
        end
        n = size(contacts, 1)
        return ws.n_forces[1:n], ws.flags[1:n], ws.forces
    end

    # The forces of row p of `forces` as rows of a floe's interactions (zero forces left out)
    _wall_rows(forces, p, n, w) = [hcat(w, forces.force[p, r, 1], forces.force[p, r, 2],
        forces.point[p, r, 1], forces.point[p, r, 2], forces.overlap[p, r])
        for r in 1:n if forces.force[p, r, 1] != 0 || forces.force[p, r, 2] != 0]

    #= Every floe's contacts with walls, from the device functions called on the CPU without a
    kernel, against `floe_domain_interaction!` for a StructArray of floes, bit for bit with
    Float64: the rows it adds to the floe's interactions (forces, points, overlaps, and the
    wall as -1 to -4), and whether it removes the floe. =#
    @testset "Forces from walls against floe_domain_interaction! with Float64" begin
        FT = Float64
        consts, max_overlap = Constants{FT}(), _max_overlap(FT)
        cols = Int.([Subzero.floeidx, Subzero.xforce, Subzero.yforce, Subzero.xpoint,
            Subzero.ypoint, Subzero.overlap])
        different = Tuple{Int, Int}[]
        n_contacts, n_forces, n_remove, n_corner, n_failed = 0, 0, 0, 0, 0
        n_ghosts_at_walls = 0  # ghosts that would touch a wall if they weren't ghosts
        n_several = 0  # contacts with several forces
        for (case, (floes, domain)) in enumerate(_wall_test_cases(FT))
            fwf = Subzero.FixedWidthFloes(floes)
            contacts = _host_contacts(fwf, domain)
            n, flags, forces = _host_wall_interactions(fwf, contacts, domain, consts,
                max_overlap)
            n_contacts += length(n)
            # ghosts have no contacts, as on the CPU
            @test all(p -> fwf.ghost_id[contacts[p, 1]] == 0, axes(contacts, 1))
            not_ghosts = deepcopy(fwf)
            not_ghosts.ghost_id .= 0
            n_ghosts_at_walls += count(i -> fwf.ghost_id[i] != 0,
                _host_contacts(not_ghosts, domain)[:, 1])
            for i in eachindex(floes)
                cpu = deepcopy(floes[[i]])
                cpu.status[1].tag = Subzero.active
                cpu.num_inters[1] = 0
                cpu_failed = try
                    Subzero.floe_domain_interaction!(Subzero.get_floe(cpu, 1), domain, consts,
                        Δt, max_overlap)
                    false
                catch
                    true
                end
                mine = [p for p in axes(contacts, 1) if contacts[p, 1] == i]
                length(mine) > 1 && (n_corner += 1)
                if cpu_failed || any(p -> n[p] < 0, mine)
                    n_failed += 1
                    cpu_failed && any(p -> n[p] == GOG.CLIP_FAILED, mine) ||
                        push!(different, (case, i))
                    continue
                end
                rows = reduce(vcat, [r for p in mine for r in _wall_rows(forces, p, n[p],
                    FT(contacts[p, 2]))]; init = zeros(FT, 0, 6))
                remove = any(p -> flags[p], mine)
                isequal(cpu.interactions[1][1:cpu.num_inters[1], cols], rows) &&
                    (cpu.status[1].tag == Subzero.remove) == remove ||
                    push!(different, (case, i))
                n_forces += size(rows, 1)
                n_remove += remove
                n_several += count(p -> n[p] > 1, mine)
            end
        end
        @test isempty(different)
        # The test covers many contacts and forces, removed floes, floes at two walls,
        # contacts with several forces, and ghosts that reach past a wall
        @test n_contacts > 300
        @test n_forces > 100
        @test n_remove > 100
        @test n_corner > 5
        @test n_several > 3
        @test n_ghosts_at_walls > 5
        @test n_failed == 0
    end

    #= A contact with a periodic wall, which `find_wall_contacts!` doesn't return, does nothing,
    as on the CPU: no forces, and the floe isn't removed (here for floes that overlap the east
    and west walls' polygons in the domain where those are periodic) =#
    @testset "Contacts with periodic walls with $FT" for FT in (Float64, Float32)
        floes, domain = _wall_test_cases(FT)[3]
        fwf = Subzero.FixedWidthFloes(floes)
        L = domain.east.val
        crossing = [i for i in 1:fwf.n_floes
            if fwf.centroid[i, 1] + fwf.rmax[i] > L || fwf.centroid[i, 1] - fwf.rmax[i] < 0]
        @test length(crossing) > 5
        contacts = Int32[[i for i in crossing for _ in 1:2] repeat([-3, -4], length(crossing))]
        n, remove, _ = _host_wall_interactions(fwf, contacts, domain, Constants{FT}(),
            _max_overlap(FT))
        @test all(==(0), n)
        @test !any(remove)
    end

    #= A floe across a periodic edge next to a collision wall touches the wall once, as the
    same floe away from the periodic edge does: its ghost doesn't touch the wall (see issue
    #181). With the same force, apart from rounding: the floe at the edge is further from the
    origin. =#
    @testset "Floe across a periodic edge at a wall on $backend with $FT" for
            backend in test_backends(), FT in (Float64, Float32)
        grid = RegRectilinearGrid(FT; x0 = 0.0, xf = 1e4, y0 = 0.0, yf = 1e4, Δx = 1e3,
            Δy = 1e3)
        domain = _wall_test_domains(FT, grid).north_south
        fs = FloeSettings(FT; min_floe_area = 0)
        # A trapezoid pushed into the north wall, starting at x = x0, as in the CPU test
        function wall_contacts_and_forces(x0)
            ring = [[x0, 8.5e3], [x0 + 2e3, 8.5e3], [x0 + 2e3, 1.05e4], [x0, 1.02e4],
                [x0, 8.5e3]]
            floes = StructArray([Floe{FT}([[FT.(p) for p in ring]], FT(0.5);
                floe_settings = fs, rng = Xoshiro(1))])
            Subzero.add_ghosts!(floes, domain)
            fwf = Subzero.FixedWidthFloes(floes)
            dev = Subzero.adapt(backend, fwf)
            contacts, _ = Subzero.find_wall_contacts!(dev, domain, backend)
            contacts = Subzero.adapt(Array, contacts)
            n, remove, forces = _host_wall_interactions(fwf, contacts, domain,
                Constants{FT}(), _max_overlap(FT))
            return length(floes), contacts, n, remove, forces.force[1, 1:n[1], :]
        end
        n_middle, contacts_middle, n_f_middle, remove_middle, force_middle =
            wall_contacts_and_forces(4e3)
        n_edge, contacts_edge, n_f_edge, remove_edge, force_edge =
            wall_contacts_and_forces(9e3)
        @test (n_middle, n_edge) == (1, 2)  # only the floe across the edge has a ghost
        @test contacts_middle == contacts_edge == Int32[1 -1]
        @test n_f_middle == n_f_edge == [1]
        @test !remove_middle[1] && !remove_edge[1]
        @test force_edge ≈ force_middle
        @test force_middle[1, 2] < 0  # the wall pushes the floe south
    end

    #= `find_wall_contacts!` on each backend, against the per-floe function on the CPU. Its
    kernels are small, so it runs on every backend with both float types. =#
    @testset "find_wall_contacts! on $backend with $FT" for backend in test_backends(),
            FT in (Float64, Float32)
        for (floes, domain) in _wall_test_cases(FT)
            fwf = Subzero.FixedWidthFloes(floes)
            dev = Subzero.adapt(backend, fwf)
            # with too little room for the contacts, so that it has to grow
            small = Subzero.WallContactWorkspace(dev; max_contacts = 1)
            for workspace in (nothing, small)
                contacts, ws = Subzero.find_wall_contacts!(dev, domain, backend; workspace)
                @test Subzero.adapt(Array, contacts) == _host_contacts(fwf, domain)
                @test parent(contacts) === ws.contacts
            end
        end
        # Without walls that act on floes, there are no contacts
        grid = RegRectilinearGrid(FT; x0 = 0.0, xf = 1e4, y0 = 0.0, yf = 1e4, Δx = 1e3,
            Δy = 1e3)
        periodic = Domain(; north = PeriodicBoundary(North, FT; grid),
            south = PeriodicBoundary(South, FT; grid), east = PeriodicBoundary(East, FT; grid),
            west = PeriodicBoundary(West, FT; grid))
        dev = Subzero.adapt(backend, Subzero.FixedWidthFloes(_ghost_test_floes(FT)))
        contacts, _ = Subzero.find_wall_contacts!(dev, periodic, backend)
        @test size(contacts) == (0, 2)
        # Moving boundaries and topography aren't ported yet
        moving = Domain(; north = MovingBoundary(North, FT; grid, u = 0.0, v = -0.1),
            south = CollisionBoundary(South, FT; grid), east = PeriodicBoundary(East, FT; grid),
            west = PeriodicBoundary(West, FT; grid))
        @test_throws ArgumentError Subzero.find_wall_contacts!(dev, moving, backend)
        topography = initialize_topography_field(FT;
            coords = [[[(4e3, 4e3), (4e3, 5e3), (5e3, 5e3), (5e3, 4e3), (4e3, 4e3)]]])
        with_topography = Domain(; north = CollisionBoundary(North, FT; grid),
            south = CollisionBoundary(South, FT; grid),
            east = CollisionBoundary(East, FT; grid), west = CollisionBoundary(West, FT; grid),
            topography)
        @test_throws ArgumentError Subzero.find_wall_contacts!(dev, with_topography, backend)
        @test_throws ArgumentError Subzero.floe_domain_interactions!(dev, contacts, moving,
            Constants{FT}(), Δt, _max_overlap(FT), backend)
    end

    #= `floe_domain_interactions!` on each backend, against its per-contact function called on
    the CPU without a kernel, in batches smaller than the number of contacts, and with so
    little room that most contacts are computed again with more room. It runs the kernel of
    `floe_floe_interactions!`, with arguments of the same types, so it is compiled once for
    both: on the same backends and with the same float types as in `test_device_collisions.jl`
    (see there). =#
    _kernel_float_types(backend) =
        backend isa JLArrays.JLBackend ? () :
        backend isa typeof(Subzero.KernelAbstractions.CPU()) ? (Float64,) : (Float64, Float32)
    @testset "floe_domain_interactions! on $backend with $FT" for backend in test_backends(),
            FT in _kernel_float_types(backend)
        consts, max_overlap = Constants{FT}(), _max_overlap(FT)
        for (floes, domain) in _wall_test_cases(FT)
            fwf = Subzero.FixedWidthFloes(floes)
            dev = Subzero.adapt(backend, fwf)
            contacts, _ = Subzero.find_wall_contacts!(dev, domain, backend)
            ref_n, ref_remove, ref_forces = _host_wall_interactions(fwf,
                Subzero.adapt(Array, contacts), domain, consts, max_overlap)
            @test all(>=(0), ref_n)
            for (batch_size, max_ipoints, max_regions) in ((7, 128, 16), (1024, 2, 1))
                workspace = Subzero.CollisionForceWorkspace(dev; batch_size, max_ipoints,
                    max_regions)
                # twice, so that the second call reuses the workspace that the first returned
                for _ in 1:2
                    results, workspace = Subzero.floe_domain_interactions!(dev, contacts,
                        domain, consts, Δt, max_overlap, backend; workspace)
                    n = collect(Subzero.adapt(Array, results.n_forces))
                    forces = Subzero.adapt(Array, results.forces)
                    @test n == ref_n
                    @test collect(Subzero.adapt(Array, results.remove)) == ref_remove
                    @test isempty([p for p in eachindex(n) if !isequal(
                        _wall_rows(forces, p, n[p], 0), _wall_rows(ref_forces, p, n[p], 0))])
                end
            end
        end
        #= The pairs and the walls with workspaces that share their scratch memory: the
        results of each are kept, and are those with workspaces of their own =#
        floes, domain = _wall_test_cases(FT)[4]
        dev = Subzero.adapt(backend, Subzero.FixedWidthFloes(floes))
        pairs, _ = Subzero.find_collision_pairs!(dev, backend)
        contacts, _ = Subzero.find_wall_contacts!(dev, domain, backend)
        pair_ref, _ = Subzero.floe_floe_interactions!(dev, pairs, consts, Δt,
            FT(CollisionSettings().floe_floe_max_overlap), backend)
        pair_ref = Subzero.adapt(Array, pair_ref)
        wall_ref, _ = Subzero.floe_domain_interactions!(dev, contacts, domain, consts, Δt,
            max_overlap, backend)
        wall_ref = Subzero.adapt(Array, wall_ref)
        pair_ws = Subzero.CollisionForceWorkspace(dev; batch_size = 16)
        wall_ws = Subzero.CollisionForceWorkspace(dev; max_contacts = Subzero.capacity(dev),
            scratch = pair_ws.scratch)
        pair_results, pair_ws = Subzero.floe_floe_interactions!(dev, pairs, consts, Δt,
            FT(CollisionSettings().floe_floe_max_overlap), backend; workspace = pair_ws)
        wall_results, wall_ws = Subzero.floe_domain_interactions!(dev, contacts, domain,
            consts, Δt, max_overlap, backend; workspace = wall_ws)
        @test wall_ws.scratch === pair_ws.scratch
        for (got, ref) in ((pair_results, pair_ref), (wall_results, wall_ref))
            got = Subzero.adapt(Array, got)
            @test got.n_forces == ref.n_forces
            @test got[3] == ref[3]  # fuse or remove
            @test isempty([p for p in eachindex(ref.n_forces) if !isequal(
                _wall_rows(got.forces, p, ref.n_forces[p], 0),
                _wall_rows(ref.forces, p, ref.n_forces[p], 0))])
        end
        # No contacts
        results, ws = Subzero.floe_domain_interactions!(dev, view(contacts, 1:0, :), domain,
            consts, Δt, max_overlap, backend)
        @test isempty(results.n_forces) && isempty(results.remove)
        @test ws isa Subzero.CollisionForceWorkspace
        # a new workspace for walls has room for one contact per floe, and for pairs for four
        @test length(ws.n_forces) == Subzero.capacity(dev)
        _, ws = Subzero.floe_floe_interactions!(dev, view(pairs, 1:0, :), consts, Δt,
            FT(CollisionSettings().floe_floe_max_overlap), backend)
        @test length(ws.n_forces) == 4 * Subzero.capacity(dev)
        #= A floe and a wall whose force has no direction: a narrow floe across the north
        wall, from inside the domain to beyond the wall's far side (see the bar across a floe
        in `test_device_collisions.jl`). The force is zero. With a `max_overlap` of 1, so
        that the floe isn't removed. =#
        grid = RegRectilinearGrid(FT; x0 = 0.0, xf = 1e4, y0 = 0.0, yf = 1e4, Δx = 1e3,
            Δy = 1e3)
        walls = _wall_test_domains(FT, grid).collision
        bar = [(4.9e3, 9e3), (5.1e3, 9e3), (5.1e3, 1.6e4), (4.9e3, 1.6e4), (4.9e3, 9e3)]
        floes = StructArray([Floe{FT}([[[FT(x), FT(y)] for (x, y) in bar]], FT(0.5);
            floe_settings = FloeSettings(FT; min_floe_area = 0), rng = Xoshiro(1))])
        dev = Subzero.adapt(backend, Subzero.FixedWidthFloes(floes))
        contacts, _ = Subzero.find_wall_contacts!(dev, walls, backend)
        @test Subzero.adapt(Array, contacts) == Int32[1 -1]
        results, _ = Subzero.floe_domain_interactions!(dev, contacts, walls, consts, Δt,
            FT(1), backend)
        @test collect(Subzero.adapt(Array, results.n_forces)) == [1]
        @test collect(Subzero.adapt(Array, results.remove)) == [false]
        @test all(iszero, Subzero.adapt(Array, results.forces.force)[1, 1, :])
    end
end

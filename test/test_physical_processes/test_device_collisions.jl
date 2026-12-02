#=
The collision forces between two floes on the device (the `floe_floe_interaction!` method for
a `FixedWidthFloes`, and the functions it calls) against the CPU functions that
`floe_floe_interaction!` calls for a StructArray of floes: bit for bit with Float64 floes,
and approximately with Float32 floes, for which the CPU functions compute the intersection
points, and some steps of the clipping, in Float64. Then the forces of every pair that may
collide, in a kernel (`floe_floe_interactions!`).
=#
@testset "Device collision forces" begin
    Δt = 10
    #= In the floes' type, as in a simulation (`CollisionSettings{FT}`): the CPU
    `floe_floe_interaction!` takes its float type from `max_overlap` =#
    _max_overlap(FT) = FT(CollisionSettings().floe_floe_max_overlap)

    #= Pairs of floes that overlap by different amounts: real floe shapes next to each other
    (by how much along x is random, so a few overlap enough to fuse), and some synthetic
    polygons, which mostly overlap a lot. Floes 2k - 1 and 2k are a pair. The floes move and
    turn, so that there is friction. The floes are the same for both float types, apart from
    rounding: making a floe uses random numbers for its sub-floe points, how many depending on
    the float type, so it gets its own generator. =#
    function _collision_test_floes(::Type{FT}; rng = Xoshiro(21)) where FT
        fs = FloeSettings(FT; min_floe_area = 0)
        shapes = _floe_shape_rings()
        # every sixth shape with up to 300 vertices, to keep the buffers small
        shapes = filter(s -> length(s) <= 300, shapes)[1:6:end]
        polys = Vector{Vector{Tuple{Float64, Float64}}}()
        # for each shape, a pair that overlaps a little and one that overlaps more
        for p in shapes, depth in (0.6, 0.3)
            q = rand(rng, shapes)
            cp, cq = (mean(first, p), mean(last, p)), (mean(first, q), mean(last, q))
            half_widths = (maximum(first, p) - minimum(first, p) +
                maximum(first, q) - minimum(first, q)) / 2
            Δx = cp[1] - cq[1] + rand(rng, (-1, 1)) * half_widths * (depth + 0.4 * rand(rng))
            Δy = cp[2] - cq[2] + 0.1 * half_widths * randn(rng)
            push!(polys, p, [(x + Δx, y + Δy) for (x, y) in q])
        end
        append!(polys, _geom_test_polys(Float64; n = 20, rng))
        n = length(polys)
        heights, u, v, ξ = 0.25 .+ rand(rng, n), 0.5 .* randn(rng, n), 0.5 .* randn(rng, n),
            1e-4 .* randn(rng, n)
        floes = StructArray([Floe{FT}([[[FT(x), FT(y)] for (x, y) in [p; [p[1]]]]],
            FT(heights[k]); floe_settings = fs, rng = Xoshiro(k)) for (k, p) in enumerate(polys)])
        floes.u .= FT.(u)
        floes.v .= FT.(v)
        floes.ξ .= FT.(ξ)
        return floes
    end

    #= The forces on floe i from floe j from the CPU functions that `floe_floe_interaction!`
    calls, in the same way: whether they fuse, and the force, point and overlap of each region
    (rows), including forces that are zero =#
    function _cpu_pair_forces(floes, i, j, consts, max_overlap)
        FT = eltype(floes.area)
        ifloe, jfloe = Subzero.get_floe(floes, i), Subzero.get_floe(floes, j)
        regions = Subzero.intersect_polys(ifloe.poly, jfloe.poly, FT)
        areas = [FT(Subzero.area_poly(r, FT)) for r in regions]
        total_area = sum(areas; init = FT(0))
        empty_rows = (zeros(FT, 0, 2), zeros(FT, 0, 2), zeros(FT, 0))
        total_area > 0 || return false, empty_rows...
        max(total_area / ifloe.area, total_area / jfloe.area) > max_overlap &&
            return true, empty_rows...
        ih, jh = ifloe.height, jfloe.height
        ir, jr = FT(sqrt(ifloe.area)), FT(sqrt(jfloe.area))
        force_factor = ir > 1e5 || jr > 1e5 ? consts.E * min(ih, jh) / min(ir, jr) :
            consts.E * (ih * jh) / (ih * jr + jh * ir)
        normal, points, overlaps, Δl = Subzero.calc_elastic_forces(ifloe.poly, jfloe.poly,
            regions, areas, force_factor)
        size(points, 1) == 0 && return false, empty_rows...
        friction = Subzero.calc_friction_forces(ifloe, jfloe, points, normal, Δl, consts, Δt)
        return false, normal .+ friction, points, overlaps
    end

    # The forces of row k of `out` as the rows of _cpu_pair_forces
    _device_rows(out, k, n) = (out.force[k, 1:n, :], out.point[k, 1:n, :], out.overlap[k, 1:n])

    # Pairs both ways round, since floe i gets the forces
    _test_pairs(n) = [p for k in 1:2:(n - 1) for p in ((k, k + 1), (k + 1, k))]

    # Room for the real floe shapes, which can intersect at many points
    _buffers(fwf, npairs; max_ipoints = 64, max_regions = 8) = (
        Subzero.CollisionWorkspace(eltype(fwf.area), npairs, size(fwf.poly, 2); max_ipoints,
            max_regions),
        Subzero.PairForces(eltype(fwf.area), npairs, max_regions))

    _pair_run(out, ws, fwf, k, i, j, consts, max_overlap) = Subzero.floe_floe_interaction!(
        Subzero.PairForces(out, k), Subzero.CollisionWorkspace(ws, k), fwf, i, j, consts, Δt,
        max_overlap)

    #= The overlap regions of floes i and j from the CPU functions, each with the number of
    intersection points m that `calc_normal_force` finds in it (0 if the floes' edges
    intersect at fewer than two points, when there are no forces). The force direction comes
    from `_many_intersect_normal_force` where m isn't 0 or 2. =#
    function _regions_and_points(floes, i, j)
        FT = eltype(floes.area)
        ipoints = Subzero.get_intersection_points(floes.poly[i], floes.poly[j])
        regions = Subzero.intersect_polys(floes.poly[i], floes.poly[j], FT)
        length(ipoints) >= 2 || return [(r, 0) for r in regions]
        return [(r, length(Subzero.which_vertices_match_points(ipoints, r))) for r in regions]
    end
    _many_points(m) = m != 0 && m != 2

    @testset "Pairs of floes with Float64" begin
        FT = Float64
        floes = _collision_test_floes(FT)
        consts = Constants{FT}()
        max_overlap = _max_overlap(FT)
        fwf = Subzero.FixedWidthFloes(floes)
        pairs = _test_pairs(length(floes))
        ws, out = _buffers(fwf, length(pairs))
        # pairs whose forces differ from the CPU functions' and floe_floe_interaction!'s
        different_rows, different_interactions = Tuple{Int, Int}[], Tuple{Int, Int}[]
        n_fuse, n_forces, n_many = 0, 0, 0
        for (k, (i, j)) in enumerate(pairs)
            n, fuse = _pair_run(out, ws, fwf, k, i, j, consts, max_overlap)
            @test n >= 0
            # with the CPU functions
            cpu_fuse, cpu_rows... = _cpu_pair_forces(floes, i, j, consts, max_overlap)
            fuse == cpu_fuse && isequal(_device_rows(out, k, n), cpu_rows) ||
                push!(different_rows, (i, j))
            # with floe_floe_interaction! itself, which leaves out forces that are zero
            cpu_floes = deepcopy(floes[[i, j]])
            Subzero.floe_floe_interaction!(Subzero.get_floe(cpu_floes, 1), 1,
                Subzero.get_floe(cpu_floes, 2), 2, consts, Δt, max_overlap)
            ninters = cpu_floes.num_inters[1]
            inters = cpu_floes.interactions[1][1:ninters, :]
            kept = [r for r in 1:n if out.force[k, r, 1] != 0 || out.force[k, r, 2] != 0]
            (cpu_floes.status[1].tag == Subzero.fuse) == fuse &&
                isequal(inters[:, Subzero.xforce:Subzero.yforce], out.force[k, kept, :]) &&
                isequal(inters[:, Subzero.xpoint:Subzero.ypoint], out.point[k, kept, :]) &&
                isequal(inters[:, Subzero.overlap], out.overlap[k, kept]) ||
                push!(different_interactions, (i, j))
            n_fuse += fuse
            n_forces += n
            n > 0 && (n_many += count(((_, m),) -> _many_points(m), _regions_and_points(floes, i, j)))
        end
        @test isempty(different_rows)
        @test isempty(different_interactions)
        # The test covers floes that fuse, many forces, and regions with many intersections
        @test n_fuse > 3
        @test n_forces > 50
        @test n_many > 10
    end

    #= With Float32 floes, the device functions are compared with their Float64 results,
    which are the CPU functions' (see above). The CPU functions aren't a good reference for
    Float32 floes: they clip them partly in Float64 and return the overlap regions with
    Float64 points. In regions with two intersection points, the forces agree to about 1e-3;
    overlap areas of a few thousand m² lose precision in Float32 at these coordinates (up to
    about 65 km). In regions with more intersection points, they agree to within 1%. =#
    @testset "Pairs of floes with Float32" begin
        function _device_pairs(::Type{FT}) where FT
            floes = _collision_test_floes(FT)
            fwf = Subzero.FixedWidthFloes(floes)
            pairs = _test_pairs(length(floes))
            ws, out = _buffers(fwf, length(pairs))
            results = [_pair_run(out, ws, fwf, k, i, j, Constants{FT}(), _max_overlap(FT))
                for (k, (i, j)) in enumerate(pairs)]
            return floes, pairs, results, out
        end
        floes64, pairs, results64, out64 = _device_pairs(Float64)
        _, _, results32, out32 = _device_pairs(Float32)
        @test all(r -> r[1] >= 0, results32)
        # The same fuse decisions and numbers of forces
        @test results32 == results64
        # Relative differences of the forces, for regions with two and with more intersection
        # points
        Δ_two, Δ_many = Float64[], Float64[]
        for (k, (i, j)) in enumerate(pairs)
            results64[k][1] > 0 || continue
            regions = _regions_and_points(floes64, i, j)
            for r in 1:results64[k][1]
                f64, f32 = out64.force[k, r, :], Float64.(out32.force[k, r, :])
                Δ = iszero(f64) ? (iszero(f32) ? 0.0 : Inf) : hypot((f32 .- f64)...) / hypot(f64...)
                # the region of this force: the one with its area
                _, m = regions[argmin([abs(Subzero.area_poly(x, Float64) - out64.overlap[k, r])
                    for (x, _) in regions])]
                push!(m == 2 ? Δ_two : Δ_many, Δ)
            end
        end
        @test length(Δ_two) > 100
        @test count(<=(0.01), Δ_two) >= 0.95 * length(Δ_two)
        @test length(Δ_many) > 10
        @test all(<=(0.01), Δ_many)
    end

    # The direction of the force from a region's edges, for regions with other than two
    # intersection points
    @testset "Force direction from many intersection points" begin
        FT = Float64
        floes = _collision_test_floes(FT)
        fwf = Subzero.FixedWidthFloes(floes)
        # pairs with a region whose Δl or direction differs from the CPU function's
        n_tested, different = 0, Tuple{Int, Int}[]
        for (i, j) in _test_pairs(length(floes)), (region, m) in _regions_and_points(floes, i, j)
            _many_points(m) || continue
            cpu_dir = zeros(FT, 2)
            cpu_Δl = Subzero._many_intersect_normal_force!(FT, cpu_dir, region, floes.poly[i],
                FT(1e6))
            ring = [(GI.x(p), GI.y(p)) for p in GI.getpoint(GI.getexterior(region))][1:end-1]
            _, (dev_region,) = _array_polys([ring])
            Δl, dir = Subzero._many_intersect_normal_force(FT, dev_region,
                Subzero._floe_poly(fwf, i), FT(1e6))
            isequal((Δl, dir), (cpu_Δl, (cpu_dir[1], cpu_dir[2]))) || push!(different, (i, j))
            n_tested += 1
        end
        @test isempty(different)
        @test n_tested > 10
    end

    # The orientation of the regions' rings, and of the reversed rings, as on the host
    @testset "Ring orientation" begin
        FT = Float64
        floes = _collision_test_floes(FT)
        n_tested, different, signs = 0, Tuple{Int, Int}[], Set{Int}()
        for (i, j) in _test_pairs(length(floes)), (region, _) in _regions_and_points(floes, i, j)
            ring = [(GI.x(p), GI.y(p)) for p in GI.getpoint(GI.getexterior(region))][1:end-1]
            for r in (ring, reverse(ring))
                host = GI.Polygon([GI.LinearRing([r; [r[1]]])])
                _, (dev_region,) = _array_polys([r])
                o = Subzero._ring_orientation(FT, host)
                Subzero._ring_orientation(FT, dev_region) == o || push!(different, (i, j))
                push!(signs, o)
            end
            n_tested += 1
        end
        @test isempty(different)
        @test n_tested > 10
        @test signs == Set([1, -1])
    end

    #= A narrow floe across a wider one: the edges of the overlap region on the first floe are
    on opposite sides, so their normals cancel out and the force has no direction. The region
    then gets a force of zero. With `max_overlap = 1`, the floes don't fuse. =#
    @testset "No force direction with $FT" for FT in (Float64, Float32)
        square = [(0.0, 0.0), (1000.0, 0.0), (1000.0, 1000.0), (0.0, 1000.0)]
        bar = [(-200.0, 400.0), (1200.0, 400.0), (1200.0, 600.0), (-200.0, 600.0)]
        fs = FloeSettings(FT; min_floe_area = 0)
        floes = StructArray([Floe{FT}([[[FT(x), FT(y)] for (x, y) in [p; [p[1]]]]], FT(0.5);
            floe_settings = fs, rng = Xoshiro(1)) for p in (square, bar)])
        fwf = Subzero.FixedWidthFloes(floes)
        ws, out = _buffers(fwf, 1)
        consts = Constants{FT}()
        n, fuse = _pair_run(out, ws, fwf, 1, 1, 2, consts, FT(1))
        @test (n, fuse) == (1, false)
        @test all(iszero, out.force[1, 1:n, :])
        cpu_fuse, cpu_rows... = _cpu_pair_forces(floes, 1, 2, consts, FT(1))
        @test !cpu_fuse && size(cpu_rows[1], 1) == 1 && all(iszero, cpu_rows[1])
        # bit for bit with Float64 floes
        FT == Float64 && @test isequal(_device_rows(out, 1, n), cpu_rows)
    end

    # Buffers that are too small are reported, not overrun
    @testset "Too little room with $FT" for FT in (Float64, Float32)
        floes = _collision_test_floes(FT)
        consts = Constants{FT}()
        max_overlap = _max_overlap(FT)
        fwf = Subzero.FixedWidthFloes(floes)
        pairs = _test_pairs(length(floes))
        ws, out = _buffers(fwf, length(pairs))
        counts = [first(_pair_run(out, ws, fwf, k, i, j, consts, max_overlap))
            for (k, (i, j)) in enumerate(pairs)]
        # the pair with the most forces
        i, j = pairs[argmax(counts)]
        n = maximum(counts)
        @test n > 1
        run_with(ws, out) = first(_pair_run(out, ws, fwf, 1, i, j, consts, max_overlap))
        big_ws, big_out = _buffers(fwf, 1)
        @test run_with(big_ws, big_out) == n
        @test run_with(big_ws, Subzero.PairForces(FT, 1, n - 1)) == GOG.CLIP_TOO_SMALL
        @test run_with(first(_buffers(fwf, 1; max_ipoints = 1)), big_out) == GOG.CLIP_TOO_SMALL
        @test run_with(first(_buffers(fwf, 1; max_regions = n - 1)), big_out) ==
            GOG.CLIP_TOO_SMALL
    end

    #= The forces go to row `out.k` of the output and the scratch memory is row `ws.k` of the
    workspace, which can differ: `floe_floe_interactions!` reuses the workspace's rows for
    batch after batch, while each pair has its own output row. The output starts as NaN, so
    that a write to another row shows. =#
    @testset "Output and workspace rows that differ" begin
        FT = Float64
        floes = _collision_test_floes(FT)
        consts, max_overlap = Constants{FT}(), _max_overlap(FT)
        fwf = Subzero.FixedWidthFloes(floes)
        pairs = _test_pairs(length(floes))
        # a pair with several forces, computed with the same row for both
        ws, out = _buffers(fwf, 1)
        counts = [first(_pair_run(out, ws, fwf, 1, i, j, consts, max_overlap))
            for (i, j) in pairs]
        i, j = pairs[argmax(counts)]
        n = maximum(counts)
        @test n > 1
        _pair_run(out, ws, fwf, 1, i, j, consts, max_overlap)
        ref, ref_Δl = _device_rows(out, 1, n), ws.Δl[1, 1:n]
        # output row 3 of 4, workspace row 2 of 3
        ws, out = _buffers(fwf, 3)
        out = Subzero.PairForces(FT, 4, size(out.force, 2))
        foreach(a -> fill!(a, NaN), (out.force, out.point, out.overlap))
        fill!(ws.Δl, NaN)
        result = Subzero.floe_floe_interaction!(Subzero.PairForces(out, 3),
            Subzero.CollisionWorkspace(ws, 2), fwf, i, j, consts, Δt, max_overlap)
        @test result == (n, false)
        @test isequal(_device_rows(out, 3, n), ref)
        @test isequal(ws.Δl[2, 1:n], ref_Δl)
        # nothing was written to the other rows
        @test all(isnan, out.force[[1, 2, 4], :, :])
        @test all(isnan, out.point[[1, 2, 4], :, :])
        @test all(isnan, out.overlap[[1, 2, 4], :])
        @test all(isnan, ws.Δl[[1, 3], :])
    end

    #= The floes for `floe_floe_interactions!`, with the pairs that may collide: the floes above
    (with ids, which the CPU's choice of pairs uses), and the ghost test floes with long floes
    (`_collision_pair_test_floes`), many of which overlap, with their ghosts in a domain that
    is periodic in both directions. Among the latter, the long floe across the north boundary
    crosses the long floe across the east boundary, and the normals of their overlap cancel
    out, so its force has no direction and is zero (see "No force direction" above). =#
    function _interaction_test_cases(::Type{FT}) where FT
        grid = RegRectilinearGrid(FT; x0 = 0.0, xf = 1e4, y0 = 0.0, yf = 1e4, Δx = 1e3,
            Δy = 1e3)
        domain = Domain(; north = PeriodicBoundary(North, FT; grid),
            south = PeriodicBoundary(South, FT; grid), east = PeriodicBoundary(East, FT; grid),
            west = PeriodicBoundary(West, FT; grid))
        overlapping = _collision_test_floes(FT)
        overlapping.id .= eachindex(overlapping)
        ghosted = _collision_pair_test_floes(FT)
        Subzero.add_ghosts!(ghosted, domain)
        return [floes => first(_cpu_collision_pairs(floes)) for floes in (overlapping, ghosted)]
    end

    # The pairs as an n × 2 array, like those of find_collision_pairs!
    _pair_matrix(pairs) = Int32[p[k] for p in pairs, k in 1:2]

    #= The results of `floe_floe_interactions!` for the pairs, from its per-pair function
    called on the CPU without a kernel, with room for the real floe shapes =#
    function _host_interactions(fwf, pairs, consts, max_overlap)
        ws = Subzero.CollisionForceWorkspace(fwf; batch_size = 1,
            max_contacts = size(pairs, 1), max_ipoints = 64, max_regions = 8)
        no_walls = Subzero._no_walls(eltype(fwf.area))
        for p in axes(pairs, 1)
            Subzero._interaction!(fwf, 1, 1, ws.ids, p, pairs, ws.walls, no_walls...,
                ws.scratch.collision, ws.forces, ws.n_forces, ws.flags, consts, Δt, max_overlap)
        end
        return ws.n_forces, ws.flags, ws.forces
    end

    #= The forces of every pair, from `floe_floe_interactions!`'s per-pair function called on
    the CPU without a kernel, against `floe_floe_interaction!` for a StructArray of floes,
    which `timestep_collisions!` calls for each pair: bit for bit with Float64. Where the CPU
    function throws an error, the device function must return `GOG.CLIP_FAILED`. =#
    @testset "Forces of every pair against floe_floe_interaction! with Float64" begin
        FT = Float64
        consts, max_overlap = Constants{FT}(), _max_overlap(FT)
        different = Tuple{Int, Int}[]
        n_pairs, n_forces, n_fuse, n_failed, n_ghost_forces = 0, 0, 0, 0, 0
        for (floes, pairs) in _interaction_test_cases(FT)
            fwf = Subzero.FixedWidthFloes(floes)
            dev_n, dev_fuse, dev_forces = _host_interactions(fwf, _pair_matrix(pairs), consts,
                max_overlap)
            for (p, (i, j)) in enumerate(pairs)
                n, fuse = dev_n[p], dev_fuse[p]
                cpu_floes = deepcopy(floes[[i, j]])
                cpu_failed = try
                    Subzero.floe_floe_interaction!(Subzero.get_floe(cpu_floes, 1), 1,
                        Subzero.get_floe(cpu_floes, 2), 2, consts, Δt, max_overlap)
                    false
                catch
                    true
                end
                n_pairs += 1
                if cpu_failed || n < 0
                    n_failed += 1
                    cpu_failed && n == GOG.CLIP_FAILED || push!(different, (i, j))
                    continue
                end
                # floe_floe_interaction! leaves out forces that are zero
                inters = cpu_floes.interactions[1][1:cpu_floes.num_inters[1], :]
                kept = [r for r in 1:n if dev_forces.force[p, r, 1] != 0 ||
                    dev_forces.force[p, r, 2] != 0]
                # floe 2 is j (some floes are marked to fuse already)
                (2 in cpu_floes.status[1].fuse_idx) == fuse &&
                    isequal(inters[:, Subzero.xforce:Subzero.yforce], dev_forces.force[p, kept, :]) &&
                    isequal(inters[:, Subzero.xpoint:Subzero.ypoint], dev_forces.point[p, kept, :]) &&
                    isequal(inters[:, Subzero.overlap], dev_forces.overlap[p, kept]) ||
                    push!(different, (i, j))
                n_forces += length(kept)
                n_fuse += fuse
                n_ghost_forces += (floes.ghost_id[i] != 0 || floes.ghost_id[j] != 0) * length(kept)
            end
        end
        @test isempty(different)
        # The test covers many pairs, forces, pairs that fuse, and forces with ghosts
        @test n_pairs > 500
        @test n_forces > 300
        @test n_fuse > 10
        @test n_ghost_forces > 10
        @test n_failed == 0
    end

    #= `floe_floe_interactions!` with Float32 floes doesn't compute in Float64. Checked without
    compiling its kernel with POCL, which takes minutes (see `_kernel_computes_in_float64`). =#
    @testset "No Float64 maths in floe_floe_interactions! with Float32" begin
        FT = Float32
        floes, pairs = first(_interaction_test_cases(FT))
        fwf = Subzero.FixedWidthFloes(floes)
        @test !_kernel_computes_in_float64(() -> Subzero.floe_floe_interactions!(fwf,
            view(_pair_matrix(pairs), :, :), Constants{FT}(), Δt, _max_overlap(FT),
            Subzero.KernelAbstractions.CPU()))
    end

    #= The host code of `floe_floe_interactions!` on each backend's arrays, without launching
    the kernel, which JLBackend doesn't compile (see below): so that GPU arrays are tested on CI
    too, where JLArrays refuses what GPU arrays can't do, such as indexing single elements. =#
    @testset "Workspace of floe_floe_interactions! on $backend" for backend in test_backends()
        FT = Float64
        few = Subzero.adapt(backend, Subzero.FixedWidthFloes(_ghost_test_floes(FT)[1:20]))
        many = Subzero.adapt(backend, Subzero.FixedWidthFloes(_collision_test_floes(FT)[1:4]))
        @test size(few.poly, 2) < size(many.poly, 2)
        ws = Subzero.CollisionForceWorkspace(many; batch_size = 8, max_contacts = 10)
        @test ws.n_forces isa typeof(many.num_ghosts)
        @test Array(ws.ids) == 1:10
        # more room for forces keeps those of the first pairs
        f = rand(FT, size(ws.forces.force))
        copyto!(ws.forces.force, f)
        Subzero._resize_forces!(ws, 5, 8)
        @test Subzero.max_forces(ws.forces) == 8
        @test Array(ws.forces.force)[1:5, 1:4, :] == f[1:5, :, :]
        # more pairs than room: the same workspace, with room for 25% more
        @test Subzero._collision_force_workspace(ws, many, 100, 4) === ws
        @test length(ws.n_forces) == 125
        @test Array(ws.ids) == 1:125
        # floes with fewer points: the same workspace
        @test Subzero._collision_force_workspace(ws, few, 10, 4) === ws
        #= floes with more points: the same workspace, with wider scratch memory that keeps its
        batch size and room, also for a workspace that shares it =#
        old = Subzero.CollisionForceWorkspace(few; batch_size = 8, max_ipoints = 32,
            max_regions = 6)
        Subzero._resize_forces!(old, 0, 9)
        shares = Subzero.CollisionForceWorkspace(few; scratch = old.scratch)
        @test shares.scratch === old.scratch
        @test Subzero.max_forces(shares.forces) == 6
        @test Subzero._collision_force_workspace(old, many, 10, 4) === old
        for s in (old.scratch.collision, old.scratch.retry)
            @test size(s.moved, 2) == size(many.poly, 2)
        end
        @test Subzero._nrows(old.scratch.collision) == 8
        @test Subzero._room(old.scratch.collision) == (32, 6)
        @test Subzero._room(old.scratch.retry) == (64, 12)
        @test Subzero.max_forces(old.forces) == 9
        @test shares.scratch === old.scratch
        # sharing scratch memory that is too narrow widens it; of another float type, throws
        narrow = Subzero.CollisionForceWorkspace(few; batch_size = 8)
        Subzero.CollisionForceWorkspace(many; scratch = narrow.scratch)
        @test size(narrow.scratch.collision.moved, 2) == size(many.poly, 2)
        few32 = Subzero.adapt(backend, Subzero.FixedWidthFloes(_ghost_test_floes(Float32)[1:20]))
        @test_throws ArgumentError Subzero.CollisionForceWorkspace(few32; scratch = old.scratch)
        # floes on another backend: a new one on theirs, with the batch size of the old one
        host = Subzero.FixedWidthFloes(_ghost_test_floes(FT)[1:20])
        other = backend isa typeof(Subzero.KernelAbstractions.CPU()) ? Subzero.adapt(
            JLArrays.JLBackend(), host) : host
        moved = Subzero._collision_force_workspace(ws, other, 10, 4)
        @test moved !== ws
        @test moved.n_forces isa typeof(other.num_ghosts)
        @test Subzero._nrows(moved.scratch.collision) == 8
        @test_throws ArgumentError Subzero.CollisionForceWorkspace(other; scratch = ws.scratch)
        # the numbers of forces to the host, and the pairs that need more room to the device
        n = Int32[0, GOG.CLIP_TOO_SMALL, 2, GOG.CLIP_TOO_SMALL, GOG.CLIP_FAILED]
        copyto!(ws.n_forces, 1, n, 1, length(n))
        Subzero._check_contacts!(ws, length(n), backend)
        @test ws.host_n_forces[1:length(n)] == n
        @test Subzero._retry_ids!(ws, length(n)) == 2
        @test Array(ws.retry_ids)[1:2] == [2, 4]
        #= a pair whose overlap can't be computed, because the clipping failed: the error names
        it. No test floes make the clipping fail, so its result is written here. =#
        failed_pairs = Subzero.adapt(backend, Int32[1 2; 1 3; 2 3; 2 4; 3 4])
        @test_throws "The overlap of 1 pairs of floes (i, j) can't be computed: the clipping \
            failed, e.g. [(3, 4)]" Subzero._throw_failed(ws, failed_pairs, length(n),
            "pairs of floes (i, j)")
        # the pairs: the matrix of a view of its first rows as it is, other arrays copied
        m = Subzero.adapt(backend, Int32[1 2; 3 4; 5 6])
        @test Subzero._pair_matrix(view(m, 1:2, :)) === m
        for other in (view(m, 2:3, :), Subzero.adapt(backend, [1 2; 3 4]))
            got = Subzero._pair_matrix(other)
            @test got isa typeof(m)
            @test Array(got) == collect(Subzero.adapt(Array, other))
        end
    end

    #= `floe_floe_interactions!` on each backend, against its per-pair function called on
    the CPU without a kernel: in batches smaller than the number of pairs, and with so
    little room per pair that most pairs are computed again with more room, also in small
    batches. Float64 on the CPU backend and the GPUs, Float32 on the GPUs only: POCL takes
    minutes to compile this kernel. JLBackend compiles with POCL too, without reusing
    CPU()'s compile, so it doesn't run it. With Float32, the kernel's maths is checked
    above, without compiling it. Every call uses the same compiled kernel, also with other
    types of `Δt` and `pairs`. =#
    _kernel_float_types(backend) =
        backend isa JLArrays.JLBackend ? () :
        backend isa typeof(Subzero.KernelAbstractions.CPU()) ? (Float64,) : (Float64, Float32)
    @testset "floe_floe_interactions! on $backend with $FT" for backend in test_backends(),
            FT in _kernel_float_types(backend)
        consts, max_overlap = Constants{FT}(), _max_overlap(FT)
        # the workspace of the floes with real shapes, which have more points than the others
        previous = nothing
        for (floes, cpu_pairs) in _interaction_test_cases(FT)
            fwf = Subzero.FixedWidthFloes(floes)
            dev = Subzero.adapt(backend, fwf)
            pairs, _ = Subzero.find_collision_pairs!(dev, backend)
            @test _device_pairs(pairs) == cpu_pairs
            ref_n, ref_fuse, ref_forces = _host_interactions(fwf, _pair_matrix(cpu_pairs),
                consts, max_overlap)
            @test all(>=(0), ref_n)
            #= The same results with a workspace for more points, which is kept, with Δt as a
            float and with the pairs as a matrix of their own, which the kernel gets in the
            same types as above (so these don't compile it again) =#
            if !isnothing(previous)
                @test size(previous.scratch.collision.moved, 2) > size(fwf.poly, 2)
                own_pairs = Subzero.adapt(backend, _pair_matrix(cpu_pairs))
                results, ws = Subzero.floe_floe_interactions!(dev, own_pairs, consts,
                    Float64(Δt), max_overlap, backend; workspace = previous)
                @test ws === previous
                n = collect(Subzero.adapt(Array, results.n_forces))
                forces = Subzero.adapt(Array, results.forces)
                @test n == ref_n
                @test collect(Subzero.adapt(Array, results.fuse)) == ref_fuse
                @test isempty([p for p in eachindex(n) if !isequal(
                    _device_rows(forces, p, n[p]), _device_rows(ref_forces, p, n[p]))])
            end
            for (batch_size, max_ipoints, max_regions) in ((7, 64, 8), (1024, 2, 1), (7, 2, 1))
                workspace = Subzero.CollisionForceWorkspace(dev; batch_size, max_ipoints,
                    max_regions)
                # twice, so that the second call reuses the workspace that the first returned
                for _ in 1:2
                    results, workspace = Subzero.floe_floe_interactions!(dev, pairs, consts,
                        Δt, max_overlap, backend; workspace)
                    n = collect(Subzero.adapt(Array, results.n_forces))
                    fuse = collect(Subzero.adapt(Array, results.fuse))
                    forces = Subzero.adapt(Array, results.forces)
                    @test n == ref_n
                    @test fuse == ref_fuse
                    # pairs whose forces differ from those on the CPU without a kernel
                    @test isempty([p for p in eachindex(n) if !isequal(
                        _device_rows(forces, p, n[p]), _device_rows(ref_forces, p, n[p]))])
                end
                # with little room, pairs were computed again and needed room for more forces
                max_regions == 1 && @test Subzero.max_forces(workspace.forces) > 1
                # the pairs computed again are in batches too
                @test Subzero._nrows(workspace.scratch.retry) <= batch_size
                previous = workspace
            end
        end
        #= A narrow floe across a wider one, whose force has no direction: a force of zero (see
        "No force direction" above). With `max_overlap = 1`, the floes don't fuse. =#
        square = [(0.0, 0.0), (1000.0, 0.0), (1000.0, 1000.0), (0.0, 1000.0)]
        bar = [(-200.0, 400.0), (1200.0, 400.0), (1200.0, 600.0), (-200.0, 600.0)]
        fs = FloeSettings(FT; min_floe_area = 0)
        floes = StructArray([Floe{FT}([[[FT(x), FT(y)] for (x, y) in [p; [p[1]]]]], FT(0.5);
            floe_settings = fs, rng = Xoshiro(1)) for p in (square, bar)])
        dev = Subzero.adapt(backend, Subzero.FixedWidthFloes(floes))
        pairs, _ = Subzero.find_collision_pairs!(dev, backend)
        @test size(pairs, 1) == 1
        results, _ = Subzero.floe_floe_interactions!(dev, pairs, consts, Δt, FT(1), backend)
        @test collect(Subzero.adapt(Array, results.n_forces)) == [1]
        @test collect(Subzero.adapt(Array, results.fuse)) == [false]
        @test all(iszero, Subzero.adapt(Array, results.forces.force)[1, 1, :])
        # No pairs
        results, ws = Subzero.floe_floe_interactions!(dev, view(pairs, 1:0, :), consts, Δt,
            max_overlap, backend)
        @test isempty(results.n_forces)
        @test ws isa Subzero.CollisionForceWorkspace
    end
end

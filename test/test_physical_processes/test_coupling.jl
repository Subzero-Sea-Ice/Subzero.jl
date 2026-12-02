include("../CPU_reference/coupling.jl")

#=
Helpers to test the port on GPU of timestep_coupling
=#

# The Δd of the reference interpolation, CouplingSettings()'s
const _TEST_Δd = CouplingSettings().Δd

# Saves npoints (number of in-bounds sub-floe points of floe i), which launch_per_floe! would discard
function _subfloe_values_test!(floes, i, grid, domain, cart, gidx, npoints)
    npoints[i] = Subzero.calc_subfloe_values!(floes, i, grid, domain, cart, gidx)
    return
end

# vals[i, j, :] = (atmos u, atmos v, ocean u, ocean v, ocean hflx_factor) at point j of floe i.
# The points are inputs: cart[i, j, :] = (x, y), gidx[i, j, :] = grid cell, npoints[i] = number
# of points of floe i, so the interpolation can be tested at the reference points.
function _interpolate_test!(floes, i, grid, domain, atmos, ocean, cart, gidx, npoints, vals)
    n = npoints[i]
    win = Subzero.interp_window(gidx, i, n, grid, _TEST_Δd)
    for j in 1:n
        x, y = cart[i, j, 1], cart[i, j, 2]
        vals[i, j, 1], vals[i, j, 2] =
            Subzero.interpolate_fields(x, y, grid, domain, win, (atmos.u, atmos.v))
        vals[i, j, 3], vals[i, j, 4], vals[i, j, 5] =
            Subzero.interpolate_fields(x, y, grid, domain, win, (ocean.u, ocean.v, ocean.hflx_factor))
    end
    return
end

# Atmosphere stress at the given points (cart, gidx, npoints are inputs, as in _interpolate_test!)
function _atmosphere_forcing(floes, i, grid, domain, atmos, cart, gidx, npoints, vals, consts)
    n = npoints[i]
    win = Subzero.interp_window(gidx, i, n, grid, _TEST_Δd)
    for j in 1:n
        x, y = cart[i, j, 1], cart[i, j, 2]
        xcentered = cart[i, j, 1] - floes.centroid[i, 1]
        ycentered = cart[i, j, 2] - floes.centroid[i, 2]
        θ = atan(ycentered, xcentered)
        rad = sqrt(xcentered^2 + ycentered^2)
        upoint = floes.u[i] - floes.ξ[i] * rad * sin(θ)
        vpoint = floes.v[i] + floes.ξ[i] * rad * cos(θ)
        vals[i, j, 1], vals[i, j, 2] =
            Subzero.atmosphere_forcing(x, y, upoint, vpoint, atmos, grid, domain, win, consts)
    end
end

# Ocean stress and heat flux at the given points (cart, gidx, npoints are inputs)
function _ocean_forcing(floes, i, grid, domain, ocean, cart, gidx, npoints, vals, consts)
    n = npoints[i]
    win = Subzero.interp_window(gidx, i, n, grid, _TEST_Δd)
    for j in 1:n
        x, y = cart[i, j, 1], cart[i, j, 2]
        xcentered = cart[i, j, 1] - floes.centroid[i, 1]
        ycentered = cart[i, j, 2] - floes.centroid[i, 2]
        θ = atan(ycentered, xcentered)
        rad = sqrt(xcentered^2 + ycentered^2)
        upoint = floes.u[i] - floes.ξ[i] * rad * sin(θ)
        vpoint = floes.v[i] + floes.ξ[i] * rad * cos(θ)
        vals[i, j, 1], vals[i, j, 2],
        vals[i, j, 3], vals[i, j, 4],
        vals[i, j, 5] =
            Subzero.ocean_forcing(x, y, upoint, vpoint, ocean, floes.mass[i]/floes.area[i], grid, domain, win, consts)
    end
end

function _coupling_test_model(::Type{FT}, ns_bc, ew_bc) where FT
    rng = Xoshiro(7)
    # Δx ≠ Δy and Nx ≠ Ny (10 × 5 cells) so swapped x/y indices are caught
    grid = RegRectilinearGrid(FT; x0 = 0, xf = 1e4, y0 = 0, yf = 1e4, Δx = 1e3, Δy = 2e3)
    ocean = Ocean(FT; grid, u = 0, v = 0, temp = 0)
    atmos = Atmos(FT; grid, u = 0, v = 0, temp = 0)
    # Random fields: the last grid line differs from the first, so a wrong periodic wrap shows up
    for f in (ocean.u, ocean.v, ocean.hflx_factor, atmos.u, atmos.v)
        f .= rand(rng, FT, size(f)) .- FT(0.5)
    end
    domain = Domain(; north = ns_bc(North, FT; grid), south = ns_bc(South, FT; grid),
                      east = ew_bc(East, FT; grid),  west = ew_bc(West, FT; grid))
    floes = _make_timestep_test_floes(FT, FloeSettings(FT))
    floes.α .= FT(2π) .* rand(rng, FT, length(floes))   # α (rotation angle) ≠ 0 exercises the rotation
    floes.centroid[1] .= (FT(9.5e3), FT(9.5e3))  # straddles the north-east corner
    floes.centroid[2] .= (FT(5e2),   FT(5e3))    # straddles the west edge
    floes.centroid[3] .= (FT(1.25e4), FT(5e3))   # fully east of the grid: n = 0 if east-west is open
# 
    return Model(; grid, ocean, atmos, domain, floes)
end

#= Reference sub-floe points of every floe, computed by the original CPU code, in the layout
calc_subfloe_values! uses on the device: cart[i, j, :] = (x, y) and gidx[i, j, :] = grid cell
of point j of floe i, and npts[i] = number of points of floe i in the domain. Entries after
the npts[i] points stay zero. =#
function _ref_subfloe_points(model, ::Type{FT}, maxp) where FT
    nfloes = length(model.floes)
    cart = zeros(FT, nfloes, maxp, 2)
    gidx = zeros(Int, nfloes, maxp, 2)
    npts = zeros(Int, nfloes)
    ref_cart = Matrix{FT}(undef, maxp, 2)
    ref_gidx = Matrix{Int}(undef, maxp, 2)
    for i in 1:nfloes
        n = _ref_calc_subfloe_values!(_ref_get_floe(model.floes, i), model.grid, model.domain,
                                      ref_cart, ref_gidx)
        npts[i] = n
        cart[i, 1:n, :] .= @view ref_cart[1:n, :]
        gidx[i, 1:n, :] .= @view ref_gidx[1:n, :]
    end
    return cart, gidx, npts
end

@testset "Coupling" begin
    FT = Float64
    @testset "Generating sub-floe points" begin
        FT = Float64
        # test generating monte carlo points
        file = jldopen("inputs/floe_shapes.jld2", "r")
        floe_coords = file["floe_vertices"][1:end]
        close(file)
        poly1 = Subzero.make_polygon(Subzero.valid_polyvec!(floe_coords[1]))
        centroid1 = GO.centroid(poly1)
        origin_coords = translate_coords(
            floe_coords[1],
            -centroid1[1],
            -centroid1[2],
        )
        origin_poly = Subzero.make_polygon(origin_coords)
        origin_centroid = GO.centroid(origin_poly)
        xo, yo = first.(origin_coords[1]), last.(origin_coords[1])
        rmax = sqrt(maximum([sum(xo[i]^2 + yo[i]^2) for i in eachindex(xo)]))
        area = GO.area(poly1)
        mc_x, mc_y, status = Subzero.generate_subfloe_points(
            MonteCarloPointsGenerator(),
            origin_poly,
            origin_centroid,
            area,
            Subzero.Status(),
            Xoshiro(1)
        )
        @test length(mc_x) == length(mc_y) && length(mc_x) > 0
        mc_in = [GO.coveredby((mc_x[i], mc_y[i]), origin_poly) for i in eachindex(mc_x)]
        @test all(mc_in)
        xmin, xmax = extrema(xo)
        ymin, ymax = extrema(yo)
        @test abs(sum(mc_in)/1000 * (xmax - xmin) * (ymax - ymin) - area)/area < 0.1
        @test status.tag == Subzero.active
        # Test that random number generator is working
        mc_x2, mc_y2, status2 = Subzero.generate_subfloe_points(
            MonteCarloPointsGenerator(),
            origin_poly,
            origin_centroid,
            area,
            Subzero.Status(),
            Xoshiro(1)
        )
        @test all(mc_x .== mc_x2)
        @test all(mc_y .== mc_y2)
        @test status2.tag == Subzero.active
    
        mc_x3, mc_y3, status3 = Subzero.generate_subfloe_points(
            MonteCarloPointsGenerator(Float32),
            GO.tuples(origin_poly, Float32),
            origin_centroid,
            area,
            Subzero.Status(),
            Xoshiro(1)
        )
        @test status3.tag == Subzero.active
        @test eltype(mc_x3) == eltype(mc_y3) == Float32

        # test generating sub-grid points for grid with Δx = Δy = 10
        point_generator = SubGridPointsGenerator(Float64; Δg = 10/sqrt(2))
        # Floe is smaller than grid cells --> centroid and vertices added
        square = Subzero.make_polygon([[
            [-2.5, -2.5],
            [-2.5, 2.5],
            [2.5, 2.5],
            [2.5, -2.5],
            [-2.5, -2.5],
        ]])
        square_centroid = GO.centroid(square)
        xpoints, ypoints, _ = Subzero.generate_subfloe_points(
            point_generator,
            square,
            square_centroid,
            0.0, # Not used
            Subzero.Status(),
            Xoshiro(), # Not random
        )
        @test xpoints == [-2.5, -2.5, 2.5, 2.5, 0.0]
        @test ypoints == [-2.5, 2.5, 2.5, -2.5, 0.0]
        # Floe is larger than grid cell
        tall_rect = Subzero.make_polygon([[
            [-2.0, -10.0],
            [-2.0, 10.0],
            [2.0, 10.0],
            [2.0, -10.0],
            [-2.0, -10.0],
        ]])
        tall_rect_centroid = GO.centroid(tall_rect)
        xpoints, ypoints, _ = Subzero.generate_subfloe_points(
            point_generator,
            tall_rect,
            tall_rect_centroid,
            0.0, # Not used
            Subzero.Status(),
            Xoshiro(), # Not random
        )
        @test xpoints == [repeat([-2.0], 5); repeat([2.0], 5); repeat([0.0], 3)]
        @test all(isapprox.(
            ypoints,
            [-10.0, -6.46447, 0.0, 6.46447, 10.0, 10.0, 6.46447, 0.0,
                -6.46447, -10, -6.46447, 0.0, 6.46447,
            ],
            atol = 1e-5))

        wide_rect = Subzero.make_polygon([[
            [-10.0, -2.0],
            [-10.0, 2.0],
            [10.0, 2.0],
            [10.0, -2.0],
            [-10.0, -2.0],
        ]])
        wide_rect_centroid = GO.centroid(wide_rect)
        xpoints, ypoints, _ = Subzero.generate_subfloe_points(
            point_generator,
            wide_rect,
            wide_rect_centroid,
            0.0, # Not used
            Subzero.Status(),
            Xoshiro(), # Not random
        )
        @test all(isapprox.(
            xpoints,
            [-10, -10, -6.46447, 0.0, 6.46447, 10, 10, 6.46447, 0.0,
                -6.464466, -6.46447, 0, 6.46447,
            ],
            atol = 1e-5
        ))
        @test ypoints == [-2; repeat([2], 5); repeat([-2], 4); repeat([0], 3)] 
        trapeziod = Subzero.make_polygon([[
            [-8.0, -8.0],
            [-4.0, 8.0],
            [4.0, 8.0],
            [8.0, -8.0],
            [-8.0, -8.0],
        ]])
        trapeziod_centroid = GO.centroid(trapeziod)
        xpoints, ypoints, _ = Subzero.generate_subfloe_points(
            point_generator,
            trapeziod,
            trapeziod_centroid,
            0.0, # Not used
            Subzero.Status(),
            Xoshiro(), # Not random
        )
        ypoints .+= trapeziod_centroid[2]  # y-point of centroid is not centered on the origin
        @test all(isapprox.(
            xpoints,
            [-8, -7.14251, -6.0, -4.85749, -4.0, 0.0, 4.0, 4.85749, 6.0,
                7.14251, 8.0, 4.46447, 0.0, -4.46447, -4.46447, 0.0, 4.46447,
                -4.46447, 0.0, 4.46447, -4.46447, 0.0, 4.46447
            ],
            atol = 1e-5
        ))
        @test all(isapprox.(
            ypoints,
            [-8; -4.57003; 0.0; 4.57003; repeat([8.0], 3); 4.57003; 0.0;
                -4.57003; repeat([-8.0], 4); repeat([-4.46447], 3);
                repeat([0.0], 3); repeat([4.46447], 3);
            ],
            atol = 1e-5
        ))
    end

    @testset "Coupling Helper Functions" begin
        grid = Subzero.RegRectilinearGrid(; x0 = -10, xf = 10, y0 = -8, yf = 8, Δx = 2, Δy = 4)
        # Test find_cell_indices
        xpoints = [-10.5, -10, -10, -6.5, -6, -4, 10, 10.5, 12]
        ypoints = [0.0, 6.0, -8.0, 4.5, 0.0, 5.0, -8.0, 0.0, 0.0]
        xidx = [1, 1, 1, 3, 3, 4, 11, 11, 12]
        yidx = [3, 5, 1, 4, 3, 4, 1, 3, 3]
        for i in eachindex(xpoints)
            @test  Subzero.find_center_cell_index(
                xpoints[i],
                ypoints[i],
                grid,
            ) == (xidx[i], yidx[i])
        end

        # Test filter_oob_points
        open_bound = Subzero.OpenBoundary(East; grid)
        periodic_bound = Subzero.PeriodicBoundary(East; grid)
        x = [-12, -10, -8, -6, 0, 4, 4, 10, 12, 12]
        y = [5, -6, 4, 10, -10, 8, -8, -6, 4, 10]
        open_open_answers = [false, true, true, false, false, true, true, true, false, false]
        periodic_open_answers = [false, true, true, true, true, true, true, true, false, false]
        open_periodic_answers = [true, true, true, false, false, true, true, true, true, false]
        periodic_periodic_answers = [true, true, true, true, true, true, true, true, true, true]
        # both bounds non-periodic
        for i in eachindex(x)
            @test Subzero.in_bounds(x[i], y[i], grid, open_bound, open_bound) == open_open_answers[i]
            @test Subzero.in_bounds(x[i], y[i], grid, open_bound, periodic_bound) == open_periodic_answers[i]
            @test Subzero.in_bounds(x[i], y[i], grid, periodic_bound, open_bound) == periodic_open_answers[i]
            @test Subzero.in_bounds(x[i], y[i], grid, periodic_bound, periodic_bound) == periodic_periodic_answers[i]
        end

        # Test _ref_find_interp_knots
        # in bounds
        @test _ref_find_interp_knots(
            [4],
            8,  # 8 grid cells
            0:10:80,  # grid lines
            80, # grid dimension is 80m
            2,
            open_bound,
        ) == (0:10:60, 1:7)
        @test _ref_find_interp_knots(
            [4],
            8,  # 8 grid cells
            0:10:80,  # grid lines
            80, # grid dimension is 80m
            2,
            periodic_bound,
        ) == (0:10:60, 1:7)
        # out of bounds to left
        @test _ref_find_interp_knots(
            [0, 1],
            8,  # 8 grid cells
            0:10:80,  # grid lines
            80, # grid dimension is 80m
            2,
            open_bound,
        ) == (0:10:30, 1:4)
        @test _ref_find_interp_knots(
            [0, 1],
            8,  # 8 grid cells
            0:10:80,  # grid lines
            80, # grid dimension is 80m
            2,
            periodic_bound,
        ) == (-40:10:30, [5:8; 1:4])
        # out of bounds to right
        @test _ref_find_interp_knots(
            [8, 9],
            8,  # 8 grid cells
            0:10:80,  # grid lines
            80, # grid dimension is 80m
            1,
            open_bound,
        ) == (50:10:80, 6:9)
        @test _ref_find_interp_knots(
            [8, 9],
            8,  # 8 grid cells
            0:10:80,  # grid lines
            80, # grid dimension is 80m
            1,
            periodic_bound,
        ) == (50:10:100, [6:8; 1:3])
        # buffer out of bounds on both sides
        @test _ref_find_interp_knots(
            1:8,
            8,  # 8 grid cells
            0:10:80,  # grid lines
            80, # grid dimension is 80m
            2,
            open_bound,
        ) == (0:10:80, 1:9)
        @test _ref_find_interp_knots(
            1:8,
            8,  # 8 grid cells
            0:10:80,  # grid lines
            80, # grid dimension is 80m
            2,
            periodic_bound,
        ) == (-30:10:100, [6:8; 1:8; 1:3])
        # floe out of bounds on both sides - would be filtered out for periodic in advance
        @test _ref_find_interp_knots(
            0:9,
            8,  # 8 grid cells
            0:10:80,  # grid lines
            80, # grid dimension is 80m
            2,
            open_bound,
        ) == (0:10:80, 1:9)

        #Test cell_coords
         @test GO.equals(Subzero.center_cell_poly(Float64, 2, 3, grid, periodic_bound, periodic_bound),
            GI.Polygon([[[-9, -2], [-9, 2], [-7, 2], [-7, -2], [-9, -2]]]))
        @test GO.equals(Subzero.center_cell_poly(Float64, 1, 1, grid, open_bound, open_bound),
            GI.Polygon([[[-10, -8], [-10, -6], [-9, -6], [-9, -8], [-10, -8]]]))
        @test GO.equals(Subzero.center_cell_poly(Float64, 11, 6, grid, periodic_bound, periodic_bound),
            GI.Polygon([[[9, 10], [9, 14], [11, 14], [11, 10], [9, 10]]]))
        @test GO.equals(Subzero.center_cell_poly(Float64, 11, 6, grid, open_bound, open_bound),
            GI.Polygon([[[9, 8], [9, 8], [10, 8], [10, 8], [9, 8]]]))
        @test GO.equals(Subzero.center_cell_poly(Float64, 11, 6, grid, open_bound, periodic_bound),
            GI.Polygon([[[9, 8], [9, 8], [11, 8], [11, 8], [9, 8]]]))
        @test GO.equals(Subzero.center_cell_poly(Float64, 11, 6, grid, periodic_bound, open_bound),
            GI.Polygon([[[9, 10], [9, 14], [10, 14], [10, 10], [9, 10]]]))

        # Test aggregate_grid_stress!
        function test_floe_to_grid(
            floeidx,
            xidx,
            yidx,
            τxs,
            τys,
            grid,
            bound1,
            bound2,
            scells,
            settings,
            occupied_cells,
            Δxs,
            Δys,
            sum_τx,
            sum_τy,
            npoints,
        )
            for i in eachindex(xidx)
                _ref_floe_to_grid_info!(
                    floeidx,
                    xidx[i],
                    yidx[i],
                    τxs[i],
                    τys[i],
                    grid,
                    bound1,
                    bound2,
                    scells,
                    settings,
                )
            end

            for i in eachindex(occupied_cells)
                @test grid.floe_locations[occupied_cells[i]].floeidx[end] == floeidx
                @test grid.floe_locations[occupied_cells[i]].Δx[end] == Δxs[i]
                @test grid.floe_locations[occupied_cells[i]].Δy[end] == Δys[i]
                @test scells[occupied_cells[i]].τx[end] == sum_τx[i]
                @test scells[occupied_cells[i]].τy[end] == sum_τy[i]
                @test scells[occupied_cells[i]].npoints[end] == npoints[i]
            end

            empty_check = true
            for cidx in CartesianIndices(scells)
                if !(cidx in occupied_cells)
                    empty_check = empty_check &&
                        isempty(grid.floe_locations[cidx].floeidx) &&
                        isempty(grid.floe_locations[cidx].Δx) &&
                        isempty(grid.floe_locations[cidx].Δy)
                    empty_check = empty_check &&
                        isempty(scells[cidx].τx) &&
                        isempty(scells[cidx].τy) &&
                        isempty(scells[cidx].npoints)
                end
            end
            @test empty_check
        end
        # Open bounds, everything within bounds
        test_floe_to_grid(
            1,
            [7, 7, 6, 6, 7, 7],
            [4, 4, 3, 3, 4, 4],
            ones(Float64, 6),
            2ones(Float64, 6),
            deepcopy(grid),
            open_bound,
            open_bound,
            Subzero.Ocean(; grid, u = 0, v = 0, temp = 0).scells,
            CouplingSettings(two_way_coupling_on = true),
            [CartesianIndex(7, 4), CartesianIndex(6, 3)],
            [0.0, 0.0],
            [0.0, 0.0],
            [-4, -2],
            [-8, -4],
            [4, 2],
        )
        # Periodic bounds, everything within bounds
        test_floe_to_grid(
            2,
            [7, 7, 8, 8, 9, 9],
            [2, 3, 3, 3, 2, 2],
            ones(Float64, 6),
            2ones(Float64, 6),
            deepcopy(grid),
            periodic_bound,
            periodic_bound,
            Subzero.Ocean(; grid, u = 0, v = 0, temp = 0).scells,
            CouplingSettings(two_way_coupling_on = true),
            [
                CartesianIndex(7, 2),
                CartesianIndex(7, 3),
                CartesianIndex(9, 2),
                CartesianIndex(8, 3),
            ],
            [0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0],
            [-1, -1, -2, -2],
            [-2, -2, -4, -4],
            [1, 1, 2, 2],
        )
        # Periodic bounds in NS, floe out of bounds - moved to other side of grid
        test_floe_to_grid(
            3,
            [10, 10, 10, 11, 11, 11, 11],
            [4, 5, 6, 5, 6, 5, 6],
            ones(Float64, 7),
            2ones(Float64, 7),
            deepcopy(grid),
            periodic_bound,
            open_bound,
            Subzero.Ocean(; grid, u = 0, v = 0, temp = 0).scells,
            CouplingSettings(two_way_coupling_on = true),
            [
                CartesianIndex(10, 1),
                CartesianIndex(11, 1),
                CartesianIndex(10, 2),
                CartesianIndex(11, 2),
                CartesianIndex(10, 4),
            ],
            [0.0, 0.0, 0.0, 0.0, 0.0],
            [-16.0, -16.0, -16.0, -16.0, 0.0],
            [-1, -2, -1, -2, -1],
            [-2, -4, -2, -4, -2],
            [1, 2, 1, 2, 1],
        )
        # Periodic bounds in EW, floe out of bounds - moved to other side of grid
        test_floe_to_grid(
            4,
            [11, 11, 12, 12, 11],
            [4, 5, 5, 5, 4],
            ones(Float64, 5),
            2ones(Float64, 5),
            deepcopy(grid),
            open_bound,
            periodic_bound,
            Subzero.Ocean(; grid, u = 0, v = 0, temp = 0).scells,
            CouplingSettings(two_way_coupling_on = true),
            [
                CartesianIndex(1, 4),
                CartesianIndex(1, 5),
                CartesianIndex(2, 5),
            ],
            [-20.0, -20.0, -20.0],
            [0.0, 0.0, 0.0],
            [-2, -1, -2],
            [-4, -2, -4],
            [2, 1, 2],
        )
        # Periodic bounds in both direction, floe out of bounds
        test_floe_to_grid(
            2,
            [0, -1, -1, 1, -1],
            [0, -1, -2, 1, -1],
            -ones(Float64, 5),
            -2ones(Float64, 5),
            deepcopy(grid),
            periodic_bound,
            periodic_bound,
            Subzero.Ocean(; grid, u = 0, v = 0, temp = 0).scells,
            CouplingSettings(two_way_coupling_on = true),
            [
                CartesianIndex(1, 1),
                CartesianIndex(10, 4),
                CartesianIndex(9, 3),
                CartesianIndex(9, 2),
            ],
            [0.0, 20.0, 20.0, 20.0],
            [0.0, 16.0, 16.0, 16.0],
            [1, 1, 2, 1],
            [2, 2, 4, 2],
            [1, 1, 2, 1],
        )
    end
    @testset "OA Forcings" begin
    #     # set up model and floe
        FT = Float64
        grid = Subzero.RegRectilinearGrid(; x0 = -1e5, xf = 1e5, y0 = -1e5, yf = 1e5, Δx = 1e4, Δy = 1e4)
        zonal_ocean = Subzero.Ocean(; grid, u = 1.0, v = 0.0, temp = 0.0)
        zero_atmos = Subzero.Atmos(; grid, u = 0.0, v = 0.0, temp = -20.0)
        domain = Subzero.Domain(;
            north = CollisionBoundary(North; grid),
            south = CollisionBoundary(South; grid),
            east = CollisionBoundary(East; grid),
            west = CollisionBoundary(West; grid),
        )
        floe = Subzero.Floe(
            [[
                [-1.75e4, 5e4],
                [-1.75e4, 7e4],
                [-1.25e4, 7e4], 
                [-1.25e4, 5e4],
                [-1.75e4, 5e4],
            ]],
            0.25,
        )
        area = floe.area
    # Standard Monte Carlo points for below floe - used to compare with MATLAB
        jldopen("inputs/test_mc_points.jld2", "r") do f
            floe.x_subfloe_points = f["X"]
            floe.y_subfloe_points = f["Y"]
        end
        
        modulus = 1.5e3*(sqrt(area) + sqrt(area))
        consts = Constants(E = modulus)
        floe_settings = FloeSettings()

    # stationary floe, uniform zonal ocean flow
        model1 = Model(;
            grid,
            ocean = zonal_ocean,
            atmos = zero_atmos,
            domain,
            floes = StructArray([deepcopy(floe)]),
        )
        _ref_timestep_coupling!(
            model1,
            10,
            consts,
            CouplingSettings(Δd = 2),
            floe_settings,
        )
        @test isapprox(model1.floes[1].fxOA/area, 2.9760, atol = 1e-3)
        @test isapprox(model1.floes[1].fyOA/area, 0.8296, atol = 1e-3)
        @test isapprox(model1.floes[1].trqOA/area, -523.9212, atol = 1e-3)

    # stationary floe, uniform meridional ocean flow
        meridional_ocean = Subzero.Ocean(; grid, u = 0.0, v = 1.0, temp = 0.0)
        model2 = Subzero.Model(;
            grid,
            ocean = meridional_ocean,
            atmos = zero_atmos,
            domain,
            floes = StructArray([deepcopy(floe)]),
        )
        _ref_timestep_coupling!(
            model2,
            10,
            consts,
            CouplingSettings(Δd = 2),
            floe_settings,
        )
        @test isapprox(model2.floes[1].fxOA/area, -0.8296, atol = 1e-3)
        @test isapprox(model2.floes[1].fyOA/area, 2.9760, atol = 1e-3)
        @test isapprox(model2.floes[1].trqOA/area, 239.3141, atol = 1e-3)

    # moving floe, uniform 0 ocean flow
        zero_ocean = Subzero.Ocean(; grid, u = 0.0, v = 0.0, temp = 0.0)
        floe3 = deepcopy(floe)
        floe3.u = 0.25
        floe3.v = 0.1
        model3 = Subzero.Model(;
            grid,
            ocean = zero_ocean,
            atmos = zero_atmos,
            domain,
            floes = StructArray([floe3]),
        )
        _ref_timestep_coupling!(
            model3,
            10,
            consts,
            CouplingSettings(Δd = 2),
            floe_settings,
        )
        @test isapprox(model3.floes[1].fxOA/area, -0.1756, atol = 1e-3)
        @test isapprox(model3.floes[1].fyOA/area, -0.1419, atol = 1e-3)
        @test isapprox(model3.floes[1].trqOA/area, 29.0465, atol = 1e-1)
        
        # stationary floe, diagonal atmos flow
        diagonal_atmos = Subzero.Atmos(; grid, u = -1, v = -0.5, temp = 0.0)
        model4 = Subzero.Model(;
            grid,
            ocean = zero_ocean,
            atmos = diagonal_atmos,
            domain,
            floes = StructArray([deepcopy(floe)]),
        )
        _ref_timestep_coupling!(
            model4,
            10,
            consts,
            CouplingSettings(Δd = 2),
            floe_settings,
        )
        @test isapprox(model4.floes[1].fxOA/area, -0.0013, atol = 1e-3)
        @test isapprox(model4.floes[1].fyOA/area, -6.7082e-4, atol = 1e-3)
        @test isapprox(model4.floes[1].trqOA/area, 0.2276, atol = 1e-3)

        # non-uniform ocean flow, zero atmos, stationary floe
        xgrid, ygrid = Subzero.grids_from_lines(
            grid.x0:grid.Δx:grid.xf,
            grid.y0:grid.Δy:grid.yf,
        )
        psi_ocn = 0.5e4*(sin.(4*(π/4e5).*xgrid) .* sin.(4*(π/4e5).*ygrid))
        non_unif_uocn = zeros(size(xgrid))
        non_unif_uocn[2:end, :] = -1e-4*(psi_ocn[2:end, :] .- psi_ocn[1:end-1, :])
        non_unif_vocn = zeros(size(ygrid))
        non_unif_vocn[:, 2:end] = 1e-4*(psi_ocn[:, 2:end] .- psi_ocn[:, 1:end-1])
        non_unif_ocean = Subzero.Ocean(;
            u = non_unif_uocn',
            v = non_unif_vocn',
            temp = zeros(size(xgrid)),
        )
        model5 = Subzero.Model(;
            grid,
            ocean = non_unif_ocean,
            atmos = zero_atmos,
            domain,
            floes = StructArray([deepcopy(floe)]),
        )
        _ref_timestep_coupling!(
            model5,
            10,
            consts,
            CouplingSettings(),
            floe_settings,
        )
        @test isapprox(model5.floes[1].fxOA/area, -0.0182, atol = 1e-3)
        @test isapprox(model5.floes[1].fyOA/area, 0.0392, atol = 1e-3)
        @test isapprox(model5.floes[1].trqOA/area, 23.6399, atol = 1e-3)


        # moving floe, non-uniform ocean, non-uniform atmos
        non_unif_atmos = Subzero.Atmos(;
            u = non_unif_uocn',
            v = non_unif_vocn',
            temp = zeros(size(xgrid)),
        )
        floe6 = deepcopy(floe)
        floe6.u = 0.5
        floe6.v = -0.5
        model6 = Subzero.Model(;
            grid,
            ocean = non_unif_ocean,
            atmos = non_unif_atmos,
            domain,
            floes = StructArray([floe6]),
        )
        _ref_timestep_coupling!(
            model6,
            10,
            consts,
            CouplingSettings(),
            floe_settings,
        )
        @test isapprox(model6.floes[1].fxOA/area, -1.6300, atol = 1e-3)
        @test isapprox(model6.floes[1].fyOA/area, 1.1240, atol = 1e-3)
        @test isapprox(model6.floes[1].trqOA/area, 523.2361, atol = 2e-1)
    end

    @testset "Sub-floe points: $backend, $FT, NS=$ns, EW=$ew" for backend in test_backends(),
            FT in (Float64, Float32), ns in (OpenBoundary, PeriodicBoundary), ew in (OpenBoundary, PeriodicBoundary)
        model = _coupling_test_model(FT, ns, ew)
        dm = Subzero.adapt(backend, Subzero.DeviceModel(model))
        fwf = Subzero.FixedWidthFloes(model.floes)

        nfloes, maxp = fwf.n_floes, size(fwf.x_subfloe_points, 2)
        cart = Subzero.adapt(backend, zeros(FT, nfloes, maxp, 2))
        gidx = Subzero.adapt(backend, zeros(Int, nfloes, maxp, 2))
        npts = Subzero.adapt(backend, zeros(Int, nfloes))
        Subzero.launch_per_floe!(_subfloe_values_test!, backend, Subzero.adapt(backend, fwf),
            dm.grid, dm.domain, cart, gidx, npts)
        Subzero.KernelAbstractions.synchronize(backend)
        cart, gidx, npts = (Subzero.adapt(Array, a) for a in (cart, gidx, npts))

        cart_cpu, gidx_cpu, npts_cpu = _ref_subfloe_points(model, FT, maxp)

        # Bit for bit with Float64 on the CPU. On GPU backends (and JLBackend), allow round-off.
        exact = FT == Float64 && backend isa Subzero.KernelAbstractions.CPU
        tol_r = exact ? 1eps(FT) : 3eps(FT) #apparently, running the CI on windows gives a difference in the last digit. 
        tol_a = exact ? 0 : 2eps(FT) * maximum(abs, cart_cpu)

        @test npts == npts_cpu
        @test gidx == gidx_cpu
        @test all_approx(cart, cart_cpu; atol = tol_a, rtol = tol_r)
    end


    @testset "Interpolation at reference sub-floe points: $backend, $FT, NS=$ns, EW=$ew" for backend in test_backends(),
            FT in (Float64, Float32), ns in (OpenBoundary, PeriodicBoundary), ew in (OpenBoundary, PeriodicBoundary)
        model = _coupling_test_model(FT, ns, ew)
        dm = Subzero.adapt(backend, Subzero.DeviceModel(model))
        fwf = Subzero.FixedWidthFloes(model.floes)

        nfloes, maxp = fwf.n_floes, size(fwf.x_subfloe_points, 2)
        cart_cpu, gidx_cpu, npts_cpu = _ref_subfloe_points(model, FT, maxp)

        # The kernel interpolates at the reference points
        cart, gidx, npts = (Subzero.adapt(backend, a) for a in (cart_cpu, gidx_cpu, npts_cpu))
        vals = Subzero.adapt(backend, zeros(FT, nfloes, maxp, 5))
        Subzero.launch_per_floe!(_interpolate_test!, backend, Subzero.adapt(backend, fwf),
            dm.grid, dm.domain, dm.atmos, dm.ocean, cart, gidx, npts, vals)
        Subzero.KernelAbstractions.synchronize(backend)
        vals = Subzero.adapt(Array, vals)

        # Interpolations.jl at the same points
        vals_cpu = zeros(FT, nfloes, maxp, 5)
        for i in 1:nfloes
            n = npts_cpu[i]
            n == 0 && continue
            interps = _ref_mc_interpolation(n, view(gidx_cpu, i, :, :), model.grid, model.domain,
                                            model.atmos, model.ocean, CouplingSettings())
            for j in 1:n, (c, itp) in enumerate(interps)
                vals_cpu[i, j, c] = itp(cart_cpu[i, j, 1], cart_cpu[i, j, 2])
            end
        end

        # Bit for bit with Float64 on the CPU, where the new interpolation must match
        # Interpolations.jl exactly. On GPU backends (and JLBackend), allow round-off.
        exact = FT == Float64 && backend isa Subzero.KernelAbstractions.CPU
        tol_r = exact ? 0 : 10eps(FT)
        tol_a = exact ? 0 : 2eps(FT) * maximum(abs, vals_cpu)
        @test all_approx(vals, vals_cpu; atol = tol_a, rtol = tol_r)
    end

    @testset "Atmosphere and ocean forcing in one-way-coupling: $backend, $FT, NS=$ns, EW=$ew" for backend in test_backends(),
            FT in (Float64, Float32), ns in (OpenBoundary, PeriodicBoundary), ew in (OpenBoundary, PeriodicBoundary)
        model = _coupling_test_model(FT, ns, ew)
        dm = Subzero.adapt(backend, Subzero.DeviceModel(model))
        fwf = Subzero.FixedWidthFloes(model.floes)

        nfloes, maxp = fwf.n_floes, size(fwf.x_subfloe_points, 2)
        cart_cpu, gidx_cpu, npts_cpu = _ref_subfloe_points(model, FT, maxp)
        cart, gidx, npts = (Subzero.adapt(backend, a) for a in (cart_cpu, gidx_cpu, npts_cpu))
        atm_vals = Subzero.adapt(backend, zeros(FT, nfloes, maxp, 2))
        ocean_vals = Subzero.adapt(backend, zeros(FT, nfloes, maxp, 5))
        sim_const = Subzero.Constants()

        Subzero.launch_per_floe!(_atmosphere_forcing, backend, Subzero.adapt(backend, fwf),
            dm.grid, dm.domain, dm.atmos, cart, gidx, npts, atm_vals, sim_const)
        Subzero.KernelAbstractions.synchronize(backend)
        Subzero.launch_per_floe!(_ocean_forcing, backend, Subzero.adapt(backend, fwf),
            dm.grid, dm.domain, dm.ocean, cart, gidx, npts, ocean_vals, sim_const)
        Subzero.KernelAbstractions.synchronize(backend)
        atm_vals, ocean_vals = (Subzero.adapt(Array, a) for a in (atm_vals, ocean_vals))

        atm_cpu   = zeros(FT, nfloes, maxp, 2)   # τx_atm, τy_atm
        ocean_cpu = zeros(FT, nfloes, maxp, 5)   # τx_ocn, τy_ocn, τx_p∇, τy_p∇, hflx_factor
        for i in 1:nfloes
            n = npts_cpu[i]
            n == 0 && continue
            uatm_int, vatm_int, uocn_int, vocn_int, hflx_int = _ref_mc_interpolation(n,
                view(gidx_cpu, i, :, :), model.grid, model.domain, model.atmos, model.ocean,
                CouplingSettings())
            for j in 1:n
                x, y = cart_cpu[i, j, 1], cart_cpu[i, j, 2]
                xcentered = x - model.floes.centroid[i][1]
                ycentered = y - model.floes.centroid[i][2]
                θ = atan(ycentered, xcentered)
                rad = sqrt(xcentered^2 + ycentered^2)
                upoint = model.floes.u[i] - model.floes.ξ[i] * rad * sin(θ)
                vpoint = model.floes.v[i] + model.floes.ξ[i] * rad * cos(θ)
                # Stress at monte carlo point from ocean and atmosphere
                atm_cpu[i, j, 1], atm_cpu[i, j, 2] = _ref_calc_atmosphere_forcing(
                    x, 
                    y,
                    upoint,
                    vpoint,
                    uatm_int,
                    vatm_int,
                    sim_const,
                )
                ocean_cpu[i, j, 1], ocean_cpu[i, j, 2], ocean_cpu[i, j, 3],
                ocean_cpu[i, j, 4], ocean_cpu[i, j, 5] =  _ref_calc_ocean_forcing!(
                    x, 
                    y,
                    upoint,
                    vpoint,
                    uocn_int,
                    vocn_int,
                    hflx_int,
                    model.floes.mass[i]/model.floes.area[i],
                    sim_const,
                )
            end
        end

        stricter = FT == Float64 && backend isa Subzero.KernelAbstractions.CPU
        tol_r = stricter ? 3.0eps(FT) : 10eps(FT)
        
        for (vals, ref) in ((atm_vals, atm_cpu), (ocean_vals, ocean_cpu)), c in axes(ref, 3)
            v, r = view(vals, :, :, c), view(ref, :, :, c)
            tol_a = stricter ? 0 : 2eps(FT) * maximum(abs, r)
            @test all_approx(v, r; atol = tol_a, rtol = tol_r)
        end
    end

    @testset "One way coupling on the host: NS=$ns, EW=$ew" for
            ns in (OpenBoundary, PeriodicBoundary), ew in (OpenBoundary, PeriodicBoundary)
        FT = Float64
        model = _coupling_test_model(FT, ns, ew)
        consts = Subzero.Constants(FT)
        settings = CouplingSettings()

        # Port: the per-floe function in a plain loop, no backend and no kernel
        fwf = Subzero.FixedWidthFloes(model.floes)
        dm = Subzero.DeviceModel(model)
        cart_vals = zeros(FT, size(fwf.x_subfloe_points)..., 2)
        grid_idx = zeros(Int, size(fwf.x_subfloe_points)..., 2)
        for i in 1:fwf.n_floes
            Subzero.one_way_coupling(fwf, i, dm.grid, dm.atmos, dm.ocean, dm.domain,
                                settings, consts, cart_vals, grid_idx)
        end

        # Reference: the original CPU code
        _ref_calc_one_way_coupling!(model.floes, model.grid, model.atmos, model.ocean, model.domain,
                                    settings, consts)

        # Identical, bit for bit
        in_use = 1:fwf.n_floes
        @test fwf.fxOA[in_use] == model.floes.fxOA
        @test fwf.fyOA[in_use] == model.floes.fyOA
        @test fwf.trqOA[in_use] == model.floes.trqOA
        @test fwf.hflx_factor[in_use] == model.floes.hflx_factor
        @test fwf.status[in_use] == Int32.(getfield.(model.floes.status, :tag))
    end

    @testset "One way coupling on GPU: $backend, $FT, NS=$ns, EW=$ew" for backend in test_backends(),
            FT in (Float64, Float32), ns in (OpenBoundary, PeriodicBoundary), ew in (OpenBoundary, PeriodicBoundary)

        model = _coupling_test_model(FT, ns, ew)
        dm = Subzero.adapt(backend, Subzero.DeviceModel(model))
        fwf = Subzero.FixedWidthFloes(model.floes)
        dev_floes = Subzero.adapt(backend, fwf)

        nfloes = fwf.n_floes

        Subzero.calc_one_way_coupling!(
            dev_floes,
            dm.grid,
            dm.atmos,
            dm.ocean,
            dm.domain,
            CouplingSettings(),
            Subzero.Constants(FT),
            backend
        )
        Subzero.KernelAbstractions.synchronize(backend)
        gpu_floes = Subzero.adapt(Array, dev_floes)

        _ref_calc_one_way_coupling!(
            model.floes,
            model.grid,
            model.atmos,
            model.ocean, 
            model.domain, 
            CouplingSettings(),
            Subzero.Constants(FT),
        )

        stricter = FT == Float64 && backend isa Subzero.KernelAbstractions.CPU
        tol_r = stricter ? 4.0eps(FT) : 10eps(FT)

        # Only the first nfloes rows are floes in use; the rest is spare capacity
        in_use = 1:nfloes
        for (port, ref) in ((gpu_floes.fxOA, model.floes.fxOA), (gpu_floes.fyOA, model.floes.fyOA),
                            (gpu_floes.trqOA, model.floes.trqOA), (gpu_floes.hflx_factor, model.floes.hflx_factor))
            tol_a = stricter ? 0 : 2eps(FT) * maximum(abs, ref)
            @test all_approx(port[in_use], ref; atol = tol_a, rtol = tol_r)
        end
    end
end

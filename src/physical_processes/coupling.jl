# Functions needed for coupling between floes, ocean, and atmosphere

#=
Find the index of given point's cartesian value (in either the x or y direction)
within the simulation grid. 
=#
grid_cell_index(p, Δg, g0) = floor(Int, (p - g0)/Δg) + 1

#=
Find index of the grid cell of the given RegRectilinearGrid that the given
x-coordinate and y-coordinate falls within.
Method depends on grid being a regular rectilinear grid.
Inputs:
    xp      <AbstractFloat> x-coordinates of point
    yp      <AbstractFloat> y-coordinate of point
    grid    <RegRectilinearGrid> simulation grid
Outputs:
    xidx    <AbstractFloat> x-index of grid cell x-point is within - this is the
                column
    yidx    <AbstractFloat> y-index of grid cell y-point is within - this is the
                row
Note:
    Points can be outside of the grid, so index can be less than 1 or greater
    than the number of grid cells
=#
function find_grid_cell_index(xp, yp, grid::RegRectilinearGrid)
    xidx = floor(Int, (xp - grid.x0) / grid.Δx) + 1
    yidx = floor(Int, (yp - grid.y0) / grid.Δy) + 1
    return xidx, yidx
end


#=
Find index of the cell centered on grid lines of the given RegRectilinearGrid
that the given x-coordinate and y-coordinate falls within.
This cell is centered around the grid lines, so it is a shifted grid cell
by half a cell. Method depends on grid being a regular rectilinear grid.
Inputs:
    xp      <AbstractFloat> x-coordinates of point
    yp      <AbstractFloat> y-coordinate of point
    grid    <RegRectilinearGrid> simulation grid
Outputs:
    xidx    <AbstractFloat> x-index of grid cell (centered on grid lines) x-point
                is within - this is the column
    yidx    <AbstractFloat> y-index of grid cell (centered on grid lines) y-point
                is within - this is the row
Note:
    Points can be outside of the grid, so index can be less than 1 or greater
    than the number of grid lines in a given direction.
=#
function find_center_cell_index(
    xp,
    yp,
    grid::Union{RegRectilinearGrid{FT}, DeviceRegRectilinearGrid{FT}},
) where FT
    # FT(0.5), not 0.5: a Float64 literal would turn Float32 maths into Float64
    xidx = floor(Int, (xp - grid.x0)/(grid.Δx) + FT(0.5)) + 1
    yidx = floor(Int, (yp - grid.y0)/(grid.Δy) + FT(0.5)) + 1
    return xidx, yidx
end

#=
With all non-periodic boundaries, points outside of the grid in both the x and y
are defined to be out of bounds since these points can't be interpolated as we
don't have any information on the ocean outside of the grid.

Returns a Boolean that is true if both xr and yr are within domain boundaries 
and false otherwise.
=#
function in_bounds(
    xr,
    yr,
    grid,
    ::NonPeriodicBoundary,
    ::NonPeriodicBoundary,
)
    return (grid.x0 <= xr <= grid.xf) && 
        (grid.y0 <= yr <= grid.yf)
end

#=
With the north/south non-periodic boundaries, points outside of the grid in the
y-direction are defined to be out of bounds since these points can't be
interpolated as we don't have any information on the ocean outside of the grid.
Returns a Boolean that is true if yr is within domain boundaries, and false otherwise.
=#
function in_bounds(
    xr,
    yr,
    grid,
    ::NonPeriodicBoundary,
    ::PeriodicBoundary,
)
    return grid.y0 <= yr <= grid.yf
end

#=
With the east/west non-periodic boundaries, points outside of the grid in the
x-direction are defined to be out of bounds since these points can't be
interpolated as we don't have any information on the ocean outside of the grid.
Returns a Boolean that is true if xr is within domain boundaries, and false otherwise.
=#
function in_bounds(
    xr,
    yr,
    grid,
    ::PeriodicBoundary,
    ::NonPeriodicBoundary,
)
    return grid.x0 <= xr <= grid.xf
end

#=
With all periodic boundaries, all points are considered to be in-bounds.
Returns a Boolean that is true regardless of point values.
=#
function in_bounds(
    xr,
    yr,
    grid,
    ::PeriodicBoundary,
    ::PeriodicBoundary,
)
    return true
end

#-------------- Interpolation of Ocean and Atmosphere --------------#

#=
Linear interpolation of the ocean and atmosphere fields between grid lines, with the
arithmetic of Interpolations.jl's `linear_interpolation`, so that the results round the same:
- If a boundary is periodic, the interpolation is "gridded" on both axes: the cell is the one
  with knot(k) < x <= knot(k + 1), and the weight is (x - knot(k)) / (knot(k + 1) - knot(k)).
- If all boundaries are open, it's a "scaled B-spline" on a window of lines m:M around the
  floe's points (Δd lines more on each side, plus one), and the weight depends on where the
  window starts.
Each `axis_stencil` returns the indices of the two field values to combine and the weight of
the second.
=#

# Grid line k (any k) on an axis, as the interpolation uses it
grid_line(l::GridLines, k, N, ::NonPeriodicBoundary) = l.lines[k]
function grid_line(l::GridLines, k, N, ::PeriodicBoundary)
    k < 1 && return l.below[k + N]
    k > N && return l.above[k - N]
    return l.lines[k]
end
# The index in the field of grid line k
field_index(k, N, ::NonPeriodicBoundary) = k
field_index(k, N, ::PeriodicBoundary) = mod1(k, N)

# Gridded: x is in the cell with grid_line(k) < x <= grid_line(k + 1)
function axis_stencil(x, l::GridLines, x0, Δx, N, b)
    k = floor(Int, (x - x0) / Δx) + 1  # a first guess, corrected by the loops
    while (b isa PeriodicBoundary || k > 1) && grid_line(l, k, N, b) >= x
        k -= 1
    end
    while grid_line(l, k + 1, N, b) < x
        k += 1
    end
    lo, hi = grid_line(l, k, N, b), grid_line(l, k + 1, N, b)
    return field_index(k, N, b), field_index(k + 1, N, b), (x - lo) / (hi - lo)
end

# Scaled B-spline, on the window of lines m:M
function axis_stencil(x, l::GridLines{FT}, m, M) where FT
    n = M - m + 1
    s = (x - l.window_start[m]) / l.step + one(FT)
    s = clamp(s, one(FT), FT(n))
    f = floor(s)
    f = ifelse(s == n, f - one(FT), f)
    fi = unsafe_trunc(Int, f)
    return m + fi - 1, m + fi, s - f
end

# The stencils on both axes: B-splines if all boundaries are open, gridded otherwise
axis_stencils(x, y, grid, win, ::NonPeriodicBoundary, ::NonPeriodicBoundary) =
    (axis_stencil(x, grid.xlines, win[1], win[2])...,
        axis_stencil(y, grid.ylines, win[3], win[4])...)
axis_stencils(x, y, grid, win, east, north) =
    (axis_stencil(x, grid.xlines, grid.x0, grid.Δx, grid.Nx, east)...,
        axis_stencil(y, grid.ylines, grid.y0, grid.Δy, grid.Ny, north)...)

#= The window of grid lines (mx, Mx, my, My) that the interpolation uses for floe i if all
boundaries are open: the lines around the cells of its first `npoints` points in `grid_idx`,
with Δd more lines on each side, plus one. =#
function interp_window(grid_idx, i, npoints, grid, Δd)
    xmin, xmax = grid_idx[i, 1, 1], grid_idx[i, 1, 1]
    ymin, ymax = grid_idx[i, 1, 2], grid_idx[i, 1, 2]
    for j in 2:npoints
        xmin, xmax = min(xmin, grid_idx[i, j, 1]), max(xmax, grid_idx[i, j, 1])
        ymin, ymax = min(ymin, grid_idx[i, j, 2]), max(ymax, grid_idx[i, j, 2])
    end
    return (max(1, xmin - Δd - 1), min(grid.Nx + 1, xmax + Δd + 1),
        max(1, ymin - Δd - 1), min(grid.Ny + 1, ymax + Δd + 1))
end

# Compute the value of one or more fields at a point (x, y) using a bilinear interpolation
# Inputs:
# - x, y = point coordinates
# - grid = model's grid on the device
# - domain = model's domain on the device
# - win = the floe's window of grid lines, (mx, Mx, my, My), used if all boundaries are open
# - fields = a tuple of matrices such as (atmos.u, atmos.v)
# Returns: 
# - a tuple of numbers, one per matrix, in the same order as fields.
function interpolate_fields(x, y, grid, domain, win, fields::Tuple)
    i1, i2, tx, j1, j2, ty = axis_stencils(x, y, grid, win, domain.east, domain.north)
    return map(fields) do f
        tx * (ty * f[i2, j2] + (1 - ty) * f[i2, j1]) +
            (1 - tx) * (ty * f[i1, j2] + (1 - ty) * f[i1, j1])
    end
end

# Compute the stress (force per unit area) applied by the wind to the floe at one point.
# Inputs:
# - x,y = point coordinates
# - upoint, vpoint = floe's velocity at this point in x and y, including it's rotation
# - atmos = atmosphere on the device
# - grid, domain on the device
# - constants for air density and ice-atmosphere drag coefficient
# Returns:
# - stress on the floe point on x and y
function atmosphere_forcing(x, y, upoint, vpoint, atmos, grid, domain, win, c)
    uatm, vatm = interpolate_fields(x, y, grid, domain, win, (atmos.u, atmos.v))
    Δu_AI = uatm - upoint
    Δv_AI = vatm - vpoint
    norm = sqrt(Δu_AI^2 + Δv_AI^2)
    τx_atm = c.ρa * c.Cd_ia * norm * Δu_AI
    τy_atm = c.ρa * c.Cd_ia * norm * Δv_AI
    return τx_atm, τy_atm
end

# Compute ocean's stress and read the heat flux on a floe point
# Input:
# - x, y = point coordinates
# - upoint, vpoint = floe's velocity at this point in x and y, including it's rotation
# - ocean = ocean on the device
# - ma_ratio = floe mass divided by its area
# - grid, domain on the device
# - constants for ocean density and ice-ocean drag coefficient, ocean turning angle, and coriolis frequency
# Returns:
# - drag stress from the ocean along x and y
# - the pressure gradient stress
# - heat flux at the floe point
function ocean_forcing(x, y, upoint, vpoint, ocean, ma_ratio, grid, domain, win, c)
    uocn, vocn, hflx_factor = interpolate_fields(x, y, grid, domain, win,
                                                 (ocean.u, ocean.v, ocean.hflx_factor))
    Δu_OI = uocn - upoint
    Δv_OI = vocn - vpoint
    norm = sqrt(Δu_OI^2 + Δv_OI^2)
    τx_ocn = c.ρo * c.Cd_io * norm * (cos(c.turnθ) * Δu_OI - sin(c.turnθ) * Δv_OI)
    τy_ocn = c.ρo * c.Cd_io * norm * (sin(c.turnθ) * Δu_OI + cos(c.turnθ) * Δv_OI)
    τx_pressure∇ = -ma_ratio * c.f * vocn
    τy_pressure∇ = ma_ratio * c.f * uocn
    return τx_ocn, τy_ocn, τx_pressure∇, τy_pressure∇, hflx_factor
end

#-------------- Effects of Ice and Atmosphere on Ocean --------------#
#=
    check_cell_bounds(..., ::PeriodicBoundary, ::PeriodicBoundary)

Return cell bounding values as is given the domain is doubley periodic and thus
the cell can extend beyond the grid as it will simply wrap back around into grid
through opposite periodic boundary.
=#
function check_cell_bounds(
    xmin,
    xmax,
    ymin,
    ymax,
    grid,
    ::PeriodicBoundary,
    ::PeriodicBoundary,
)
    return xmin, xmax, ymin, ymax
end

#=
    check_cell_bounds(..., ::NonPeriodicBoundary, ::PeriodicBoundary)

Trim cell bound in the north-south direction if it exends past grid due to
non-periodic boundary pair. 
=#
function check_cell_bounds(
    xmin,
    xmax,
    ymin,
    ymax,
    grid,
    ::NonPeriodicBoundary,
    ::PeriodicBoundary,
)
    ymin = ymin < grid.y0 ?
        grid.y0 :
        (ymin > grid.yf ? grid.yf : ymin)

    ymax = ymax > grid.yf ?
        grid.yf :
        (ymax < grid.y0 ? grid.y0 : ymax)
    return xmin, xmax, ymin, ymax
end

#=
    check_cell_bounds(..., ::PeriodicBoundary, ::NonPeriodicBoundary)

Trim cell bound in the east-west direction if it exends past grid due to
non-periodic boundary pair.
=#
function check_cell_bounds(
    xmin,
    xmax,
    ymin,
    ymax,
    grid,
    ::PeriodicBoundary,
    ::NonPeriodicBoundary,
)
    xmin = xmin < grid.x0 ?
        grid.x0 :
        (xmin > grid.xf ? grid.xf : xmin)

    xmax = xmax > grid.xf ?
        grid.xf :
        (xmax < grid.x0 ? grid.x0 : xmax) 
    return xmin, xmax, ymin, ymax
end

#=
    check_cell_bounds(..., ::NonPeriodicBoundary, ::NonPeriodicBoundary)

Trim cell bounds in the east-west and north-south direction if they exend past
grid due to non-periodic boundary pairs. 
=#
function check_cell_bounds(
    xmin,
    xmax,
    ymin,
    ymax,
    grid,
    ::NonPeriodicBoundary,
    ::NonPeriodicBoundary,
)
    xmin = xmin < grid.x0 ?
        grid.x0 :
        (xmin > grid.xf ? grid.xf : xmin)

    xmax = xmax > grid.xf ?
        grid.xf :
        (xmax < grid.x0 ? grid.x0 : xmax)

    ymin = ymin < grid.y0 ?
        grid.y0 :
        (ymin > grid.yf ? grid.yf : ymin)

    ymax = ymax > grid.yf ?
        grid.yf :
        (ymax < grid.y0 ? grid.y0 : ymax)
    return xmin, xmax, ymin, ymax
end

#=
    center_cell_poly(...)

Find the coordinates of a given grid cell, centered on a grid line with row yidx
and column xidx. This is offset from the cells within the regular rectilinear
grid by half of a grid cell. Create a polygon that is the shape of this cell.
Inputs:
    xidx        <Int> x index of grid line within list of gridlines (cell column)
    yidx        <Int> y index of grid line within list of gridlines (cell row)
    grid        <RegRectilinearGrid> model's grid 
    ns_bound    <AbstractBoundary> type of either north or south boundary - for
                    checking if periodic
    ew_bound    <AbstractBoundary> type of either east or west boundary - for
                    checking if perioidic

Note that cell bounds will be adjusted depending on if the bounds are
periodic. Cells cannot extend outside of non-periodic boundaries and thus
will be trimmed at boundaries. Therefore, if indices place cell completely
outside of grid, could return a line at the edge of the boundary. 
=#
function center_cell_poly(
    ::Type{FT},
    xidx::Int,
    yidx::Int,
    grid::RegRectilinearGrid,
    ns_bound,
    ew_bound,
) where FT
    xmin = (xidx - 1.5) * grid.Δx + grid.x0
    xmax = xmin + grid.Δx
    ymin = (yidx - 1.5) * grid.Δy + grid.y0
    ymax = ymin + grid.Δy
    #= Check if cell extends beyond boundaries and if non-periodic, trim cell to
    fit within grid. =#
    xmin, xmax, ymin, ymax = check_cell_bounds(
        xmin,
        xmax,
        ymin,
        ymax,
        grid,
        ns_bound,
        ew_bound,
    )
    return _make_bounding_box_polygon(FT, xmin, xmax, ymin, ymax)
end

# Return index as is given non-periodic boundary pair in either x or y direction.
function shift_cell_idx(idx, nlines, ::NonPeriodicBoundary)
    return idx
end

#=
If index is greater than or equal to the grid lines, shift index to equivalent
grid line on opposite side of grid due to periodic boundary. Similarly if given
index is less than 1, shift index to equivalent grid line on opposite side of
grid due to periodic boundary.
For example, the last grid index, nlines, is equivalent to the 1st grid line.
The nlines+1 grid line is equivalent to the 2nd grid line.
=#
function shift_cell_idx(idx, nlines, ::PeriodicBoundary)
    ncells = nlines - 1
    return idx < 1 ? (idx + ncells) : ncells < idx ? (idx - ncells) : idx
end

#-------------- Ocean and Atmosphere on Ice --------------#
"""
    floe_to_grid_info!(...)

Add force from the ice on ocean to ocean force fields (fx & fy) for each grid
cell and update ocean sea ice area fraction (si_area), representing total area
of sea ice in a given cell. Function is called for each sub-floe point.

## _Positional arguments_
- `floeidx::Int`: index of floe within model's floe array
- `xidx::Int`: grid x index that floe's point is within for grid centered on grid lines
- `yidx::Int`: grid column that floe's point is within for grid centered on grid lines
- `τx_ocn::AbstractFloat`: x-stress caused by ocean on point
- `τy_ocn::AbstractFloat`: y-stress caused by ocean on point
- $GRID_DEF
- $DOMAIN_DEF
- `cell_floes::Matrix{CellFloes}`: matrix of `CellFloes`, one for each grid cell
- `ocean::Ocean`: model's ocean
- `coupling_settings::CouplingSettings`: simulation's coupling settings

## _Returns_
- None. Updates `cell_floes` and `scells`.
"""
function floe_to_grid_info!(
    floeidx,
    xidx,
    yidx,
    τx_ocn::FT,
    τy_ocn::FT,
    grid,
    ns_bound,
    ew_bound,
    ocean,
) where {FT}
    # Determine grid cell point is in and if floe is shifted by periodic bounds
    cx = shift_cell_idx(xidx, grid.Nx + 1, ew_bound)
    cy = shift_cell_idx(yidx, grid.Ny + 1, ns_bound)
    n = grid.floe_loc_n_cells[floeidx]
    for k in 1:n                                   # search floe i's own cells
        if grid.floe_loc_cell_x[floeidx, k] == cx && grid.floe_loc_cell_y[floeidx, k] == cy
            ocean.scells_τx[floeidx, k] -= τx_ocn
            ocean.scells_τy[floeidx, k] -= τy_ocn
            ocean.scells_npoints[floeidx, k] += 1
            return
        end
    end
    n += 1                                         # new cell for this floe
    grid.floe_loc_n_cells[floeidx] = n
    grid.floe_loc_cell_x[floeidx, n] = cx
    grid.floe_loc_cell_y[floeidx, n] = cy
    grid.floe_loc_Δx[floeidx, n] = (cx - xidx) * grid.Δx
    grid.floe_loc_Δy[floeidx, n] = (cy - yidx) * grid.Δy
    ocean.scells_τx[floeidx, n] = -τx_ocn
    ocean.scells_τy[floeidx, n] = -τy_ocn
    ocean.scells_npoints[floeidx, n] = 1
    return
end



#=
GPU version:
Calculates subfloe point's cartesian coordinates and index within the grid and 
records them in pre-allocated input arrays, cart_vals and grid_idx. Returns
the index of the last element in cart_vals and grid_idx that corresponds to
elements from given floe.
=#
function calc_subfloe_values!(
    floes::FixedWidthFloes,
    i,
    grid,
    domain,
    cart_vals,
    grid_idx,
)
    # Translate/rotate monte carlo points to floe location/orientation
    α = floes.α[i]
    j = 0 # index in output array
    for k in 1:floes.subfloe_points[i]  # index of monte carlo points
        px = cos(α)*floes.x_subfloe_points[i,k] -
            sin(α)*floes.y_subfloe_points[i,k]  # at origin
        py = sin(α)*floes.x_subfloe_points[i,k] +
            cos(α)*floes.y_subfloe_points[i,k]  # at origin
        x = px + floes.centroid[i,1]  # at centroid
        y = py + floes.centroid[i,2]  # at centroid

        # If point is in bounds, continue to find rest of values
        if in_bounds(x, y, grid, domain.north, domain.east)
            j += 1  # if added to outputs, move to next index in output array
            cart_vals[i, j, 1] = x
            cart_vals[i, j, 2] = y
            grid_idx[i, j, 1], grid_idx[i, j, 2] = find_center_cell_index(
                cart_vals[i, j, 1],
                cart_vals[i, j, 2],
                grid,
            )
        end
    end
    return j # number of point-per-floe inside booundaries
end





function one_way_coupling(
    floes::FixedWidthFloes{FT},
    i, 
    grid, 
    atmos,
    ocean,
    domain,
    coupling_settings,
    consts,
    cart_vals,
    grid_idx,
) where {FT}

    npoints = calc_subfloe_values!(
        floes,
        i,
        grid,
        domain,
        cart_vals,
        grid_idx,
    )
    if npoints == 0
        floes.status[i] = Int32(remove)
    else
        win = interp_window(grid_idx, i, npoints, grid, coupling_settings.Δd)
        # Add coriolis stress to total stress - same for every point
        xcoriolis = (floes.mass[i]/floes.area[i]) * consts.f * floes.v[i]
        ycoriolis = (floes.mass[i]/floes.area[i]) * consts.f * floes.u[i]
        tot_τx = npoints * xcoriolis
        tot_τy = -npoints * ycoriolis
        tot_τtrq = FT(0)
        tot_hflx_factor = FT(0)
        # Determine total stress per-monte carlo point
        for j in 1:npoints
            # Monte carlo point properties
            xcentered = cart_vals[i, j, 1] - floes.centroid[i, 1]
            ycentered = cart_vals[i, j, 2] - floes.centroid[i, 2]
            θ = atan(ycentered, xcentered)
            rad = sqrt(xcentered^2 + ycentered^2)
            upoint = floes.u[i] - floes.ξ[i] * rad * sin(θ)
            vpoint = floes.v[i] + floes.ξ[i] * rad * cos(θ)
            # Stress at monte carlo point from ocean and atmosphere
            τx_atm, τy_atm = atmosphere_forcing(
                cart_vals[i, j, 1],
                cart_vals[i, j, 2],
                upoint,
                vpoint,
                atmos,
                grid,
                domain,
                win,
                consts
            )
            τx_ocn, τy_ocn, τx_p∇, τy_p∇, hflx_factor = ocean_forcing(
                cart_vals[i, j, 1],
                cart_vals[i, j, 2],
                upoint,
                vpoint,
                ocean,
                floes.mass[i]/floes.area[i],
                grid,
                domain,
                win,
                consts,
            )
            τx = τx_atm + τx_p∇ + τx_ocn
            τy = τy_atm + τy_p∇ + τy_ocn
            # Torque at monte carlo point
            τtrq = (-τx * sin(θ) + τy * cos(θ)) * rad
            # Add values to total stresses
            tot_τx += τx
            tot_τy += τy
            tot_τtrq += τtrq
            tot_hflx_factor += hflx_factor
            # Save floe info onto the grid
            if coupling_settings.two_way_coupling_on 
                throw(ArgumentError("Two-way coupling is not yet implemented"))
                floe_to_grid_info!(
                    i,
                    grid_idx[i, j, 1],
                    grid_idx[i, j, 2],
                    τx_ocn,
                    τy_ocn,
                    grid,
                    domain.north,
                    domain.east,
                    ocean,
                )
            end
        end
        # Average forces on ice floe
        floes.fxOA[i] = tot_τx/npoints * floes.area[i]
        floes.fyOA[i] = tot_τy/npoints * floes.area[i]
        floes.trqOA[i] = tot_τtrq/npoints * floes.area[i]
        floes.hflx_factor[i] = tot_hflx_factor/npoints
    end
end

"""
    calc_one_way_coupling!(...)

Preforms calculations needed for one way coupling by calculating floe's forcings
from ocean and atmosphere as well as the heatflux below a given floe.

## _Positional arguments_
- $FLOES_DEF
- $GRID_DEF
- `atmos::Atoms`: model's atmosphere
- `ocean::Ocean`: model's ocean
- $DOMAIN_DEF
- `coupling_settings::CouplingSettings`: simulation coupling settings
- $CONSTS_DEF

## _Returns_
- None. Update each floe's forces, torque, and heatflux factor from ocean/atmosphere.
"""
function calc_one_way_coupling!(
    dev_floes::FixedWidthFloes{FT},
    grid,
    atmos,
    ocean,
    domain,
    coupling_settings,
    consts,
    backend,
) where {FT}
    nfloes = length(dev_floes.height)
    max_points = size(dev_floes.x_subfloe_points, 2)
    cart_vals = adapt(backend, Array{FT,3}(undef, nfloes, max_points, 2))
    grid_idx  = adapt(backend, Array{Int,3}(undef, nfloes, max_points, 2))  

    launch_per_floe!(one_way_coupling,
        backend,
        dev_floes,
        grid,
        atmos,
        ocean,
        domain,
        coupling_settings,
        consts,
        cart_vals,
        grid_idx,
    )
end

"""
    calc_two_way_coupling!(...)

Calculate effects of ice and atmosphere on the ocean and update ocean stress
fields and sea ice fraction.

## _Positional arguments_
- $FLOES_DEF
- $GRID_DEF
- `atmos::Atoms`: model's atmosphere
- `ocean::Ocean`: model's ocean
- $DOMAIN_DEF
- $FLOE_SETTINGS_DEF
- $CONSTS_DEF
- $ΔT_DEF

## _Returns_
- None. Update's ocean's stress fields and heatflux factor field. 
"""
function calc_two_way_coupling!(
    floes::StructArray{Floe{FT}},
    grid::RegRectilinearGrid,
    atmos,
    ocean,
    domain,
    floe_settings,
    consts,
    Δt,
) where {FT}
    # Determine force from floe on each grid cell it is in
    cell_area = grid.Δx * grid.Δy
    Threads.@threads for cartidx in CartesianIndices(ocean.scells)
        ocean.τx[cartidx] = FT(0)
        ocean.τy[cartidx] = FT(0)
        ocean.si_frac[cartidx] = FT(0)
        τocn = ocean.scells[cartidx]
        floe_locations = grid.floe_locations[cartidx]
        if !isempty(floe_locations.floeidx)
            # Coordinates of grid cell
            cell_poly = center_cell_poly(
                FT,
                cartidx[1],
                cartidx[2],
                grid,
                domain.north,
                domain.east
            )
            for i in eachindex(floe_locations.floeidx)
                floe_poly = _translate_poly(FT,
                    floes.poly[floe_locations.floeidx[i]],
                    floe_locations.Δx[i],
                    floe_locations.Δy[i],
                )::Polys{FT}
                floe_area_in_cell = sum(
                    area_poly.(intersect_polys(cell_poly, floe_poly), FT)
                )
                if floe_area_in_cell > 0
                    # Add forces and area to ocean fields
                    ocean.τx[cartidx] += (τocn.τx[i]/τocn.npoints[i]) * floe_area_in_cell
                    ocean.τy[cartidx] += (τocn.τy[i]/τocn.npoints[i]) * floe_area_in_cell
                    ocean.si_frac[cartidx] += floe_area_in_cell
                end
            end
            if ocean.si_frac[cartidx] > 0
                # Divide by total floe area in cell to get ocean stress
                ocean.τx[cartidx] /= ocean.si_frac[cartidx]
                ocean.τy[cartidx] /= ocean.si_frac[cartidx]
                # Divide by cell area to get sea-ice fraction
                ocean.si_frac[cartidx] /= cell_area
            end
        end
        Δu_AO = atmos.u[cartidx] - ocean.u[cartidx]
        Δv_AO = atmos.v[cartidx] - ocean.v[cartidx]
        ocn_frac = 1 - ocean.si_frac[cartidx]
        norm = sqrt(Δu_AO^2 + Δv_AO^2)
        ocean.τx[cartidx] += consts.ρa * consts.Cd_ao * ocn_frac * norm * Δu_AO
        ocean.τy[cartidx] += consts.ρa * consts.Cd_ao * ocn_frac * norm * Δv_AO
        # Not sure this is where the heatflux should be??
        ocean.hflx_factor[cartidx] = Δt * consts.k/(floe_settings.ρi*consts.L) *
            (ocean.temp[cartidx] - atmos.temp[cartidx])
    end
    return
end

"""
    timestep_coupling!(...)

Calculates the effects of the ocean and atmosphere on the ice and the effects of
the ice and atmosphere on the ocean if the coupling is two-way.

## _Positional arguments_
- $MODEL_DEF
- $ΔT_DEF
- $CONSTS_DEF
- `coupling_settings::CouplingSettings`:: simulation coupling settings
- $FLOE_SETTINGS_DEF

## _Returns_
- None. Updates each floe's ocean/atmosphere forcings (fxOA, fyOA, torqueOA)
    and calculates stresses on each ocean grid cell from ice and atmosphere if
    two-way coupling is enabled in coupling_settings       
"""
function timestep_coupling!(
    dev_floes,
    dev_model,
    Δt,
    consts,
    coupling_settings,
    floe_settings,
    backend,
)
    calc_one_way_coupling!(
        dev_floes,
        dev_model.grid,
        dev_model.atmos,
        dev_model.ocean,
        dev_model.domain,
        coupling_settings,
        consts,
        backend,
    )
    if coupling_settings.two_way_coupling_on
        throw(ArgumentError("Two-way coupling is not currently supported"))
        #TODO copy the dev_model into model to fix the current logic
        calc_two_way_coupling!(
            dev_model.floes,
            dev_model.grid,
            dev_model.atmos,
            dev_model.ocean,
            dev_model.domain,
            floe_settings,
            consts,
            Δt,
        )
    end
    return
end

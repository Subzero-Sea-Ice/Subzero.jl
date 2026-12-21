# Functions needed for collisions between floes, boundaries, and topography

"""
    calc_normal_force(...)

Calculate normal force for collision between polygons p1 and p2 given an overlapping region,
the area of that region, their intersection points in the region, and a force factor. 

## _Positional arguments_
- `p1::Polys`: first polygon
- `p2::Polys`: second polygon
- `region::Polys`: polygon for one region of intersection between p1 and p2
- `area::Float`: area of region
- `ipoints::Vector{Tuple{Float, Float}`: Points of intersection between p1 and p2
- `force_factor::Float`: Spring constant equivalent for collisions

##  _Returns_
- `Float`: normal force of collision
- `Float`: mean length of distance between intersection points
"""
function calc_normal_force(p1, p2, region, area, ipoints, force_factor::FT) where {FT<:AbstractFloat}
    force_dir = zeros(FT, 2)
    # Identify which region coordinates are the intersection points (ipoints)
    p = which_vertices_match_points(ipoints, region)
    m = length(p)
    # Calculate force direction
    Δl = FT(0)
    if m == 2  # Two intersection points
        idx1, idx2 = p
        pt1 = GI.getpoint(GI.getexterior(region), idx1)
        pt2 = GI.getpoint(GI.getexterior(region), idx2)
        Δx = FT(GI.x(pt2) - GI.x(pt1))
        Δy = FT(GI.y(pt2) - GI.y(pt1))
        Δl = sqrt(Δx^2 + Δy^2)
        if Δl > 0.1  # If overlap is large enough to consider
            force_dir .= [-Δy/Δl; Δx/Δl]
        end
    elseif m != 0  # Unusual number of intersection points
        Δl = _many_intersect_normal_force!(FT, force_dir, region, p1, force_factor)
    end
    # Check if direction of the force desceases overlap, else negate direction
    if Δl > 0.1
        p1new = _translate_poly(FT, p1, force_dir[1], force_dir[2])::Polys{FT}
        # Floe/boudary intersection after being moved in force direction
        new_regions_list = intersect_polys(p1new, p2, FT)
        # See if the area of overlap has increased in corresponding region
        for new_region in new_regions_list
            if check_intersects(new_region, region) && area_poly(new_region, FT)/area > 1
                force_dir .*= -1 
            end
        end
    end
    return force_dir * area * force_factor, Δl
end

#=
    _many_intersect_normal_force!(::Type{T}, force_dir, region, poly, force_factor)
    
Calculate the force direction (`force_dir`) given more than two points of intersection
within the region between two polygons (the first of which is `poly`).

The direction is the sum of the normals of the region's edges that lie on `poly`, each
pointing into the region. An edge lies on `poly` if its midpoint is within a tolerance of
`poly` that grows with the size of the coordinates, as their rounding errors do. If the
normals cancel out (e.g. for a narrow floe lying across a wider one), i.e. their sum is no
larger than their rounding errors, the force has no direction and `force_dir` is left as it
is.
=#
function _many_intersect_normal_force!(::Type{T}, force_dir, region, poly, force_factor) where T
    x1, y1 = zero(T), zero(T)
    Δl, n_pts = zero(T), 0
    Fn_tot = (zero(T), zero(T))
    #= Will hold the size of the coordinates (largest |x| or |y| of the midpoints of the
    edges on `poly`), which sets the size of their rounding errors =#
    scale = zero(T)
    #= The normal (-Δy, Δx) of an edge points to its left, which is into the region if the
    region's ring runs anticlockwise, else out of it =#
    f_sign = _ring_orientation(T, region)
    # Loop over each edge within the overlap region
    for (i, p) in enumerate(GI.getpoint(GI.getexterior(region)))
        x2, y2 = T(GI.x(p)), T(GI.y(p))
        if i == 1
            x1, y1 = x2, y2
            continue
        end
        # Find the edge midpoint and calculate distance to first polygon
        xmid, ymid = T(0.5) * (x2 + x1), T(0.5) * (y2 + y1)
        dist = abs(dist_to_poly((xmid, ymid), poly, T))
        # Only consider region edges on the first polygon
        if dist < max(T(1e-8), 10 * eps(T) * max(abs(xmid), abs(ymid)))
            Δx, Δy = x2 - x1, y2 - y1
            mag = sqrt(Δx^2 + Δy^2)
            # Calculate force from given edge and incorporate it into the total forces
            Fn = (f_sign * force_factor) .* (-Δy, Δx)
            Δl += mag
            n_pts += 1
            Fn_tot = Fn_tot .+ Fn
            scale = max(scale, abs(xmid), abs(ymid))
        end
        x1, y1 = x2, y2
    end
    # Take the average of the summed values
    if 0 < n_pts < (GI.npoint(region) - 1)
        Δl /= n_pts
        norm_Fn = sqrt(GI.x(Fn_tot)^2 + GI.y(Fn_tot)^2)
        # The normals' rounding errors grow with the coordinates, as the edges' do
        Fn_err = 10 * n_pts * eps(T) * scale * abs(force_factor)
        # If overlap is large enough and has a direction, set new force direction
        if Δl > 0.1 && norm_Fn > Fn_err
            force_dir[1] = GI.x(Fn_tot) / norm_Fn
            force_dir[2] = GI.y(Fn_tot) / norm_Fn
        end
    end
    return Δl
end

#=
    _ring_orientation(::Type{T}, region)

Return 1 if the exterior ring of `region` runs anticlockwise and -1 if it runs clockwise.

The direction is the sign of the ring's area from the shoelace formula, which is positive
for an anticlockwise ring. The area is computed in type `T` with the coordinates taken
relative to the ring's first point, so that its sign stays accurate far from the origin.
=#
function _ring_orientation(::Type{T}, region) where T
    ring = GI.getexterior(region)
    p0 = GI.getpoint(ring, 1)
    x0, y0 = T(GI.x(p0)), T(GI.y(p0))
    twice_area = zero(T)  # twice the signed area
    x1, y1 = zero(T), zero(T)
    for (i, p) in enumerate(GI.getpoint(ring))
        x2, y2 = T(GI.x(p)) - x0, T(GI.y(p)) - y0
        i > 1 && (twice_area += x1 * y2 - y1 * x2)
        x1, y1 = x2, y2
    end
    return twice_area > 0 ? 1 : -1
end

"""
    calc_elastic_forces(...)

Calculate normal forces, the point the force is applied, and the overlap area of
regions created from floe collisions 

## _Positional arguments_
- `p1::Polys`: first polygon
- `p2::Polys`: second polygon
- `regions::Vector{Polys}`: list of polygons for regions of intersection between p1 and p2
- `region_areas::Vector{Float}`: areas of regions
- `force_factor::Float`: Spring constant equivalent for collisions

##  _Returns_
- `force::Array{Float, n, 2}`: normal forces on each of the n regions greater than a minimum area
- `fpoint::Array{Float, n, 2}`: point force is applied on each of the n regions greater than a minimum area
- `overlap::Array{Float, n, 1}`: area of each of the n regions greater than a minimum area
- `Δl::Float`: mean length of distance between intersection points
"""
function calc_elastic_forces(p1, p2, regions, region_areas, force_factor::FT) where {FT<:AbstractFloat}
    ipoints = get_intersection_points(p1, p2)
    ncontact = 0
    if !isempty(ipoints) && length(ipoints) >= 2
        # Find overlapping regions greater than minumum area
        n1, n2 = GI.npoint(p1) - 1, GI.npoint(p2) - 1
        min_area = min(n1, n2) * 100 / 1.75
        for i in reverse(eachindex(region_areas))
            if region_areas[i] < min_area
                deleteat!(region_areas, i)
                deleteat!(regions, i)
            else
                ncontact += 1
            end
        end
    end
    # Calculate forces for each remaining region
    force = zeros(FT, ncontact, 2)
    fpoint = zeros(FT, ncontact, 2)
    overlap = ncontact > 0 ? region_areas : zeros(FT, ncontact)
    Δl_lst = zeros(FT, ncontact)
    for k in 1:ncontact
        if region_areas[k] != 0
            cx, cy = centroid_poly(regions[k], FT)
            fpoint[k, 1] = cx
            fpoint[k, 2] = cy
            normal_force, Δl = calc_normal_force(p1, p2, regions[k], region_areas[k], ipoints, force_factor)
            force[k, 1] = normal_force[1]
            force[k, 2] = normal_force[2]
            Δl_lst[k] = Δl
        end
    end
    return force, fpoint, overlap, Δl_lst
end

#= Get velocity of a point, assumed to be on given floe. Includes the rotational velocity
broken down into x- and y-directions. The floe rotates anticlockwise at ξ about its centroid
so a point at (dx, dy) from the centroid moves at ξ⋅(-dy, dx), perpendicular to (dx, dy). =#
function _get_velocity(
    floe::FloeType{FT},
    x::FT,
    y::FT,
) where {FT}
    u = floe.u - floe.ξ * (y - floe.centroid[2])
    v = floe.v + floe.ξ * (x - floe.centroid[1])
    return u, v
end

"""
    calc_friction_forces(...)

Calculate frictional force for collision between two floes or a floe and a
domain element.

## _Positional arguments_
- `ifloe::Floe`: first floe in collsion
- `jfloe::Union{Floe, DomainElement}`: either second floe or topography element/boundary element
- `fpoints::Array{Float, N, 2}`: x,y-coordinates of the point the force is applied on floe overlap region
- `normal::Array{Float, N, 2}`: x,y normal force applied on fpoint on floe overlap region
- `Δl::Vector`: mean length of distance between intersection points
- $CONSTS_DEF
- $ΔT_DEF

##  _Returns_
- `force::Array{Float, N, 2}`: frictional/tangential force of the collision in 
    x and y (each row) for each collision (each column)
"""
function calc_friction_forces(
    ifloe,
    jfloe,  # could be a boundary or a topography
    fpoints,
    normal::Matrix{FT},
    Δl,
    consts,
    Δt,
) where {FT}
    force = zeros(FT, size(fpoints, 1), 2)
    G = consts.E/(2*(1+consts.ν))
    for i in axes(fpoints, 1)
        px = fpoints[i, 1]
        py = fpoints[i, 2]
        nnorm = sqrt(normal[i, 1]^2 + normal[i, 2]^2)
        iu, iv = _get_velocity(ifloe, px, py)
        ju, jv = _get_velocity(jfloe, px, py)

        udiff = iu - ju
        vdiff = iv - jv

        vnorm = sqrt(udiff^2 + vdiff^2)
        xdir = FT(0)
        ydir = FT(0)
        if udiff != 0 || vdiff != 0
            xdir = udiff/vnorm
            ydir = vdiff/vnorm
        end
        dot_dir = xdir * udiff + ydir * vdiff
        xfriction = G *  Δl[i] * Δt * nnorm * xdir * -dot_dir
        yfriction = G *  Δl[i] * Δt * nnorm * ydir * -dot_dir
        norm_fric = sqrt(xfriction^2 + yfriction^2)
        if norm_fric > consts.μ * nnorm
            xfriction = -consts.μ * nnorm * xdir
            yfriction = -consts.μ * nnorm * ydir
        end
        force[i, 1] = xfriction
        force[i, 2] = yfriction
    end
    return force
end

"""
    add_interactions!(...)

Add interactions in-place to Floe's `interactions` field based on the number of interactions (`np`)
it had with other floe's/domain elements.

The interactions field has the following form for each interaction:

    `[Inf, xforce, yforce, xfpoints, yfpoints, overlaps]`

where the xforce and yforce are the forces, xfpoints and yfpoints are the location of the force
and overlaps is the overlap between the floe and boundary. The overlaps field is also added to
the floe's overarea field that describes the total overlapping area at any timestep. 

## _Positional arguments_
- `np::Int`: number of points to add to the interactions field
- `ifloe::Floe`: floe to add interactions to
- `idx::Int`: 
- `forces::Array{Float, n, 2}`: x and y-forces for each interaction
- `points::Array{Float, n, 2}`: x and y-location of interaction point
- `overs::Array{Float, n, 1}`:overlapping area between floes for each interaction
"""
function add_interactions!(np, ifloe, idx::FT, forces, points, overs) where FT
    inter_spots = size(ifloe.interactions, 1) - ifloe.num_inters
    @views for i in 1:np
        if forces[i, 1] != 0 || forces[i, 2] != 0
            ifloe.num_inters += 1
            if inter_spots < 1
                ifloe.interactions = vcat(
                    ifloe.interactions,
                    zeros(FT, np - i + 1 , 7)
                )
                inter_spots += np - i
            end
            ifloe.interactions[ifloe.num_inters, floeidx] = idx
            ifloe.interactions[ifloe.num_inters, xforce:yforce] .=
                forces[i, :]
            ifloe.interactions[ifloe.num_inters, xpoint:ypoint] .=
                points[i, :]
            ifloe.interactions[ifloe.num_inters, torque] = FT(0)
            ifloe.interactions[ifloe.num_inters, overlap] = overs[i]
            ifloe.overarea += overs[i]
            inter_spots -= 1
        end
    end
    return
end

"""
    floe_floe_interaction!(...)

If the two floes interact, update floe i's interactions accordingly. Floe j is
not update here so that the function can be parallelized.

## _Positional arguments_
- `ifloe::Floe`: first floe in potential interaction
- `i::Int`: index of ifloe in model's list of floes 
- `jfloe::Floe`: second floe in potential interaction
- `j::Int`: index of jfloe in model's list of floes 
- `nfloes::Int`: number of non-ghost floes in the simulation this timestep
- $CONSTS_DEF
- $ΔT_DEF
- `max_overlap::Float`: Percent two floes can overlap before marking them for fusion
"""
function floe_floe_interaction!(
    ifloe,
    i,
    jfloe,
    j,
    consts,
    Δt,
    max_overlap::FT,
) where {FT<:AbstractFloat}
    inter_regions = intersect_polys(ifloe.poly, jfloe.poly, FT)
    region_areas = Vector{FT}(undef, length(inter_regions))
    total_area = FT(0)
    for i in eachindex(inter_regions)
        a = FT(area_poly(inter_regions[i], FT))
        region_areas[i] = a
        total_area += a
    end
    if total_area > 0
        # Floes overlap too much - mark floes to be fused
        if max(total_area/ifloe.area, total_area/jfloe.area) > max_overlap
            ifloe.status.tag = fuse
            push!(ifloe.status.fuse_idx, j)
        else
            # Constant needed to calculate force
            ih = ifloe.height
            ir = FT(sqrt(ifloe.area))
            jh = jfloe.height
            jr = FT(sqrt(jfloe.area))
            force_factor = if ir>1e5 || jr>1e5
                consts.E*min(ih, jh)/min(ir, jr)
            else
                consts.E*(ih*jh)/(ih*jr+jh*ir)
            end
            # Calculate normal forces, force points, and overlap areas
            normal_forces, fpoints, overlaps, Δl = calc_elastic_forces(
                ifloe.poly,
                jfloe.poly,
                inter_regions,
                region_areas,
                force_factor
            )
            #= Calculate frictional forces at each force point - based on
            velocities at force points =#
            np = size(fpoints, 1)
            if np > 0
                friction_forces = calc_friction_forces(
                    ifloe,
                    jfloe,
                    fpoints,
                    normal_forces,
                    Δl,
                    consts,
                    Δt,
                )
                # Calculate total forces and update ifloe's interactions
                forces = normal_forces .+ friction_forces
                add_interactions!(np, ifloe, j, forces, fpoints, overlaps)
            end
        end
    end
    return
end

#=
Collision forces between pairs of floes in a `FixedWidthFloes`, one pair at a time, so that a
GPU kernel can compute many pairs at once. The functions write their results to buffers with
one row per pair (`PairForces`), using scratch space with one row per pair (a
`CollisionWorkspace`), so that the results of all pairs can be combined afterwards. They take
the polygons as `GOG.ArrayPolygon`s, so that they work for both floes and domain elements.
=#

#=
    CollisionWorkspace(FT, nrows, max_points; max_ipoints = 16, max_regions = 4)
    CollisionWorkspace(workspace, k)

Scratch space for the collision forces between pairs of polygons of float type `FT` with up
to `max_points` points each (for floes, `size(floes.poly, 2)`), with `nrows` rows: one per
pair that is processed at the same time. The first form makes the arrays on the CPU (move
them to a device with `adapt`); the second refers to row `k` of the same arrays, e.g. the
row of one pair in a kernel.

Each row has room for `max_ipoints` points where the polygons' edges intersect and
`max_regions` overlap regions. The regions have room for `2max_points + max_ipoints + 1`
points each and the node lists for clipping for `max_points + max_ipoints` nodes, which is
enough as long as the intersection points fit. The functions that use the workspace return
`GOG.CLIP_TOO_SMALL` if a pair needs more room.

Fields:
- `lists`: node lists for clipping, used by both clippings in turn
- `regions`: the overlap regions of the two polygons
- `new_regions`: the overlap regions after the first polygon is moved in the direction of a
  normal force, in `calc_normal_force`
- `ipoints`: the points where the polygons' edges intersect (`ipoints[k, :, :]`)
- `vertex_idx`: the vertices of a region that are such points (`vertex_idx[k, :]`)
- `moved`: the first polygon, moved in the direction of a normal force (`moved[k, :, :]`)
- `Δl`: for each force, the mean length between the intersection points of its region
  (`Δl[k, r]`), which the friction needs
=#
struct CollisionWorkspace{L<:GOG.ClipLists, R<:GOG.PolyRegions, A3<:AbstractArray{<:Any, 3},
        I2<:AbstractMatrix{Int32}, A2<:AbstractMatrix}
    lists::L
    regions::R
    new_regions::R
    ipoints::A3
    vertex_idx::I2
    moved::A3
    Δl::A2
    k::Int
end

Adapt.@adapt_structure CollisionWorkspace

function CollisionWorkspace(::Type{FT}, nrows, max_points; max_ipoints = 16,
        max_regions = 4) where FT
    region_capacity = 2max_points + max_ipoints + 1
    return CollisionWorkspace(
        GOG.ClipLists(FT, nrows, max_points + max_ipoints),
        GOG.PolyRegions(FT, nrows, max_regions, region_capacity),
        GOG.PolyRegions(FT, nrows, max_regions, region_capacity),
        zeros(FT, nrows, max_ipoints, 2),
        # Int32, not Int: with Int, the Float64 collision kernel fails on AMD GPUs (AGENTS.md)
        zeros(Int32, nrows, max_ipoints),
        zeros(FT, nrows, max_points, 2),
        zeros(FT, nrows, max_regions),
        0,
    )
end

CollisionWorkspace(w::CollisionWorkspace, k) = CollisionWorkspace(GOG.ClipLists(w.lists, k),
    GOG.PolyRegions(w.regions, k), GOG.PolyRegions(w.new_regions, k), w.ipoints, w.vertex_idx,
    w.moved, w.Δl, Int(k))

#=
    PairForces(FT, nrows, max_forces)
    PairForces(forces, k)

Collision forces between pairs of polygons, with one row per pair and room for `max_forces`
forces per pair: force `r` of the pair in row `k` is `force[k, r, :]`, it acts at the point
`point[k, r, :]`, and it comes from an overlap region with area `overlap[k, r]`. Forces that
are zero are included. The first form makes the arrays on the CPU (move them to a device
with `adapt`); the second refers to row `k` of the same arrays.
=#
struct PairForces{A3<:AbstractArray{<:Any, 3}, A2<:AbstractMatrix}
    force::A3
    point::A3
    overlap::A2
    k::Int
end

Adapt.@adapt_structure PairForces

PairForces(::Type{FT}, nrows, max_forces) where FT = PairForces(
    zeros(FT, nrows, max_forces, 2), zeros(FT, nrows, max_forces, 2),
    zeros(FT, nrows, max_forces), 0)

PairForces(f::PairForces, k) = PairForces(f.force, f.point, f.overlap, Int(k))

# The number of forces per pair that `forces` has room for
max_forces(f::PairForces) = size(f.force, 2)

#=
Velocity of the point (x, y) of floe i, including the floe's rotation: the floe rotates
anticlockwise at ξ about its centroid, so a point at (dx, dy) from the centroid moves at
ξ⋅(-dy, dx).
=#
@inline function _get_velocity(floes::FixedWidthFloes, i, x, y)
    u = floes.u[i] - floes.ξ[i] * (y - floes.centroid[i, 2])
    v = floes.v[i] + floes.ξ[i] * (x - floes.centroid[i, 1])
    return u, v
end

#=
Friction between two bodies (floes, or a floe and a domain element) that press against each
other with the normal force (nx, ny), at a point where they move with velocities (iu, iv) and
(ju, jv), when the mean length between the intersection points of their overlap region is Δl.
It opposes the relative velocity, and is at most the coefficient of friction times the normal
force.
=#
function _calc_friction_force(iu, iv, ju, jv, nx::FT, ny::FT, Δl, consts, Δt) where FT
    G = consts.E/(2*(1+consts.ν))
    nnorm = sqrt(nx^2 + ny^2)
    udiff = iu - ju
    vdiff = iv - jv
    vnorm = sqrt(udiff^2 + vdiff^2)
    xdir = zero(FT)
    ydir = zero(FT)
    if udiff != 0 || vdiff != 0
        xdir = udiff/vnorm
        ydir = vdiff/vnorm
    end
    dot_dir = xdir * udiff + ydir * vdiff
    xfriction = G * Δl * Δt * nnorm * xdir * -dot_dir
    yfriction = G * Δl * Δt * nnorm * ydir * -dot_dir
    norm_fric = sqrt(xfriction^2 + yfriction^2)
    if norm_fric > consts.μ * nnorm
        xfriction = -consts.μ * nnorm * xdir
        yfriction = -consts.μ * nnorm * ydir
    end
    return xfriction, yfriction
end

#=
The direction of the normal force on the overlap region `region` of `poly` and another
polygon, for a region with other than two intersection points: the sum of the normals of the
region's edges that are on `poly`, each pointing into the region and as long as its edge,
normalised. Returns the mean length of those edges, Δl, and the direction, which is (0, 0)
unless Δl > 0.1 and the normals don't cancel out.

As in `_many_intersect_normal_force!`, an edge is on `poly` if its midpoint is within a
tolerance of `poly` that grows with the size of the coordinates, as their rounding errors do.
The normals point into the region if its ring runs anticlockwise (`_ring_orientation`). If
their sum is no larger than their rounding errors (e.g. for a narrow floe lying across a wider
one), the force has no direction.

It's `@noinline` because of what looks like a compiler bug on AMD GPUs (see
`GOG.intersection!`): in a kernel where some threads of a workgroup took this path and others
didn't, it threw a GPU kernel exception (an `InexactError`) unless both functions were
`@noinline`.
=#
@noinline function _many_intersect_normal_force(::Type{T},
        region::GOG.ArrayPolygon{<:AbstractArray{T}}, poly::GOG.ArrayPolygon{<:AbstractArray{T}},
        force_factor) where T
    force_dir = (zero(T), zero(T))
    x1, y1 = zero(T), zero(T)
    Δl, n_pts = zero(T), 0
    Fn_tot = (zero(T), zero(T))
    #= The size of the coordinates (largest |x| or |y| of the midpoints of the edges on
    `poly`), which sets the size of their rounding errors =#
    scale = zero(T)
    #= The normal (-Δy, Δx) of an edge points to its left, which is into the region if the
    region's ring runs anticlockwise, else out of it =#
    f_sign = _ring_orientation(T, region)
    # Loop over each edge of the overlap region
    for i in 1:GOG.npoint(region)
        x2, y2 = GOG.getpoint(region, i)
        if i == 1
            x1, y1 = x2, y2
            continue
        end
        # The edge's midpoint and its distance to `poly`
        xmid, ymid = T(0.5) * (x2 + x1), T(0.5) * (y2 + y1)
        dist = abs(dist_to_poly((xmid, ymid), poly, T))
        # only the region's edges on `poly`
        if dist < max(T(1e-8), 10 * eps(T) * max(abs(xmid), abs(ymid)))
            Δx, Δy = x2 - x1, y2 - y1
            mag = sqrt(Δx^2 + Δy^2)
            s = f_sign * force_factor
            Fn = (s * -Δy, s * Δx)
            Δl += mag
            n_pts += 1
            Fn_tot = Fn_tot .+ Fn
            scale = max(scale, abs(xmid), abs(ymid))
        end
        x1, y1 = x2, y2
    end
    # The mean of the summed values
    if 0 < n_pts < (GOG.npoint(region) - 1)
        Δl /= n_pts
        norm_Fn = sqrt(Fn_tot[1]^2 + Fn_tot[2]^2)
        # The normals' rounding errors grow with the coordinates, as the edges' do
        Fn_err = 10 * n_pts * eps(T) * scale * abs(force_factor)
        # large enough to set the direction, and has a direction
        if Δl > T(0.1) && norm_Fn > Fn_err
            force_dir = (Fn_tot[1] / norm_Fn, Fn_tot[2] / norm_Fn)
        end
    end
    return Δl, force_dir
end

#=
1 if the ring of `region` runs anticlockwise and -1 if it runs clockwise, as
`_ring_orientation` for a region on the host: the sign of the ring's area from the shoelace
formula, computed with the coordinates relative to the ring's first point.
=#
function _ring_orientation(::Type{T}, region::GOG.ArrayPolygon) where T
    x0, y0 = GOG.getpoint(region, 1)
    twice_area = zero(T)  # twice the signed area
    x1, y1 = zero(T), zero(T)
    for i in 1:GOG.npoint(region)
        x, y = GOG.getpoint(region, i)
        x2, y2 = x - x0, y - y0
        i > 1 && (twice_area += x1 * y2 - y1 * x2)
        x1, y1 = x2, y2
    end
    return twice_area > 0 ? 1 : -1
end

#=
The normal force on the overlap region `region` of polygons `p1` and `p2`, whose area is
`area`, given the `n_ipoints` points where the polygons' edges intersect, in
`ws.ipoints[ws.k, :, :]`. It pushes p1 out of the region: its direction is perpendicular to
the line between the region's two intersection points, or comes from
`_many_intersect_normal_force` if the region has another number of them, and it's reversed if
moving p1 in that direction makes the overlap larger. Its size is `area * force_factor`. Uses
`ws` for the clipping.

Returns the force, the mean length between the intersection points Δl, and 0, or a negative
code as the third value: `GOG.CLIP_TOO_SMALL` if `ws` is too small, and `GOG.CLIP_FAILED` if
the clipping failed.

TODO: the direction is reversed once for each region of the overlap after the move that
intersects `region` and is larger, so two such regions cancel each other out.

It's `@noinline` because of what looks like a compiler bug on AMD GPUs (see
`GOG.intersection!`): the kernel of `floe_floe_interactions!` with Float64 floes threw a GPU
kernel exception with several threads per workgroup, and gave the right results with one.
Making this function, `calc_elastic_forces!`, `GOG.intersection_points!` or `GOG.intersects`
`@noinline` each fixed it.
=#
@noinline function calc_normal_force(ws::CollisionWorkspace, p1::GOG.ArrayPolygon,
        p2::GOG.ArrayPolygon, region::GOG.ArrayPolygon, area, n_ipoints,
        force_factor::FT) where FT
    k = ws.k
    force_dir = (zero(FT), zero(FT))
    # Which of the region's vertices are intersection points
    m = which_vertices_match_points!(ws.vertex_idx, k, ws.ipoints, n_ipoints, region)
    m < 0 && return force_dir, zero(FT), GOG.CLIP_TOO_SMALL
    Δl = zero(FT)
    if m == 2  # two intersection points
        x1, y1 = GOG.getpoint(region, ws.vertex_idx[k, 1])
        x2, y2 = GOG.getpoint(region, ws.vertex_idx[k, 2])
        Δx = x2 - x1
        Δy = y2 - y1
        Δl = sqrt(Δx^2 + Δy^2)
        if Δl > FT(0.1)  # if the overlap is large enough to consider
            force_dir = (-Δy/Δl, Δx/Δl)
        end
    elseif m != 0  # another number of intersection points
        Δl, force_dir = _many_intersect_normal_force(FT, region, p1, force_factor)
    end
    # Reverse the direction if moving p1 in it makes the overlap larger
    if Δl > FT(0.1)
        GOG.npoint(p1) > size(ws.moved, 2) && return force_dir, Δl, GOG.CLIP_TOO_SMALL
        p1new = _translate_poly!(GOG.ArrayPolygon(ws.moved, k, 0), p1, force_dir[1],
            force_dir[2])
        n_new = intersect_polys!(ws.new_regions, ws.lists, p1new, p2)
        n_new < 0 && return force_dir, Δl, n_new
        for r in 1:n_new
            new_region = GOG.region(ws.new_regions, r)
            if check_intersects(new_region, region) && area_poly(new_region, FT)/area > 1
                force_dir = .-force_dir
            end
        end
    end
    return force_dir .* area .* force_factor, Δl, 0
end

#=
The normal forces on the first `n_regions` overlap regions of polygons `p1` and `p2`, which
are in `ws.regions`. Each region that is large enough gets a force, which is written to row
`out.k` of `out` with its point (the region's centroid) and the region's area; its Δl (see
`calc_normal_force`) is written to row `ws.k` of `ws.Δl`. Only if the polygons' edges
intersect at two or more points do the regions get forces.

Returns the number of forces, or a negative code (see `calc_normal_force`).
=#
function calc_elastic_forces!(out::PairForces, ws::CollisionWorkspace, p1::GOG.ArrayPolygon,
        p2::GOG.ArrayPolygon, n_regions, force_factor::FT) where FT
    k = ws.k
    n_ipoints = get_intersection_points!(ws.ipoints, k, p1, p2, FT)
    n_ipoints < 0 && return GOG.CLIP_TOO_SMALL
    n_ipoints >= 2 || return 0
    # Regions smaller than this get no force
    n1, n2 = GOG.npoint(p1) - 1, GOG.npoint(p2) - 1
    min_area = FT(min(n1, n2) * 100) / FT(1.75)
    n_forces = 0
    for r in 1:n_regions
        region = GOG.region(ws.regions, r)
        area = area_poly(region, FT)
        area < min_area && continue
        (n_forces == max_forces(out) || n_forces == size(ws.Δl, 2)) && return GOG.CLIP_TOO_SMALL
        n_forces += 1
        force, Δl = (zero(FT), zero(FT)), zero(FT)
        px, py = zero(FT), zero(FT)
        if area != 0
            px, py = centroid_poly(region, FT)
            force, Δl, err = calc_normal_force(ws, p1, p2, region, area, n_ipoints,
                force_factor)
            err < 0 && return err
        end
        o = out.k
        out.force[o, n_forces, 1], out.force[o, n_forces, 2] = force
        out.point[o, n_forces, 1], out.point[o, n_forces, 2] = px, py
        out.overlap[o, n_forces] = area
        ws.Δl[k, n_forces] = Δl
    end
    return n_forces
end

"""
    floe_floe_interaction!(out::PairForces, ws::CollisionWorkspace, floes::FixedWidthFloes,
        i, j, consts, Δt, max_overlap)

The collision forces on floe i from floe j: a normal force and friction for each region
where they overlap enough. They are written to row `out.k` of `out` (see `PairForces`),
using row `ws.k` of `ws` (see `CollisionWorkspace`) as scratch memory, so that a kernel can
compute many pairs at once. The rows can differ: `floe_floe_interactions!` writes the forces
of every pair to their own row, and reuses the rows of `ws` for one batch of pairs after
another. The `floes` are only read, not modified. `max_overlap` is the fraction of either
floe's area that the floes can overlap before they should fuse.

Returns the number of forces n and whether the floes should fuse (then n is 0), or a
negative code and `false` if the workspace is too small (`GOG.CLIP_TOO_SMALL`) or the
clipping failed (`GOG.CLIP_FAILED`).
"""
floe_floe_interaction!(out::PairForces, ws::CollisionWorkspace, floes::FixedWidthFloes{FT},
    i, j, consts, Δt, max_overlap) where FT = _floe_interaction!(out, ws, floes, i, j,
    floes.poly, _no_walls(FT)..., consts, Δt, max_overlap)

#=
The collision forces on floe i from floe j (j > 0), as `floe_floe_interaction!`, or from wall
-j (j < 0, 1 to 4: north, south, east, west), as `floe_domain_element_interaction!` computes
them for a floe and a `CollisionBoundary` or an `OpenBoundary`. The wall's polygon is
`walls[-j, :, :]`, and `kinds[-j]` and `vals[-j]` say what it is (see `_walls`); for pairs,
`walls` is any array of the type of `floes.poly`.

One function does both, with a branch where they differ: which polygon the floe overlaps,
whether the floes fuse (from the total area of the overlap) or the floe is removed (from its
largest region, or for an open boundary any overlap at all), the force factor, the part of a
normal force along a wall that is left out beyond the wall's edge
(`_normal_direction_correct!`), and the friction against a wall that doesn't move. So the
kernel that computes both has the clipping and the normal forces once: PoCL (the CPU backend)
inlines every call into a kernel, and with a separate function for walls this kernel took it
about 35 minutes to compile, instead of 8 to 10.

Returns the number of forces n and the flag (then n is 0): whether the floes should fuse, or
the floe should be removed. Or a negative code and `false`, as `floe_floe_interaction!`.
=#
@inline function _floe_interaction!(out::PairForces, ws::CollisionWorkspace,
        floes::FixedWidthFloes{FT}, i, j, walls, kinds, vals, consts, Δt,
        max_overlap) where FT
    k = ws.k
    wall = j < 0
    w = wall ? Int(-j) : 1
    # A periodic boundary does nothing: floes pass through it as ghosts
    wall && kinds[w] == _WALL_NONE && return 0, false
    p1 = _floe_poly(floes, i)
    p2 = wall ? GOG.ArrayPolygon(walls, w, 5) : _floe_poly(floes, j)
    n_regions = intersect_polys!(ws.regions, ws.lists, p1, p2)
    n_regions < 0 && return n_regions, false
    # The total area of the overlap, and its largest region
    total_area, max_area = zero(FT), zero(FT)
    for r in 1:n_regions
        a = area_poly(GOG.region(ws.regions, r), FT)
        total_area += a
        if a > max_area
            max_area = a
        end
    end
    # An open boundary removes a floe that overlaps it
    wall && kinds[w] == _WALL_OPEN && return 0, total_area > 0
    if wall
        # The floe overlaps the wall too much: it should be removed
        max_area > 0 || return 0, false
        max_area/floes.area[i] > max_overlap && return 0, true
        force_factor = consts.E * floes.height[i] / sqrt(floes.area[i])
    else
        # The floes overlap too much: they should fuse
        total_area > 0 || return 0, false
        if max(total_area/floes.area[i], total_area/floes.area[j]) > max_overlap
            return 0, true
        end
        ih = floes.height[i]
        ir = sqrt(floes.area[i])
        jh = floes.height[j]
        jr = sqrt(floes.area[j])
        force_factor = if ir > FT(1e5) || jr > FT(1e5)
            consts.E*min(ih, jh)/min(ir, jr)
        else
            consts.E*(ih*jh)/(ih*jr+jh*ir)
        end
    end
    n = calc_elastic_forces!(out, ws, p1, p2, n_regions, force_factor)
    n < 0 && return n, false
    # Add the friction at each force's point, from the velocities there
    o = out.k
    for r in 1:n
        px, py = out.point[o, r, 1], out.point[o, r, 2]
        if wall  # beyond the wall's edge, only the part of the normal force across the wall
            if (w == 1 && py >= vals[1]) || (w == 2 && py <= vals[2])
                out.force[o, r, 1] = zero(FT)
            elseif (w == 3 && px >= vals[3]) || (w == 4 && px <= vals[4])
                out.force[o, r, 2] = zero(FT)
            end
        end
        nx, ny = out.force[o, r, 1], out.force[o, r, 2]
        iu, iv = _get_velocity(floes, i, px, py)
        ju, jv = wall ? (zero(FT), zero(FT)) : _get_velocity(floes, j, px, py)
        fx, fy = _calc_friction_force(iu, iv, ju, jv, nx, ny, ws.Δl[k, r], consts, Δt)
        out.force[o, r, 1] = nx + fx
        out.force[o, r, 2] = ny + fy
    end
    return n, false
end

"""
    floe_domain_element_interaction!(floe, boundary::OpenBoundary, ...)

Dispatch off of `OpenBoundary`.

If given floe insersects with `OpenBoundary`, the floe is set to be removed
from the simulation.

## _Positional arguments_
- `floe::Floe`: floe interacting with boundary
- `boundary::OpenBoundary`: coordinates of boundary
- others inputs are NOT used in this dispatch
"""
function floe_domain_element_interaction!(
    floe::FloeType{FT},
    boundary::OpenBoundary,
    element_idx,
    consts,
    Δt,
    max_overlap,
) where FT
    # Check if the floe and boundary actually overlap
    FT_area_poly(p) = area_poly(p, FT)
    inter_area = sum(FT_area_poly, intersect_polys(floe.poly, boundary.poly, FT); init = 0.0)
    if inter_area > 0
        floe.status.tag = remove
    end
    return
end

"""
    floe_domain_element_interaction!(floe, boundary::PeriodicBoundary, ...)

Dispatch off of `PeriodicBoundary`.

If a given floe intersects with a periodic boundary, nothing happens at this
point. Periodic floes pass through boundaries using ghost floes.

## _Positional arguments_
- inputs are NOT used in this dispatch
"""
function floe_domain_element_interaction!(
    floe,
    ::PeriodicBoundary,
    element_idx,
    consts,
    Δt,
    max_overlap,
)
    return
end

"""
    floe_domain_element_interaction!(floe, element::Union{CollisionBoundary, MovingBoundary, TopographyElement}, ...)

Dispatch off of `CollisionBoundary`, `MovingBoundary`, or `TopographyElement`.

If floe intersects with given element (either collision boundary, moving boundary, or
topography element), floe interactions field is updated with details of the collision. 

## _Positional arguments_
- `floe::Floe`: floe interacting with element
- `element::Union{CollisionBoundary, MovingBoundary, TopographyElement}`: element floe is colliding with
- `elem_idx::Int`: negative integer value notating which type of element the floe is colliding with
    (-1 to -4 for NSEW walls and lower numbers for each topographic element)
- `consts::Constants`: model constants needed for calculations
- $ΔT_DEF
- `max_overlap::Float`: Percent a floe can overlap with an element before being killed/removed
"""
function floe_domain_element_interaction!(
    floe,
    element::Union{
        CollisionBoundary,
        MovingBoundary,
        TopographyElement,
    },
    elem_idx,
    consts,
    Δt,
    max_overlap::FT,
) where {FT}
    inter_regions = intersect_polys(floe.poly, element.poly, FT)
    region_areas = Vector{FT}(undef, length(inter_regions))
    max_area = FT(0)
    for i in eachindex(inter_regions)
        a = area_poly(inter_regions[i], FT)
        region_areas[i] = a
        if a > max_area
            max_area = a
        end
    end

    if max_area > 0
        # Regions overlap too much
        if maximum(region_areas)/floe.area > max_overlap
            floe.status.tag = remove
        else
            # Constant needed for force calculations
            force_factor = consts.E * floe.height / sqrt(floe.area)
            # Calculate normal forces, force points, and overlap areas
            normal_forces, fpoints, overlaps, Δl =  calc_elastic_forces(
                floe.poly,
                element.poly,
                inter_regions,
                region_areas,
                force_factor,
            )
            _normal_direction_correct!(normal_forces, fpoints, element)
            # Calculate frictional forces at each force point
            np = size(fpoints, 1)
            if np > 0
                friction_forces = calc_friction_forces(
                    floe,
                    element,
                    fpoints,
                    normal_forces,
                    Δl,
                    consts,
                    Δt,
                )
                # Calculate total forces and update ifloe's interactions
                forces = normal_forces .+ friction_forces
                add_interactions!(np, floe, elem_idx, forces, fpoints, overlaps)
            end
        end
    end
    return
end

"""
    update_boundaries!(domain)
    
Update each boundary in the domain. For now, this simply means updating the position of any `MovingBoundary` elements.
"""
function update_boundaries!(domain, Δt)
    _update_boundary!(domain.north, Δt)
    _update_boundary!(domain.south, Δt)
    _update_boundary!(domain.east, Δt)
    _update_boundary!(domain.west, Δt)
    return
end

"""
    floe_domain_interaction!(floe, domain::Domain, ...)

If the floe interacts with the domain, update the floe accordingly. Dispatches
on different boundary types and topography elements within the domain.

A ghost floe interacts only with the topography elements, not with the boundaries:
its parent's interactions with the boundaries already include those of the ghost.

## _Positional arguments_
- `floe::Floe`: floe interacting with element
- $DOMAIN_DEF
- $CONSTS_DEF
- $ΔT_DEF
- `max_overlap::Float`: Percent a floe can overlap with an element before being killed/removed
"""
function floe_domain_interaction!(
    floe,
    domain::Domain,
    consts,
    Δt,
    max_overlap::FT,
) where {FT<:AbstractFloat}
    centroid = floe.centroid
    rmax = floe.rmax
    nbound = domain.north
    sbound = domain.south
    ebound = domain.east
    wbound = domain.west
    #= Only floes that aren't ghosts interact with the boundaries. A ghost exists only
    through a periodic boundary, and the other boundaries' polygons reach past the domain's
    corners, so both the ghost and its parent overlap them by the same area. This would
    cause the parent floe to experience twice the force it should. =#
    if floe.ghost_id == 0
        if centroid[2] + rmax > nbound.val
            floe_domain_element_interaction!(
                floe,
                nbound,
                -1,  # north wall index
                consts,
                Δt,
                max_overlap,
            )
        end
        if centroid[2] - rmax < sbound.val
            floe_domain_element_interaction!(
                floe,
                sbound,
                -2,  # south wall index
                consts,
                Δt,
                max_overlap,
            )
        end
        if centroid[1] + rmax > ebound.val
            floe_domain_element_interaction!(
                floe,
                ebound,
                -3,  # east wall index
                consts,
                Δt,
                max_overlap,
            )
        end
        if centroid[1] - rmax < wbound.val
            floe_domain_element_interaction!(
                floe,
                wbound,
                -4,  # west wall index
                consts,
                Δt,
                max_overlap,
            )
        end
    end

    for (i, topo_element) in enumerate(domain.topography)
        if sum((topo_element.centroid .- floe.centroid).^2) < (topo_element.rmax + floe.rmax)^2
            floe_domain_element_interaction!(
                floe,
                topo_element,
                -(4 + i),  # topograph elements indices
                consts,
                Δt,
                max_overlap,
            )
        end
    end
    return
end

#Calculate a floe's torque based on the interactions.
function _calc_torque!(
    floe::Union{LazyRow{<:Floe{FT}}, Floe{FT}},
) where {FT<:AbstractFloat}
    inters = floe.interactions
    for i in 1:floe.num_inters
        xp = inters[i, xpoint] .- floe.centroid[1]
        yp = inters[i, ypoint] .- floe.centroid[2]
        xf = inters[i, xforce]
        yf = inters[i, yforce]
        # cross product of direction and force where third element of both is 0
        floe.interactions[i, torque] = xp * yf - yp * xf
    end
    return
end


#=
Determine if two floes could potentially interact using the two centroid and two
radii to form a bounding circle.
=#
_potential_interaction(centroid1, centroid2, rmax1, rmax2) =
    ((centroid1[1] - centroid2[1])^2 + (centroid1[2] - centroid2[2])^2) < (rmax1 + rmax2)^2

#=
Finding the pairs of floes that may collide, on a device (`FixedWidthFloes`).

A pair of floes (i, j) with i < j may collide if their bounding circles overlap
(`_potential_interaction`) and they aren't the same floe: a floe and its ghosts are the same
floe. A floe and its ghosts can then pass this test with another floe and its ghosts in several
pairs. Two pairs that share neither floe, e.g. (A, B) and (A's ghost, B's ghost), are usually
the same contact moved across a periodic boundary, and counting both would double its force.
A pair that shares a floe with another, e.g. (A, B) and (A, B's ghost), is a different contact:
a long floe can touch both another floe and that floe's ghost. So, of the pairs of the same two
floes, the first that passes `_potential_interaction`, in order of i and then of j, is used,
and a later one only if it shares a floe with the first.

TODO: the reasons above are inferred, not confirmed. The CPU code that this copies
(`timestep_collisions!`) applies the same rule but doesn't say why, in particular why a later
pair that shares a floe with the first is kept.

The pairs are found in order of i and then of j, because the forces of a floe's collisions are
added up in that order, and floating-point addition depends on the order.

`FixedWidthFloes` has no floe ids, and only a parent floe (ghost id 0) lists its ghosts, so the
first step stores each floe's parent, which tells whether two floes are the same floe. The
steps:
1. `_find_parent!`: per parent floe, store it as the parent of itself and of its ghosts.
2. `_count_collision_pairs!`: per floe i, the number of its pairs (i, j) with j > i.
3. `_scan_total!`: a scan of these counts, which gives each floe the rows of its pairs, and the
   total, which the host needs to make sure that the pairs fit.
4. `_write_collision_pairs!`: per floe i, write its pairs to those rows, in order of j.

All floes in use take part, whatever their status. Every floe is checked against every later
floe, so the work is O(n²) in the number of floes, and floe i checks n - i floes.
=#

#=
Scratch memory for finding the pairs of floes with the capacity of `floes`, on the same
device: the parent of each floe, the number of pairs per floe, its inclusive scan,
AcceleratedKernels' scratch memory for the scan, a host buffer for the total, and the pairs
(`pairs[k, 1]` and `pairs[k, 2]` are the floes i < j of pair k), with room for `max_pairs`
pairs. Make it once and pass it to `find_collision_pairs!` so that it doesn't allocate
device memory. The default room of 4 pairs per floe is generous: 10,000 synthetic floes
at about 75% concentration have 1.4 pairs per floe.
=#
struct CollisionPairWorkspace{IT1, IT2, W}
    parents::IT1
    counts::IT1
    offsets::IT1
    scan::W
    total::Vector{Int32}
    pairs::IT2
end

function CollisionPairWorkspace(floes::FixedWidthFloes; max_pairs = 4 * capacity(floes))
    parents = similar(floes.num_ghosts)
    counts = similar(parents)
    offsets = similar(parents)
    scan = AK.workspace(AK.accumulate!, +, offsets, counts)
    return CollisionPairWorkspace(parents, counts, offsets, scan, zeros(Int32, 1),
        similar(floes.ghosts, max_pairs, 2))
end

"""
    find_collision_pairs!(floes::FixedWidthFloes, backend; workspace = nothing)

Find the pairs of floes `(i, j)` with `i < j` that may collide, on `backend`: their bounding
circles overlap and they aren't the same floe (a floe and its ghosts). Of the pairs of a floe
and its ghosts with another floe and its ghosts, the first in order (of `i`, then of `j`) is
used, and a later one only if it shares a floe with the first, because the others are usually
the same contact moved across a periodic boundary. These are the pairs for which
`timestep_collisions!` calls `floe_floe_interaction!` when it runs on one thread.

Returns the pairs and the workspace that holds them. The pairs are a view of the workspace's
`pairs` array with one row per pair: `pairs[k, 1]` and `pairs[k, 2]` are the floes of pair `k`,
in order of `i` and then of `j`. `workspace` is a `CollisionPairWorkspace` for the capacity of
`floes`, made if not given. It is returned as it is if it has room for the pairs; otherwise a
workspace with a larger `pairs` array is returned, which should be passed to the next call.
Without floes, no pairs and the given workspace (or `nothing`) are returned. This waits for
the kernels to finish, because the number of pairs is needed on the host.
"""
function find_collision_pairs!(floes::FixedWidthFloes, backend; workspace = nothing)
    # no pairs: an empty view of an array of the same type, so that the return type is the same
    floes.n_floes == 0 && return view(floes.ghosts, 1:0, 1:2), workspace
    ws = _collision_pair_workspace(workspace, floes)
    launch_per_floe!(_find_parent!, backend, floes, ws.parents)
    fill!(ws.counts, 0)
    launch_per_floe!(_count_collision_pairs!, backend, floes, ws.parents, ws.counts)
    # the counts of the spare rows are zero, so the last element of the scan is the total
    npairs = _scan_total!(ws.offsets, ws.counts, ws.scan, ws.total)
    if npairs > size(ws.pairs, 1)
        # rare: make room for the pairs and 25% more
        pairs = similar(ws.pairs, npairs + cld(npairs, 4), 2)
        ws = CollisionPairWorkspace(ws.parents, ws.counts, ws.offsets, ws.scan, ws.total, pairs)
    end
    launch_per_floe!(_write_collision_pairs!, backend, floes, ws.parents, ws.counts,
        ws.offsets, ws.pairs)
    #= Kernels on the same backend run in order, so the next step could use the pairs
    without waiting; this waits so that the pairs can be read on the host, as after
    `add_ghosts!`. =#
    KernelAbstractions.synchronize(backend)
    return view(ws.pairs, 1:npairs, 1:2), ws
end

# The given workspace if it fits the capacity of floes and is on their backend, else a new one
function _collision_pair_workspace(workspace, floes)
    if isnothing(workspace) || length(workspace.counts) != capacity(floes) ||
            !(workspace.counts isa typeof(floes.num_ghosts))
        return CollisionPairWorkspace(floes)
    end
    return workspace
end

#=
A parent floe i is the parent of itself and of its ghosts. A ghost doesn't know its parent
(only the parent lists its ghosts), so the parent writes it.
=#
function _find_parent!(floes::FixedWidthFloes, i, parents)
    floes.ghost_id[i] == 0 || return
    parents[i] = Int32(i)
    for k in 1:floes.num_ghosts[i]
        parents[floes.ghosts[i, k]] = Int32(i)
    end
    return
end

# Floe k of the floes with parent p: p itself (k = 0), then its ghosts
@inline _parent_member(floes::FixedWidthFloes, p, k) = k == 0 ? p : floes.ghosts[p, k]

# `_potential_interaction` of floes i and j
@inline _potential_interaction(floes::FixedWidthFloes, i, j) = _potential_interaction(
    (floes.centroid[i, 1], floes.centroid[i, 2]), (floes.centroid[j, 1], floes.centroid[j, 2]),
    floes.rmax[i], floes.rmax[j])

#=
The first pair of the floes with parents p and q (p ≠ q) that passes `_potential_interaction`:
of these pairs (i, j) with i < j, the one with the smallest i, and then the smallest j.
Returns the floe of the pair with parent p and the one with parent q, or (0, 0) if no pair
passes. Each pair finds the first pair of its two floes itself, instead of looking it up in a
table that all pairs share: a parent has at most `MAX_GHOSTS` ghosts, so this checks at most
16 pairs.
=#
@inline function _first_collision_pair(floes::FixedWidthFloes, p, q)
    first_ij = (typemax(Int32), typemax(Int32))
    first_p, first_q = zero(p), zero(q)
    for kp in 0:floes.num_ghosts[p], kq in 0:floes.num_ghosts[q]
        a, b = _parent_member(floes, p, kp), _parent_member(floes, q, kq)
        ij = minmax(a, b)
        # tuples compare by their first elements, then by their second
        if ij < first_ij && _potential_interaction(floes, ij...)
            first_ij, first_p, first_q = ij, a, b
        end
    end
    return first_p, first_q
end

#=
Whether floes i < j are a pair that may collide: they aren't the same floe, they pass
`_potential_interaction`, and they share a floe with the first pair of the same two floes
(or are that pair).
=#
@inline function _is_collision_pair(floes::FixedWidthFloes, parents, i, j)
    p, q = parents[i], parents[j]
    p == q && return false
    _potential_interaction(floes, i, j) || return false
    first_p, first_q = _first_collision_pair(floes, p, q)
    return i == first_p || j == first_q
end

#=
Go through the pairs (i, j) of floe i with j > i, in order of j, and write them to `pairs`
from row `row + 1` on, or only count them if `pairs` is `nothing`. Returns the number of pairs.
Counting and writing use this one loop, so that they find the same pairs.
=#
@inline function _collision_pairs!(pairs, floes::FixedWidthFloes, parents, i, row)
    n = Int32(0)
    for j in (i + 1):floes.n_floes
        if _is_collision_pair(floes, parents, i, j)
            n += Int32(1)
            _store_pair!(pairs, row + n, i, j)
        end
    end
    return n
end

_store_pair!(::Nothing, row, i, j) = nothing
@inline function _store_pair!(pairs, row, i, j)
    pairs[row, 1] = Int32(i)
    pairs[row, 2] = Int32(j)
    return
end

# The number of pairs of floe i, to give each floe its rows in `pairs` with a scan
function _count_collision_pairs!(floes::FixedWidthFloes, i, parents, counts)
    counts[i] = _collision_pairs!(nothing, floes, parents, i, Int32(0))
    return
end

# Write the pairs of floe i to its rows: after the `offsets[i] - counts[i]` pairs of floes 1:i-1
function _write_collision_pairs!(floes::FixedWidthFloes, i, parents, counts, offsets, pairs)
    counts[i] == 0 && return
    _collision_pairs!(pairs, floes, parents, i, offsets[i] - counts[i])
    return
end

#=
The collision forces of every pair of floes that may collide, and of every floe that may
touch a wall, on a device (`FixedWidthFloes`).

`_floe_interaction!` computes the forces of one pair of floes (i, j), or of a floe i and a
wall (i, -w), as the CPU stores them (-1 to -4 for the north, south, east and west walls).
Both are called a contact: a pair of floes, or a floe and a wall, that may touch. The
clipping decides whether they overlap; those that don't get no forces.
`floe_floe_interactions!` and `floe_domain_interactions!` run it for every pair that
`find_collision_pairs!` found and every contact with a wall that `find_wall_contacts!` found,
with one thread per contact, in the same kernel, `_interaction!`: a second kernel would take
PoCL (the CPU backend) another 10 minutes to compile.

A contact's thread needs scratch memory for the clipping while it runs: a row of a
`CollisionWorkspace`, which is 16 to 90 KiB, depending on the floes' number of points. A row
for every contact would need memory in proportion to the number of contacts, about 1 to 5 GB
for 55,000 pairs (40,000 floes). So the scratch memory has a fixed number of rows, and the
contacts are computed in batches of that size, one kernel launch per batch, which reuse the
rows. Kernels launched from the same task run in order, so a batch doesn't start before the
previous one has finished with the rows. The results (the forces, their number, and a flag:
whether the floes should fuse, or the floe should be removed) are small and have a row per
contact, because the next step, `gather_interactions!`, needs all of them.

A contact can need more room than a row has (`GOG.CLIP_TOO_SMALL`): more intersection points,
overlap regions or forces. The CPU code can't run out of room, as its arrays grow, so such
contacts are computed again, with twice the room, until they fit. Only these contacts are
computed again, in the scratch memory for retries (`retry` of the `CollisionScratch`), with a
row for each such contact, up to the batch size, so that one unusual contact doesn't make
every row larger. They are passed to the kernel as a list of contact indices; the first pass
uses the list `1:max_contacts`, so that both are the same kernel.

A contact whose overlap can't be computed (`GOG.CLIP_FAILED`: the clipping failed, see
`GOG.intersection!`) is where the CPU code throws an error, so this throws an error too.
=#

#=
The scratch memory of the contacts being computed, which `CollisionForceWorkspace`s can share,
because only one call computes at a time: kernels launched from the same task on the same
backend run in order. Not from different tasks, which CUDA.jl and AMDGPU.jl give a stream each:
calls from tasks that run at the same time need scratch memory of their own.
- `collision`: a `CollisionWorkspace` with a row for each contact of a batch
- `retry`: the same for the contacts that are computed again with more room, with a row for
  each, up to the batch size
It is mutable, so that when a call makes either of them larger, every workspace that shares it
gets the larger one.
=#
mutable struct CollisionScratch{CW<:CollisionWorkspace}
    collision::CW
    retry::CW
end

function CollisionScratch(::Type{FT}, backend, batch_size, max_points; max_ipoints = 16,
        max_regions = 4, retry_ipoints = 2max_ipoints, retry_regions = 2max_regions) where FT
    collision = adapt(backend, CollisionWorkspace(FT, batch_size, max_points; max_ipoints,
        max_regions))
    retry = adapt(backend, CollisionWorkspace(FT, 0, max_points; max_ipoints = retry_ipoints,
        max_regions = retry_regions))
    return CollisionScratch(collision, retry)
end

#=
Memory for `floe_floe_interactions!` or `floe_domain_interactions!`, on the floes' device,
with room for `max_contacts` contacts (pairs of floes, or floes and walls). Make it once and
pass it to each call, so that it doesn't allocate device memory, unless there are more
contacts than it has room for or a contact needs more room than it has; then the call makes
the arrays larger. Use one for the pairs and another for the walls, because each call
overwrites the results, but let them share the scratch memory, which is most of the memory
(16 to 90 MB for the default 1,024 rows, depending on the floes' number of points): make the
second with `scratch = first.scratch`, in the same task (see `CollisionScratch`). Then
`batch_size`, `max_ipoints` and `max_regions` are those of the scratch memory. The default
`max_contacts` is for pairs; floes touch walls only along the domain's edges, so for walls
`max_contacts = capacity(floes)` is plenty. Fields:
- `scratch`: the scratch memory of the contacts being computed, a `CollisionScratch` with
  `batch_size` rows
- `forces`: the forces of each contact, a `PairForces`
- `n_forces`: for each contact, its number of forces, or a negative code (`GOG.CLIP_TOO_SMALL`,
  `GOG.CLIP_FAILED`)
- `flags`: for each contact, whether the floes should fuse (pairs) or the floe should be
  removed (walls)
- `ids`: `1:max_contacts`, the contacts of the first pass
- `retry_ids`: the contacts that are computed again, in its first elements
- `host_n_forces`: `n_forces` copied to the host, to find the contacts that need more room
- `walls`: the polygons of the north, south, east and west walls (`walls[w, :, :]`, 5 points
  each), which `floe_domain_interactions!` copies from the domain
=#
mutable struct CollisionForceWorkspace{CS<:CollisionScratch, PF<:PairForces, IT1, BT1,
        AT3<:AbstractArray{<:Any, 3}}
    scratch::CS
    forces::PF
    n_forces::IT1
    flags::BT1
    ids::IT1
    retry_ids::IT1
    host_n_forces::Vector{Int32}
    walls::AT3
end

function CollisionForceWorkspace(floes::FixedWidthFloes{FT}; batch_size = 1024,
        max_contacts = 4 * capacity(floes), max_ipoints = 16, max_regions = 4,
        scratch = nothing) where FT
    backend = KernelAbstractions.get_backend(floes.area)
    if isnothing(scratch)
        scratch = CollisionScratch(FT, backend, batch_size, size(floes.poly, 2); max_ipoints,
            max_regions)
    else
        if eltype(scratch.collision.Δl) != FT ||
                KernelAbstractions.get_backend(scratch.collision.Δl) != backend
            throw(ArgumentError("the scratch memory is for another float type or backend"))
        end
        size(scratch.collision.moved, 2) < size(floes.poly, 2) &&
            _widen_scratch!(scratch, floes)
    end
    ws = CollisionForceWorkspace(scratch,
        adapt(backend, PairForces(FT, 0, _room(scratch.collision)[2])),
        similar(floes.num_ghosts, 0), similar(floes.num_ghosts, Bool, 0),
        similar(floes.num_ghosts, 0), similar(floes.num_ghosts, 0), Int32[],
        adapt(backend, zeros(FT, 4, 5, 2)))
    _resize_contacts!(ws, max_contacts)
    return ws
end

# The rows of a CollisionWorkspace, and its room per row: intersection points and regions
_nrows(c::CollisionWorkspace) = size(c.ipoints, 1)
_room(c::CollisionWorkspace) = (size(c.ipoints, 2), size(c.Δl, 2))

#= Make room for `max_contacts` contacts in the arrays with a row per contact, which are then
undefined =#
function _resize_contacts!(ws::CollisionForceWorkspace, max_contacts)
    f = ws.forces
    ws.forces = PairForces(similar(f.force, max_contacts, max_forces(f), 2),
        similar(f.point, max_contacts, max_forces(f), 2), similar(f.overlap, max_contacts,
        max_forces(f)), 0)
    ws.n_forces = similar(ws.n_forces, max_contacts)
    ws.flags = similar(ws.flags, max_contacts)
    ws.ids = similar(ws.ids, max_contacts)
    copyto!(ws.ids, collect(Int32(1):Int32(max_contacts)))
    ws.retry_ids = similar(ws.retry_ids, max_contacts)
    ws.host_n_forces = Vector{Int32}(undef, max_contacts)
    return ws
end

#= Make room for `n` forces per contact, keeping the forces of the first `ncontacts` contacts:
only the contacts that need more room are computed again, so the others' forces are kept =#
function _resize_forces!(ws::CollisionForceWorkspace, ncontacts, n)
    f = ws.forces
    rows, m = size(f.force, 1), max_forces(f)
    new = PairForces(similar(f.force, rows, n, 2), similar(f.point, rows, n, 2),
        similar(f.overlap, rows, n), 0)
    view(new.force, 1:ncontacts, 1:m, :) .= view(f.force, 1:ncontacts, 1:m, :)
    view(new.point, 1:ncontacts, 1:m, :) .= view(f.point, 1:ncontacts, 1:m, :)
    view(new.overlap, 1:ncontacts, 1:m) .= view(f.overlap, 1:ncontacts, 1:m)
    ws.forces = new
    return ws
end

#= The workspace to use for `ncontacts` contacts of `floes`: `workspace`, with more room for
contacts if needed. A new one, with room for `per_floe` contacts per floe, if there is none,
or if it's for another float type or another kind of array (another backend). If the floes'
polygons have more points than its scratch memory has room for, the scratch memory is made
wider, for every workspace that shares it. A
workspace for more points works for fewer, so it is kept when the floes' largest polygon gets
smaller. A new workspace or scratch memory keeps the old one's batch size and the room per
contact that its contacts needed, so that they aren't computed again. =#
function _collision_force_workspace(workspace, floes::FixedWidthFloes{FT}, ncontacts,
        per_floe) where FT
    max_contacts = max(per_floe * capacity(floes), ncontacts + cld(ncontacts, 4))
    isnothing(workspace) && return CollisionForceWorkspace(floes; max_contacts)
    if eltype(workspace.forces.force) != FT ||
            !(workspace.n_forces isa typeof(floes.num_ghosts))
        max_contacts = max(max_contacts, length(workspace.n_forces))
        return _remade_workspace(workspace, floes, max_contacts)
    end
    if size(workspace.scratch.collision.moved, 2) < size(floes.poly, 2)
        _widen_scratch!(workspace.scratch, floes)
    end
    if ncontacts > length(workspace.n_forces)
        # rare: make room for the contacts and 25% more
        _resize_contacts!(workspace, ncontacts + cld(ncontacts, 4))
    end
    return workspace
end

# Scratch memory like `old`'s (rows and room per row), for `floes`
function _scratch_like(old::CollisionScratch, floes::FixedWidthFloes{FT}) where FT
    max_ipoints, max_regions = _room(old.collision)
    retry_ipoints, retry_regions = _room(old.retry)
    return CollisionScratch(FT, KernelAbstractions.get_backend(floes.area),
        _nrows(old.collision), size(floes.poly, 2); max_ipoints, max_regions, retry_ipoints,
        retry_regions)
end

# Make the scratch memory wide enough for the floes' polygons, for every workspace sharing it
function _widen_scratch!(scratch::CollisionScratch, floes::FixedWidthFloes)
    new = _scratch_like(scratch, floes)
    scratch.collision, scratch.retry = new.collision, new.retry
    return scratch
end

# A new workspace for `floes`, with the batch size and room per contact of `old`
function _remade_workspace(old::CollisionForceWorkspace, floes::FixedWidthFloes, max_contacts)
    ws = CollisionForceWorkspace(floes; max_contacts,
        scratch = _scratch_like(old.scratch, floes))
    n = max_forces(old.forces)
    n > max_forces(ws.forces) && _resize_forces!(ws, 0, n)
    return ws
end

"""
    floe_floe_interactions!(floes::FixedWidthFloes, pairs, consts, Δt, max_overlap, backend;
        workspace = nothing)

The collision forces of every pair of floes `(i, j)` in `pairs`, on `backend`: for each pair,
the forces on floe `i` from floe `j`, as [`floe_floe_interaction!`](@ref) computes them for one
pair, or whether the floes should fuse. `pairs` are the pairs that
[`find_collision_pairs!`](@ref) returns, an `n × 2` array on the device. With those pairs,
these are the forces that `timestep_collisions!` computes before it adds them to the floes;
[`gather_interactions!`](@ref) adds them to the floes.

Returns the results and the workspace that holds them. The results are a NamedTuple:
- `forces`: a `PairForces`, in which the forces of pair `k` are in row `k`, including forces
  that are zero
- `n_forces`: for each pair, its number of forces (0 if the floes should fuse)
- `fuse`: for each pair, whether the floes should fuse
`workspace` is a `CollisionForceWorkspace` for the floes, made if not given. It is returned
with larger arrays if the pairs need more room, and should be passed to the next call. This
waits for the kernels to finish, because it checks the results on the host.

Throws an error if the overlap of a pair can't be computed, because the clipping fails.

## _Positional arguments_
- `floes::FixedWidthFloes`: the floes, on `backend`
- `pairs::AbstractMatrix{<:Integer}`: the pairs of floes, one per row, on `backend`. Those
    from `find_collision_pairs!` are used as they are; other arrays are copied, so that every
    call uses the same compiled kernel
- `consts::Constants`: physical constants, with the floes' float type
- `Δt`: the timestep, in seconds
- `max_overlap`: the fraction of either floe's area that two floes can overlap before they
    should fuse (`floe_floe_max_overlap` of the `CollisionSettings`)
- `backend::KernelAbstractions.Backend`: backend to run the kernels on, e.g. `CPU()`
"""
function floe_floe_interactions!(floes::FixedWidthFloes{FT}, pairs, consts, Δt, max_overlap,
        backend; workspace = nothing) where FT
    npairs = size(pairs, 1)
    ws = _collision_force_workspace(workspace, floes, npairs, 4)
    npairs > 0 && _interactions!(ws, floes, pairs, _no_walls(FT), consts, Δt, max_overlap,
        backend, "pairs of floes (i, j)")
    results = (; forces = ws.forces, n_forces = view(ws.n_forces, 1:npairs),
        fuse = view(ws.flags, 1:npairs))
    return results, ws
end

"""
    floe_domain_interactions!(floes::FixedWidthFloes, contacts, domain, consts, Δt,
        max_overlap, backend; workspace = nothing)

The collision forces of every floe and wall `(i, -w)` in `contacts`, on `backend`: for each
contact, the forces on floe `i` from wall `w` (1 to 4: north, south, east, west), as
`floe_domain_element_interaction!` computes them for a floe and a `CollisionBoundary`, or
whether the floe should be removed: because it overlaps the wall too much, or overlaps an
`OpenBoundary` at all. `contacts` are those that [`find_wall_contacts!`](@ref) returns, an
`n × 2` array on the device. With those contacts, these are the forces from the walls that
`timestep_collisions!` computes (in `floe_domain_interaction!`) before it adds them to the
floes; [`gather_interactions!`](@ref) adds them to the floes.

Returns the results and the workspace that holds them, as `floe_floe_interactions!`, with
`remove` in place of `fuse`: whether the floe should be removed. Use a workspace other than
the pairs', because each call overwrites its results; it can share their scratch memory
(see `CollisionForceWorkspace`).

Throws an `ArgumentError` for a domain with moving boundaries or topography, which aren't
ported to the device yet, and an error if the overlap of a floe and a wall can't be computed.

## _Positional arguments_
- `floes::FixedWidthFloes`: the floes, on `backend`
- `contacts::AbstractMatrix{<:Integer}`: the floes and walls, one per row, on `backend`
- `domain::Domain`: the domain whose walls they are
- `consts::Constants`: physical constants, with the floes' float type
- `Δt`: the timestep, in seconds
- `max_overlap`: the fraction of a floe's area that it can overlap a wall before it should be
    removed (`floe_domain_max_overlap` of the `CollisionSettings`)
- `backend::KernelAbstractions.Backend`: backend to run the kernels on, e.g. `CPU()`
"""
function floe_domain_interactions!(floes::FixedWidthFloes{FT}, contacts, domain::Domain,
        consts, Δt, max_overlap, backend; workspace = nothing) where FT
    walls = _walls(domain, FT)
    ncontacts = size(contacts, 1)
    # floes touch walls only along the domain's edges: room for one contact per floe is plenty
    ws = _collision_force_workspace(workspace, floes, ncontacts, 1)
    if ncontacts > 0
        copyto!(ws.walls, _wall_coords(domain, FT))
        _interactions!(ws, floes, contacts, walls, consts, Δt, max_overlap, backend,
            "floes and walls (i, -w)")
    end
    results = (; forces = ws.forces, n_forces = view(ws.n_forces, 1:ncontacts),
        remove = view(ws.flags, 1:ncontacts))
    return results, ws
end

#= Compute the `contacts` (pairs of floes, or floes and walls) in batches, compute those that
need more room again until they fit, and throw an error for those that can't be computed.
`what` names the contacts in the errors. =#
function _interactions!(ws, floes::FixedWidthFloes{FT}, contacts, walls, consts, Δt,
        max_overlap, backend, what) where FT
    ncontacts = size(contacts, 1)
    #= The kernel is compiled for the types of its arguments, which takes minutes, so these are
    always of the same types: the floes' float type, and the matrix that the contacts are in.
    FT(Δt) gives the same results as an integer Δt, which the friction converts to FT. =#
    args = (_pair_matrix(contacts), ws.walls, walls..., consts, FT(Δt), FT(max_overlap),
        backend)
    _interaction_batches!(ws, ws.scratch.collision, ws.ids, ncontacts, floes, args...)
    _check_contacts!(ws, ncontacts, backend)
    # rare: compute the contacts that need more room again, with twice the room, until they fit
    room = _room(ws.scratch.collision)
    while (nretry = _retry_ids!(ws, ncontacts)) > 0
        # twice the room of the last pass, and at least what earlier retries needed
        last_room = room
        room = max.(2 .* room, _room(ws.scratch.retry))
        room[1] > _MAX_RETRY_IPOINTS &&
            _throw_too_small(ws, contacts, ncontacts, last_room, what)
        # a row for each such contact, in batches of at most the batch size
        rows = min(nretry, _nrows(ws.scratch.collision))
        if _nrows(ws.scratch.retry) < rows || any(_room(ws.scratch.retry) .< room)
            # as wide as the other scratch memory, which may be wider than these floes need
            width = size(ws.scratch.collision.moved, 2)
            ws.scratch.retry = adapt(backend, CollisionWorkspace(FT, rows, width;
                max_ipoints = room[1], max_regions = room[2]))
        end
        room = _room(ws.scratch.retry)
        room[2] > max_forces(ws.forces) && _resize_forces!(ws, ncontacts, room[2])
        _interaction_batches!(ws, ws.scratch.retry, ws.retry_ids, nretry, floes, args...)
        _check_contacts!(ws, ncontacts, backend)
    end
    any(==(GOG.CLIP_FAILED), view(ws.host_n_forces, 1:ncontacts)) &&
        _throw_failed(ws, contacts, ncontacts, what)
    return
end

#= The pairs (or contacts) as an `Int32` matrix whose first rows they are, of the type that
the pairs of `find_collision_pairs!` are in: the matrix that they're a view of, or else a
copy (which allocates, but only for pairs that don't come from `find_collision_pairs!`). =#
_pair_matrix(pairs::AbstractMatrix{Int32}) = pairs
_pair_matrix(pairs::AbstractMatrix) = _copy_pairs(pairs)
function _pair_matrix(pairs::SubArray{Int32, 2, <:AbstractMatrix})
    rows, cols = parentindices(pairs)
    p = parent(pairs)
    rows isa AbstractUnitRange && first(rows) == 1 && cols == axes(p, 2) == 1:2 && return p
    return _copy_pairs(pairs)
end
function _copy_pairs(pairs)
    m = similar(pairs, Int32, size(pairs))
    m .= pairs
    return m
end

#= Compute the contacts `ids[1:n]` in batches of the rows of `collision`. Kernels on the same
backend run in order, so a batch doesn't start before the previous one is done with the
rows. =#
function _interaction_batches!(ws, collision, ids, n, floes, contacts, walls, kinds, vals,
        consts, Δt, max_overlap, backend)
    rows = _nrows(collision)
    w = _PAIR_WORKGROUP_SIZE
    for first in 1:rows:n
        nb = min(rows, n - first + 1)
        launch_per_index!(_interaction!, backend, floes, cld(nb, w) * w, nb, ids, first,
            contacts, walls, kinds, vals, collision, ws.forces, ws.n_forces, ws.flags, consts,
            Δt, max_overlap; workgroup_size = w)
    end
    return
end

#=
The workgroup size of the kernel of `_interaction_batches!`. Every launch of the kernel has
this workgroup size and a multiple of it as its number of threads, whatever the number of
contacts: the threads after the contacts do nothing. Otherwise, batches and retries with
different numbers of contacts would compile different kernels, which takes PoCL (the CPU
backend) about 10 minutes each for this kernel: KernelAbstractions compiles a kernel without
bounds checks for a number of threads that is a multiple of the workgroup size and one with
them for others, and PoCL compiles a kernel again for each workgroup size.

64 is a multiple of the number of threads that GPUs run together (32 or 64), and below the
largest size that PoCL allowed for this kernel on GitHub CI (224).
=#
const _PAIR_WORKGROUP_SIZE = 64

#= The forces of contact `ids[first + k - 1]`, using row k of `collision`, for k in 1:n; nothing
for larger k, the threads that make the number of threads a multiple of the workgroup size.
The contact is a pair of floes (i, j) if j > 0, and floe i and wall -j otherwise. It's a plain
function, run for every k by `_interaction_batches!`, so that it can be called without a
kernel in tests. =#
@inline function _interaction!(floes::FixedWidthFloes, k, n, ids, first, contacts, walls,
        kinds, vals, collision, forces, n_forces, flags, consts, Δt, max_overlap)
    k > n && return
    p = ids[first + k - 1]
    i, j = contacts[p, 1], contacts[p, 2]
    m, f = @inline _floe_interaction!(PairForces(forces, p), CollisionWorkspace(collision, k),
        floes, i, j, walls, kinds, vals, consts, Δt, max_overlap)
    # m is small, so this doesn't need the check (and error) of a conversion to Int32
    n_forces[p] = m % Int32
    flags[p] = f
    return
end

# Wait for the kernels and copy the number of forces of each contact to the host
function _check_contacts!(ws, ncontacts, backend)
    KernelAbstractions.synchronize(backend)
    copyto!(ws.host_n_forces, 1, ws.n_forces, 1, ncontacts)
    return
end

#= Put the contacts that need more room into `ws.retry_ids` and return their number. Only then
does it allocate, on the host. =#
function _retry_ids!(ws, ncontacts)
    n = view(ws.host_n_forces, 1:ncontacts)
    any(==(GOG.CLIP_TOO_SMALL), n) || return 0
    ids = Int32.(findall(==(GOG.CLIP_TOO_SMALL), n))
    copyto!(ws.retry_ids, 1, ids, 1, length(ids))
    return length(ids)
end

#= The most intersection points per contact that the contacts are given room for. Twice the
default 16 per round, so after 4 rounds, with room for 64 overlap regions per contact. =#
const _MAX_RETRY_IPOINTS = 256

# The contacts (i, j) with the given result, on the host
function _contacts_with(ws, contacts, ncontacts, result)
    host_contacts = adapt(Array, contacts)
    return [(Int(host_contacts[p, 1]), Int(host_contacts[p, 2])) for p in 1:ncontacts
        if ws.host_n_forces[p] == result]
end

function _throw_too_small(ws, contacts, ncontacts, room, what)
    failed = _contacts_with(ws, contacts, ncontacts, GOG.CLIP_TOO_SMALL)
    throw(ErrorException("$(length(failed)) $what need more room for the collision forces \
        than $(room[1]) intersection points and $(room[2]) overlap regions each, e.g. \
        $(first(failed, 5))"))
end

function _throw_failed(ws, contacts, ncontacts, what)
    failed = _contacts_with(ws, contacts, ncontacts, GOG.CLIP_FAILED)
    throw(ErrorException("The overlap of $(length(failed)) $what can't be computed: the \
        clipping failed, e.g. $(first(failed, 5))"))
end

#=
The walls on the device: what each wall of a domain is, as `(kinds, vals)`, tuples with one
element per wall (north, south, east, west), which kernels can take as arguments. `kinds`
says what touching the wall does: nothing (`_WALL_NONE`, periodic boundaries, through which
floes pass as ghosts), forces (`_WALL_COLLISION`) or removing the floe (`_WALL_OPEN`). `vals`
is where the domain meets the wall (`val` of the boundary). Moving boundaries (mutable, so
they can't be passed to a kernel) and topography aren't ported yet.
=#
const _WALL_NONE = Int32(0)
const _WALL_COLLISION = Int32(1)
const _WALL_OPEN = Int32(2)
_wall_kind(::PeriodicBoundary) = _WALL_NONE
_wall_kind(::CollisionBoundary) = _WALL_COLLISION
_wall_kind(::OpenBoundary) = _WALL_OPEN
_wall_kind(b::MovingBoundary) = throw(ArgumentError(
    "moving boundaries aren't ported to the device yet ($(typeof(b)))"))
function _walls(domain::Domain, ::Type{FT}) where FT
    isempty(domain.topography) || throw(ArgumentError(
        "topography isn't ported to the device yet"))
    bounds = (domain.north, domain.south, domain.east, domain.west)
    return map(_wall_kind, bounds), map(b -> FT(b.val), bounds)
end
# For pairs of floes, which don't use the walls: values of the same types
_no_walls(::Type{FT}) where FT = ntuple(_ -> _WALL_NONE, 4), ntuple(_ -> zero(FT), 4)

# The points of the walls' polygons, as `CollisionForceWorkspace.walls`, on the host
function _wall_coords(domain::Domain, ::Type{FT}) where FT
    coords = zeros(FT, 4, 5, 2)
    for (w, b) in enumerate((domain.north, domain.south, domain.east, domain.west))
        ring = GI.getexterior(b.poly)
        GI.npoint(ring) == 5 || throw(ArgumentError("a wall's polygon doesn't have 5 points"))
        for (q, pt) in enumerate(GI.getpoint(ring))
            coords[w, q, 1], coords[w, q, 2] = FT(GI.x(pt)), FT(GI.y(pt))
        end
    end
    return coords
end

#=
Finding the floes that may touch a wall, on a device (`FixedWidthFloes`).

As `floe_domain_interaction!`, a floe may touch the north wall if its centroid plus its rmax
is north of the wall's edge, and so on. Only collision and open boundaries count: touching a
periodic boundary does nothing. The steps are those of `find_collision_pairs!`: count the
contacts of each floe, scan the counts (`_scan_total!`), and write the contacts. A floe's
contacts are in the order of `floe_domain_interaction!` (north, south, east, west), so that
its forces are added in the same order.
=#

#=
Scratch memory for finding the floes that may touch a wall, with the capacity of `floes`, on
the same device: the number of contacts per floe, its inclusive scan, AcceleratedKernels'
scratch memory for the scan, a host buffer for the total, and the contacts (`contacts[k, 1]`
is the floe, `contacts[k, 2]` minus the wall), with room for `max_contacts` contacts. Floes
touch walls only along the domain's edges, so one contact per floe is plenty.
=#
struct WallContactWorkspace{IT1, IT2, W}
    counts::IT1
    offsets::IT1
    scan::W
    total::Vector{Int32}
    contacts::IT2
end

function WallContactWorkspace(floes::FixedWidthFloes; max_contacts = capacity(floes))
    counts = similar(floes.num_ghosts)
    offsets = similar(counts)
    scan = AK.workspace(AK.accumulate!, +, offsets, counts)
    return WallContactWorkspace(counts, offsets, scan, zeros(Int32, 1),
        similar(floes.ghosts, max_contacts, 2))
end

"""
    find_wall_contacts!(floes::FixedWidthFloes, domain, backend; workspace = nothing)

Find the floes `i` that may touch a wall `w` (1 to 4: north, south, east, west), on
`backend`: those whose bounding circle reaches past the wall's edge, in the order in which
`floe_domain_interaction!` checks the walls. Periodic boundaries are left out: floes pass
through them as ghosts, so touching one does nothing. Ghosts are left out too, as in
`floe_domain_interaction!`: their parents' contacts with the walls already include theirs.
Moving boundaries and topography aren't ported to the device yet: a domain with them throws
an `ArgumentError`.

Returns the contacts and the workspace that holds them, as `find_collision_pairs!` returns
pairs: a view with one row per contact, `contacts[k, 1]` the floe and `contacts[k, 2] = -w`
(the CPU's index of the wall), in order of the floe and then of the wall. `workspace` is a
`WallContactWorkspace` for the capacity of `floes`, made if not given, and returned with a
larger `contacts` array if needed. This waits for the kernels to finish.
"""
function find_wall_contacts!(floes::FixedWidthFloes{FT}, domain::Domain, backend;
        workspace = nothing) where FT
    kinds, vals = _walls(domain, FT)
    floes.n_floes == 0 && return view(floes.ghosts, 1:0, 1:2), workspace
    ws = _wall_contact_workspace(workspace, floes)
    fill!(ws.counts, 0)
    launch_per_floe!(_count_wall_contacts!, backend, floes, kinds, vals, ws.counts)
    # the counts of the spare rows are zero, so the last element of the scan is the total
    ncontacts = _scan_total!(ws.offsets, ws.counts, ws.scan, ws.total)
    if ncontacts > size(ws.contacts, 1)
        # rare: make room for the contacts and 25% more
        contacts = similar(ws.contacts, ncontacts + cld(ncontacts, 4), 2)
        ws = WallContactWorkspace(ws.counts, ws.offsets, ws.scan, ws.total, contacts)
    end
    launch_per_floe!(_write_wall_contacts!, backend, floes, kinds, vals, ws.counts,
        ws.offsets, ws.contacts)
    KernelAbstractions.synchronize(backend)
    return view(ws.contacts, 1:ncontacts, 1:2), ws
end

# The given workspace if it fits the capacity of floes and is on their backend, else a new one
function _wall_contact_workspace(workspace, floes)
    if isnothing(workspace) || length(workspace.counts) != capacity(floes) ||
            !(workspace.counts isa typeof(floes.num_ghosts))
        return WallContactWorkspace(floes)
    end
    return workspace
end

#= The walls that floe i may touch, as `floe_domain_interaction!` tests them, in its order; the
contacts are stored from row `row + 1` of `contacts` (not with `contacts = nothing`). Returns
their number. =#
@inline function _wall_contacts!(contacts, floes::FixedWidthFloes, i, kinds, vals, row)
    #= Only floes that aren't ghosts touch the walls. A ghost exists only through a periodic
    boundary, and the other walls' polygons reach past the domain's corners, so both the
    ghost and its parent overlap them by the same area, which would give the parent twice
    the force (see `floe_domain_interaction!`). =#
    floes.ghost_id[i] != 0 && return Int32(0)
    cx, cy, r = floes.centroid[i, 1], floes.centroid[i, 2], floes.rmax[i]
    n = Int32(0)
    for w in 1:4
        kinds[w] == _WALL_NONE && continue
        reaches = w == 1 ? cy + r > vals[1] : w == 2 ? cy - r < vals[2] :
            w == 3 ? cx + r > vals[3] : cx - r < vals[4]
        if reaches
            n += Int32(1)
            _store_pair!(contacts, row + n, i, -w)
        end
    end
    return n
end
function _count_wall_contacts!(floes::FixedWidthFloes, i, kinds, vals, counts)
    counts[i] = _wall_contacts!(nothing, floes, i, kinds, vals, Int32(0))
    return
end
function _write_wall_contacts!(floes::FixedWidthFloes, i, kinds, vals, counts, offsets,
        contacts)
    counts[i] == 0 && return
    _wall_contacts!(contacts, floes, i, kinds, vals, offsets[i] - counts[i])
    return
end

#=
Adding the collision forces to the floes, on a device (`FixedWidthFloes`).

`floe_floe_interactions!` and `floe_domain_interactions!` compute the forces of each pair of
floes and of each floe and wall, with a row per contact. `gather_interactions!` adds them to
the floes' `interactions`, in the order in which `timestep_collisions!` adds them, because the
floes' totals are added up in that order. The results are those of `timestep_collisions!` on
one thread, with any number of threads and on every backend. With several threads,
`timestep_collisions!` gives other results when floes have ghosts, which change from run to
run: which copies of two floes (a floe or one of its ghosts) get forces depends on which copy
the threads reach first. This is a known limitation of the original, and
`find_collision_pairs!` picks the pairs of one thread. Floe i gets, in this order:
1. its own rows: the forces of its pairs (i, j), in order of j, then those of its contacts with
   the walls (north, south, east, west),
2. the opposite rows: for each pair (k, i), in order of k, the forces on floe k with the
   opposite sign, as `timestep_collisions!` adds them after all floes have their own rows,
3. if it's a parent, the rows of each of its ghosts, in the order of its `ghosts`, with their
   points moved from the ghost to the parent. `timestep_collisions!` moves them in the
   ghost's rows before it copies them, so this does too.
Only forces that aren't zero get a row, as in `add_interactions!`, and each row adds its
overlap to the floe's `overarea`. Then each parent gets the torque of each row about its
centroid, and its totals `collision_force` and `collision_trq`, the sums of its rows. A
ghost's totals are zero.

Each floe's thread finds its rows itself:
- its pairs (i, j) and its contacts with the walls are consecutive rows of the pairs and of
  the contacts, which are in order of i, so a binary search finds them;
- for the opposite rows, the pairs are sorted by their second floe, with a key
  `(j << 32) | p` for pair p = (i, j), so the pairs (k, j) of each floe j are consecutive keys,
  in order of k. A binary search finds them too.
The steps:
1. `_write_pair_key!`: the keys of the pairs, which AcceleratedKernels then sorts.
2. `_count_rows!`: per floe, the number of all of its rows: its own and opposite rows, and for
   a parent those of its ghosts too, which it counts itself (a parent has at most 3 ghosts).
   The host takes the largest, and makes `interactions` larger if it has room for fewer rows
   per floe.
3. `_gather_own_rows!`: per floe, write its own and opposite rows, `num_inters` and
   `overarea`. Counting and writing go through the same loop (`_own_rows!`), so that they
   find the same rows. Of the rows after them, only those up to the old `num_inters` are
   zeroed: the others are zero already, as in every `FixedWidthFloes`.
4. `_gather_ghost_rows!`: per parent floe, add its ghosts' rows, then compute the torques and
   totals. It needs the ghosts' rows from step 3, so it's a separate kernel.

The contacts must be in the order in which `find_collision_pairs!` and `find_wall_contacts!`
return them: the pairs (i, j) in order of i and then of j, and the contacts (i, -w) with the
walls in order of i and then of w. The binary searches need the order of i, and the rows of a
floe follow the order of its contacts, which must be that of `timestep_collisions!`.

The totals are added up in order of the rows. `timestep_collisions!` adds them with `sum`,
which adds in order for fewer than 16 values, so the totals of floes with up to 15 rows are the
same bit for bit. For 16 rows or more, `sum` adds with SIMD in an order that depends on the
CPU, so the totals can differ in the last bits.
=#

#=
Memory for `gather_interactions!`, on the floes' device: for each floe, the number of its rows
(`rows`); the keys of the pairs, sorted by their second floe (`keys`, with room for more keys
than there are pairs: the keys after those of the pairs are `typemax(Int64)`, so that they
stay at the end, and the sort always sorts the same number of keys); and AcceleratedKernels'
scratch memory for the sort and for the largest number of rows. Make it once and pass it to
`gather_interactions!`, so that it doesn't allocate device memory.
=#
struct GatherWorkspace{IT1, KT1, SW, RW}
    rows::IT1
    keys::KT1
    sort::SW
    reduce::RW
end

function GatherWorkspace(floes::FixedWidthFloes; max_pairs = 2 * capacity(floes))
    rows = similar(floes.num_ghosts)
    keys = similar(rows, Int64, max(max_pairs, 1))
    sort = AK.workspace(AK.sort!, keys)
    reduce = AK.workspace(AK.reduce, max, rows; init = Int32(0))
    return GatherWorkspace(rows, keys, sort, reduce)
end

"""
    gather_interactions!(floes::FixedWidthFloes, pairs, pair_results, wall_contacts,
        wall_results, backend; workspace = nothing)

Add the collision forces of the pairs of floes and of the floes and walls to the floes, on
`backend`, as `timestep_collisions!` adds those it computes when it runs on one thread (with
several threads, its results differ when floes have ghosts). `pairs` and `pair_results` are
what [`find_collision_pairs!`](@ref) and [`floe_floe_interactions!`](@ref) return, and
`wall_contacts` and `wall_results` what [`find_wall_contacts!`](@ref) and
[`floe_domain_interactions!`](@ref) return, in that order (see the arguments). Each floe gets:
- `interactions`: a row for each force that isn't zero. These are, in this order, the forces of
    its pairs `(i, j)`, of its contacts with the walls, the forces of the pairs `(k, i)` with the
    opposite sign, and for a parent floe, the rows of its ghosts, with their points moved to
    the parent (in the ghosts' rows too);
- `num_inters`: its number of rows;
- `overarea`: its overlaps added to it, as `timestep_collisions!` does;
- for a parent floe, the torque of each row about its centroid, and its totals
    `collision_force` and `collision_trq`, the sums of its rows. A ghost's totals are zero.
The floes' `interactions` are replaced; the rows after `num_inters` are zero. They must be
zero when the floes are passed too, as in every `FixedWidthFloes`.

The totals of floes with 16 rows or more can differ from those of `timestep_collisions!` in
the last bits, because `sum` adds 16 values or more in an order that depends on the CPU.
Fusing or removing floes, as the results' `fuse` and `remove` say, isn't done here.

Returns the floes and the workspace. The floes have the same arrays, unless a floe gets more
rows than `interactions` has room for: then they have a larger `interactions` array (with room
for 25% more), and should be used from then on. `workspace` is a `GatherWorkspace` for the
capacity of `floes`, made if not given. It is returned as it is if it has room for the pairs,
and otherwise a larger one is returned, which should be passed to the next call. Without
floes, the floes and the given workspace (or `nothing`) are returned. The last kernels run
asynchronously: call `KernelAbstractions.synchronize(backend)` before reading the floes on the
host.

## _Positional arguments_
- `floes::FixedWidthFloes`: the floes, on `backend`
- `pairs::AbstractMatrix{<:Integer}`: the pairs of floes `(i, j)`, one per row, on `backend`,
    in order of `i` and then of `j`, as `find_collision_pairs!` returns them
- `pair_results`: the forces of the pairs, from `floe_floe_interactions!`
- `wall_contacts::AbstractMatrix{<:Integer}`: the floes and walls `(i, -w)`, one per row, on
    `backend`, in order of `i` and then of `w`, as `find_wall_contacts!` returns them
- `wall_results`: the forces of the floes and walls, from `floe_domain_interactions!`
- `backend::KernelAbstractions.Backend`: backend to run the kernels on, e.g. `CPU()`
"""
function gather_interactions!(floes::FixedWidthFloes, pairs, pair_results, wall_contacts,
        wall_results, backend; workspace = nothing)
    floes.n_floes == 0 && return floes, workspace
    npairs = size(pairs, 1)
    ws = _gather_workspace(workspace, floes, npairs)
    pair_forces = _ContactForces(pairs, pair_results)
    wall_forces = _ContactForces(wall_contacts, wall_results)
    launch_per_index!(_write_pair_key!, backend, floes, length(ws.keys), pair_forces.contacts,
        npairs, ws.keys)
    AK.sort!(ws.keys; workspace = ws.sort)
    #= the kernel counts only the floes in use: the counts of the spare floes (after `n_floes`)
    must be zero, and not left from an earlier call, so that the largest count is that of a
    floe in use =#
    fill!(ws.rows, 0)
    launch_per_floe!(_count_rows!, backend, floes, pair_forces, wall_forces, ws.keys, ws.rows)
    #= TODO: this waits for the kernels and copies the largest count to the host, once per
    call, to make `interactions` larger if needed. That's fine while the floes are copied to
    the device and back every timestep, but not once they stay on the device. =#
    max_rows = Int(AK.reduce(max, ws.rows; init = Int32(0), workspace = ws.reduce))
    if max_rows > size(floes.interactions, 2)
        # make room for the rows and 25% more
        floes = _with_interaction_rows(floes, max_rows + cld(max_rows, 4))
    end
    launch_per_floe!(_gather_own_rows!, backend, floes, pair_forces, wall_forces, ws.keys)
    launch_per_floe!(_gather_ghost_rows!, backend, floes)
    return floes, ws
end

#= The given workspace if it fits the capacity of floes, is on their backend, and has room for
`npairs` pairs, else a new one =#
function _gather_workspace(workspace, floes, npairs)
    if isnothing(workspace) || length(workspace.rows) != capacity(floes) ||
            !(workspace.rows isa typeof(floes.num_ghosts))
        return GatherWorkspace(floes; max_pairs = max(2 * capacity(floes),
            npairs + cld(npairs, 4)))
    end
    # rare: make room for the pairs and 25% more
    npairs > length(workspace.keys) &&
        return GatherWorkspace(floes; max_pairs = npairs + cld(npairs, 4))
    return workspace
end

#= A copy of `floes` that shares all of its arrays except `interactions`, which has room for
`n` rows per floe, all zero. The old rows aren't copied: `gather_interactions!` writes all of
the rows again. =#
function _with_interaction_rows(floes::FixedWidthFloes, n)
    old = floes.interactions
    interactions = similar(old, size(old, 1), n, size(old, 3))
    fill!(interactions, 0)
    fields = ntuple(Val(fieldcount(typeof(floes)))) do k
        fieldname(typeof(floes), k) === :interactions ? interactions : getfield(floes, k)
    end
    return FixedWidthFloes(fields...)
end

#=
The contacts of a list (pairs of floes, or floes and walls) and their forces, as the kernels
take them: the matrix whose first `n` rows are the contacts (`contacts[p, 1]` is the floe, and
`contacts[p, 2]` the other floe, or the wall as -1 to -4), their number, their forces (a
`PairForces` with a row per contact), and the number of forces of each contact.
=#
struct _ContactForces{C<:AbstractMatrix, F<:PairForces, N<:AbstractVector}
    contacts::C
    n::Int32
    forces::F
    n_forces::N
end

Adapt.@adapt_structure _ContactForces

#= The contacts and the `results` of `floe_floe_interactions!` or `floe_domain_interactions!`
for them, as whole arrays, so that every call uses the same compiled kernels =#
_ContactForces(contacts, results) = _ContactForces(_pair_matrix(contacts),
    Int32(size(contacts, 1)), results.forces, _whole_vector(results.n_forces))

# The vector that `v` is the first elements of, or a copy of `v`
_whole_vector(v::AbstractVector) = v
function _whole_vector(v::SubArray{<:Any, 1})
    rows = only(parentindices(v))
    rows isa AbstractUnitRange && first(rows) == 1 && return parent(v)
    return copy(v)
end

#= The key of pair p = (i, j) to sort the pairs by j, and then by p; the keys after the pairs
are `typemax(Int64)`, so that they stay at the end =#
function _write_pair_key!(floes::FixedWidthFloes, p, pairs, npairs, keys)
    keys[p] = p <= npairs ? (Int64(pairs[p, 2]) << 32) | Int64(p) : typemax(Int64)
    return
end

# The pair of a key
@inline _key_pair(key) = Int(key & Int64(0xffffffff))

#= The first of the rows 1:n of `contacts` whose first floe is at least i, or n + 1 if there is
none: the contacts are in order of their first floe =#
@inline function _search_contacts(contacts, n, i)
    lo, hi = 1, Int(n) + 1
    while lo < hi
        mid = (lo + hi) >>> 1
        if contacts[mid, 1] < i
            lo = mid + 1
        else
            hi = mid
        end
    end
    return lo
end

# The contacts of floe i: those whose first floe is i
@inline _contacts_of(c::_ContactForces, i) =
    _search_contacts(c.contacts, c.n, i):(_search_contacts(c.contacts, c.n, i + 1) - 1)

# The first of the sorted keys that is at least x, or length(keys) + 1 if there is none
@inline function _search_keys(keys, x)
    lo, hi = 1, length(keys) + 1
    while lo < hi
        mid = (lo + hi) >>> 1
        if keys[mid] < x
            lo = mid + 1
        else
            hi = mid
        end
    end
    return lo
end

# The sorted keys of the pairs (k, j) of floe j, in order of k
@inline _keys_of(keys, j) =
    _search_keys(keys, Int64(j) << 32):(_search_keys(keys, Int64(j + 1) << 32) - 1)

# Whether force r of contact p isn't zero: `add_interactions!` adds only those
@inline _is_kept(f::PairForces, p, r) = f.force[p, r, 1] != 0 || f.force[p, r, 2] != 0

#= Go through floe i's own rows and opposite rows: write them to its rows (from the first) and
add their overlaps to `area`, or, if `interactions` is `nothing`, only count them. Returns the
number of rows and the area. Counting and writing use this one loop, so that they find the same
rows. =#
@inline function _own_rows!(interactions, floes::FixedWidthFloes{FT}, i, pairs, walls, keys,
        area) where FT
    row = 0
    for p in _contacts_of(pairs, i)
        row, area = _add_rows!(interactions, i, row, area, pairs, p, FT(pairs.contacts[p, 2]),
            false)
    end
    for c in _contacts_of(walls, i)
        row, area = _add_rows!(interactions, i, row, area, walls, c, FT(walls.contacts[c, 2]),
            false)
    end
    for s in _keys_of(keys, i)
        p = _key_pair(keys[s])
        row, area = _add_rows!(interactions, i, row, area, pairs, p, FT(pairs.contacts[p, 1]),
            true)
    end
    return row, area
end

#= Add the forces of contact p that aren't zero to floe i's rows after `row`, as forces from
floe or wall `idx`, with the opposite sign if `opposite`, and their overlaps to `area`; or only
count them, if `a` is `nothing`. Returns the last row and the area. =#
@inline function _add_rows!(a, i, row, area, c::_ContactForces, p, idx, opposite)
    f = c.forces
    for r in 1:c.n_forces[p]
        _is_kept(f, p, r) || continue
        row += 1
        area += f.overlap[p, r]
        _set_row!(a, i, row, idx, f, p, r, opposite)
    end
    return row, area
end

@inline _set_row!(::Nothing, i, row, idx, f::PairForces, p, r, opposite) = nothing
@inline function _set_row!(a, i, row, idx, f::PairForces, p, r, opposite)
    fx, fy = f.force[p, r, 1], f.force[p, r, 2]
    a[i, row, Int(floeidx)] = idx
    a[i, row, Int(xforce)] = opposite ? -fx : fx
    a[i, row, Int(yforce)] = opposite ? -fy : fy
    a[i, row, Int(xpoint)] = f.point[p, r, 1]
    a[i, row, Int(ypoint)] = f.point[p, r, 2]
    a[i, row, Int(torque)] = zero(fx)
    a[i, row, Int(overlap)] = f.overlap[p, r]
    return
end

#= The number of all of floe i's rows: its own and opposite rows, and if it's a parent, those of
its ghosts =#
function _count_rows!(floes::FixedWidthFloes, i, pairs, walls, keys, rows)
    area = zero(eltype(floes.overarea))
    n, _ = _own_rows!(nothing, floes, i, pairs, walls, keys, area)
    if floes.ghost_id[i] == 0
        for k in 1:floes.num_ghosts[i]
            m, _ = _own_rows!(nothing, floes, floes.ghosts[i, k], pairs, walls, keys, area)
            n += m
        end
    end
    rows[i] = n % Int32
    return
end

#= Write floe i's own rows and opposite rows, its `num_inters` and its `overarea`, and zero the
rows after them that were in use. The rows after the old `num_inters` are zero already, so
they're left as they are: writing to them is slow on GPUs, where the threads of a workgroup
would each write a different row at the same time. =#
function _gather_own_rows!(floes::FixedWidthFloes{FT}, i, pairs, walls, keys) where FT
    old_rows = Int(floes.num_inters[i])
    row, area = _own_rows!(floes.interactions, floes, i, pairs, walls, keys,
        floes.overarea[i])
    floes.num_inters[i] = row % Int32
    floes.overarea[i] = area
    for c in 1:size(floes.interactions, 3), r in (row + 1):old_rows
        floes.interactions[i, r, c] = zero(FT)
    end
    return
end

#= Add the rows of parent floe i's ghosts to its rows, with their points moved to the parent
(in the ghosts' rows too), and their overlaps to its `overarea`; then compute the torque of
each row, and the totals. A ghost's totals are zero. =#
function _gather_ghost_rows!(floes::FixedWidthFloes{FT}, i) where FT
    if floes.ghost_id[i] != 0
        floes.collision_force[i, 1] = zero(FT)
        floes.collision_force[i, 2] = zero(FT)
        floes.collision_trq[i] = zero(FT)
        return
    end
    a = floes.interactions
    row, area = Int(floes.num_inters[i]), floes.overarea[i]
    for k in 1:floes.num_ghosts[i]
        g = floes.ghosts[i, k]
        Δx = floes.centroid[g, 1] - floes.centroid[i, 1]
        Δy = floes.centroid[g, 2] - floes.centroid[i, 2]
        for r in 1:floes.num_inters[g]
            a[g, r, Int(xpoint)] -= Δx
            a[g, r, Int(ypoint)] -= Δy
            row += 1
            for c in 1:size(a, 3)
                a[i, row, c] = a[g, r, c]
            end
            area += a[g, r, Int(overlap)]
        end
    end
    floes.num_inters[i] = row % Int32
    floes.overarea[i] = area
    # the torque of each row, as `_calc_torque!`, and the totals, in order of the rows
    fx, fy, trq = zero(FT), zero(FT), zero(FT)
    for r in 1:row
        xf, yf = a[i, r, Int(xforce)], a[i, r, Int(yforce)]
        t = (a[i, r, Int(xpoint)] - floes.centroid[i, 1]) * yf -
            (a[i, r, Int(ypoint)] - floes.centroid[i, 2]) * xf
        a[i, r, Int(torque)] = t
        fx += xf
        fy += yf
        trq += t
    end
    floes.collision_force[i, 1] = fx
    floes.collision_force[i, 2] = fy
    floes.collision_trq[i] = trq
    return
end

"""
    timestep_collisions!(...)

Resolves collisions between pairs of floes and domain elements and calculates the forces and torques
caused by those collisions.

## _Positional arguments_
- $FLOES_DEF
- `n_init_floes:Int`: number of floes without ghost floes
- $DOMAIN_DEF
- $CONSTS_DEF
- $ΔT_DEF
- `collision_settings::CollisionSettings`: simulation's collision settings
- `spinlock::Thread.SpinLock`: lock's multi-threading to prevent parallel errors
"""
function timestep_collisions!(
    floes::StructArray{<:Floe{FT}},
    n_init_floes,
    domain,
    consts,
    Δt,
    collision_settings,
    spinlock,
) where {FT<:AbstractFloat}
    collide_pairs = Dict{Tuple{Int, Int}, Tuple{Int, Int}}()
    # floe-floe collisions for floes i and j where i<j
    Threads.@threads for i in eachindex(floes)
        # reset collision values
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
            # If checking two distinct floes (i.e. not a parent ghost pair) and they are in close proximity continue
            if (id_pair[1] != id_pair[2]) && _potential_interaction(
                floes.centroid[i],
                floes.centroid[j],
                floes.rmax[i],
                floes.rmax[j],
            )
                # Add floes/ghosts to collision list if they didn't exist before
                (g1, g2) = Threads.lock(spinlock) do
                    get!(collide_pairs, id_pair, ghost_id_pair)
                end
                #=
                    New collision or floe and ghost colliding with same floe ->
                    not a repeat collision
                =#
                if (
                    (ghost_id_pair[1] == g1) && (ghost_id_pair[2] == g2) ||
                    (ghost_id_pair[1] == g1) ⊻ (ghost_id_pair[2] == g2)
                )
                    floe_floe_interaction!(
                        get_floe(floes, i),
                        i,
                        get_floe(floes, j),
                        j,
                        consts,
                        Δt,
                        collision_settings.floe_floe_max_overlap,
                    )
                end
            end
        end
        floe_domain_interaction!(
            get_floe(floes, i),
            domain,
            consts,
            Δt,
            collision_settings.floe_domain_max_overlap,
        )
    end
    # Move compression boundaries if they exist
    update_boundaries!(domain, Δt)
    # Update floes not directly calculated above where i>j - can't be parallel
    for i in eachindex(floes)
        # Update fuse information
        if floes.status[i].tag == fuse
            for idx in floes.status[i].fuse_idx
                floes.status[idx].tag = fuse
                push!(floes.status[idx].fuse_idx, i)
            end
        end
        # Update interaction information
        i_inters = floes.interactions[i]
        if floes.num_inters[i] > 0
            # Loop over each interaction with floe i
            for inter_idx in 1:floes.num_inters[i]
                j = i_inters[inter_idx, floeidx]  # Index of floe to update
                # not boundaries and hasn't been updated yet
                if j <= length(floes) && j > i
                    jidx = Int(j)
                    # add matching interaction (j with i)
                    add_interactions!(1, get_floe(floes, jidx), FT(i),
                        i_inters[inter_idx:inter_idx, xforce:yforce],
                        i_inters[inter_idx:inter_idx, xpoint:ypoint],
                        i_inters[inter_idx:inter_idx, overlap:overlap]
                    )
                    # equal and opposite forces
                    j_np = floes.num_inters[jidx]
                    floes.interactions[jidx][j_np, xforce:yforce] *= -1
                end
            end
        end
    end
    # The ghosts are removed before floes are fused or removed, so their marks go to parents
    _pass_ghost_marks_to_parents!(floes, n_init_floes)
    # Calculate total on parents by summing interactions on parent and children
    for i in 1:n_init_floes
        if !isempty(floes.ghosts[i])
            for g in floes.ghosts[i]
                gnp = floes.num_inters[g]
                # shift interaction points to parent locations
                floes.interactions[g][1:gnp, xpoint] .-=
                    floes.centroid[g][1] - floes.centroid[i][1]
                floes.interactions[g][1:gnp, ypoint] .-=
                    floes.centroid[g][2] - floes.centroid[i][2]
                # add interactions
                add_interactions!(gnp, get_floe(floes, i), i,
                    floes.interactions[g][1:gnp, xforce:yforce],
                    floes.interactions[g][1:gnp, xpoint:ypoint],
                    floes.interactions[g][1:gnp, overlap]
                )
                inp = floes.num_inters[i]
                # set interaction indices to correct values
                floes.interactions[i][(inp - gnp + 1):inp, floeidx] .= 
                    floes.interactions[g][1:gnp, floeidx]
            end
        end
        # calculate interactions torque and total forces / torque
        _calc_torque!(get_floe(floes, i))
        floes.collision_force[i][1] += sum(
            @view floes.interactions[i][1:floes.num_inters[i], xforce]
        )
        floes.collision_force[i][2] += sum(
            @view floes.interactions[i][1:floes.num_inters[i], yforce]
        )
        floes.collision_trq[i] += sum(
            @view floes.interactions[i][1:floes.num_inters[i], torque]
        )
    end
    return
end

#=
Pass the fuse and remove marks of the ghost floes (the floes after the first
`n_init_floes`) to their parents. `timestep_sim!` deletes the ghosts before
`fuse_floes!` and `remove_floes!` read the marks. Without this, the ghosts' marks would be
lost, and a `fuse_idx` holding a ghost's index would point past the end of `floes`.
Afterwards, every `fuse_idx` of a parent holds only parents. A remove mark wins over a
fuse mark.
=#
function _pass_ghost_marks_to_parents!(floes, n_init_floes)
    # The index of each floe's parent: the floe itself, unless it is a ghost
    parent = collect(eachindex(floes))
    for i in 1:n_init_floes, g in floes.ghosts[i]
        parent[g] = i
    end
    for g in (n_init_floes + 1):length(floes)
        ghost_status, parent_status = floes.status[g], floes.status[parent[g]]
        if ghost_status.tag == remove
            parent_status.tag = remove
        elseif ghost_status.tag == fuse
            if parent_status.tag != remove
                parent_status.tag = fuse
            end
            append!(parent_status.fuse_idx, ghost_status.fuse_idx)
        end
    end
    for i in 1:n_init_floes
        floes.status[i].fuse_idx .= parent[floes.status[i].fuse_idx]
    end
    return
end

#=
If the given element intersects with the boundary, add ghosts of the element and 
any of its existing ghosts to the `floes` list. The ghost will be translated from
the "parent" floe with `trans_vec`.
=#
function ghosts_on_bounds!(
    floes::FLT,
    elem_idx,
    boundary,
    trans_vec,
) where {FT <: AbstractFloat, FLT <: StructArray{<:Floe{FT}}}
    nfloes = length(floes)
    nghosts = 1
    if !isempty(intersect_polys(floes.poly[elem_idx], boundary.poly, FT))
        # ghosts of existing ghosts and original element
        for i in floes.ghosts[elem_idx]
            push!(floes, deepcopy_floe(get_floe(floes, i)))
            nghosts += 1
        end
        push!(floes, deepcopy_floe(get_floe(floes, elem_idx)))
        for i in (nfloes + 1):(nfloes + nghosts)
            _translate_floe!(FT, get_floe(floes, i), trans_vec...)
        end
    end
    return
end

#=
Find ghosts of given element and its known ghosts through an eastern or western
periodic boundary. If element's centroid isn't within the domain in the
north/south direction, swap it with its ghost since the ghost's centroid must
then be within the domain. `elem_idx`is the floe of floe of interest's index within
the floe list.
=#
function find_ghosts!(
    floes,
    elem_idx,
    ebound::PeriodicBoundary{East, FT},
    wbound::PeriodicBoundary{West, FT},
) where {FT <: AbstractFloat}
    Lx = ebound.val - wbound.val
    nfloes = length(floes)
    # passing through western boundary
    if (floes.centroid[elem_idx][1] - floes.rmax[elem_idx] < wbound.val)
        ghosts_on_bounds!(floes, elem_idx, wbound, [Lx, FT(0)])
    # passing through eastern boundary
    elseif (floes.centroid[elem_idx][1] + floes.rmax[elem_idx] > ebound.val)
        ghosts_on_bounds!(floes, elem_idx, ebound, [-Lx, FT(0)])
    end
    # if element centroid isn't in domain's east/west direction, swap with ghost
    new_nfloes = length(floes)
    if new_nfloes > nfloes
        if floes.centroid[elem_idx][1] < wbound.val
            _translate_floe!(FT, get_floe(floes, elem_idx), Lx, zero(FT))
            _translate_floe!(FT, get_floe(floes, new_nfloes), -Lx, zero(FT))
        elseif ebound.val < floes.centroid[elem_idx][1]
            _translate_floe!(FT, get_floe(floes, elem_idx), -Lx, zero(FT))
            _translate_floe!(FT, get_floe(floes, new_nfloes), Lx, zero(FT))
        end
    end
    return
end

#=
Find ghosts of given element and its known ghosts through a northern or
southern periodic boundary. If element's centroid isn't within the domain in the
north/south direction, swap it with its ghost since the ghost's centroid must
then be within the domain. `elem_idx`is the floe of floe of interest's index within
the floe list.
=#
function find_ghosts!(
    floes,
    elem_idx,
    nbound::PeriodicBoundary{North, FT},
    sbound::PeriodicBoundary{South, FT},
) where {FT <: AbstractFloat}
    Ly =  nbound.val - sbound.val
    nfloes = length(floes)
        # passing through southern boundary
    if (floes.centroid[elem_idx][2] - floes.rmax[elem_idx] < sbound.val)
        ghosts_on_bounds!(floes, elem_idx, sbound, [FT(0), Ly])
    # passing through northern boundary
    elseif (floes.centroid[elem_idx][2] + floes.rmax[elem_idx] > nbound.val) 
        ghosts_on_bounds!(floes, elem_idx, nbound, [FT(0), -Ly])
    end
    # if element centroid isn't in domain's north/south direction, swap with ghost
    new_nfloes = length(floes)
    if new_nfloes > nfloes
        if floes.centroid[elem_idx][2] < sbound.val
            _translate_floe!(FT, get_floe(floes, elem_idx), zero(FT), Ly)
            _translate_floe!(FT, get_floe(floes, new_nfloes), zero(FT), -Ly)
        elseif nbound.val < floes.centroid[elem_idx][2]
            _translate_floe!(FT, get_floe(floes, elem_idx), zero(FT), -Ly)
            _translate_floe!(FT, get_floe(floes, new_nfloes), zero(FT), Ly)
        end
    end
    return
end

#=
Add ghosts of all of the given floes passing through the two given boundaries to
the list of floes. The `max_boundary` is the northern or eastern boundary of domain.
The `min_boundary` is the southern or western boundary of domain.
=#
function add_floe_ghosts!(floes, max_boundary, min_boundary)
    nfloes = length(floes)
    # uses initial length of floes so we can append to list
    for i in eachindex(floes)
        # the floe is active in the simulation and a parent floe
        if floes.status[i].tag == active && floes.ghost_id[i] == 0
            find_ghosts!(
                floes,
                i,
                max_boundary,
                min_boundary,
            )
            new_nfloes = length(floes)
            if new_nfloes > nfloes
                nghosts = new_nfloes - nfloes
                # set ghost floe's ghost id
                floes.ghost_id[(nfloes + 1):new_nfloes] .= range(1, nghosts) .+ length(floes.ghosts[i])
                # remove ghost floes ghosts as these were added to parent
                empty!.(floes.ghosts[nfloes + 1:new_nfloes])
                # index of ghosts floes saved in parent
                append!(floes.ghosts[i], (nfloes + 1):(nfloes + nghosts))
                nfloes += nghosts
            end
        end
    end
    return
end

# When there are no periodic boundaries, no ghosts should be added.
function add_ghosts!(
    elems,
    ::Domain{
        FT,
        <:NonPeriodicBoundary,
        <:NonPeriodicBoundary,
        <:NonPeriodicBoundary,
        <:NonPeriodicBoundary,
    },
) where {FT<:AbstractFloat}
    return
end

# Add ghosts for elements that pass through the northern or southern periodic boundaries. 
function add_ghosts!(
    elems,
    domain::Domain{
        FT,
        <:PeriodicBoundary,
        <:PeriodicBoundary,
        <:NonPeriodicBoundary,
        <:NonPeriodicBoundary,
    },
) where {FT<:AbstractFloat}
    add_floe_ghosts!(elems, domain.north, domain.south)
    return
end


# Add ghosts for elements that pass through the eastern or western periodic boundaries. 
function add_ghosts!(
    elems,
    domain::Domain{
        FT,
        <:NonPeriodicBoundary,
        <:NonPeriodicBoundary,
        <:PeriodicBoundary,
        <:PeriodicBoundary,
    },
) where {FT<:AbstractFloat}
    add_floe_ghosts!(elems, domain.east, domain.west)
    return
end

"""
    add_ghosts!(elems, domain)

Add ghosts for elements (floes of topography elements) that pass through any of the domain boundaries.
Add ghost elements to list in-place. Note that ghosts will only be added when the elements pass through
periodic boundaries.

## _Positional arguments_
- `elems::Union{StructArray{Floe}, StructArray{TopographyElement}`: list of elements (floes or topigraphy) to
    add "ghost" elements to.
- $DOMAIN_DEF
"""
function add_ghosts!(
    elems,
    domain::Domain{
        FT,
        <:PeriodicBoundary,
        <:PeriodicBoundary,
        <:PeriodicBoundary,
        <:PeriodicBoundary
    }
) where {FT<:AbstractFloat}
    add_floe_ghosts!(elems, domain.east, domain.west)
    add_floe_ghosts!(elems, domain.north, domain.south)
    return
end

#=
Adding ghosts to floes on a device (`FixedWidthFloes`).

The ghosts are added after the floes in use (i.e. currently active floes), in the order
of their parents: first the ghosts through the east/west boundaries, then those through
the north/south boundaries, which also makes ghosts of the first ones.

Each pass:
1. `_count_ghosts!`: per floe, the number of ghosts it needs.
2. A scan of these counts, which gives each floe the rows of its new ghosts.
3. `_plan_ghosts!`: per floe, the source row, ghost id, and shift of each of its ghosts.
4. `_ghost_values_kernel!`: one thread per value of each ghost, which copies (and shifts)
   that value from the source row. One thread per floe would copy a few hundred values one
   after another, which is slow on a GPU, where there are often only a few hundred ghosts.
5. `_link_ghosts!`: per floe, add its ghosts to its list of ghosts, and swap places with its
   last ghost if its centroid is outside of the domain.
=#

"""
    GhostWorkspace(floes::FixedWidthFloes)

Scratch memory for [`add_ghosts!`](@ref) on a device, for floes with the capacity of
`floes`, on the same backend. `add_ghosts!` creates one if it isn't given one, and returns
it (that should then be passed to any subsequent calls so that no new allocations of
device memory happen). Alternatively, a `GhostWorkspace` may be made in advance, allocating
that memory before the simulation starts. A workspace only fits floes with the same
capacity, backend and float type (otherwise, `add_ghosts!` makes a new one).

It holds the number of new ghosts per floe and their scan, the scan's scratch memory, a host
buffer for the total, and the source row, ghost id and shift of each new ghost. The fields
are internal.
"""
struct GhostWorkspace{IT1, AT1, W}
    counts::IT1
    offsets::IT1
    scan::W
    total::Vector{Int32}
    sources::IT1
    ghost_ids::IT1
    shifts::AT1
end

function GhostWorkspace(floes::FixedWidthFloes)
    counts = similar(floes.num_ghosts)
    offsets = similar(counts)
    scan = AK.workspace(AK.accumulate!, +, offsets, counts)
    return GhostWorkspace(counts, offsets, scan, zeros(Int32, 1), similar(counts),
        similar(counts), similar(floes.rmax))
end

"""
    add_ghosts!(floes::FixedWidthFloes{FT}, domain::Domain{FT}, backend; workspace = nothing)

Add ghosts of the floes that pass through periodic boundaries of `domain` on `backend`.
The ghosts are added after the floes in use, and their indices are stored in the `ghosts`
of their parents. `domain` must have the float type of the floes, as the kernels don't
convert its values.

Returns the floes with the ghosts in use (see `set_n_floes`) and the workspace that fits
them (`nothing` if none was given and none was needed). `workspace` is a
[`GhostWorkspace`](@ref) for the capacity of `floes`, created here if not already given.
Waits for the kernels to finish, because the number of ghosts is needed on the host.

The returned floes share the arrays of `floes` unless they had to be made larger (see
`with_capacity`). Either way, replace `floes` with the returned floes, and pass the returned
workspace to the next call, so that it isn't made again. If the arrays are made larger in
the north/south pass, the arrays of `floes` are left half-updated, with only the east/west
ghosts.

The floes must not have ghosts yet (call `remove_ghosts!` first): `ghosts` has room for
`MAX_GHOSTS` ghosts per floe, which is the most a floe without ghosts can get, and the kernels
don't check it.
"""
function add_ghosts!(floes::FixedWidthFloes{FT}, domain::Domain{FT}, backend;
    workspace = nothing) where FT
    floes, workspace = add_floe_ghosts!(floes, domain.east, domain.west, backend, workspace)
    return add_floe_ghosts!(floes, domain.north, domain.south, backend, workspace)
end

# No ghosts through boundaries that aren't periodic
add_floe_ghosts!(floes::FixedWidthFloes{FT}, ::AbstractBoundary, ::AbstractBoundary, backend,
    workspace) where FT = floes, workspace

#=
Add the ghosts through `max_boundary` (north or east) and `min_boundary` (south or west).
Writes into `floes`, but returns the floes with the ghosts in use, which may have new,
larger arrays (see `with_capacity`), and the workspace that fits them.
=#
function add_floe_ghosts!(
    floes::FixedWidthFloes{FT},
    max_boundary::PeriodicBoundary,
    min_boundary::PeriodicBoundary,
    backend,
    workspace,
) where FT
    n = floes.n_floes
    n == 0 && return floes, workspace
    axis = _ghost_axis(max_boundary)
    min_val, max_val = min_boundary.val, max_boundary.val
    workspace = _ghost_workspace(workspace, floes)
    total = _count_ghosts(floes, axis, min_val, max_val, backend, workspace)
    total == 0 && return floes, workspace
    if n + total > capacity(floes)
        # rare: make room for the ghosts and 25% more, and count again with a new workspace
        floes = with_capacity(floes, n + total + cld(n + total, 4))
        workspace = GhostWorkspace(floes)
        _count_ghosts(floes, axis, min_val, max_val, backend, workspace)
    end
    L = max_val - min_val
    ws = workspace
    launch_per_floe!(_plan_ghosts!, backend, floes, ws.counts, ws.offsets, ws.sources,
        ws.ghost_ids, ws.shifts, axis, L, min_val)
    _ghost_values_kernel!(backend, (256, 1))(floes, n, ws.sources, ws.ghost_ids, ws.shifts,
        axis; ndrange = (total, _values_per_floe(floes)))
    launch_per_floe!(_link_ghosts!, backend, floes, ws.counts, ws.offsets, axis, L, min_val,
        max_val)
    KernelAbstractions.synchronize(backend)
    return set_n_floes(floes, n + total), workspace
end

#=
The coordinate that crosses the boundary: 1 (x) for east/west, 2 (y) for north/south.
It is passed to the kernels as a number.
=#
_ghost_axis(::PeriodicBoundary{<:Union{East, West}}) = 1
_ghost_axis(::PeriodicBoundary{<:Union{North, South}}) = 2

#= The given workspace if it fits the floes (their capacity, backend and float type), else a
new one. The backend and float type are those of the workspace's arrays. =#
function _ghost_workspace(workspace, floes)
    if isnothing(workspace) || length(workspace.counts) != capacity(floes) ||
            !(workspace.counts isa typeof(floes.num_ghosts)) ||
            !(workspace.shifts isa typeof(floes.rmax))
        return GhostWorkspace(floes)
    end
    return workspace
end

#=
Count the ghosts each floe needs into `workspace.counts` and scan them into
`workspace.offsets`. Returns the total number of ghosts. The counts of the spare rows are
zero, so the last element of the scan is the total.
=#
function _count_ghosts(floes, axis, min_val, max_val, backend, workspace)
    fill!(workspace.counts, 0)
    launch_per_floe!(_count_ghosts!, backend, floes, workspace.counts, axis, min_val, max_val)
    return _scan_total!(workspace.offsets, workspace.counts, workspace.scan, workspace.total)
end

#=
The number of ghosts that floe `i` needs: if an active parent floe crosses a boundary
that it may cross (i.e. periodic), it needs a ghost of itself and of each of its ghosts.
Every vertex is within `rmax` of the centroid, so a floe can only cross a boundary if its
centroid is within `rmax` of it. A quick test checks this first.

A floe "crosses the boundary" if one of its vertices is strictly beyond it.

Note that a floe that is wider than the domain (i.e. crosses both boundaries) would not
be handled properly (although it would not be realistic, in any case).
=#
function _count_ghosts!(floes::FixedWidthFloes, i, counts, axis, min_val, max_val)
    (floes.status[i] == Int32(active) && floes.ghost_id[i] == 0) || return
    c = floes.centroid[i, axis]
    r = floes.rmax[i]
    if c - r < min_val
        _any_vertex_satisfies(<(min_val), _floe_poly(floes, i), axis) || return
    elseif c + r > max_val
        _any_vertex_satisfies(>(max_val), _floe_poly(floes, i), axis) || return
    else
        return
    end
    counts[i] = floes.num_ghosts[i] + Int32(1)
    return
end

#=
Returns whether the coordinate `axis` (1: x, 2: y) of any vertex of polygon `p` satisfies
the check given by `f`.
=#
@inline function _any_vertex_satisfies(f, p::GOG.ArrayPolygon, axis)
    for j in 1:GOG.npoint(p)
        f(GOG.getpoint(p, j)[axis]) && return true
    end
    return false
end

#=
Plan the ghosts of floe `i` in the rows that the scan gave it: copies
of its ghosts (in order), then of itself, translated by the domain size `L` to the other
side of the domain, with ghost ids that follow those of floe i's ghosts. Ghost j (row
`n_floes + j`) is a copy of row `sources[j]`, shifted by `shifts[j]` along `axis`.
=#
function _plan_ghosts!(floes::FixedWidthFloes, i, counts, offsets, sources, ghost_ids, shifts, axis, L, min_val)
    nnew = counts[i]
    nnew == 0 && return
    before = offsets[i] - nnew
    # through the min boundary, the ghost is on the max side of the domain, and vice versa
    shift = floes.centroid[i, axis] - floes.rmax[i] < min_val ? L : -L
    nghosts = floes.num_ghosts[i]
    # Int32, as the index arrays: the stores don't convert
    for k in Int32(1):nnew
        j = before + k
        sources[j] = k <= nghosts ? floes.ghosts[i, k] : Int32(i)
        ghost_ids[j] = nghosts + k
        shifts[j] = shift
    end
    return
end

#=
Write value v of ghost j: one thread per value, so that a ghost's values are written at the
same time, not one after another.
=#
@kernel function _ghost_values_kernel!(floes, n, sources, ghost_ids, shifts, axis)
    j, v = @index(Global, NTuple)
    @inline _ghost_value!(floes, n + j, sources[j], v, axis, shifts[j], ghost_ids[j])
end

#=
Fields that a ghost does not copy from its parent: a new ghost has no interactions,
no damage (?) and no ghosts of its own, and flags are for the events of the floe itself.

TODO: Check if it is correct for a new ghost to have no damage - this seems to be how
the original CPU version of Subzero did it.
=#
const _GHOST_ZEROED_FIELDS = (:num_inters, :interactions, :damage, :num_ghosts, :ghosts, :flags)

#=
Value v of row dst, the ghost of row src: the values of a row are numbered field by field,
in the order of the fields of `FixedWidthFloes`, and within a field in memory order. The
value is copied from src, and shifted by `shift` along `axis` for the centroid and the
vertices of the polygon (`src + shift`, as `_translate_floe!`), except for the fields in
`_GHOST_ZEROED_FIELDS`, which are zero, and the ghost id. Generated, so that the field and
what to do with it are known at compile time.
=#
@generated function _ghost_value!(floes::FixedWidthFloes, dst, src, v, axis, shift, ghost_id)
    body = Expr(:block, Expr(:meta, :inline), :(first = 0))
    for (k, name) in enumerate(fieldnames(floes))
        fieldtype(floes, k) <: AbstractArray || continue
        value = if name in _GHOST_ZEROED_FIELDS
            :(zero(eltype(a)))
        elseif name == :ghost_id
            :(ghost_id)
        elseif name == :centroid
            :(_element(a, src, e) + (e == axis ? shift : zero(shift)))
        elseif name == :poly
            # e is vertex p, coordinate d; the padding after the last vertex stays zero
            quote
                p, d = mod1(e, size(a, 2)), cld(e, size(a, 2))
                p <= floes.n_points[src] ?
                    _element(a, src, e) + (d == axis ? shift : zero(shift)) :
                    _element(a, src, e)
            end
        else
            :(_element(a, src, e))
        end
        push!(body.args, quote
            a = getfield(floes, $k)
            len = _row_length(a)
            if first < v <= first + len
                e = v - first
                _set_element!(a, dst, e, $value)
                return
            end
            first += len
        end)
    end
    push!(body.args, :(return))
    return body
end

# Number of values in a row of an array of a FixedWidthFloes, and element e of row i, with
# the elements of a row in memory order. Inlined, so that the arrays aren't passed by
# reference, which made CUDA copy all of the floes into each thread's local memory.
_row_length(a::AbstractArray{<:Any, 1}) = 1
_row_length(a::AbstractArray{<:Any, 2}) = size(a, 2)
_row_length(a::AbstractArray{<:Any, 3}) = size(a, 2) * size(a, 3)
@inline _element(a::AbstractArray{<:Any, 1}, i, e) = a[i]
@inline _element(a::AbstractArray{<:Any, 2}, i, e) = a[i, e]
@inline _element(a::AbstractArray{<:Any, 3}, i, e) =
    a[i, mod1(e, size(a, 2)), cld(e, size(a, 2))]
@inline _set_element!(a::AbstractArray{<:Any, 1}, i, e, x) = (a[i] = x; nothing)
@inline _set_element!(a::AbstractArray{<:Any, 2}, i, e, x) = (a[i, e] = x; nothing)
@inline _set_element!(a::AbstractArray{<:Any, 3}, i, e, x) =
    (a[i, mod1(e, size(a, 2)), cld(e, size(a, 2))] = x; nothing)

# Number of values in a row of floes, over all fields
_values_per_floe(floes::FixedWidthFloes) = sum(fieldnames(FixedWidthFloes)) do name
    field = getfield(floes, name)
    field isa AbstractArray ? _row_length(field) : 0
end

#=
Add the new ghosts of floe i to its list of ghosts. If floe i's centroid is outside of the
domain, swap places with its last new ghost, the copy of floe i, so that the floe in use is
the one inside the domain. Note that this "swap" is a swap of coordinates, not an exchange
of rows in the Floes array.
=#
function _link_ghosts!(floes::FixedWidthFloes, i, counts, offsets, axis, L, min_val, max_val)
    nnew = counts[i]
    nnew == 0 && return
    # rows of the new ghosts: before + 1, ..., before + nnew, as Int32 like the index arrays
    before = Int32(floes.n_floes) + offsets[i] - nnew
    nghosts = floes.num_ghosts[i]
    for k in Int32(1):nnew
        floes.ghosts[i, nghosts + k] = before + k
    end
    floes.num_ghosts[i] = nghosts + nnew
    c = floes.centroid[i, axis]
    if c < min_val
        _translate_floe!(floes, i, _along_axis(axis, L)...)
        _translate_floe!(floes, before + nnew, _along_axis(axis, -L)...)
    elseif max_val < c
        _translate_floe!(floes, i, _along_axis(axis, -L)...)
        _translate_floe!(floes, before + nnew, _along_axis(axis, L)...)
    end
    return
end

# A translation by Δ along an axis (1 = x, 2 = y), as (Δx, Δy)
_along_axis(axis, Δ) = axis == 1 ? (Δ, zero(Δ)) : (zero(Δ), Δ)

#=
Remove the ghosts that `add_ghosts!` added: keep the first `n_init_floes` floes, which
are the floes without ghosts, and empty their lists of ghosts. Floes that
swapped places with a ghost keep their new place.

Returns the floes without ghosts, which share the arrays of `floes`: replace `floes` with
them. The kernel is launched asynchronously. The rows of the ghosts keep their values (they
aren't zero and their status isn't 0), so fill them before using them.
=#
function remove_ghosts!(floes::FixedWidthFloes, n_init_floes, backend)
    floes = set_n_floes(floes, n_init_floes)
    launch_per_floe!(_clear_ghosts!, backend, floes)
    return floes
end

function _clear_ghosts!(floes::FixedWidthFloes, i)
    floes.num_ghosts[i] = Int32(0)
    _zero_row!(floes.ghosts, i)
    return
end

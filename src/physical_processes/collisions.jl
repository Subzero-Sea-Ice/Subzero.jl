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
        floes.overarea[i] = FT(0)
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

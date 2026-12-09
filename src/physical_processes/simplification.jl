# Functions to simplify and reduce individual floes and floe list. 

#=
Dissolve given floe into dissolved ocean matrix.
Inputs:
    floe        <Union{Floe, LazyRow{Floe}}> single floe
    grid        <RegRectilinearGrid> model's grid
    domain      <Domain> model's domain
    dissolved    <Matrix{AbstractFloat}> ocean's dissolved field
Outputs:
    None. Update dissolved matrix with given floe's mass and mark floe for
    removal.
=#
function dissolve_floe!(floe, grid::RegRectilinearGrid, domain, dissolved)
    xidx, yidx = find_grid_cell_index(
        floe.centroid[1],
        floe.centroid[2],
        grid,
    )
    # Wrap indexes around grid if bounds are periodic 
    xidx = shift_cell_idx(xidx, grid.Nx + 1, domain.east)
    yidx = shift_cell_idx(yidx, grid.Ny + 1, domain.north)
    # If centroid is within bounds after wrapping, add mass to dissolved
    if 0 < xidx <= grid.Nx && 0 < yidx <= grid.Ny
        dissolved[yidx, xidx] += floe.mass
    end
    return
end

"""
    smooth_floes!(...)

Smooths floe coordinates for floes with more vertices than the maximum
allowed number. Uses Ramer–Douglas–Peucker algorithm with a user-defined
tolerance. If new shape causes overlap greater with another floe greater than
the maximum percentage allowed, mark the two floes for fusion.

## _Positional arguments_
- $FLOES_DEF
- $TOPO_FIELD
- `simp_settings::SimplificationSettings`: simulation's simplification settings
- `collision_settings::CollisionSettings`: simulation's collision settings
- $ΔT_DEF
- `rng::RandomNumberGenerator`:: random number generator
"""
function smooth_floes!(
    floes::StructArray{Floe{FT}},
    topography,
    simp_settings,
    collision_settings,
    floe_settings,
    Δt,
    rng,
) where {FT <: AbstractFloat}
    FT_area_poly(p) = area_poly(p, FT)
    for i in eachindex(floes)
        if GI.npoint(GI.getexterior(floes.poly[i])) > simp_settings.max_vertices
            poly_list = [simplify_poly(floes.poly[i], simp_settings.tol)]
            if !isempty(topography)
                poly_list = diff_polys(make_multipolygon(poly_list), make_multipolygon(topography.poly), FT)
            end
            simp_poly =
                if length(poly_list) == 1
                    poly_list[1]
                else
                    areas = [area_poly(p, FT) for p in poly_list]
                    _, max_idx = findmax(areas)
                    poly_list[max_idx]
                end
            x_tmp, y_tmp = floes.centroid[i]
            moment_tmp = floes.moment[i]
            replace_floe!(
                get_floe(floes, i),
                simp_poly,
                floes.mass[i],
                floe_settings,
                rng,
            )
            # conserve momentum
            conserve_momentum_change_floe_shape!(
                floes.mass[i],
                moment_tmp,
                x_tmp,
                y_tmp,
                Δt,
                get_floe(floes, i),
            )
            # Mark interactions for fusion
            for j in eachindex(floes)
                if i != j && floes.status[j].tag != remove && _potential_interaction(
                    floes.centroid[i],
                    floes.centroid[j],
                    floes.rmax[i],
                    floes.rmax[j],
                )
                    if floes.status[j].tag == fuse && i in floes.status[j].fuse_idx
                        floes.status[i].tag = fuse
                        push!(floes.status[i].fuse_idx, j)
                    else
                        jpoly = floes.poly[j]
                        intersect_area = sum(FT_area_poly, intersect_polys(simp_poly, jpoly, FT); init = 0.0)
                        if intersect_area/area_poly(jpoly, FT) > collision_settings.floe_floe_max_overlap
                            floes.status[i].tag = fuse
                            push!(floes.status[i].fuse_idx, j)
                        end
                    end
                end
            end
        end
    end
    return
end

#=
Fuses two floes together if they intersect and replaces the larger of the two
floes with their union. Mass and momentum are conserved.
Inputs:
    keep_floe           <Union{Floe, LazyRow{Floe}}> first floe
    remove_floe         <Union{Floe, LazyRow{Floe}}> second floe
    floe_settings       <FloeSettings> simulation's settings to make new floes
    prefuse_max_floe_id <Int> maximum floe ID used yet in simulation
    rng                 <RNG> random number generator
Outputs:
    If floes are not intersecting, no changes. If intersecing, the fused floe
    replaces the larger of the two floes and the smaller floe is marked for
    removal.
    Note that the smaller floe's ID is NOT updated!
=#
function fuse_two_floes!(
    keep_floe::FloeType{FT},
    remove_floe,
    Δt,
    floe_settings,
    prefuse_max_floe_id,
    rng,
) where FT
    # Create new polygon if they fuse
    rmholes!(keep_floe.poly)
    rmholes!(remove_floe.poly)
    poly1 = keep_floe.poly
    poly2 = remove_floe.poly
    new_poly_list = union_polys(poly1, poly2, FT)
    if length(new_poly_list) == 1  # if they fused, they will make one polygon
        new_poly = new_poly_list[1]
        rmholes!(new_poly)
        # mark smaller floe for removal
        remove_floe.status.tag = remove
        # record as value will change with replace
        mass_tmp = keep_floe.mass
        moment_tmp = keep_floe.moment
        x_tmp, y_tmp = keep_floe.centroid
        # give keep_floe new shape
        replace_floe!(
            keep_floe,
            new_poly,
            keep_floe.mass + remove_floe.mass,
            floe_settings,
            rng,
        )
        # conserve momentum
        conserve_momentum_change_floe_shape!(
            mass_tmp,
            moment_tmp,
            x_tmp,
            y_tmp,
            Δt,
            keep_floe,
            remove_floe,
        )
        # Update stress history
        keep_floe.stress_accum .= (1/keep_floe.mass) * (
            keep_floe.stress_accum * mass_tmp .+
            remove_floe.stress_accum * remove_floe.mass
        )
        keep_floe.stress_instant = (1/keep_floe.mass) * (
            keep_floe.stress_instant * mass_tmp + 
            remove_floe.stress_instant * remove_floe.mass)
        # Update IDs
        if 0 < keep_floe.id <= prefuse_max_floe_id
            push!(keep_floe.parent_ids, keep_floe.id)
        end
        if 0 < remove_floe.id <= prefuse_max_floe_id
            push!(keep_floe.parent_ids, remove_floe.id)
        end
    end
    return
end

"""
    fuse_floes!(...)

Fuse all floes marked for fusion by combining them into one floe and adjusting shapes/mass/etc as needed.
"Fused" floe marked for removal.

Two floes marked to fuse through a ghost floe lie on opposite sides of a periodic
boundary of the `domain`. The smaller one is then moved through the boundary, next to the
larger one, to fuse with it.

## _Positional arguments_
- $FLOES_DEF
- `max_floe_id::Int`: maximum floe id in simulation
- $FLOE_SETTINGS_DEF
- $ΔT_DEF
- `rng::RandomNumberGenerator`:: random number generator
- `domain::Union{Domain, Nothing}`: the simulation's domain (default `nothing`: floes aren't
  moved through periodic boundaries)
"""
function fuse_floes!(
    floes::StructArray{<:Floe{FT}},
    max_floe_id,
    floe_settings,
    Δt,
    rng,
    domain = nothing,
) where FT
    prefuse_max_floe_id = max_floe_id
    for i in eachindex(floes)
        if floes.status[i].tag == fuse
            for j in floes.status[i].fuse_idx
                #= Skip if either floe is marked for removal, e.g. because it has already
                been fused into another floe: floe i can have been fused into an earlier j
                of its fuse_idx =#
                if floes.status[i].tag != remove && floes.status[j].tag != remove
                    keep_idx, remove_idx = floes.area[i] < floes.area[j] ?
                        (j, i) : (i, j)
                    #= Floes that fuse through a ghost lie on opposite sides of a periodic
                    boundary: the floe to remove is then copied and moved next to the
                    floe to keep, and the copy fuses =#
                    remove_floe = get_floe(floes, remove_idx)
                    Δx, Δy = _periodic_shift(domain, floes.centroid[keep_idx],
                        floes.centroid[remove_idx])
                    if Δx != 0 || Δy != 0
                        remove_floe = deepcopy_floe(remove_floe)
                        _translate_floe!(FT, remove_floe, Δx, Δy)
                    end
                    fuse_two_floes!(
                        get_floe(floes, keep_idx),
                        remove_floe,
                        Δt,
                        floe_settings,
                        prefuse_max_floe_id,
                        rng,
                    )
                    # a copy's removal mark from the fuse goes to the copied floe
                    floes.status[remove_idx].tag = remove_floe.status.tag
                    max_floe_id += 1
                    floes.id[keep_idx] = max_floe_id
                end
            end
        end
    end
    return max_floe_id
end

#=
The shift (Δx, Δy) that moves a floe with centroid `from` through the periodic boundaries of
the `domain` to the place closest to the centroid `to`. In each periodic direction, it is
the difference of the centroids, rounded to a multiple of the domain's length L. Centroids
lie inside the domain, so the shift is -L, 0 or L: floes that touched through a ghost are
about L apart and are moved next to each other, while neighbouring floes are less than L/2
apart and are not moved. It is 0 in directions without periodic boundaries, and if there
is no `domain`. This assumes floes much smaller than the domain: for a floe wider than about
3/4 of the domain, the closest place may not be where the two floes touch.
=#
_periodic_shift(::Nothing, to, from) = (zero(eltype(to)), zero(eltype(to)))
_periodic_shift(domain::Domain, to, from) = (
    _periodic_shift(domain.east, domain.west, to[1] - from[1]),
    _periodic_shift(domain.north, domain.south, to[2] - from[2]),
)
function _periodic_shift(max_bound::PeriodicBoundary, min_bound::PeriodicBoundary, d)
    L = max_bound.val - min_bound.val
    return L * round(d / L)
end
_periodic_shift(max_bound, min_bound, d) = zero(d)

"""
    remove_floes!(...)

Remove floes marked for removal and dissolve floes smaller than minimum floe
area if the dissolve setting is on.

## _Positional arguments_
- $FLOES_DEF
- $GRID_DEF
- $DOMAIN_DEF
- `dissolved::Matrix{AbstractFloat}`: ocean's dissolved field
- $FLOE_SETTINGS_DEF
"""
function remove_floes!(
    floes,
    grid,
    domain,
    dissolved,
    floe_settings,
)
    for i in reverse(eachindex(floes))
        if floes.status[i].tag != remove && (
            floes.area[i] < floe_settings.min_floe_area ||
            floes.height[i] < floe_settings.min_floe_height
        )
            # Dissolve small/thin floes and add mass to ocean
            dissolve_floe!(
                get_floe(floes, i),
                grid,
                domain,
                dissolved,
            )
            # remove dissolved floes
            StructArrays.foreachfield(
                    field -> deleteat!(field, i),
                    floes,
            )
        elseif floes.status[i].tag == remove
            StructArrays.foreachfield(
                    field -> deleteat!(field, i),
                    floes,
            )
        else  # reset continuing floes' status
            floes.status[i].tag = active
            empty!(floes.status[i].fuse_idx)
        end
    end
    return
end

"""
    simplify_floes!(...)

Simplify the floe list be smoothing vertices, fusing floes, dissolving floes,
and removing floes as needed. Updates floe list and removes floe that won't
continue to the next timestep.

## _Positional arguments_
- $MODEL_DEF
- `max_floe_id::Int`: maximum floe id in simulation
- `simp_settings::SimplificationSettings`: simulation's simplification settings
- `collision_settings::CollisionSettings`: simulation's collision settings
- $FLOE_SETTINGS_DEF
- $ΔT_DEF
- `rng::RandomNumberGenerator`:: random number generator
"""
function simplify_floes!(
    model,
    max_floe_id,
    simp_settings,
    collision_settings,
    floe_settings,
    Δt,
    rng,
)
    # Smooth coordinates to reduce total number of vertices
    if simp_settings.smooth_vertices_on
        smooth_floes!(
            model.floes,
            model.domain.topography,
            simp_settings,
            collision_settings,
            floe_settings,
            Δt,
            rng,
        )
    end
    # Fuse floes that have been marked for fusion
    max_floe_id = fuse_floes!(
        model.floes,
        max_floe_id,
        floe_settings,
        Δt,
        rng,
        model.domain,
    )

    # Remove floes marked for removal and dissolving
    remove_floes!(
        model.floes,
        model.grid,
        model.domain,
        model.ocean.dissolved,
        floe_settings,
    )
    return max_floe_id
end
# # One Floe versus a Block of Bonded Floes
# This example compares two ways of making the same piece of ice. At the top of the domain is one square
# floe. At the bottom is a square of the same size, made of 3×3 smaller square floes that are bonded to
# each other along their shared edges. Both are forced by the same wind, with the ocean at rest.
#
# The wind drag and the ocean drag on each floe both scale with the floe's area, and so does
# its mass. So every small floe should accelerate exactly like the big floe. The bonds see no relative
# motion, and the block should move like the single floe. At the end, we check this with the
# velocities and the bond forces from the output.

using Subzero, CairoMakie, GeoInterfaceMakie
using JLD2, Random

# ## User Inputs
const FT = Float64      # Float type used to run simulation
const L = 1.2e4         # domain size (m)
const S = 3e3           # side length of the single floe, and of the block of floes (m)
const n = 3             # the block is n × n small floes
const h = 1.0           # floe height (m)
const u_atm = 10.0      # wind speed in the x-direction (m/s)
const Δt = 5.0          # timestep (s)
const nΔt = 4000;       # number of timesteps to run (2 hours)

# ## Grid and Domain Creation
# The east and west boundaries are periodic, so floes that leave through the east boundary come back in through
# the west boundary. The north and south boundaries are closed walls, which the floes never reach.
grid = RegRectilinearGrid(FT; x0 = 0.0, xf = L, y0 = 0.0, yf = L, Δx = 5e2, Δy = 5e2)
nboundary = CollisionBoundary(North, FT; grid)
sboundary = CollisionBoundary(South, FT; grid)
eboundary = PeriodicBoundary(East; grid)
wboundary = PeriodicBoundary(West; grid)
domain = Domain(; north = nboundary, south = sboundary, east = eboundary, west = wboundary)

# ## Ocean and Atmosphere Creation
# The ocean is at rest and the wind blows in the positive x-direction everywhere.
ocean = Ocean(FT; grid, u = 0.0, v = 0.0, temp = 0.0)
atmos = Atmos(FT; grid, u = u_atm, v = 0.0, temp = -1.0)

# ## Floe Creation
# The single floe is placed in the top part of the domain. The block of small floes is placed in the
# bottom part, directly below it. All of the floes have the same x-range, so it is easy to compare them.
# The wind blows the floes towards the periodic east boundary, so they move through it. When a floe
# is partly across the boundary, a copy of it (a ghost floe) appears on the other side of the domain. The
# bonds between the small floes are kept across the boundary.
# Each floe is a square given by its lower left corner `(x, y)` and its side `s`. The corners are
# counter-clockwise, and each ring is closed by repeating the first corner.
square(x, y, s) = [[(x, y), (x + s, y), (x + s, y + s), (x, y + s), (x, y)]]
x0 = 8e3   # the floes start 1 km from the east boundary and are blown through it
single = square(x0, 8e3, S)
s = S / n
block = [square(x0 + i * s, 1e3 + j * s, s) for j in 0:n-1 for i in 0:n-1]
coords = vcat([single], block)   # a list of polygons: the single floe first, then the small floes

# Floe 1 is the single floe, and floes 2 to 10 are the small floes of the block. The default minimum floe
# area is larger than the area of one small floe, so we make it smaller.
floe_settings = FloeSettings(
    subfloe_point_generator = SubGridPointsGenerator(FT; grid, npoint_per_cell = 2),
    min_floe_area = 1e5,
)
floe_generator = CoordinateListFieldGenerator(FT; coords, hmean = h, Δh = 0.0)
floe_arr = initialize_floe_field(FT; generator = floe_generator, domain, rng = Xoshiro(1), floe_settings)

# The small floes are bonded along their shared edges, and the single floe has no bonds. A 3×3 block has
# 12 shared edges.
nbonds = sum(count(>(0), b) for b in floe_arr.bonds) ÷ 2
println("$(length(floe_arr)) floes, $nbonds bonds")
@assert nbonds == 2 * n * (n - 1)
@assert all(<=(0), floe_arr.bonds[1])

# The mass of the block is the same as the mass of the single floe.
println("mass of single floe: ", floe_arr.mass[1], " kg, mass of block: ", sum(floe_arr.mass[2:end]), " kg")

# ## Model, Constants and Settings
model = Model(; grid, ocean, atmos, domain, floes = floe_arr)
modulus = 1.5e3 * (sum(sqrt.(floe_arr.area)) / length(floe_arr) + minimum(sqrt.(floe_arr.area)))
# The Coriolis frequency `f` and the ocean turning angle `turnθ` are set to zero, so the floes only move in the x-direction.
consts = Constants(FT; E = modulus, f = 0.0, turnθ = 0.0)

# Bonds are on and the bond strengths are very large, so that no bond breaks. Collisions are off, so that the
# small floes do not push on each other where they touch, and there is no fracture, welding or
# ridging.
bond_settings = BondSettings(FT; bonds_on = true, ζ_b = 0.95)
bond_fracture_settings = Bond_FractureSettings(FT; σt_max_bond = 1e10, σc_max_bond = 1e10, τ_max_bond = 1e10)
collision_settings = CollisionSettings(FT; collisions_on = false)

# ## Output Creation
dir = "bonded_vs_single_floe"
init_fn, floe_fn = "bonded_vs_single_floe_init_state.jld2", "bonded_vs_single_floe_floes.jld2"
initwriter = InitialStateOutputWriter(dir = dir, filename = init_fn, overwrite = true)
floewriter = FloeOutputWriter(20, dir = dir, filename = floe_fn, overwrite = true)
writers = OutputWriters(initwriter, floewriter)

# ## Simulation Creation
simulation = Simulation(;
    model,
    consts,
    writers,
    Δt,
    nΔt,
    floe_settings,
    bond_settings,
    bond_fracture_settings,
    collision_settings,
    verbose = true,
    rng = Xoshiro(1),
)

# ## Running the Simulation
@time run!(simulation)

# ## Plotting the Simulation
plot_sim(
    joinpath(dir, floe_fn), joinpath(dir, init_fn), Δt, joinpath(dir, "bonded_vs_single_floe.mp4");
    plot_broken_bonds = false, bond_legend = false,
)

# ```@raw html
# <video width="auto" controls autoplay loop>
# <source src="../bonded_vs_single_floe/bonded_vs_single_floe.mp4" type="video/mp4">
# </video>
# ```

# ## Comparing the Single Floe and the Block
# From the output file, we get the `x`-velocity of the single floe and of each small floe. The velocity of the center of
# mass of the block is the mass-weighted average of the velocities of the small floes. We also get the
# `x`-displacement of the center of mass of the block and the largest bond force in the block at every output step.
#
# Floes that cross the periodic boundary also have ghost floes in the output, with the same `id` and a nonzero
# `ghost_id`. We only use the original floes (`ghost_id == 0`). When a floe passes through the boundary, its
# `x`-position jumps from the east side to the west side. So we use displacements from the starting position,
# and `wrap` brings a displacement back to the range of half a domain around zero.
wrap(d) = d - L * round(d / L)
file = jldopen(joinpath(dir, floe_fn))
steps = sort(parse.(Int, keys(file["u"])))
t = steps .* Δt
nblock = n^2
u_single = zeros(length(steps))
u_block = zeros(nblock, length(steps))
u_com = zeros(length(steps))
dx_single = zeros(length(steps))
dx_com = zeros(length(steps))
bond_force_max = zeros(length(steps))
x_start = Float64[]   # starting x-positions of floes 1 to nblock + 1
for (j, step) in enumerate(steps)
    key = string(step)
    ids, gids = file["id"][key], file["ghost_id"][key]
    u, m, c, bf = file["u"][key], file["mass"][key], file["centroid"][key], file["bond_force"][key]
    idx = [findfirst(i -> ids[i] == id && gids[i] == 0, eachindex(ids)) for id in 1:nblock+1]
    i1, iblock = idx[1], idx[2:end]
    x = [c[i][1] for i in idx]
    j == 1 && append!(x_start, x)
    dx = wrap.(x .- x_start)
    u_single[j] = u[i1]
    u_block[:, j] = u[iblock]
    u_com[j] = sum(m[iblock] .* u[iblock]) / sum(m[iblock])
    dx_single[j] = dx[1]
    dx_com[j] = sum(m[iblock] .* dx[2:end]) / sum(m[iblock])
    bond_force_max[j] = maximum(maximum(abs, bf[i]) for i in iblock)
end
close(file)

# How different are the two? These are the largest differences over all output steps.
println("Final velocity of single floe: ", u_single[end], " m/s")
println("Largest difference between a small floe and the single floe: ", maximum(abs.(u_block .- u_single')), " m/s")
println("Largest difference between the center of mass of the block and the single floe: ", maximum(abs.(u_com .- u_single)), " m/s")
println("Largest difference in displacement: ", maximum(abs.(dx_com .- dx_single)), " m")
println("Total displacement of single floe: ", dx_single[end], " m")
println("Largest bond force: ", maximum(bond_force_max), " N")

# The figure shows the velocity of the single floe, the small floes and the center of mass of the block (left),
# and the error of each small floe compared with the single floe, in percent (right).
fig = Figure(size = (900, 380))
ax1 = Axis(fig[1, 1]; xlabel = "time (s)", ylabel = "x-velocity (m/s)", title = "Single floe and block")
for i in 1:nblock
    lines!(ax1, t, u_block[i, :]; color = (:royalblue, 0.5), linewidth = 1.5, label = i == 1 ? "small floes" : nothing)
end
lines!(ax1, t, u_single; color = (:black, 0.4), linewidth = 6, label = "single floe")
lines!(ax1, t, u_com; color = :darkorange, linewidth = 2, linestyle = :dash, label = "center of mass of block")
axislegend(ax1; position = :rb)
# The error is relative to the velocity of the single floe, so it is not defined at the start, when the
# floes are at rest. It is only plotted once the floes are moving.
moving = abs.(u_single) .> 1e-8
err_percent = (u_block .- u_single') ./ u_single' .* 100
println("Largest error of a small floe: ", maximum(abs.(err_percent[:, moving])), " %")
ax2 = Axis(fig[1, 2]; xlabel = "time (s)", ylabel = "error (%)", title = "Error of small floes relative to single floe")
for i in 1:nblock
    lines!(ax2, t[moving], err_percent[i, moving]; color = (:royalblue, 0.5), linewidth = 1.5)
end
save(joinpath(dir, "bonded_vs_single_floe.png"), fig)
fig



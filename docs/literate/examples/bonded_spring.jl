using Subzero, CairoMakie, GeoInterfaceMakie
using JLD2, Random

# ## User Inputs
const FT = Float64     # Float type used to run simulation
const L = 2.4e3        # domain size (m)
const a = 1e3          # side length of each square floe (m)
const h = 1.0          # floe height (m)
const E = 1e7          # Young's modulus (Pa)
const A = 100.0        # amplitude of the oscillation (m)
const N = 1000;        # timesteps per oscillation period

# ## Grid and Domain Creation
# The domain is only a little larger than the two floes, so the stretching bond is easy to see in the video.
grid = RegRectilinearGrid(FT; x0 = 0.0, xf = L, y0 = 0.0, yf = L, Δx = 4e2, Δy = 4e2)
nboundary = CollisionBoundary(North, FT; grid)
sboundary = CollisionBoundary(South, FT; grid)
eboundary = CollisionBoundary(East, FT; grid)
wboundary = CollisionBoundary(West, FT; grid)
domain = Domain(; north = nboundary, south = sboundary, east = eboundary, west = wboundary)

# ## Ocean and Atmosphere Creation
# Still ocean and atmosphere. Coupling is turned off below as well.
ocean = Ocean(FT; grid, u = 0.0, v = 0.0, temp = 0.0)
atmos = Atmos(FT; grid, u = 0.0, v = 0.0, temp = -1.0)

# ## Floe Creation
# The floes are two squares, side by side, that share the edge at `x = 1200` m. The corners are given
# counter-clockwise, and each ring is closed by repeating the first corner. When the floe field is
# created, the shared edge is found and bonded.
x0, y0 = 0.5 * (L - 2a), 0.5 * (L - a)
square(x) = [[(x, y0), (x + a, y0), (x + a, y0 + a), (x, y0 + a), (x, y0)]]
coords = [square(x0), square(x0 + a)]

floe_settings = FloeSettings(
    subfloe_point_generator = SubGridPointsGenerator(FT; grid, npoint_per_cell = 2),
    min_floe_area = 1e5,
)
floe_generator = CoordinateListFieldGenerator(FT; coords, hmean = h, Δh = 0.0)
floe_arr = initialize_floe_field(FT; generator = floe_generator, domain, rng = Xoshiro(1), floe_settings)

# Check that each floe is bonded to the other one: a bond entry is the `id` of the neighbour on that edge.
@assert 2 in floe_arr.bonds[1] && 1 in floe_arr.bonds[2]

# ## The Analytical Solution
# The bond between two squares of side `a` and height `h` acts like a spring with stiffness `k = E h`.
# Both floes have the same mass `m`, so the relative displacement `x` of the floes (the distance
# between their centroids minus `a`) obeys
#
# ``\ddot x = -\frac{2k}{m}\, x``
#
# which is a harmonic oscillator with angular frequency ``\omega = \sqrt{2Eh/m}``. If the floes start at
# rest relative to the initial positions, with a relative velocity ``v_0 = A\omega``, then
#
# ``x(t) = A \sin(\omega t).``
m = floe_arr.mass[1]
ω = sqrt(2 * E * h / m)
period = 2π / ω
println("mass = $m kg, ω = $ω rad/s, period = $period s")

# The timestep is chosen so that one period takes `N` steps, and the simulation runs for two periods.
Δt = period / N
nΔt = 2N

# ## Initial Velocities
# The floes move away from each other, each with half of the relative velocity.
v0 = A * ω
floe_arr.u[1] = -v0 / 2
floe_arr.u[2] = v0 / 2

# ## Model, Constants and Settings
model = Model(; grid, ocean, atmos, domain, floes = floe_arr)
consts = Constants(FT; E = E)

# Bonds are on and are perfectly elastic (`ζ_b = 1`). Collisions and coupling with the ocean and
# atmosphere are off. The bond strengths are very large so that the bond never breaks.
bond_settings = BondSettings(FT; bonds_on = true, ζ_b = 1.0)
bond_fracture_settings = Bond_FractureSettings(FT; σt_max_bond = 1e10, σc_max_bond = 1e10, τ_max_bond = 1e10)
collision_settings = CollisionSettings(FT; collisions_on = false)
coupling_settings = CouplingSettings(; coupling_on = false)

# ## Output Creation
dir = "bonded_spring"
init_fn, floe_fn = "bonded_spring_init_state.jld2", "bonded_spring_floes.jld2"
initwriter = InitialStateOutputWriter(dir = dir, filename = init_fn, overwrite = true)
floewriter = FloeOutputWriter(10, dir = dir, filename = floe_fn, overwrite = true)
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
    coupling_settings,
    verbose = true,
    rng = Xoshiro(1),
)

# ## Running the Simulation
@time run!(simulation)

plot_sim(joinpath(dir, floe_fn), joinpath(dir, init_fn), Δt, joinpath(dir, "bonded_spring.mp4"))

file = jldopen(joinpath(dir, floe_fn))
steps = sort(parse.(Int, keys(file["centroid"])))
x_sim = map(steps) do step
    key = string(step)
    ids = file["id"][key]
    centroids = file["centroid"][key]
    c1 = centroids[findfirst(==(1), ids)]
    c2 = centroids[findfirst(==(2), ids)]
    c2[1] - c1[1] - a
end
close(file)

t = steps .* Δt
x_exact = A .* sin.(ω .* t)
err = x_sim .- x_exact
println("Largest difference: $(round(maximum(abs, err) / A * 100; digits = 2))% of the amplitude")

fig = Figure(size = (900, 380))
ax1 = Axis(fig[1, 1]; xlabel = "time (s)", ylabel = "relative displacement x (m)", title = "Two bonded floes")
lines!(ax1, t, x_exact; color = (:black, 0.35), linewidth = 6, label = "analytical: A sin(ωt)")
lines!(ax1, t, x_sim; color = :royalblue, linewidth = 2, label = "simulation")
axislegend(ax1; position = :lb)
ax2 = Axis(fig[1, 2]; xlabel = "time (s)", ylabel = "difference (% of amplitude)", title = "Simulation − analytical")
lines!(ax2, t, err ./ A .* 100; color = :darkorange, linewidth = 2)
save(joinpath(dir, "bonded_spring_analytical.png"), fig)
fig

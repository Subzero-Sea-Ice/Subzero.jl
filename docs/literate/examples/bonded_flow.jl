using Subzero, CairoMakie, GeoInterfaceMakie
using JLD2, Random, Statistics

# ## User Inputs
const FT = Float64  # Float type used to run simulation
const Lx = 4e4      # domain x-length (m)
const Ly = 4e4      # domain y-length (m)
const Δgrid = 2e3   # grid cell edge-size (m)
const hmean = 0.25  # mean floe height (m)
const Δh = 0.0      # difference in floe heights - here all floes are the same height
const Δt = 20.0     # timestep (s) - a Float64 on this branch, see Simulation.Δt::FT
const nΔt = 3000;   # number of timesteps to run


grid = RegRectilinearGrid(FT; x0 = 0.0, xf = Lx, y0 = 0.0, yf = Ly, Δx = Δgrid, Δy = Δgrid)
nboundary = CollisionBoundary(North, FT; grid)
sboundary = CollisionBoundary(South, FT; grid)
eboundary = CollisionBoundary(East, FT; grid)
wboundary = CollisionBoundary(West, FT; grid)
domain = Domain(; north = nboundary, south = sboundary, east = eboundary, west = wboundary)


u_y = transpose(range(0.0, 0.4, length = grid.Ny + 1))   # ocean fields are indexed [x, y]
uvels = repeat(u_y, outer = (grid.Nx + 1, 1))
ocean = Ocean(FT; grid, u = uvels, v = 0.0, temp = 0.0)
atmos = Atmos(FT; grid, u = 0.0, v = 0.0, temp = -1.0)


floe_settings = FloeSettings(
    subfloe_point_generator = SubGridPointsGenerator(FT; grid, npoint_per_cell = 2),
)
floe_generator = VoronoiTesselationFieldGenerator(
    FT;
    nfloes = 20,
    concentrations = [1.0],
    hmean,
    Δh,
    lloyd_iters = 5,
)
floe_arr = initialize_floe_field(FT; generator = floe_generator, domain, rng = Xoshiro(1), floe_settings)


nbonds = sum(count(>(0), b) for b in floe_arr.bonds) ÷ 2   # each bond is stored on both floes
println("$(length(floe_arr)) floes, $nbonds bonds")

# ## Model Creation
model = Model(; grid, ocean, atmos, domain, floes = floe_arr)
modulus = 1.5e3 * (mean(sqrt.(floe_arr.area)) + minimum(sqrt.(floe_arr.area)))
consts = Constants(FT; E = modulus)
bond_settings = BondSettings(FT; bonds_on = true, ζ_b = 0.95)
r_mean = mean(sqrt.(floe_arr.area ./ π))
bond_fracture_settings = Bond_FractureSettings(
    FT;
    σt_max_bond = 5e4,  # tensile strength (Pa)
    σc_max_bond = 5e5,  # compressive strength (Pa)
    τ_max_bond = 2e5,   # shear strength (Pa)
    h_mean = hmean,
    r_mean = r_mean,
)

dir = "bonded_flow"
init_fn, floe_fn = "bonded_flow_init_state.jld2", "bonded_flow_floes.jld2"
initwriter = InitialStateOutputWriter(dir = dir, filename = init_fn, overwrite = true)
floewriter = FloeOutputWriter(25, dir = dir, filename = floe_fn, overwrite = true)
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
    verbose = true,
    rng = Xoshiro(1),
)

@time run!(simulation)


final_bonds = simulation.model.floes.bonds
nbroken(mode) = sum(count(==(mode), b) for b in final_bonds) ÷ 2
println("Intact bonds: ", sum(count(>(0), b) for b in final_bonds) ÷ 2)
println("Broken in tension: ", nbroken(-1))
println("Broken in compression: ", nbroken(-2))
println("Broken in shear: ", nbroken(-3))

plot_sim(joinpath(dir, floe_fn), joinpath(dir, init_fn), Δt, joinpath(dir, "bonded_flow.mp4"))


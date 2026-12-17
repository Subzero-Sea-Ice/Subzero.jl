# timestep_coupling!: forces of the ocean and the atmosphere on the floes, from the floes'
# subfloe points on the grid. One-way coupling is ported: a KernelAbstractions kernel on
# FixedWidthFloes and the model moved to the device with  DeviceModel(model_CPU)

const COUPLING_FIELDS = (:fxOA, :fyOA, :trqOA, :hflx_factor)

# The grid, ocean, atmosphere and domain of `make_model(floes, n)`, in the float type FT, as
# a DeviceModel (still on the host). A `Model` would also need the floes in FT.
function coupling_model(FT, n)
    d = input()
    grid = RegRectilinearGrid(FT; x0 = 0, xf = ntiles(n) * d["Lx"], y0 = 0, yf = d["Ly"],
        Δx = d["Δgrid"], Δy = d["Δgrid"])
    domain = Domain(;
        north = PeriodicBoundary(North, FT; grid), south = PeriodicBoundary(South, FT; grid),
        east = PeriodicBoundary(East, FT; grid), west = PeriodicBoundary(West, FT; grid),
    )
    # The shear flow of make_model
    half_ny = fld(grid.Ny, 2)
    u_vec = [range(0, 0.5, length = half_ny); 0.5; range(0.5, 0, length = half_ny)]
    u = repeat(transpose(u_vec), outer = (grid.Nx + 1, 1))
    ocean = Ocean(FT; u, v = 0, temp = 0, grid)
    atmos = Atmos(FT; u = 0, v = 0, temp = -1, grid)
    return Subzero.DeviceModel(Subzero.DeviceRegRectilinearGrid(grid),
        Subzero.DeviceOcean(ocean), Subzero.DeviceAtmos(atmos), Subzero.DeviceDomain(domain))
end

register_step!(;
    title = "`timestep_coupling!`",
    # Every call overwrites the forces, so there's nothing to reset
    baseline = function (ctx)
        floes = load_floes(ctx.n)
        model = make_model(floes, ctx.n)
        consts, settings = input_constants(floes), CouplingSettings()
        fs = input_floe_settings(model.grid)
        trial = @bench(Subzero.timestep_coupling!($model, $(input_Δt()), $consts, $settings, $fs))
        record!(ctx, "timestep_coupling!", trial; primary = true)
    end,
    # Kernels only: the floes and the model are already on the device. Converting and
    # copying the floes is measured in 95_transfer. The forces are overwritten every call
    # and nothing else changes, so there's nothing to reset between samples.
    # Everything is in FT: one Float64 input would turn the Float32 maths into Float64.
    current = function (ctx, backend, FT)
        dev_floes = adapt(backend, to_float(FT, Subzero.FixedWidthFloes(load_floes(ctx.n))))
        dev_model = adapt(backend, coupling_model(FT, ctx.n))
        # One-way coupling uses neither E, the only constant that input_constants changes,
        # nor the floe settings
        consts, settings, fs = Constants(FT), CouplingSettings(), FloeSettings(FT)

        trial = @bench(begin
                Subzero.timestep_coupling!($dev_floes, $dev_model, $(input_Δt()),
                    $consts, $settings, $fs, $backend)
                KernelAbstractions.synchronize($backend)
            end)
        record!(ctx, "kernels", trial; FT, primary = true)
        free!(dev_floes)
    end,
    baseline_result = function (n)
        floes = load_floes(n)
        model = make_model(floes, n)
        Subzero.timestep_coupling!(model, input_Δt(), input_constants(floes), CouplingSettings(),
            input_floe_settings(model.grid))
        floe_fields(model.floes, COUPLING_FIELDS)
    end,
    # What timestep_sim! does around the call, including the copies between host and device
    current_result = function (n, backend)
        floes = load_floes(n)
        dev_floes = adapt(backend, Subzero.FixedWidthFloes(floes))
        dev_model = adapt(backend, coupling_model(Float64, n))
        Subzero.timestep_coupling!(dev_floes, dev_model, input_Δt(), Constants(Float64),
            CouplingSettings(), FloeSettings(Float64), backend)
        KernelAbstractions.synchronize(backend)
        Subzero.update_floes!(floes, adapt(Array, dev_floes))
        floe_fields(floes, COUPLING_FIELDS)
    end,
    float32 = true,
)

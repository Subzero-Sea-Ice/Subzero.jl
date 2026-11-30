#=
Plots the bond code against the analytical solutions used in test_physical_processes/test_bonds.jl.
Needs CairoMakie in the environment (it is already used by the Subzero plotting extension).
Writes bond_validation.png into the current directory.
=#
using Test, StructArrays, Subzero, CairoMakie
include(joinpath(@__DIR__, "test_physical_processes", "test_bonds.jl"))   # runs the tests, defines the helpers

a, h, E, ν = 1000.0, 1.0, 1e7, 0.3
consts = (E = E, ν = ν)
dt, nsteps = 10.0, 200
t = dt .* (1:nsteps)

# Run one case: set up the pair with `init!`, step it, and record `getter(floes)` after every step
function record_case(init!, getter; ζ = 1.0)
    floes = _bonds_make_pair(; a, h)
    init!(floes)
    out = zeros(nsteps)
    for n in 1:nsteps
        _bonds_step!(floes, consts, dt, (ζ_b = ζ,))
        out[n] = getter(floes)
    end
    return out
end

V, ω = 1e-3, 1e-4
G = E * h / (2 * (1 + ν))

tension_code = record_case(f -> (f.u[2] = V), f -> f.bond_force[1][1])
tension_exact = E * h * V .* t

shear_code = record_case(f -> (f.v[2] = V), f -> f.bond_force[1][2])
shear_exact = G * V .* t

bending_code = record_case(f -> (f.ξ[2] = ω; f.v[2] = ω * a / 2), f -> f.bond_trq[1])
bending_exact = E * h * a^2 / 12 * ω .* t

# Free spring: relative displacement of the two floes over two periods
function oscillator_trajectory(N; A = 1.0)
    floes = _bonds_make_pair(; a, h)
    m = floes.mass[1]
    ωs = sqrt(2 * E * h / m)
    dts = 2π / ωs / N
    floes.u[1] = -A * ωs / 2
    floes.u[2] = A * ωs / 2
    ts = dts .* (1:2N)
    x = zeros(2N)
    for n in 1:2N
        _bonds_step!(floes, consts, dts, (ζ_b = 1.0,))
        for i in 1:2
            floes.u[i] += floes.bond_force[i][1] / floes.mass[i] * dts
        end
        for i in 1:2
            _bonds_shift_x!(floes, i, floes.u[i] * dts)
        end
        x[n] = floes.centroid[2][1] - floes.centroid[1][1] - a
    end
    return ts ./ (2π / ωs), x, A .* sin.(ωs .* ts)       # time in periods
end
T1, x1, x_exact = oscillator_trajectory(1000)
T2, x2, _ = oscillator_trajectory(2000)
_, _, x2_exact = oscillator_trajectory(2000)

fig = Figure(size = (1000, 800))
function panel!(pos, title, ylabel, tvals, code, exact; xlabel = "time (s)")
    ax = Axis(pos; title, xlabel, ylabel)
    lines!(ax, tvals, exact; color = :black, linewidth = 4, label = "analytical")
    lines!(ax, tvals, code; color = :red, linestyle = :dash, linewidth = 2, label = "code")
    axislegend(ax; position = :lt)
    return ax
end
panel!(fig[1, 1], "Tension (floe 2 pulled away at constant speed)", "normal force on floe 1 (N)", t, tension_code, tension_exact)
panel!(fig[1, 2], "Shear (floe 2 slides along the edge)", "tangential force on floe 1 (N)", t, shear_code, shear_exact)
panel!(fig[2, 1], "Bending (relative rotation)", "bond torque on floe 1 (N m)", t, bending_code, bending_exact)
ax = Axis(fig[2, 2]; title = "Free spring (two floes oscillating)", xlabel = "time (periods)", ylabel = "relative displacement (m)")
lines!(ax, T2, x2_exact; color = :black, linewidth = 4, label = "analytical")
lines!(ax, T1, x1; color = :orange, linewidth = 2, label = "code, 1000 steps/period")
lines!(ax, T2, x2; color = :red, linestyle = :dash, linewidth = 2, label = "code, 2000 steps/period")
axislegend(ax; position = :lb)

save("bond_validation.png", fig)
println("saved ", abspath("bond_validation.png"))

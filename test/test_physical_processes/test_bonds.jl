#=
Analytical tests of the bond force code (no fracture involved).
Setup: two identical square floes (side a, height h) sharing the edge x = a
    floe 1 = [0, a] x [0, a]      floe 2 = [a, 2a] x [0, a]
The bond model (timestep_bonds!) accumulates, once per step and per bond,
    Fn_n = k  * v_rel_n * dt + ζ_b * Fn_{n-1}     k  = E * A_b / L          (A_b = Lb * h)
    Ft_n = G  * v_rel_t * dt + ζ_b * Ft_{n-1}     G  = E / (2(1+ν)) * A_b / L
    M_n  = kθ * Δω      * dt + ζ_b * M_{n-1}      kθ = E * I_z / L,  I_z = h * Lb^3 / 12
with L = distance between the floe centroids. For squares Lb = L = a, so
    k = E h,   G = E h / (2(1+ν)),   kθ = E h a^2 / 12.
With ζ_b = 1 these are exactly Hooke's law for a spring (force = k * accumulated relative displacement).
=#

# Two squares sharing the edge x = a, with ids and bonds set up as in initialize_floe_field
function _bonds_make_pair(; a = 1000.0, h = 1.0)
    sq(x0) = [[[x0, 0.0], [x0 + a, 0.0], [x0 + a, a], [x0, a], [x0, 0.0]]]   # counter-clockwise
    floes = StructArray{Floe{Float64}}(undef, 0)
    push!(floes, Floe{Float64}(sq(0.0), h))
    push!(floes, Floe{Float64}(sq(a), h))
    floes.id .= 1:2
    Subzero.calculate_bonds!(floes)
    return floes
end

_bonds_step!(floes, consts, dt, bs) = Subzero.timestep_bonds!(floes, nothing, consts, dt, 0.0, bs)

# Moves floe i by dx along x. Only `coords` and `centroid` are updated, which is all the bond code reads.
function _bonds_shift_x!(floes, i, dx)
    floes.coords[i] = [[[p[1] + dx, p[2]] for p in ring] for ring in floes.coords[i]]
    floes.centroid[i][1] += dx
    return
end

# Two floes bonded along one edge, kicked apart/together and left to oscillate (free spring):
#   reduced mass μ = m/2,  ω = sqrt(k/μ) = sqrt(2 E h / m),  relative displacement x(t) = (v0/ω) sin(ω t)
function _bonds_run_oscillator(; N, a = 1000.0, h = 1.0, E = 1e7, ν = 0.3, A = 1.0)
    floes = _bonds_make_pair(; a, h)
    consts = (E = E, ν = ν)
    bs = (ζ_b = 1.0,)
    m = floes.mass[1]
    ω = sqrt(2 * E * h / m)
    dt = 2π / ω / N
    v0 = A * ω                       # amplitude A of the relative displacement (strain A / a)
    floes.u[1] = -v0 / 2
    floes.u[2] = v0 / 2
    err = 0.0
    mom = 0.0
    for n in 1:2N                    # two periods
        _bonds_step!(floes, consts, dt, bs)
        for i in 1:2
            floes.u[i] += floes.bond_force[i][1] / floes.mass[i] * dt
        end
        for i in 1:2
            _bonds_shift_x!(floes, i, floes.u[i] * dt)
        end
        x = floes.centroid[2][1] - floes.centroid[1][1] - a
        err = max(err, abs(x - A * sin(ω * n * dt)) / A)
        mom = max(mom, abs(sum(floes.mass .* floes.u)))
    end
    return err, mom, m * v0
end

@testset "Bonds: analytical checks (two floes sharing one edge)" begin
    a, h = 1000.0, 1.0
    E, ν = 1e7, 0.3
    consts = (E = E, ν = ν)
    dt, nsteps = 10.0, 20

    @testset "Setup" begin
        floes = _bonds_make_pair(; a, h)
        @test 2 in floes.bonds[1]
        @test 1 in floes.bonds[2]
        @test count(!=(0), floes.bonds[1]) == 1     # only the shared edge is bonded
        @test count(!=(0), floes.bonds[2]) == 1
    end

    @testset "Tension: Fn = E h V t (Hooke, ζ_b = 1)" begin
        V = 1e-3
        floes = _bonds_make_pair(; a, h)
        floes.u[2] = V                              # floe 2 moves away from floe 1
        for n in 1:nsteps
            _bonds_step!(floes, consts, dt, (ζ_b = 1.0,))
            F = E * h * V * n * dt
            @test floes.bond_force[1][1] ≈  F rtol = 1e-8   # floe 1 is pulled towards floe 2
            @test floes.bond_force[2][1] ≈ -F rtol = 1e-8   # equal and opposite
            @test abs(floes.bond_force[1][2]) ≤ 1e-8 * F
            @test abs(floes.bond_trq[1]) ≤ 1e-8 * F * a    # force acts through the centroid line
        end
    end

    @testset "Shear: Ft = G V t, with the torque of the couple" begin
        V = 1e-3
        G = E * h / (2 * (1 + ν))
        floes = _bonds_make_pair(; a, h)
        floes.v[2] = V                              # floe 2 slides along the shared edge
        for n in 1:nsteps
            _bonds_step!(floes, consts, dt, (ζ_b = 1.0,))
            F = G * V * n * dt
            @test floes.bond_force[1][2] ≈  F rtol = 1e-8
            @test floes.bond_force[2][2] ≈ -F rtol = 1e-8
            @test abs(floes.bond_force[1][1]) ≤ 1e-8 * F
            # the force acts at the edge midpoint, a/2 from each centroid; both floes get the same-sign torque
            @test floes.bond_trq[1] ≈ a / 2 * F rtol = 1e-8
            @test floes.bond_trq[2] ≈ a / 2 * F rtol = 1e-8
        end
    end

    @testset "Bending: M = E h a^2 / 12 * Δω * t (no linear relative velocity-Pure bending)" begin
        ω = 1e-4
        floes = _bonds_make_pair(; a, h)
        floes.ξ[2] = ω
        floes.v[2] = ω * a / 2      # floe 2 rotates about the bond midpoint, so v_rel at the midpoint is 0
        for n in 1:nsteps
            _bonds_step!(floes, consts, dt, (ζ_b = 1.0,))
            M = E * h * a^2 / 12 * ω * n * dt
            @test floes.bond_trq[1] ≈  M rtol = 1e-8
            @test floes.bond_trq[2] ≈ -M rtol = 1e-8
            scale = E * h * ω * a * dt                   # size of the force a 1e-4 rad/s relative motion would give
            @test abs(floes.bond_force[1][1]) ≤ 1e-9 * scale #Pure bending -> bond forces are zero, formula is just a reference, not real
            @test abs(floes.bond_force[1][2]) ≤ 1e-9 * scale
        end
    end

    @testset "Rigid-body rotation: no relative motion, so no bond force or moment" begin
        ω = 1e-4
        cx, cy = a, 0.5a                         # Bond midpoint center of rotation
        floes = _bonds_make_pair(; a, h)
        for i in 1:2
            floes.u[i] = -ω * (floes.centroid[i][2] - cy)
            floes.v[i] =  ω * (floes.centroid[i][1] - cx)
            floes.ξ[i] = ω
        end
        scale = E * h * ω * a * dt                   # size of the force a 1e-4 rad/s relative motion would give
        for n in 1:nsteps
            _bonds_step!(floes, consts, dt, (ζ_b = 1.0,))
            for i in 1:2
                @test all(abs.(floes.bond_force[i]) .≤ 1e-8 * scale * n)
                @test abs(floes.bond_trq[i]) ≤ 1e-8 * scale * a * n
            end
        end
    end

    @testset "Memory factor ζ_b < 1: Fn_n = k V dt (1 - ζ^n) / (1 - ζ)" begin
        V, ζ = 1e-3, 0.9
        floes = _bonds_make_pair(; a, h)
        floes.u[2] = V
        for n in 1:nsteps
            _bonds_step!(floes, consts, dt, (ζ_b = ζ,))
            F = E * h * V * dt * (1 - ζ^n) / (1 - ζ)
            @test floes.bond_force[1][1] ≈ F rtol = 1e-8
        end
    end

    @testset "Free spring: oscillation of two floes, frequency sqrt(2 E h / m)" begin
        err1, mom, mv = _bonds_run_oscillator(N = 1000)
        err2, _, _ = _bonds_run_oscillator(N = 2000)
        @test err2 < 0.01                    # explicit scheme: error is first order in dt
        @test 1.7 < err1 / err2 < 2.3        # halving dt halves the error
        @test mom < 1e-9 * mv                # momentum conserved (forces are equal and opposite)
    end
end

struct Euler <: Equation end

@declare_dofs Euler [:ρ, :ρu, :ρv, :ρE]

const γ = 1.4

# Scenario: a Gaussian density and velocity pulse
struct EulerGaussian <: Scenario end  

function is_periodic_boundary(::Euler, ::EulerGaussian)
    return true
end

function get_initial_values(::Euler, ::EulerGaussian, global_position; t = 0.0)
    pxg, pyg = global_position
    ρu = 0.0
    ρv = 0.0
    p = exp(-100 * (pxg - 0.5)^2 - 100 * (pyg - 0.5)^2) + 1.0
    ρ = 1.0
    ρE = evaluate_energy(Euler(), ρu, ρv, ρ, p)

    return [ρ, ρu, ρv, ρE]  
end

function is_analytical_solution(::Euler, ::EulerGaussian)
    return false
end

# Total energy = internal + kinetic
function evaluate_energy(::Euler, ρu, ρv, ρ, p)
    kinetic = 0.5 * (ρu^2 + ρv^2) / ρ
    internal = p / (γ - 1)
    return internal + kinetic
end

function compute_pressure(::Euler, ρu, ρv, ρ, ρE)
    kinetic = 0.5 * (ρu^2 + ρv^2) / ρ
    return (γ - 1) * (ρE - kinetic)
end

function evaluate_flux(::Euler, celldofs, cellflux)
    s = EulerShortcuts()
    cellflux .= 0.0

    q = celldofs[1, :]
    ρ  = q[s.ρ]
    ρu = q[s.ρu]
    ρv = q[s.ρv]
    ρE = q[s.ρE]

    u = ρu / ρ
    v = ρv / ρ
    p = compute_pressure(Euler(), ρu, ρv, ρ, ρE)

    # Flux in x-direction
    cellflux[1, s.ρ]   = ρu
    cellflux[1, s.ρu]  = ρu * u + p
    cellflux[1, s.ρv]  = ρu * v
    cellflux[1, s.ρE]  = u * (ρE + p)

    # Flux in y-direction
    cellflux[2, s.ρ]   = ρv
    cellflux[2, s.ρu]  = ρv * u
    cellflux[2, s.ρv]  = ρv * v + p
    cellflux[2, s.ρE]  = v * (ρE + p)
end

function max_eigenval(::Euler, celldata, normalidx)
    q = celldata[1, :]
    ρ  = q[1]
    ρu = q[2]
    ρv = q[3]
    ρE = q[4]

    u = ρu / ρ
    v = ρv / ρ
    p = compute_pressure(Euler(), ρu, ρv, ρ, ρE)
    c = sqrt(γ * p / ρ)

    vn = normalidx == 1 ? u : v

    return abs(vn) + c
end


# Scenario: Sod shock tube
struct EulerSodShockTube <: Scenario end

function is_periodic_boundary(::Euler, ::EulerSodShockTube)
    false
end

function get_initial_values(::Euler, ::EulerSodShockTube, global_position; t = 0.0)
    pxg, pyg = global_position
    if pxg < 0.5 || pyg < 0.5
        ρ = 0.125
        p = 0.1
    else
        ρ = 1.0
        p = 1.0
    end
    ρu = 0.0
    ρv = 0.0
    ρE = evaluate_energy(Euler(), ρu, ρv, ρ, p)

    return [ρu, ρv, ρ, ρE]
end

function is_analytical_solution(::Euler, ::EulerSodShockTube)
    false
end

"""
   function evaluate_boundary(eq::Acoustic, scenario::GaussianWave, face, normalidx, dofsface, dofsfaceneigh)

Evaluate the boundary condition, defined for equation `eq` and `scenario`, on face `face` with `normalidx`.
Store dofs of ghost cell in `dofsfaceneigh`.
You can use inner (face)-dofs `dofsface` to construct to boundary.
Using wall boundary conditions for the scenario Gaussian wave. 
"""

function evaluate_boundary(eq::Euler, scenario::EulerSodShockTube, face, normalidx, dofsface, dofsfaceneigh)
    #Implementing wall boundary

    # Copy scalar fields: pressure (p), density (rho), bulk modulus (K)
    dofsfaceneigh[:, 3:5] .= dofsface[:, 3:5]  # p, rho, K

    # Reflect normal velocity component (u or v)
    dofsfaceneigh[:, normalidx] .= -dofsface[:, normalidx]

    # Preserve tangential velocity component
    tangential_index = 3 - normalidx
    dofsfaceneigh[:, tangential_index] .= dofsface[:, tangential_index]
end


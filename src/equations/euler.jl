struct Euler <: Equation end

@declare_dofs Euler [:ρu, :ρv, :ρ, :ρE]

const γ = 1.4

# Scenario: a Gaussian density and velocity pulse
struct EulerGaussian <: Scenario end

function is_periodic_boundary(eq::Euler, scenario::EulerGaussian)
    return true
end

function get_initial_values(eq::Euler, scenario::EulerGaussian, global_position; t=0.0)
    pxg, pyg = global_position
    ρu = 0.0
    ρv = 0.0
    p = exp(-100 * (pxg - 0.5)^2 - 100 * (pyg - 0.5)^2) + 1.0
    ρ = 1.0
    ρE = evaluate_energy(eq, ρu, ρv, ρ, p)

    return [ρu, ρv, ρ, ρE]
end

function is_analytical_solution(eq::Euler, scenario::EulerGaussian)
    return false
end

# Total energy = internal + kinetic
function evaluate_energy(eq::Euler, ρu, ρv, ρ, p)
    kinetic = 0.5 * (ρu^2 + ρv^2) / ρ
    internal = p / (γ - 1)
    return internal + kinetic
end

function compute_pressure(eq::Euler, ρu::Number, ρv::Number, ρ::Number, ρE::Number)
    kinetic = 0.5 * (ρu^2 + ρv^2) / ρ
    return (γ - 1) * (ρE - kinetic)
end

function evaluate_flux(eq::Euler, celldofs, cellflux)
    nodes = size(celldofs, 1)
    s = EulerShortcuts()
    cellflux .= 0.0

    ρu = celldofs[:, s.ρu]
    ρv = celldofs[:, s.ρv]
    ρ = celldofs[:, s.ρ]
    ρE = celldofs[:, s.ρE]

    u = ρu ./ ρ
    v = ρv ./ ρ
    p = compute_pressure.(Ref(eq), ρu, ρv, ρ, ρE)

    # Flux in x direction
    cellflux[1:nodes, s.ρu] .= (ρu .* ρu ./ ρ) .+ p
    cellflux[1:nodes, s.ρv] .= (ρu .* ρv) ./ ρ
    cellflux[1:nodes, s.ρ] .= ρu
    cellflux[1:nodes, s.ρE] .= u .* (ρE .+ p)

    # Flux in y direction
    cellflux[nodes+1:end, s.ρu] .= (ρu .* ρv) ./ ρ
    cellflux[nodes+1:end, s.ρv] .= (ρv .* ρv ./ ρ) .+ p
    cellflux[nodes+1:end, s.ρ] .= ρv
    cellflux[nodes+1:end, s.ρE] .= v .* (ρE .+ p)
end



function max_eigenval(eq::Euler, celldata, normalidx)
    s = EulerShortcuts()
    ρu = celldata[:, s.ρu]
    ρv = celldata[:, s.ρv]
    ρ = celldata[:, s.ρ]
    ρE = celldata[:, s.ρE]

    u = ρu ./ ρ
    v = ρv ./ ρ
    p = compute_pressure.(Ref(eq), ρu, ρv, ρ, ρE)
    if any(p .< 0) || any(ρ .< 0)
        println("Negative pressure detected!")
        println("ρ: ", ρ)
        println("ρu: ", ρu)
        println("ρv: ", ρv)
        println("ρE: ", ρE)
        println("p: ", p)
        error("Pressure must be positive")
    end

    @assert all(p .>= 0)
    c = sqrt.(γ .* p ./ ρ)

    vn = normalidx == 1 ? u : v
    absolute_lamda = abs.(v_normal) .+ c
    lamda_1 = vn .+ c
    lamda_2 = vn .- c
    return maximum(absolute_lamda), maximum(lamda_1), minimum(lamda_2)
end


# Scenario: Sod shock tube
struct EulerSodShockTube <: Scenario end

function is_periodic_boundary(eq::Euler, scenario::EulerSodShockTube)
    return false
end

function get_initial_values(eq::Euler, scenario::EulerSodShockTube, global_position; t=0.0)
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
    ρE = evaluate_energy(eq, ρu, ρv, ρ, p)


    return [ρu, ρv, ρ, ρE]
end

function is_analytical_solution(eq::Euler, scenario::EulerSodShockTube)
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


    dofsfaceneigh[:, 3:4] .= dofsface[:, 3:4]

    # Reflect normal velocity component (u or v)
    dofsfaceneigh[:, normalidx] .= -dofsface[:, normalidx]

    # Preserve tangential velocity component
    tan_idx = normalidx == 1 ? 2 : 1
    dofsfaceneigh[:, tan_idx] .= dofsface[:, tan_idx]
end

struct Acoustic <: Equation end
@declare_dofs Acoustic [:u, :v, :p, :rho, :K]

struct GaussianWave <: Scenario end

"""
is_periodic_boundary(eq::Acoustic, scenario::GaussianWave) 
The GaussianWave scenario does not require periodic boundary conditions.
 """

function is_periodic_boundary(equation::Acoustic, scenario::GaussianWave)
    false
end

function get_initial_values(eq::Acoustic, scenario::GaussianWave, global_position; t=0.0)
    x, y = global_position
    u = 0.0
    v = 0.0
    p = exp(-100 * (x - 0.5)^2 - 100 * (y - 0.5)^2)
    rho = 1.0
    K = x <= 0.5 ? 1 / 5 : 1.0
    return [u, v, p, rho, K]
end

function is_analytical_solution(equation::Acoustic, scenario::GaussianWave)
    true
end

function evaluate_flux(eq::Acoustic, celldofs, cellflux)
    s = AcousticShortcuts()
    n = size(celldofs, 1)
    cellflux .= 0.0

    u = celldofs[:, s.u]
    v = celldofs[:, s.v]
    p = celldofs[:, s.p]
    rho = celldofs[:, s.rho]
    K = celldofs[:, s.K]

    # Flux in x-direction
    cellflux[1:n, s.u] .= p ./ rho
    cellflux[1:n, s.v] .= 0.0
    cellflux[1:n, s.p] .= K .* u
    cellflux[1:n, s.rho] .= 0.0
    cellflux[1:n, s.K] .= 0.0

    # Flux in y-direction
    cellflux[n+1:end, s.u] .= 0.0
    cellflux[n+1:end, s.v] .= p ./ rho
    cellflux[n+1:end, s.p] .= K .* v
    cellflux[n+1:end, s.rho] .= 0.0
    cellflux[n+1:end, s.K] .= 0.0
end

function max_eigenval(eq::Acoustic, celldata, normalidx)
    s = AcousticShortcuts()
    rho = celldata[:, s.rho]
    K = celldata[:, s.K]
    return maximum(sqrt.(K ./ rho)), maximux(sqrt.(K ./ rho)), minimum(sqrt.(K ./ rho))
end


"""
   function evaluate_boundary(eq::Acoustic, scenario::GaussianWave, face, normalidx, dofsface, dofsfaceneigh)

Evaluate the boundary condition, defined for equation `eq` and `scenario`, on face `face` with `normalidx`.
Store dofs of ghost cell in `dofsfaceneigh`.
You can use inner (face)-dofs `dofsface` to construct to boundary.
Using wall boundary conditions for the scenario Gaussian wave. 
"""

function evaluate_boundary(eq::Acoustic, scenario::GaussianWave, face, normalidx, dofsface, dofsfaceneigh)
    #Implementing wall boundary

    # Copy scalar fields: pressure (p), density (rho), bulk modulus (K)
    dofsfaceneigh[:, 3:5] .= dofsface[:, 3:5]  # p, rho, K

    # Reflect normal velocity component (u or v)
    dofsfaceneigh[:, normalidx] .= -dofsface[:, normalidx]

    # Preserve tangential velocity component
    tan_idx = normalidx == 1 ? 2 : 1
    dofsfaceneigh[:, tan_idx] .= dofsface[:, tan_idx]
end

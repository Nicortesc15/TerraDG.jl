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
    K = x <= 0.5 ? 1/5 : 1.0
    return [u, v, p, rho, K]
end

function is_analytical_solution(equation::Acoustic, scenario::GaussianWave)
    true
end

function evaluate_flux(eq::Acoustic, celldofs, cellflux)
    s = AcousticShortcuts()
    cellflux .= 0.0

    q = celldofs[1, :]

    u = q[s.u]
    v = q[s.v]
    p = q[s.p]
    rho = q[s.rho]
    K = q[s.K]

    # Flux in x-direction
    cellflux[1, s.u] = p / rho
    cellflux[1, s.v] = 0.0
    cellflux[1, s.p] = K * u
    cellflux[1, s.rho] = 0.0
    cellflux[1, s.K] = 0.0

    # Flux in y-direction
    cellflux[2, s.u] = 0.0
    cellflux[2, s.v] = p / rho
    cellflux[2, s.p] = K * v
    cellflux[2, s.rho] = 0.0
    cellflux[2, s.K] = 0.0
end

function max_eigenval(eq::Acoustic, celldata, normalidx)
    q = celldata[1, :]
    rho = q[4]
    K = q[5]
    return sqrt(K / rho)
end

struct SWE <: Equation end
@declare_dofs SWE [:h, :hu, :hv]

# Lake at rest with an immersed bump
struct LakeAtRest <: Scenario end

function is_periodic_boundary(equation::SWE, scenario::LakeAtRest)
    false
end


function evaluate_boundary(eq::SWE, scenario::LakeAtRest, face,
    normalidx, dofsface, dofsfaceneigh)

    tan_idx = normalidx == 1 ? 2 : 1
    dofsfaceneigh[:, 1] .= dofsface[:, 1]
    dofsfaceneigh[:, normalidx+1] .= -dofsface[:, normalidx+1]
    dofsfaceneigh[:, tan_idx+1] .= dofsface[:, tan_idx+1]
end


function get_initial_values(eq::SWE, scenario::LakeAtRest, global_position; t=0.0)
    pxg, pyg = global_position

    # Lake-at-rest parameters
    η₀ = 1.0                      # constant surface elevation
    A = 0.2                      # amplitude of the bump
    std = 0.1                      # standard deviation (controls width)
    x_0, y_0 = 0.5, 0.5            # center of the bump (middle of domain)

    # Bottom topography: 2D Gaussian bump
    b = A * exp(-((pxg - x_0)^2 + (pyg - y_0)^2) / (2 * std^2))

    # Fluid depth: adjusted to keep η constant
    h = η₀ - b

    return [h, 0.0, 0.0]
end

function is_source(equation::SWE, scenario::LakeAtRest)
    true
end

# function evaluate_source(eq::SWE, scenario::LakeAtRest, global_position, celldofs; t=0.0)
#     pxg, pyg = global_position
#     h = celldofs[1]
#     g = 9.81

#     # Parameters for the Gaussian bump
#     A = 0.2
#     std = 0.1
#     x_0, y_0 = 0.5, 0.5

#     # Derivatives of the Gaussian bump
#     exp_val = exp(-((pxg - x_0)^2 + (pyg - y_0)^2) / (2 * std^2))
#     db_dx = -A * (pxg - x_0) / (std^2) * exp_val
#     db_dy = -A * (pyg - y_0) / (std^2) * exp_val
#     S_h = 0.0
#     S_hu = -g * h * db_dx
#     S_hv = -g * h * db_dy

#     return [S_h, S_hu, S_hv]
# end


function evaluate_source(equation::SWE, scenario::LakeAtRest, global_position, celldofs; t=0.0)
    pxg, pyg = global_position

    h = celldofs[1]
    hu = celldofs[2]
    hv = celldofs[3]

    n_nodes = length(h)

    g = 9.81
    mu = 0.1

    # slope is a function of pxg and pyg
    if (pxg > 8 / 25) && (pxg < 12 / 25)
        slope_x = -62.5 * (pxg - 10 / 25)
    else
        slope_x = 0
    end

    slope_y = 0.0
    rain = 0.1
    infiltration = 0.0
    manning_coeff = 0.0
    f_coeff = 0.0


    return -g * [0, slope_x * h, slope_y * h]

    # Manning-Strickler's friction law


    # Darcy-Weisbach's friction law
    # friction_term = darcy_weisbach_friction(h, hu, hv, f_coeff)

    # viscosity term is not that easy to introduce, as it requires computation of du/dx and dv/dx
    # viscosity_term = TBD



end




function evaluate_flux(eq::SWE, celldofs, cellflux)
    nodes = size(celldofs, 1)
    g = 9.81
    s = SWEShortcuts()

    cellflux .= 0.0

    h = celldofs[:, s.h]
    hu = celldofs[:, s.hu]
    hv = celldofs[:, s.hv]

    u = hu ./ h
    v = hv ./ h

    # flux in x direction
    cellflux[1:nodes, s.h] .= hu
    cellflux[1:nodes, s.hu] .= hu .* u .+ 0.5 * g * h .* h
    cellflux[1:nodes, s.hv] .= hu .* v

    # flux in y direction 
    cellflux[nodes+1:end, s.h] .= hv
    cellflux[nodes+1:end, s.hu] .= hu .* v
    cellflux[nodes+1:end, s.hv] .= hv .* v .+ 0.5 * g * h .* h

end

function max_eigenval(eq::SWE, celldata, normalidx)
    g = 9.81
    h = celldata[:, 1]
    c = sqrt.(g .* h)

    v_normal = celldata[:, 1+normalidx] ./ h

    lamda = abs.(v_normal) .+ c
    return maximum(lamda)
end

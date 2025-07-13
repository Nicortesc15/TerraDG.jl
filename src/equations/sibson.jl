struct Sibson <: Equation end
@declare_dofs Sibson [:ρ1]

struct Interpolation <: Scenario
end

function is_periodic_boundary(equation::Sibson, scenario::Interpolation)
    true
end

function get_initial_values(eq::Sibson, scenario::Interpolation, global_position; t=0.0)
    x, y = global_position .- 0.5
    return [cos(4 * pi * sqrt((x - 0.25)^2 + (y - 0.25)^2))]

end

function is_analytical_solution(equation::Sibson, scenario::Interpolation)
    true
end


function evaluate_flux(eq::Sibson, celldofs, cellflux)
    0
end


function max_eigenval(eq::Sibson, celldata, normalidx)
    # Is actually correct!
    1, 1
end

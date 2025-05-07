struct Advection <: Equation end
@declare_dofs Advection [:ρ1, :ρ2, :ρ3]

struct PlanarWaves <: Scenario
end

function is_periodic_boundary(equation::Advection, scenario::PlanarWaves)
    true
end

function get_initial_values(eq::Advection, scenario::PlanarWaves, global_position; t=0.0)
    x, y = global_position
    ρ1 = sin(2π * (x + y))
    ρ2 = sin(2π*y)
    ρ3 = 1 
    return [ρ1,ρ2,ρ3]
end

function is_analytical_solution(equation::Advection, scenario::PlanarWaves)
    true
end


function evaluate_flux(eq::Advection, celldofs, cellflux)
    s = AdvectionShortcuts()

       # you can use s.ρ_1 == 1 etc to simplify stuff
       #Resetting the flux array 
       cellflux .= 0.0
       #We want to compute the rho values at a a DOF = 1 

    a = 1.0 #advection speed 
    #Fill q with rho values, shape (1,3)
    q = celldofs[1,:] 
 
   
    # Compute flux in x-direction (index 1)
    cellflux[1, s.ρ1] = a * q[s.ρ1]
    cellflux[1, s.ρ2] = a * q[s.ρ2]
    cellflux[1, s.ρ3] = a * q[s.ρ3]
    
    # Compute flux in y-direction (index 2)
    cellflux[2, s.ρ1] = a * q[s.ρ1]
    cellflux[2, s.ρ2] = a * q[s.ρ2]
    cellflux[2, s.ρ3] = a * q[s.ρ3]
    
end 


function max_eigenval(eq::Advection, celldata, normalidx)
    # Is actually correct!
    1.0
end
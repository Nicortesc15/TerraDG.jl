include("../grid.jl")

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


    return [ρ, ρu, ρv, ρE]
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


ρ = dofsface[:, 1]
ρu = dofsface[:, 2]
ρv = dofsface[:, 3]
ρE = dofsface[:, 4]


dofsfaceneigh[:, 1] .= ρ
dofsfaceneigh[:, 2] .= ρu
dofsfaceneigh[:, 3] .= ρv
dofsfaceneigh[:, 4] .= ρE

# Reflect the normal momentum component
dofsfaceneigh[:, normalidx + 1] .= -dofsface[:, normalidx + 1]
end 

#Getting cell averages and then creating the limiter 

#CHECK THIS
face = [:left, :top, :right, :bottom] 


# Computing cell average function
function cell_average(basis, coeffs) 
    println("cell_average called")
    println("face = ", face)
    a = zeros(size(coeffs, 2))
    b = zeros(size(coeffs, 2))
    c = zeros(size(coeffs, 2))

    if face === nothing 
        quadpoints = basis.quadpoints
        quadweights = basis.quadweights
    else 
        quadpoints = basis.quadpoints[face]
        quadweights = basis.quadweights[face]
    end

    for (q, w) in zip(quadpoints, quadweights)
        x, y = q
        println("quadpoints = ", quadpoints)
        println("quadweights = ", quadweights)
        u_q = evaluate_basis(basis, coeffs, q)
        a .+= w * u_q
        b .+= (1/12) * (x - 0.5) * u_q
        c .+= (1/12) * (y + 0.5) * u_q
    end
    return a, b, c
end


# Fix neighbor access by enum Face
@enum Face left=1 top=2 right=3 bottom=4

# Helper to get valid neighbor index or nothing
function get_neighbor_index(cell, face)
    idx = cell.neighbors[face]
    return idx > 0 ? idx : nothing
end

# Fix get_slopes_x using Face enum and get_neighbor_index
function get_slopes_x(cells, basis, i)
    a0, b0, c0 = cell_average(basis, cells[i].coeffs)
    
    left_idx = get_neighbor_index(cells[i], Face.left)
    right_idx = get_neighbor_index(cells[i], Face.right)
    
    a_left = left_idx === nothing ? a0 : cell_average(basis, cells[left_idx].coeffs)[1]
    a_right = right_idx === nothing ? a0 : cell_average(basis, cells[right_idx].coeffs)[1]
    
    dx = cells[i].size[1]
    
    s1 = b0 / dx
    s2 = (a0 - a_left) / dx
    s3 = (a_right - a0) / dx
    
    return s1, s2, s3
end


function get_slopes_y(cells, basis, i)
    a0, b0, c0 = cell_average(basis, cells[i].coeffs)
    
    # Ensure neighbors keys are correct symbols
    bottom_idx = get(cells[i].neighbors, :bottom, nothing)
    top_idx = get(cells[i].neighbors, :top, nothing)
    
    # Get neighbors' averages or fallback
    a_bottom = bottom_idx === nothing ? a0 : cell_average(basis, cells[bottom_idx].coeffs)[1]
    a_top = top_idx === nothing ? a0 : cell_average(basis, cells[top_idx].coeffs)[1]
    
    dy = cells[i].size[2]
    if dy == 0
        error("Cell height (dy) is zero at cell index $i")
    end
    
    s1 = c0 / dy
    s2 = (a0 - a_bottom) / dy
    s3 = (a_top - a0) / dy
    
    return s1, s2, s3
end

# Minmod function
function minmod(s1, s2, s3)
    result = similar(s1)
    for i in eachindex(s1)
        if sign(s1[i]) == sign(s2[i]) && sign(s2[i]) == sign(s3[i])
            result[i] = sign(s1[i]) * minimum(abs.([s1[i], s2[i], s3[i]]))
        else
            result[i] = 0.0
        end
    end
    return result
end



function apply_slope_limiter(cells, dofs, basis, i)
    coeffs = dofs[:, :, i]
    a, b, c = cell_average(basis, coeffs)

    s1x, s2x, s3x = get_slopes_x(cells, basis, i)
    s1y, s2y, s3y = get_slopes_y(cells, basis, i)

    # Limiting the slopes
    sx = minmod(s1x, s2x, s3x)
    sy = minmod(s1y, s2y, s3y)

    if norm(sx) < norm(s1x) || norm(sy) < norm(s1y)
        cell = cells[i]
        center_x, center_y = cell.center

        for (j, node) in enumerate(basis.nodes)
            x_phys, y_phys = globalposition(cell, node)
            dofs[:, j, i] .= a .+ sx .* (x_phys - center_x) .+ sy .* (y_phys - center_y)
        end
    end
end

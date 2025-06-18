module TerraDG
using WriteVTK
using Printf
using Logging
using LinearAlgebra
import YAML

include("configuration.jl")
include("basis.jl")
include("equations.jl")
include("grid.jl")
include("kernels/surface.jl")
include("kernels/volume.jl")
include("kernels/filtering.jl")
include("kernels/time.jl")
include("plotters.jl")
include("error_writer.jl")
include("global_matrices.jl")

# Computing cell average function
function cell_average(basis, coeffs)
    a = zeros(size(coeffs, 2))
    b = zeros(size(coeffs, 2))
    c = zeros(size(coeffs, 2))
    
    for (q, w) in zip(basis.quadpoints, basis.quadweights)
        x, y = q
        u_q = evaluate_basis(basis, coeffs, q)
        a .+= w * u_q
        b .+= (1/12) * (x - 0.5) * u_q
        c .+= (1/12) * (y + 0.5) * u_q
    end
    return a, b, c
end

# Calculating average for neighbor
function get_neighbor_average(cells::Vector{CellData}, basis::Basis, cell::Cell, dir::Symbol)
    face_map = Dict(:left => 1, :top => 2, :right => 3, :bottom => 4)
    face_idx = face_map[dir]
    neighbor_cell = cell.neighbors[face_idx]
    if neighbor_cell === nothing || neighbor_cell.dataidx == 0
        return cell_average(basis, cells[cell.dataidx].coeffs)
    else
        neighbor_idx = neighbor_cell.dataidx
        return cell_average(basis, cells[neighbor_idx].coeffs)
    end
end

# Calculating slopes in x-direction
function get_slopes(cells, basis, i)
    a0, b0, c0 = cell_average(basis, cells[i].coeffs)
    a_left, _, _ = get_neighbor_average(cells, basis, cells[i], :left)
    a_right, _, _ = get_neighbor_average(cells, basis, cells[i], :right)
    dx = cells[i].size[1]
    s1 = b0 / dx
    s2 = (a0 - a_left) / dx
    s3 = (a_right - a0) / dx
    return s1, s2, s3
end

# You will also need to define get_slopes_y similarly (assuming your code has it)
function get_slopes_y(cells, basis, i)
    a0, b0, c0 = cell_average(basis, cells[i].coeffs)
    a_bottom, _, _ = get_neighbor_average(cells, basis, cells[i], :bottom)
    a_top, _, _ = get_neighbor_average(cells, basis, cells[i], :top)
    dy = cell.size[2]
    s1 = c0 / dy
    s2 = (a0 - a_bottom) / dy
    s3 = (a_top - a0) / dy
    return s1, s2, s3
end

# Minmod function
function minmod(s1, s2, s3)
    result = zero(s1)
    for i in eachindex(s1)
        if sign(s1[i]) == sign(s2[i]) == sign(s3[i])
            result[i] = sign(s1[i]) * minimum(abs.([s1[i], s2[i], s3[i]]))
        else
            result[i] = 0.0
        end
    end
    return result
end

# Function to apply the slope limiter 
function apply_slope_limiter!(cells, basis, i)
    a, b, c = cell_average(basis, cells[i].coeffs)
    s1x, s2x, s3x = get_slopes(cells, basis, i)
    s1y, s2y, s3y = get_slopes_y(cells, basis, i)  

    # Limited slopes
    sx = minmod(s1x, s2x, s3x)
    sy = minmod(s1y, s2y, s3y)

    # If limited slope smaller, rebuild solution with limited slopes
    if norm(sx) < norm(s1x) || norm(sy) < norm(s1y)
        cell = cells[i]
        center_x, center_y = cell_center(cell)  
        for (j, node) in enumerate(basis.nodes)
            x_phys, y_phys = reference_to_physical(cell, node)  # you must implement this
            cells[i].coeffs[:, j] .= a .+ sx .* (x_phys - center_x) .+ sy .* (y_phys - center_y)
        end
    end
end

# Evaluate right-hand-side function
function evaluate_rhs(eq, scenario, filter, globals, du, dofs, grid)
    buffers_face = BuffersFaceIntegral(grid.basis, get_ndofs(eq))
    buffers_volume = BuffersVolume(grid.basis, get_ndofs(eq))
    nvar = get_ndofs(eq)
    reference_massmatrix = massmatrix(grid.basis, grid.basis.dimensions)
    du .= 0.0
    maxeigenval = -Inf
    ∇ = globals.reference_derivative_matrix
    
    for i in eachindex(grid.cells)
        @views cell = grid.cells[i]
        @views data = dofs[:, :, cell.dataidx]
        @views flux = grid.flux[:, :, cell.dataidx]
        evaluate_flux(eq, data, flux)
        if length(grid.basis.quadpoints) > 1
            @views evaluate_volume(globals, buffers_volume, flux, grid.basis, inverse_jacobian(cell), volume(cell), du[:, :, cell.dataidx])
        end
    end

    faces = [:left, :top, :right, :bottom]
    for i in eachindex(grid.cells)
        @views cell = grid.cells[i]
        @views data = dofs[:, :, cell.dataidx]
        @views flux = grid.flux[:, :, cell.dataidx]
        elem_massmatrix = volume(cell) * reference_massmatrix
        inv_massmatrix = inv(elem_massmatrix)

        for (face_idx, neigh) in enumerate(cell.neighbors)
            @views dofsneigh = dofs[:, :, neigh.dataidx]
            @views fluxneigh = grid.flux[:, :, neigh.dataidx]
            project_to_faces(globals, data, flux, buffers_face.dofsface, buffers_face.fluxface, faces[face_idx])
            facetypeneigh = cell.facetypes[face_idx]

            if facetypeneigh == regular
                faceneigh = globals.oppositefaces[faces[face_idx]]
                project_to_faces(globals, dofsneigh, fluxneigh, buffers_face.dofsfaceneigh, buffers_face.fluxfaceneigh, faceneigh)
            else
                @assert(facetypeneigh == boundary)
                normalidx = globals.normalidxs[faces[face_idx]]
                evaluate_boundary(eq, scenario, faces[face_idx], normalidx, buffers_face.dofsface, buffers_face.dofsfaceneigh)
                evaluate_flux(eq, buffers_face.dofsfaceneigh, buffers_face.fluxfaceneigh)
            end

            @views cureigenval = evaluate_face_integral(eq, globals, buffers_face, cell, faces[face_idx], du[:, :, cell.dataidx])
            maxeigenval = max(maxeigenval, cureigenval)
        end

        @views du[:, :, cell.dataidx] = inv_massmatrix * du[:, :, cell.dataidx]
    end
    grid.maxeigenval = maxeigenval
end

# Main simulation driver function
function main(configfile::String)
    config = Configuration(configfile)
    filter = make_filter(config)
    eq = make_equation(config)
    scenario = make_scenario(config)
    grid = make_grid(config, eq, scenario)
    integrator = make_timeintegrator(config, grid)

    @info "Initialising global matrices"
    globals = GlobalMatrices(grid.basis, filter, grid.basis.dimensions)
    @info "Initialised global matrices"

    filename = "output/plot"

    # Initialize degrees of freedom with initial conditions
    for cell in grid.cells
        @views interpolate_initial_dofs(eq, scenario, grid.dofs[:, :, cell.dataidx], cell, grid.basis)
    end

    plotter = VTKPlotter(eq, scenario, grid, filename)

    grid.time = 0
    timestep = 0
    next_plotted = config.plot_start

    while grid.time < config.end_time
        if timestep > 0
            time_start = time()
            dt = 1 / (config.order^2 + 1) * config.cellsize[1] * config.courant * 1 / grid.maxeigenval
            dt = min(dt, next_plotted - grid.time, config.end_time - grid.time)
            @assert dt > 0

            @info "Running timestep" timestep dt grid.time
            step(integrator, grid, dt) do du, dofs, time
                evaluate_rhs(eq, scenario, filter, globals, du, dofs, grid)
            end

            # Apply slope limiter after solution update
            for i in eachindex(grid.cells)
                apply_slope_limiter!(grid.cells, grid.basis, i)
            end

            grid.time += dt
            time_end = time()
            time_elapsed = time_end - time_start
            @info "Timestep took" time_elapsed
        else
            # Compute initial eigenvalue (needed for dt)
            grid.maxeigenval = -1
            for cell in grid.cells
                @views celldata = grid.dofs[:, :, cell.dataidx]
                for normalidx = 1:2
                    cureigenval = max_eigenval(eq, celldata, normalidx)
                    grid.maxeigenval = max(grid.maxeigenval, cureigenval)
                end
            end
        end

        if abs(grid.time - next_plotted) < 1e-10
            @info "Writing output" grid.time
            plot(plotter)
            next_plotted = grid.time + config.plot_step
        end
        timestep += 1
    end
    save(plotter)
    if is_analytical_solution(eq, scenario)
        evaluate_error(eq, scenario, grid, grid.time)
    end
end

end # module TerraDG

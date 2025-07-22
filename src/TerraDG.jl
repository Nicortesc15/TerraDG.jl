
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
include("kernels/limiter.jl")
include("kernels/source.jl")
"""
    evaluate_rhs(num_flux, eq, scenario, filter, globals, du, dofs, grid, limiter)

Evaluate the DG right-hand side for the current degrees of freedom `dofs`,
using the selected numerical flux and slope limiter. Update `du` in place.
"""
function evaluate_rhs(num_flux, eq, scenario, filter, globals, du, dofs, grid, limiter)
    buffers_face = BuffersFaceIntegral(grid.basis, get_ndofs(eq))
    buffers_volume = BuffersVolume(grid.basis, get_ndofs(eq))
    nvar = get_ndofs(eq)
    reference_massmatrix = massmatrix(grid.basis, grid.basis.dimensions)
    du .= 0.0
    maxeigenval = -Inf
    if (requires_limiting(limiter))
        buffers_limiting = SlopeLimiter(grid)
        main_limiter(grid, buffers_limiting)
    end
    ∇ = globals.reference_derivative_matrix


    for i in eachindex(grid.cells)
        @views cell = grid.cells[i]
        @views data = dofs[:, :, cell.dataidx]
        @views flux = grid.flux[:, :, cell.dataidx]
        evaluate_flux(eq, data, flux)
        # Volume matrix is zero for FV/order=1
        if length(grid.basis.quadpoints) > 1
            @views evaluate_volume(globals, buffers_volume, flux, grid.basis, inverse_jacobian(cell), volume(cell), du[:, :, cell.dataidx])
        end

        if is_source(eq, scenario)
            @views source = grid.source[:, :, cell.dataidx]
            interpolate_source_coeff(eq, scenario, data, cell, grid.basis, source)
            @views evaluate_source_integral(grid.basis, source, volume(cell), du[:, :, cell.dataidx])
        end
    end
    for i in eachindex(grid.cells)
        @views cell = grid.cells[i]
        @views data = dofs[:, :, cell.dataidx]
        @views flux = grid.flux[:, :, cell.dataidx]
        elem_massmatrix = volume(cell) * reference_massmatrix
        inv_massmatrix = inv(elem_massmatrix)
        # Here we also need to compute the maximum eigenvalue of each cell
        # and store it for each cell (needed for timestep restriction later!)
        faces = [left, top, right, bottom]
        for (i, neigh) in enumerate(cell.neighbors)
            @views dofsneigh = dofs[:, :, neigh.dataidx]
            @views fluxneigh = grid.flux[:, :, neigh.dataidx]
            # Project dofs and flux of own cell to face
            project_to_faces(globals, data, flux, buffers_face.dofsface, buffers_face.fluxface, faces[i])
            facetypeneigh = cell.facetypes[i]
            if facetypeneigh == regular
                # Project neighbors to faces
                # Neighbor needs to project to opposite face
                faceneigh = globals.oppositefaces[faces[i]]
                project_to_faces(globals, dofsneigh, fluxneigh, buffers_face.dofsfaceneigh, buffers_face.fluxfaceneigh, faceneigh)
            else
                @assert(facetypeneigh == boundary)
                normalidx = globals.normalidxs[faces[i]]
                # For boundary cells, we operate directly on the dofsface
                evaluate_boundary(eq, scenario, faces[i], normalidx, buffers_face.dofsface, buffers_face.dofsfaceneigh)
                # Evaluate flux on face directly
                # Note: When extrapolating, this is not exact!
                # The error is given by the commutation error of face projection and flux!
                evaluate_flux(eq, buffers_face.dofsfaceneigh, buffers_face.fluxfaceneigh)
            end
            @views cureigenval = evaluate_face_integral(num_flux, eq, globals, buffers_face, cell, faces[i], du[:, :, cell.dataidx])
            maxeigenval = max(maxeigenval, cureigenval)
        end
        @views du[:, :, cell.dataidx] = inv_massmatrix * @views du[:, :, cell.dataidx] #
    end
    grid.maxeigenval = maxeigenval
end

"""
    main(configfile::String)

Run a simulation from a YAML configuration. Write the VTK time series to
`output/plot.pvd` relative to the working directory. Run from the repository root.
"""
function main(configfile::String)
    config = Configuration(configfile)
    # limiter_name = config.limiter_name
    filter = make_filter(config)
    eq = make_equation(config)
    scenario = make_scenario(config)
    grid = make_grid(config, eq, scenario)
    integrator = make_timeintegrator(config, grid)
    limiter = make_limiter(config)
    num_flux = make_num_flux(config)

    @info "Initialising global matrices"
    globals = GlobalMatrices(grid.basis, filter, grid.basis.dimensions)
    @info "Initialised global matrices"

    filename = "output/plot"

    # Initialize degrees of freedom with initial conditions
    for cell in grid.cells
        @views interpolate_initial_dofs(eq, scenario, grid.dofs[:, :, cell.dataidx], cell, grid.basis)
    end

    plotter = VTKPlotter(eq, scenario, grid, filename)

    # grid.time = 0
    # evaluate_error(eq, scenario, grid, grid.time)
    # plot(plotter)
    # save(plotter)
    # return 0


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
                evaluate_rhs(num_flux, eq, scenario, filter, globals, du, dofs, grid, limiter)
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
                    cureigenval = max_eigenval(eq, celldata, normalidx)[1]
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
    l = config.grid_elements
    ceildiv = (a, b) -> (a + b - 1) ÷ b
    midcell = (ceildiv(l, 2) - 1) * l + ceildiv(l, 2)
    println("Dofs in mid cell:")
    println("Cell idx: ", midcell)
    println("Dofs: ")
    print(grid.dofs[:, :, grid.cells[midcell].dataidx])
end

end # module TerraDG

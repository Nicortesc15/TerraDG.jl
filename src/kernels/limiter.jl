abstract type Limiter end

struct IdentityLimiter <: Limiter end

struct MinmodLimiter <: Limiter end


function requires_limiting(limiter::Limiter)
    true
end

function requires_limiting(limiter::IdentityLimiter)
    false
end



function make_limiter(config::Configuration)
    if config.limiter_name == "identity"
        return IdentityLimiter()
    elseif config.limiter_name == "minmod"
        return MinmodLimiter()
    else
        error("Unknown limiter: $(config.limiter_name)")
    end
end


struct SlopeLimiter
    averages::Array{Float64,2}
    slopes::Array{Float64,3}

    function SlopeLimiter(grid::Grid)
        # Ensure grid.dofs has at least 3 dimensions
        nvars = size(grid.dofs, 2)
        ncells = size(grid.dofs, 3)

        averages = Array{Float64}(undef, nvars, ncells)
        slopes = Array{Float64}(undef, nvars, ncells, 2)

        return new(averages, slopes)
    end
end

function main_limiter(grid::Grid, buffer::SlopeLimiter)
    basis = grid.basis
    dofs = grid.dofs
    cells = grid.cells
    linear_projection_coeff(basis, dofs, buffer)
    avg = buffer.averages
    @views b = buffer.slopes[:, :, 1]
    @views c = buffer.slopes[:, :, 2]
    lin_idx = LinearIndices(((size(basis, 1), size(basis, 1))))

    for cell in cells
        neighbors = get_neighbor_slopes(cell, buffer)
        dxdy = area(cell)
        @views (curr, left, top, right, bottom) = (avg[:, cell.dataidx], neighbors[:, 1], neighbors[:, 2], neighbors[:, 3], neighbors[:, 4])

        s1x = b[:, cell.dataidx] ./ dxdy
        s2x = (curr .- left) ./ dxdy
        s3x = (right .- curr) ./ dxdy

        s1y = c[:, cell.dataidx] ./ dxdy
        s2y = (curr .- bottom) ./ dxdy
        s3y = (top .- curr) ./ dxdy

        sx = minmod.(s1x, s2x, s3x)
        sy = minmod.(s1y, s2y, s3y)

        x_lim = .!isapprox.(s1x, sx, atol=1e-14, rtol=1e-14)
        y_lim = .!isapprox.(s1y, sy, atol=1e-14, rtol=1e-14)

        if any(x_lim) || any(y_lim)
            for idx in CartesianIndices((size(basis, 1), size(basis, 1)))
                x, y = globalposition(cell, (basis.quadpoints[idx[1]], basis.quadpoints[idx[2]]))
                dofs[lin_idx[idx], :, cell.dataidx] = curr .+ sx * (x - cell.center[1]) .+ sy * (y - cell.center[2])
            end
        end



    end

end


function linear_projection_coeff(basis, dofs, buffer::SlopeLimiter)
    # Get basis metadata
    quadweights = basis.quadweights
    quadpoints = basis.quadpoints
    basis_size_1d = size(basis, 1)
    shape = ntuple(_ -> basis_size_1d, basis.dimensions)
    lin_idx = LinearIndices(shape)

    # Reset output buffers
    buffer.averages .= 0.0
    buffer.slopes .= 0.0

    # Main loop over quadrature points
    @inbounds for idx in CartesianIndices(shape)
        i, j = idx[1], idx[2]
        w = quadweights[i] * quadweights[j]
        x = quadpoints[i]
        y = quadpoints[j]
        u = @view dofs[lin_idx[idx], :, :]

        buffer.averages[:, :] .+= u .* w
        buffer.slopes[:, :, 1] .+= u .* (x * w)
        buffer.slopes[:, :, 2] .+= u .* (y * w)
    end

    # Final scaling for slopes
    buffer.slopes[:, :, 1] .= buffer.slopes[:, :, 1] .* 12 .- buffer.averages .* 6
    buffer.slopes[:, :, 2] .= buffer.slopes[:, :, 2] .* 12 .- buffer.averages .* 6
end

function minmod(s1, s2, s3)

    if sign(s1) == sign(s2) && sign(s2) == sign(s3)
        return sign(s1) * minimum(abs.([s1, s2, s3]))
    else
        return 0.0
    end

end

function get_neighbor_slopes(cell::Cell, buffer::SlopeLimiter)
    neighbors = cell.neighbors
    is_boundaries = cell.facetypes .== boundary
    ndofs = size(buffer.averages, 1)
    avg_neighbors = zeros(ndofs, length(neighbors))
    for j in 1:length(neighbors)
        if is_boundaries[j]
            avg_neighbors[:, j] = buffer.averages[:, cell.dataidx]
        else
            avg_neighbors[:, j] = buffer.averages[:, neighbors[j].dataidx]
        end
    end
    return avg_neighbors
end


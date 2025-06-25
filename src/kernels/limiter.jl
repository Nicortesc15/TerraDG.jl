# Define Face enum
@enum Face left = 1 top = 2 right = 3 bottom = 4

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


function linear_projection_coeff(grid::Grid, buffer::SlopeLimiter)
    basis = grid.basis
    dofs = grid.dofs
    quadweights = basis.quadweights
    quadpoints = basis.quadpoints
    basis_size_1d = size(basis, 1)
    buffer.averages .= 0.0
    buffer.slopes .= 0.0

    shape = ntuple(_ -> basis_size_1d, basis.dimensions)
    lin_idx = LinearIndices(shape)

    for idx in CartesianIndices(shape)
        w_nd = prod(quadweights[j] for j in idx)
        buffer.averages[:, :] .+= @view(dofs[lin_idx[idx], :, :]) * w_nd
        buffer.slopes[:, :, 1] .+= @view(dofs[lin_idx[idx], :, :]) .* quadpoints[idx[1]] * w_nd
        buffer.slopes[:, :, 2] .+= @view(dofs[lin_idx[idx], :, :]) .* quadpoints[idx[2]] * w_nd
    end

end

# function cell_average(buffer::SlopeLimiter, grid::Grid)
#     basis = grid.basis
#     dofs = grid.dofs
#     quadweights = basis.quadweights
#     basis_size_1d = size(basis, 1)
#     buffer.averages .= 0.0

#     shape = ntuple(_ -> basis_size_1d, basis.dimensions)
#     lin_idx = LinearIndices(shape)

#     for idx in CartesianIndices(shape)
#         w_nd = prod(quadweights[j] for j in idx)
#         buffer.averages[:, :] .+= @view(dofs[lin_idx[idx], :, :]) * w_nd

#     end
# end

# function slope_bc(basis, dofs, direction)
#     quadpoints = basis.quadpoints
#     quadweights = basis.quadweights
#     basis_size_1d = size(basis, 1)
#     slope = zeros(size(dofs, 2), size(dofs, 3))

#     shape = ntuple(_ -> basis_size_1d, basis.dimensions)
#     lin_idx = LinearIndices(shape)

#     for idx in CartesianIndices(shape)
#         w_nd = prod(quadweights[idx[j]] for j in 1:basis.dimensions)
#         slope_bc[:, :] .+= @view(dofs[lin_idx[idx], :, :]) .* quadpoints[idx[direction]] * w_nd
#     end

#     return slope_bc


# end





# Computing cell average function with optional face argument
function cell_average(basis, coeffs; face::Union{Nothing,Face}=nothing)
    println("cell_average called")
    println("face = ", face)
    a = zeros(size(coeffs, 2))
    b = zeros(size(coeffs, 2))
    c = zeros(size(coeffs, 2))

    if face === nothing
        quadpoints = basis.quadpoints
        quadweights = basis.quadweights
    else
        # Use integer indexing from Face enum
        quadpoints = basis.quadpoints[Int(face)]
        quadweights = basis.quadweights[Int(face)]
    end

    for (q, w) in zip(quadpoints, quadweights)
        x, y = q
        u_q = evaluate_basis(basis, coeffs, q)
        a .+= w * u_q
        b .+= (1 / 12) * (x - 0.5) * u_q
        c .+= (1 / 12) * (y + 0.5) * u_q
    end
    return a, b, c
end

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

    bottom_idx = get_neighbor_index(cells[i], Face.bottom)
    top_idx = get_neighbor_index(cells[i], Face.top)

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

# Apply slope limiter using updated cell_average and slope computations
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

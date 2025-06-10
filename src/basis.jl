using FastGaussQuadrature

"""
    lagrange_1d(points, i, x)

Evaluate the Lagrange interpolation polynomial defined over nodal `points` with index `i`
at point `x`.
"""
function lagrange_1d(points, i, x)

    # Refactor for a vectorized version
    num = x .- points
    den = points[i] .- points
    num[i], den[i] = 1, 1   #exclude i value
    return prod(num ./ den)
end

"""
    lagrange_diff(points, i, x)

Evaluate the derivative of the Lagrange interpolation polynomial defined over nodal `points` 
with index `i` at point `x`.
"""
function lagrange_diff(points, i, x)
    xi = points[i]
    result = 0.0

    for j in eachindex(points)
        if j == i
            continue
        end
        xj = points[j]
        outer = 1 / (xi - xj)

        product = 1.0
        for m in eachindex(points)
            if m == i || m == j
                continue
            end
            xm = points[m]
            product *= (x - xm) / (xi - xm)
        end

        result += outer * product
    end

    return result
end

function lagrange_2d(points, k, x, y)
    n = length(points)
    i = div(k - 1, n) + 1
    j = mod(k - 1, n) + 1
    return lagrange_1d(points, i, x) * lagrange_1d(points, j, y)
end

function lagrange_diff_2d_x(points, k, x, y)
    n = length(points)
    i = div(k - 1, n) + 1
    j = mod(k - 1, n) + 1
    return lagrange_diff(points, i, x) * lagrange_1d(points, j, y)
end

function lagrange_diff_2d_y(points, k, x, y)
    n = length(points)
    i = div(k - 1, n) + 1
    j = mod(k - 1, n) + 1
    return lagrange_1d(points, i, x) * lagrange_diff(points, j, y)
end

"""
    get_quadpoints(n)

Compute quadrature points and weights for Gaussian quadrature
of order `n`.
The points (and thus the corresponding weights) are normalized to the range
``[0.0, 1.0]``.

Return a tuple of `points, weights`.
"""

function get_quadpoints(n)
    x, w = gausslegendre(n)
    # They are scaled in [-1.0, 1.0]
    # and we need [0.0, 1.0]
    (x .+ 1) ./ 2, w ./ 2

end

"""
    Basis

A standard 1-dimensional basis of `order::Integer`
with `quadpoints::Array{Float64,1}` and 
corresponding `quadweights::Array{Float64,1}`
Is the basis (pun intended) for tensor-product
bases.

    Basis(order::Integer, dimensions)

Initialize a basis of `order::Integer` and
dimensions `dimensions`.
"""

#Cahanged the basis so that it contains the number of Lagrange base nodes
struct Basis
    quadpoints::Array{Float64,1}
    quadweights::Array{Float64,1}
    order::Int64
    dimensions::Int64

    function Basis(order, dimensions)
        quadpoints, quadweights = get_quadpoints(order)
        new(quadpoints, quadweights, order, dimensions)
    end
end


"""
    Base.length(basis::Basis)

Return number of points for `basis` in n-dimensions.
"""
Base.length(basis::Basis) = basis.order^basis.dimensions   # We have to power to the No of dimensions

"""
    Base.size(basis::Basis)

Return number of points for `basis` for each dimensions as tuple.
"""
function Base.size(basis::Basis)
    ntuple(basis.dimensions) do _
        basis.order
    end
end

"""
    Base.size(basis::Basis, dim)

Return number of points for `basis` for dimensions `dim`.
"""
function Base.size(basis::Basis, dim::Integer)
    basis.order
end

"""
    evaluate_basis(basis::Basis, coeffs, x)

Evaluate the `basis` with coefficients
`coeffs` at point `x`.
"""
function evaluate_basis(basis::Basis, coeffs, x)
    basis_size_1d = size(basis, 1)
    dim = basis.dimensions
    shape = ntuple(_ -> basis_size_1d, basis.dimensions)
    result = 0.0

    lin_idx = LinearIndices(shape)

    for idx in CartesianIndices(shape)
        lagrange_nd = 1.0
        for j in 1:dim
            lagrange_nd *= lagrange_1d(basis.quadpoints, idx[j], x[j])
        end
        result += coeffs[lin_idx[idx]] * lagrange_nd
    end

    return result

end

"""
    project_to_reference_basis(fun, basis::Basis, ndofs)

Project the result of the function `fun` to coefficients
of the basis built of a tensor-product of `basis`.
The function `fun(x,y)`  takes in the ``x, y``-coordinates
and returns a vector with size `ndofs`.
The corresponding coefficients are returned.
"""
function project_to_reference_basis(fun, basis::Basis, ndofs)

    basissize_1d = size(basis, 1)
    basissize_nd = length(basis)
    quadpoints = basis.quadpoints
    coeffs = Matrix{Float64}(undef, basissize_nd, ndofs)

    lin_idx = LinearIndices((basissize_1d, basissize_1d))
    for idx in CartesianIndices((basissize_1d, basissize_1d))
        x = quadpoints[idx[1]]
        y = quadpoints[idx[2]]
        coeffs[lin_idx[idx], :] = fun(x, y)
    end

    return coeffs
end

function massmatrix(basis, dimensions)
    nq = length(basis.quadpoints)   # number of quadrature points in 1D
    nb = length(basis.quadpoints)   # number of basis functions in 1D (assuming same)

    # 1D mass matrix initialization
    M1d = zeros(nb, nb)

    # Compute 1D mass matrix entries
    for i in 1:nb
        for j in 1:nb
            sum_val = 0.0
            for q in 1:nq
                xq = basis.quadpoints[q]
                wq = basis.quadweights[q]
                φ_i = TerraDG.lagrange_1d(basis.quadpoints, i, xq)
                φ_j = TerraDG.lagrange_1d(basis.quadpoints, j, xq)
                sum_val += wq * φ_i * φ_j
            end
            M1d[i, j] = sum_val
        end
    end

    # Tensor product for multiple dimensions
    M = M1d
    for _ in 2:dimensions
        M = kron(M, M1d)
    end

    return M
end


"""
    derivativematrix(basis)

Returns the 2-dimensional derivative matrix for `basis`.
Multiplying this with flux-coefficients of shape
`(dimensions * basissize_2d, ndofs)` returns the
coefficients of the corresponding derivative.
"""
function derivativematrix(basis::Basis)
    nq = length(basis.quadpoints)      # number of quad points in 1D
    nb = length(basis)                 # number of basis functions

    #total_quad_points = nq * nq        # total 2D quad points

    # Allocate Dx, Dy: each maps coefficients (size nb) to values at quad points (size total_quad_points)
    Dx = zeros(nq*nq, nb)
    Dy = zeros(nq*nq, nb)

    # For each basis function j, evaluate derivative at all quad points p
    for j in 1:nb
        for p_x in 1:nq
            for p_y in 1:nq
                p = (p_y - 1)*nq + p_x  # flatten 2D indices

                xq = basis.quadpoints[p_x]
                yq = basis.quadpoints[p_y]

                Dx[p, j] = lagrange_diff_2d_x(basis.quadpoints, j, xq, yq)
                Dy[p, j] = lagrange_diff_2d_y(basis.quadpoints, j, xq, yq)
            end
        end
        return Dx, Dy 
    end

    # Concatenate Dx and Dy horizontally: size (total_quad_points, 2*nb)
    D = hcat(Dx, Dy)
    return D
end

# Compute the 2D tensor product of 1D quadrature weights
function tensor_weights(basis::Basis)
    qw = basis.quadweights
    n = length(qw)

    weights_2d = zeros(Float64, n * n)

    for j in 1:n
        for i in 1:n
            idx = (j - 1) * n + i
            weights_2d[idx] = qw[i] * qw[j]
        end
    end

    return weights_2d
end

# Build the block-diagonal weight matrix for DG mass matrix integration
function build_weight_matrix(basis::Basis, cell)
    # Get 2D quadrature weights
    weights_2d = tensor_weights(basis)
    n2 = length(weights_2d)

    # Cell size and Jacobian determinant
    hx, hy = cell.size
    detJ = hx * hy

    # A is a scaling matrix from coordinate transformation
    A = [detJ / hx, detJ / hy]

    # Diagonal matrices for x and y parts
    chi_x = Diagonal(A[1] .* weights_2d)
    chi_y = Diagonal(A[2] .* weights_2d)

    # Create block-diagonal matrix
    zero_block = zeros(n2, n2)
    top = hcat(chi_x, zero_block)
    bottom = hcat(zero_block, chi_y)
    chi = vcat(top, bottom)

    return chi
end

"""
    get_face_quadpoints(basis::Basis, face)

Return the quadrature points at the face `face` for basis `basis`.
"""
function get_face_quadpoints(basis::Basis, face)
    points = basis.quadpoints
    if face == left
        return [(0.0, v) for v in points]
    elseif face == top
        return [(v, 1.0) for v in points]
    elseif face == right
        return [(1.0, v) for v in points]
    elseif face == bottom
        return [(v, 0.0) for v in points]
    end
end

"""
    face_projection_matrix(basis, face)

Return the face projection matrix for `basis` and `face`.
Multiplying it with coefficient vector for the right basis
returns the coefficients of the solution evaluated at the 
quadrature nodes of the face.
"""

function face_projection_matrix(basis, face)  
    face_points = get_face_quadpoints(basis, face)
    basissize_1d = size(basis, 1)
    idx = CartesianIndices((basissize_1d, basissize_1d))
    return [lagrange_1d(basis.quadpoints, idx[j][1], face_points[i][1]) * lagrange_1d(basis.quadpoints, idx[j][2], face_points[i][2]) for i in 1:length(face_points), j in 1:length(idx)]

    # if face == left || face == right
    #     p2 = [lagrange_1d(basis.quadpoints, i, face_points[1][1]) for i in basissize_1d]
    #     p2 = reshape(p2, 1, :)
    #     p1 = [lagrange_1d(basis.quadpoints, i, x) for x in basis.quadpoints, i in 1:basissize_1d]
    #     return kron(p2, p1)

    # elseif face == top || face == bottom
    #     p2 = [lagrange_1d(basis.quadpoints, i, face_points[1][2]) for i in basissize_1d]
    #     p2 = reshape(p2, 1, :)
    #     p1 = [lagrange_1d(basis.quadpoints, i, x) for x in basis.quadpoints, i in basissize_1d]
    #     return kron(p1, p2)
    # end


end

"""
    evaluate_m_to_n_vandermonde_basis(basis) 

Return the Vandermonde matrix that converts between the 2D-modal 
(normalized) Legendre-basis and the 2D-nodal tensor-product basis built
with `basis`.
"""
function evaluate_m_to_n_vandermonde_basis(basis)
    Array{Float64}(I, length(basis), length(basis))
end

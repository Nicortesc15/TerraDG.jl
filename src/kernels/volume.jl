"""
    BuffersVolume(basis, ndofs)

This gives buffers that are used to store intermediate
results during `evaluate_volume`.
"""
struct BuffersVolume
    scaled_fluxcoeff::Array{Float64,2}
    χ::Diagonal{Float64,Array{Float64,1}}
    weights_2d::Vector{Float64}


    function BuffersVolume(basis, ndofs)

        basissize_nd = length(basis)

        scaled_fluxcoeff = zeros(basissize_nd * 2, ndofs)
        scaling = Diagonal(zeros(basissize_nd * 2))
        weights_2d = tensor_weights(basis)
        # scaling = build_weight_matrix(basis, cell)  # Build chi here

        new(scaled_fluxcoeff, scaling, weights_2d)

    end

end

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

function build_weight_matrix_scaled_flux(buffers::BuffersVolume, flux_coeff, basis::Basis, inverse_jacobian, volume)
    weights_2d = buffers.weights_2d

    A = volume .* inverse_jacobian  # This is J^{-T} * |det(J)|

    # Concatenate the diagonals for x and y parts
    chi = Diagonal(vcat(A[1, 1] .* weights_2d, A[2, 2] .* weights_2d))

    # Update the diagonal values in-place
    buffers.χ.diag .= chi.diag
    buffers.scaled_fluxcoeff .= buffers.χ * flux_coeff
end

"""
    evaluate_volume(globals, buffers, flux_coeff, basis, inverse_jacobian, volume, celldu)

Evaluates the volume term of our pde.

# Arguments
- `globals`: struct containing global matrices
- `buffers`: buffers to store intermediate results
- `flux_coeff`: coefficients of the flux
- `basis`: 1d-basis
- `inverse_jacobian`: inverse of the Jacobian matrix. Assumed to be diagonal.
- `volume`: n-dimensional volume of the cell. E.g., area of 2d-cell
- `celldu`: update of dofs, return value is added to this
"""
function evaluate_volume(globals, buffers, flux_coeff, basis, inverse_jacobian, volume, celldu)

    build_weight_matrix_scaled_flux(buffers, flux_coeff, basis, inverse_jacobian, volume)

    v = globals.reference_derivative_matrix * buffers.scaled_fluxcoeff

    # Update degrees of freedom:
    celldu .+= v
end

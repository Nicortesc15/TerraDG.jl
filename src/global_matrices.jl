"""
    struct GlobalMatrices

Stores global matrices and some other things.
Everything that is very expensive to compute which stays
constant throughout the simulation should be stored here.


    GlobalMatrices(basis::Basis, filter::Filter, dimensions)

Initialize GlobalMatrices for `basis`, `filter` and `dimensions`.
"""
struct GlobalMatrices
    normalsigns::Dict{Face,Int64}
    normalidxs::Dict{Face,Int64}
    oppositefaces::Dict{Face,Face}
    project_dofs_to_face::Dict{Face,Array{Float64,2}}
    project_flux_to_face::Dict{Face,Array{Float64,2}}
    project_dofs_from_face::Dict{Face,Array{Float64,2}}

    quadweights_nd::Array{Float64,1}
    reference_massmatrix_face::Array{Float64,2}
    reference_massmatrix_cell::Array{Float64,2}
    reference_derivative_matrix::Array{Float64,2}
    reference_derivative_matrix_x::Array{Float64,2}
    reference_derivative_matrix_y::Array{Float64,2}
    weights_2d::Vector{Float64}


    filter_matrix::Array{Float64,2}

    function GlobalMatrices(basis::Basis, filter::Filter, dimensions)
        faces = instances(TerraDG.Face)

        normalsigns = Dict(left => -1, right => 1, top => 1, bottom => -1)
        normalidxs = Dict(left => 1, right => 1, top => 2, bottom => 2)
        oppositefaces = Dict(left => right, right => left, top => bottom, bottom => top)

        # TODO: Implement
        project_dofs_to_face = Dict(f => face_projection_matrix(basis, f) for f in faces)
        project_flux_to_face = Dict(f => face_projection_matrix(basis, f) for f in faces) # this only applies if the flux is linear, the right way should be to evaluate the flux on the projected dofs on the face (non linear)
        project_dofs_from_face = Dict(f => transpose(project_dofs_to_face[f]) for f in faces)  # this is the transpose of face_projection_matrix


        # TODO: Implement
        basissize_1d = size(basis, 1)
        basissize_nd = length(basis)
        quadweights_nd = basis.quadweights

        reference_massmatrix_cell = massmatrix(basis, dimensions)
        reference_massmatrix_face = massmatrix(basis, dimensions - 1)
        reference_derivative_matrix = derivativematrix(basis)

        # Dx, Dy = derivativematrix(basis)
        # reference_derivative_matrix_x = Dx
        # reference_derivative_matrix_y = Dy
        weights_2d = tensor_weights(basis)

        filter_matrix = evaluate_filter_matrix(filter, basis)




        new(normalsigns, normalidxs, oppositefaces, project_dofs_to_face,
            project_flux_to_face, project_dofs_from_face, quadweights_nd,
            reference_massmatrix_face,
            reference_massmatrix_cell, reference_derivative_matrix, reference_derivative_matrix_x,
            reference_derivative_matrix_y, weights_2d,
            filter_matrix)
    end
end


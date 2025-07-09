function evaluate_source_integral(basis, source_coeff, volume, celldu)

    # calculate the scaling matrix
    s = volume .* source_coeff

    lin_idx = LinearIndices((basis.order, basis.order))
    for idx in CartesianIndices((basis.order, basis.order))
        s[lin_idx[idx], :] .= s[lin_idx[idx], :] .* basis.quadweights[idx[1]] .* basis.quadweights[idx[2]]
    end

    celldu .+= s
end


# function evaluate_source_integral(basis, cell_source, volume, celldu)
#     basissize_1d = size(basis, 1)

#     s = similar(cell_source)
#     lin_idx = LinearIndices((basissize_1d, basissize_1d))
#     for idx in CartesianIndices((basissize_1d, basissize_1d))
#         s[lin_idx[idx], :] .= cell_source[lin_idx[idx], :] .* basis.quadweights[idx[1]] .* basis.quadweights[idx[2]]
#     end
#     celldu .= volume .* s
# end

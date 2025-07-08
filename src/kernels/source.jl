

function interpolate_source_coeff(eq::Equation, scenario::Scenario, celldofs, cell, basis, cell_source)
    cell_source .= project_to_reference_basis(basis, get_ndofs(eq), celldofs) do dofs, px, py
        pxg, pyg = globalposition(cell, (px, py))
        evaluate_source(eq, scenario, (pxg, pyg), dofs)
    end
end

function evaluate_source_integral(eq, scenario, dofs, cell, basis, cell_source, volume, celldu)
    interpolate_source_coeff(eq, scenario, dofs, cell, basis, cell_source)
    basissize_1d = size(basis, 1)

    s = similar(cell_source)
    lin_idx = LinearIndices((basissize_1d, basissize_1d))
    for idx in CartesianIndices((basissize_1d, basissize_1d))
        s[lin_idx[idx], :] = cell_source[lin_idx[idx], :] .* basis.quadweights[idx[1]] .* basis.quadweights[idx[2]]
    end
    celldu .= volume .* s
end

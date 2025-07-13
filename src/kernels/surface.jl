"""
    struct BuffersFaceIntegral

Stores all temporary buffers needed during face integrals.
Avoids costly re-allocation.
"""
struct BuffersFaceIntegral
    dofsface::Array{Float64,2}
    dofsfaceneigh::Array{Float64,2}
    fluxface::Array{Float64,2}
    fluxfaceneigh::Array{Float64,2}
    numericalflux::Array{Float64,2}
    numericalflux_scaled::Array{Float64,2}

    function BuffersFaceIntegral(basis, ndofs)
        @assert basis.dimensions == 2
        basissize_1d = size(basis, 1)
        basissize_nd = length(basis)
        dofsface = zeros(basissize_1d, ndofs)
        dofsfaceneigh = similar(dofsface)
        fluxface = zeros(basissize_1d * 2, ndofs)
        fluxfaceneigh = similar(fluxface)
        numericalflux = similar(dofsface)
        numericalflux_scaled = similar(numericalflux)

        new(dofsface, dofsfaceneigh, fluxface, fluxfaceneigh, numericalflux, numericalflux_scaled)
    end
end

abstract type NumericalFlux end

struct Rusanov <: NumericalFlux end
struct HLL <: NumericalFlux end

function make_num_flux(config::Configuration)
    if config.flux_method == "rusanov"
        return Rusanov()
    elseif config.flux_method == "hll"
        return HLL()
    else
        error("Unknown limiter: $(config.flux_method)")
    end
end


"""
    rusanov(eq, dofs, dofsneigh, flux, fluxneigh, dx, normalidx, normalsign, numericalflux)

Computes the Rusanov (or local Lax-Friedrichs) numerical flux for degrees of freedom
`dofs`, degrees of freedoms of the neighbor `dofsneigh`, flux `flux`, flux of neighbor
`fluxneigh`, cellsize `dx`.
All quantities are assumed to be represented by a basis on the reference line.
The face is parametrized by a index `normalidx`, where 1 stands for a face in x-direction
and 2 for a face in y-direction.
The sign of the outer normal of the face is given by `normalsign`.

The numerical flux is stored in `numericalflux`.
Method also returns the maximal eigenvalue.
"""
function calculate_num_flux(num_flux::Rusanov, eq, dofs, dofsneigh, flux, fluxneigh, dx, normalidx, normalsign, numericalflux)
    # Calculate the maximum eigenvalue for the left and right states
    maxeigenval_left, mineigenval_left = max_eigenval(eq, dofs, normalidx)
    maxeigenval_right, mineigenval_right = max_eigenval(eq, dofsneigh, normalidx)
    maxeigenval = maximum(abs.([maxeigenval_left maxeigenval_right mineigenval_left mineigenval_right]))


    # select x or y components of the flux and fluxfaceneigh depending on normalidx to get the numericalflux
    n_nodes = size(dofs, 1)
    start = (normalidx - 1) * n_nodes + 1
    stop = normalidx * n_nodes

    f_left = flux[start:stop, :]
    f_right = fluxneigh[start:stop, :]

    numericalflux[:, :] .= 0.5 .* (f_left + f_right) + 0.5 * maxeigenval * normalsign .* (dofs .- dofsneigh)

    maxeigenval
end


function calculate_num_flux(num_flux::HLL, eq, dofs, dofsneigh, flux, fluxneigh, dx, normalidx, normalsign, numericalflux)
    maxeigenval_left, mineigenval_left = max_eigenval(eq, dofs, normalidx)
    maxeigenval_right, mineigenval_right = max_eigenval(eq, dofsneigh, normalidx)
    sr = max(maxeigenval_left, maxeigenval_right)
    sl = min(mineigenval_left, mineigenval_right)


    # select x or y components of the flux and fluxfaceneigh depending on normalidx to get the numericalflux
    n_nodes = size(dofs, 1)
    start = (normalidx - 1) * n_nodes + 1
    stop = normalidx * n_nodes

    f_left = flux[start:stop, :]
    f_right = fluxneigh[start:stop, :]

    if sl >= 0
        numericalflux[:, :] .= f_left
    elseif sr <= 0
        numericalflux[:, :] .= f_right
    else
        numericalflux[:, :] = (sr .* f_left .- sl .* f_right .+ normalsign * sl * sr .* (dofsneigh .- dofs)) ./ (sr - sl)
    end


    return maximum(abs.([sr, sl]))


end

"""
    project_to_faces(globals, dofs, flux, dofsface, fluxface, face)

Projects degrees of freedom `dofs` and `flux` to `face`.
Result is stored in `dofsface` and `fluxface`.
Projection matrices are stored in `globals`.
"""
function project_to_faces(globals, dofs, flux, dofsface, fluxface, face)
    P = globals.project_dofs_to_face[face]
    dofsface .= P * dofs
    n = size(dofsface, 1)
    m = size(dofs, 1)
    fluxface[1:n, :] .= P * flux[1:m, :]
    fluxface[n+1:end, :] .= P * flux[m+1:end, :]
end

"""
    evaluate_face_integral(eq, globals, buffers, cell, face, celldu)

Computes face integrals for equation `eq`, cell `cell` on face `face`.
Global matrices are passed in `globals`, buffers in `buffers`.
Result is stored in `celldu`.
"""
function evaluate_face_integral(num_flux, eq, globals, buffers, cell, face, celldu)
    normalidx = globals.normalidxs[face]
    normalsign = globals.normalsigns[face]

    buffers.numericalflux .= 0

    maxeigenval = calculate_num_flux(num_flux, eq, buffers.dofsface, buffers.dofsfaceneigh, buffers.fluxface, buffers.fluxfaceneigh, cell.size[normalidx], normalidx, normalsign, buffers.numericalflux)

    # Scale the numericalflux by the area
    buffers.numericalflux_scaled .= area(cell) .* (Diagonal(globals.quadweights_nd) * buffers.numericalflux)

    # TODO Modify celldu with update from face integral

    # Project numerical flux on face back into cell using transpose(P)
    P = globals.project_dofs_from_face[face]  # Assuming you store face projection matrices like this
    r = normalsign .* P * buffers.numericalflux_scaled
    celldu .-= r
    maxeigenval
end


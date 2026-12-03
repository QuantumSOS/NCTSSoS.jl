# The identity has coordinate 1 and value 1. Each remaining coordinate is a
# real moment parameter. For m† = phase * n, E(n) = conj(phase) * conj(E(m)).
function _native_sos_coordinates(L::MomentLinearData{K,C}) where {K,C}
    n = length(L.moments)
    partners = Vector{Int}(undef, n)
    phases = Vector{C}(undef, n)
    for (i, key) in enumerate(L.moments)
        adjoint_poly = simplify(adjoint(Polynomial(L.key_to_monomial[key])))
        length(adjoint_poly.terms) == 1 || return nothing
        coefficient, monomial = only(adjoint_poly)
        phase = _moment_linear_unit_phase(C, coefficient)
        phase === nothing && return nothing
        j = get(L.moment_index, _moment_key(K, monomial), 0)
        iszero(j) && return nothing
        partners[i] = j
        phases[i] = phase
    end

    identity = _sos_moment_index(L, L.identity)
    partners[identity] == identity && isone(phases[identity]) || return nothing

    inactive = 1 => zero(C)
    coordinates = fill((inactive, inactive), n)
    coordinates[identity] = (1 => one(C), inactive)
    n_coordinates = 1
    for i in eachindex(partners)
        j = partners[i]
        phase = phases[i]
        partners[j] == i && phases[j] == phase || return nothing
        (i == identity || j < i) && continue
        n_coordinates += 1
        if i == j
            # Pick a direction d satisfying conj(d) = phase * d.
            direction = phase == -1 ? convert(C, im) : one(C) + conj(phase)
            phase == 1 && (direction = one(C))
            coordinates[i] = (n_coordinates => direction, inactive)
        else
            coordinates[i] = (n_coordinates => one(C), (n_coordinates + 1) => convert(C, im))
            coordinates[j] = (n_coordinates => conj(phase), (n_coordinates + 1) => -im * conj(phase))
            n_coordinates += 1
        end
    end
    return coordinates, n_coordinates
end

function _native_sos_gram!(matches, model, block, L, coordinates)
    gram = _declare_psd_block_variable!(model, block.meta.cone, block.size)
    for j in 1:block.size, i in 1:j
        gram_re, gram_im = real(gram[i, j]), imag(gram[i, j])
        weight = i == j ? 1 : 2
        for (key, coefficient) in block.entries[i, j]
            for (row, direction) in coordinates[_sos_moment_index(L, key)]
                iszero(direction) && continue
                projected = coefficient * direction
                # Re(conj(G[i,j]) * H[i,j]) pairs the Gram and moment matrices.
                add_to_expression!(matches[row], -weight * real(projected), gram_re)
                add_to_expression!(matches[row], -weight * imag(projected), gram_im)
            end
        end
    end
    return nothing
end

function _project_native_sos_form!(projected, form, L, coordinates)
    empty!(projected)
    for (key, coefficient) in form
        for (row, direction) in coordinates[_sos_moment_index(L, key)]
            iszero(direction) && continue
            projected[row] = get(projected, row, zero(coefficient)) + coefficient * direction
        end
    end
    return nothing
end

function _append_native_sos_zero_row!(zero_rows, projected, part)
    row = [index => part(value) for (index, value) in projected if !iszero(part(value))]
    isempty(row) || push!(zero_rows, row)
    return nothing
end

function _native_sos_zero_rows(mp, L::MomentLinearData{K,C}, coordinates) where {K,C}
    RC = _sos_real_type(L)
    zero_rows = Vector{Pair{Int,RC}}[]
    projected = Dict{Int,C}()
    for (cone, mat) in mp.constraints
        cone == :Zero || continue
        # The physical moment coordinates supply the adjoint phase of each
        # original entry. Its real and imaginary parts are scalar equations.
        for j in axes(mat, 2), i in 1:j
            form = _linearize_moment_polynomial(K, C, mat[i, j])
            _project_native_sos_form!(projected, form, L, coordinates)
            _append_native_sos_zero_row!(zero_rows, projected, real)
            i == j || _append_native_sos_zero_row!(zero_rows, projected, imag)
        end
    end

    for block in L.psd_blocks_lin
        block.meta.cone == :PSD || continue
        # A real PSD block also requires zero imaginary entries.
        for j in 1:block.size, i in 1:j-1
            _project_native_sos_form!(projected, block.entries[i, j], L, coordinates)
            _append_native_sos_zero_row!(zero_rows, projected, imag)
        end
    end
    return zero_rows
end

function _eliminate_native_sos_zeros!(coordinates, n_coordinates, zero_rows)
    dependents = [Int[] for _ in 1:n_coordinates]
    remaining = length.(zero_rows)
    pending = findall(==(1), remaining)
    for (row_index, row) in enumerate(zero_rows), (coordinate, _) in row
        push!(dependents[coordinate], row_index)
    end

    pinned = falses(n_coordinates)
    next = 1
    while next <= length(pending)
        row_index = pending[next]
        next += 1
        remaining[row_index] == 1 || continue
        index = findfirst(term -> !pinned[first(term)], zero_rows[row_index])
        coordinate = first(zero_rows[row_index][index])
        # Coordinate 1 is the identity, fixed to one. Preserve any scalar
        # constraint on it so infeasibility reaches the solver.
        coordinate == 1 && continue
        pinned[coordinate] = true
        for dependent in dependents[coordinate]
            remaining[dependent] -= 1
            remaining[dependent] == 1 && push!(pending, dependent)
        end
    end

    active_indices = cumsum(.!pinned)
    active_indices[pinned] .= 0
    for i in eachindex(coordinates)
        coordinates[i] = map(coordinates[i]) do (coordinate, direction)
            index = active_indices[coordinate]
            iszero(index) ? (1 => zero(direction)) : (index => direction)
        end
    end
    return active_indices, n_coordinates - count(pinned)
end

function _sos_dualize_native(mp::MomentProblem)
    L = mp.linear
    C = _sos_coeff_type(L)
    C <: Complex || return nothing
    RC = _sos_real_type(L)
    iszero(mp.objective - adjoint(mp.objective)) || return nothing
    for (cone, mat) in mp.constraints
        cone in (:Zero, :PSD, :HPSD) || return nothing
        _is_hermitian_poly_matrix(mat) || return nothing
    end

    orbit_data = _native_sos_coordinates(L)
    orbit_data === nothing && return nothing
    coordinates, n_coordinates = orbit_data
    zero_rows = _native_sos_zero_rows(mp, L, coordinates)
    active_indices, n_active = _eliminate_native_sos_zeros!(coordinates, n_coordinates, zero_rows)

    model = GenericModel{RC}()
    matches = [zero(GenericAffExpr{RC,GenericVariableRef{RC}}) for _ in 1:n_active]
    projected = Dict{Int,C}()

    _project_native_sos_form!(projected, L.objective_lin, L, coordinates)
    for (row, coefficient) in projected
        add_to_expression!(matches[row], real(coefficient))
    end

    for block in L.psd_blocks_lin
        _native_sos_gram!(matches, model, block, L, coordinates)
    end

    for row in zero_rows
        any(term -> !iszero(active_indices[first(term)]), row) || continue
        multiplier = @variable(model, set_string_name=false)
        for (coordinate, coefficient) in row
            index = active_indices[coordinate]
            iszero(index) && continue
            add_to_expression!(matches[index], -coefficient, multiplier)
        end
    end

    @objective(model, Max, first(matches))
    equalities = @constraint(model, matches[2:end] .== 0)
    moment_keys = L.moments
    model.ext[:NCTSSoS_sos_moments] = function (result_index)
        # The conic dual of max f₀ subject to fᵢ = 0 minimizes the original
        # moment objective with the equality dual as the moment parameter.
        parameters = RC[one(RC); [dual(eq; result=result_index) for eq in equalities]]
        return Dict(
            key => sum(parameters[row] * direction for (row, direction) in coordinates[idx])
            for (idx, key) in enumerate(moment_keys)
        )
    end
    return SOSProblem(model, length(L.moments))
end

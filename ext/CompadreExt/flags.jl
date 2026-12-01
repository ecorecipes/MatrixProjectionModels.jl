"""
Quality flag checks for COMPADRE/COMADRE databases (`cdb_flag`).
"""

const _ALL_CDB_CHECKS = Symbol[:check_NA_A,
                               :check_NA_U,
                               :check_NA_F,
                               :check_NA_C,
                               :check_zero_U,
                               :check_singular_U,
                               :check_component_sum,
                               :check_ergodic,
                               :check_irreducible,
                               :check_primitive,
                               :check_surv_gte_1]

_has_na(M::AbstractMatrix) = any(x -> ismissing(x) || (x isa AbstractFloat && isnan(x)), M)

"""
    cdb_flag(cdb::CompadreDB; checks=_ALL_CDB_CHECKS, return_db::Bool=true)

Evaluate standard COMPADRE/COMADRE matrix quality checks for every row of `cdb`.

Available checks:
- `:check_NA_A`, `:check_NA_U`, `:check_NA_F`, `:check_NA_C`: `true` if matrix has `NaN`/`missing`
- `:check_zero_U`: `true` if `matU` is identically zero
- `:check_singular_U`: `true` if `I - matU` is singular (fundamental matrix undefined)
- `:check_component_sum`: `true` if `matA ≈ matU + matF + matC` (within `1e-6`)
- `:check_ergodic`: `true` if `matA` is ergodic
- `:check_irreducible`: `true` if `matA` is irreducible
- `:check_primitive`: `true` if `matA` is primitive
- `:check_surv_gte_1`: `true` if any column sum of `matU` is `>= 1`

When `return_db=true` (default, matching `Rcompadre::cdb_flag`), returns a new
[`CompadreDB`](@ref) with the flag columns attached to `cdb.data`. When
`return_db=false`, returns only the `DataFrame` of flag columns.
"""
function MPM.cdb_flag(cdb::CompadreDB;
                      checks::AbstractVector{Symbol}=_ALL_CDB_CHECKS,
                      return_db::Bool=true)
    for chk in checks
        chk in _ALL_CDB_CHECKS ||
            throw(ArgumentError("Unknown quality check :$chk. Valid checks: $(_ALL_CDB_CHECKS)"))
    end

    mats = CompadreMat[_as_compadre_mat(m) for m in cdb.data.mat]
    n = length(mats)
    flags = DataFrame()

    for chk in checks
        col = Vector{Bool}(undef, n)
        for i in 1:n
            cm = mats[i]
            na_A = _has_na(cm.matA)
            na_U = _has_na(cm.matU)
            na_F = _has_na(cm.matF)
            na_C = _has_na(cm.matC)

            if chk === :check_NA_A
                col[i] = na_A
            elseif chk === :check_NA_U
                col[i] = na_U
            elseif chk === :check_NA_F
                col[i] = na_F
            elseif chk === :check_NA_C
                col[i] = na_C
            elseif chk === :check_zero_U
                col[i] = !na_U && all(==(0), cm.matU)
            elseif chk === :check_singular_U
                if na_U
                    col[i] = true
                else
                    col[i] = MPM._fundamental_matrix(cm.matU) === nothing
                end
            elseif chk === :check_component_sum
                if na_A || na_U || na_F || na_C
                    col[i] = false
                else
                    col[i] = maximum(abs.(cm.matA .- (cm.matU .+ cm.matF .+ cm.matC))) <=
                             1e-6
                end
            elseif chk === :check_ergodic
                col[i] = !na_A && _safe_mat_prop(MPM.is_ergodic, cm.matA)
            elseif chk === :check_irreducible
                col[i] = !na_A && _safe_mat_prop(MPM.is_irreducible, cm.matA)
            elseif chk === :check_primitive
                col[i] = !na_A && _safe_mat_prop(MPM.is_primitive, cm.matA)
            elseif chk === :check_surv_gte_1
                col[i] = !na_U &&
                         any(j -> sum(@view cm.matU[:, j]) >= 1.0, axes(cm.matU, 2))
            end
        end
        flags[!, chk] = col
    end

    if !return_db
        return flags
    end

    df = copy(getfield(cdb, :data))
    for chk in checks
        df[!, chk] = flags[!, chk]
    end
    return CompadreDB(df, getfield(cdb, :version), getfield(cdb, :db_type))
end

function _safe_mat_prop(f::Function, A::AbstractMatrix)
    try
        return Bool(f(A))
    catch
        return false
    end
end

"""
Weighted averaging of vital rates across stages.
Based on Rage::vr_survival, vr_growth, vr_shrinkage, vr_stasis, vr_fecundity.
"""

function _weighted_stage_mean(
        vals::AbstractVector{<:Real},
        mask::AbstractVector{Bool},
        weights::Union{Nothing, AbstractVector}
    )
    if weights !== nothing
        s = sum(weights)
        return s > 0 ? dot(vals, weights) / s : 0.0
    end
    total = 0.0
    count = 0
    for i in eachindex(vals, mask)
        if mask[i]
            total += float(vals[i])
            count += 1
        end
    end
    return count > 0 ? total / count : 0.0
end

"""
    vr_survival(matU::AbstractMatrix; weights::Union{Nothing,AbstractVector}=nothing)

Mean survival rate across stages where survival is defined (positive column sum in `matU`),
matching `Rage::vr_survival`. Pass `weights` (e.g. `stable_distribution(A)`) for weighted
averaging.
"""
function vr_survival(matU::AbstractMatrix; weights::Union{Nothing, AbstractVector} = nothing)
    vals = vr_vec_survival(matU)
    col_sums = vec(sum(matU; dims = 1))
    mask = col_sums .> 0
    return _weighted_stage_mean(vals, mask, weights)
end

"""
    vr_growth(matU::AbstractMatrix; weights::Union{Nothing,AbstractVector}=nothing)

Mean conditional growth (progression) rate across stages that can grow (`1:(n-1)` with
positive column survival in `matU`), matching `Rage::vr_growth`.
"""
function vr_growth(matU::AbstractMatrix; weights::Union{Nothing, AbstractVector} = nothing)
    n = size(matU, 1)
    vals = vr_vec_growth(matU)
    col_sums = vec(sum(matU; dims = 1))
    mask = [j < n && col_sums[j] > 0 for j in 1:n]
    return _weighted_stage_mean(vals, mask, weights)
end

"""
    vr_shrinkage(matU::AbstractMatrix; weights::Union{Nothing,AbstractVector}=nothing)

Mean conditional shrinkage (retrogression) rate across stages that can shrink (`2:n` with
positive column survival in `matU`), matching `Rage::vr_shrinkage`.
"""
function vr_shrinkage(matU::AbstractMatrix; weights::Union{Nothing, AbstractVector} = nothing)
    n = size(matU, 1)
    vals = vr_vec_shrinkage(matU)
    col_sums = vec(sum(matU; dims = 1))
    mask = [j > 1 && col_sums[j] > 0 for j in 1:n]
    return _weighted_stage_mean(vals, mask, weights)
end

"""
    vr_stasis(matU::AbstractMatrix; weights::Union{Nothing,AbstractVector}=nothing)

Mean conditional stasis rate across stages with positive column survival in `matU`,
matching `Rage::vr_stasis`.
"""
function vr_stasis(matU::AbstractMatrix; weights::Union{Nothing, AbstractVector} = nothing)
    vals = vr_vec_stasis(matU)
    col_sums = vec(sum(matU; dims = 1))
    mask = col_sums .> 0
    return _weighted_stage_mean(vals, mask, weights)
end

"""
    vr_fecundity(matU::AbstractMatrix, matF::AbstractMatrix;
                 weights::Union{Nothing,AbstractVector}=nothing)

Mean fecundity rate across reproductive stages (columns with positive fecundity in `matF`),
matching `Rage::vr_fecundity`.
"""
function vr_fecundity(
        matU::AbstractMatrix, matF::AbstractMatrix;
        weights::Union{Nothing, AbstractVector} = nothing
    )
    vals = vr_vec_reproduction(matU, matF)
    f_sums = vec(sum(matF; dims = 1))
    mask = f_sums .> 0
    return _weighted_stage_mean(vals, mask, weights)
end

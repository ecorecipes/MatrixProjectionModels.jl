"""
Elementwise summary statistics across collections of MPMs (`mpm_mean`, `mpm_sd`, `mpm_median`).
"""

function _elementwise_stat(mats::AbstractVector{<:AbstractMatrix}, stat_fn::Function;
                           na_rm::Bool=false)
    isempty(mats) &&
        throw(ArgumentError("Cannot compute summary statistic of empty matrix collection"))
    dims = size(mats[1])
    for (k, M) in enumerate(mats)
        size(M) == dims ||
            throw(DimensionMismatch("Matrix $k has size $(size(M)), expected $dims"))
    end
    nr, nc = dims
    out = Matrix{Float64}(undef, nr, nc)
    for j in 1:nc, i in 1:nr
        vals = Float64[]
        has_na = false
        for M in mats
            v = M[i, j]
            if ismissing(v) || isnan(v)
                has_na = true
                na_rm || break
            else
                push!(vals, Float64(v))
            end
        end
        if (!na_rm && has_na) || isempty(vals)
            out[i, j] = NaN
        else
            out[i, j] = Float64(stat_fn(vals))
        end
    end
    return out
end

function _safe_std(vals::Vector{Float64})
    length(vals) <= 1 && return NaN
    return std(vals)
end

"""
    mpm_mean(mats; na_rm::Bool=false)

Compute the elementwise mean across a vector of matrices, `CompadreMat`s,
`MatrixProjectionModel`s, or a `CompadreDB`.
"""
function MPM.mpm_mean(mats::AbstractVector{<:AbstractMatrix}; na_rm::Bool=false)
    return _elementwise_stat(mats, mean; na_rm=na_rm)
end

function MPM.mpm_mean(mats::AbstractVector{<:CompadreMat}; na_rm::Bool=false)
    isempty(mats) && throw(ArgumentError("Cannot compute mpm_mean of empty collection"))
    A = _elementwise_stat([m.matA for m in mats], mean; na_rm=na_rm)
    U = _elementwise_stat([m.matU for m in mats], mean; na_rm=na_rm)
    F = _elementwise_stat([m.matF for m in mats], mean; na_rm=na_rm)
    C = _elementwise_stat([m.matC for m in mats], mean; na_rm=na_rm)
    return CompadreMat(A, U, F, C, copy(mats[1].matrixClass))
end

function MPM.mpm_mean(mpms::AbstractVector{<:MPM.MatrixProjectionModel}; na_rm::Bool=false)
    isempty(mpms) && throw(ArgumentError("Cannot compute mpm_mean of empty collection"))
    A = _elementwise_stat([m.A for m in mpms], mean; na_rm=na_rm)
    U = _elementwise_stat([m.U for m in mpms], mean; na_rm=na_rm)
    F = _elementwise_stat([m.F for m in mpms], mean; na_rm=na_rm)
    C = _elementwise_stat([m.C for m in mpms], mean; na_rm=na_rm)
    return MPM.MatrixProjectionModel(A, U, F, C;
                                     stages=copy(mpms[1].stages),
                                     stage_names=copy(mpms[1].stage_names))
end

function MPM.mpm_mean(cdb::CompadreDB; na_rm::Bool=false)
    return MPM.mpm_mean(CompadreMat[_as_compadre_mat(m) for m in cdb.data.mat]; na_rm=na_rm)
end

"""
    mpm_sd(mats; na_rm::Bool=false)

Compute the elementwise sample standard deviation across a vector of matrices,
`CompadreMat`s, `MatrixProjectionModel`s, or a `CompadreDB`.
"""
function MPM.mpm_sd(mats::AbstractVector{<:AbstractMatrix}; na_rm::Bool=false)
    return _elementwise_stat(mats, _safe_std; na_rm=na_rm)
end

function MPM.mpm_sd(mats::AbstractVector{<:CompadreMat}; na_rm::Bool=false)
    isempty(mats) && throw(ArgumentError("Cannot compute mpm_sd of empty collection"))
    A = _elementwise_stat([m.matA for m in mats], _safe_std; na_rm=na_rm)
    U = _elementwise_stat([m.matU for m in mats], _safe_std; na_rm=na_rm)
    F = _elementwise_stat([m.matF for m in mats], _safe_std; na_rm=na_rm)
    C = _elementwise_stat([m.matC for m in mats], _safe_std; na_rm=na_rm)
    return CompadreMat(A, U, F, C, copy(mats[1].matrixClass))
end

function MPM.mpm_sd(mpms::AbstractVector{<:MPM.MatrixProjectionModel}; na_rm::Bool=false)
    isempty(mpms) && throw(ArgumentError("Cannot compute mpm_sd of empty collection"))
    A = _elementwise_stat([m.A for m in mpms], _safe_std; na_rm=na_rm)
    U = _elementwise_stat([m.U for m in mpms], _safe_std; na_rm=na_rm)
    F = _elementwise_stat([m.F for m in mpms], _safe_std; na_rm=na_rm)
    C = _elementwise_stat([m.C for m in mpms], _safe_std; na_rm=na_rm)
    return MPM.MatrixProjectionModel(A, U, F, C;
                                     stages=copy(mpms[1].stages),
                                     stage_names=copy(mpms[1].stage_names))
end

function MPM.mpm_sd(cdb::CompadreDB; na_rm::Bool=false)
    return MPM.mpm_sd(CompadreMat[_as_compadre_mat(m) for m in cdb.data.mat]; na_rm=na_rm)
end

"""
    mpm_median(mats; na_rm::Bool=false)

Compute the elementwise median across a vector of matrices, `CompadreMat`s,
`MatrixProjectionModel`s, or a `CompadreDB`.
"""
function MPM.mpm_median(mats::AbstractVector{<:AbstractMatrix}; na_rm::Bool=false)
    return _elementwise_stat(mats, median; na_rm=na_rm)
end

function MPM.mpm_median(mats::AbstractVector{<:CompadreMat}; na_rm::Bool=false)
    isempty(mats) && throw(ArgumentError("Cannot compute mpm_median of empty collection"))
    A = _elementwise_stat([m.matA for m in mats], median; na_rm=na_rm)
    U = _elementwise_stat([m.matU for m in mats], median; na_rm=na_rm)
    F = _elementwise_stat([m.matF for m in mats], median; na_rm=na_rm)
    C = _elementwise_stat([m.matC for m in mats], median; na_rm=na_rm)
    return CompadreMat(A, U, F, C, copy(mats[1].matrixClass))
end

function MPM.mpm_median(mpms::AbstractVector{<:MPM.MatrixProjectionModel};
                        na_rm::Bool=false)
    isempty(mpms) && throw(ArgumentError("Cannot compute mpm_median of empty collection"))
    A = _elementwise_stat([m.A for m in mpms], median; na_rm=na_rm)
    U = _elementwise_stat([m.U for m in mpms], median; na_rm=na_rm)
    F = _elementwise_stat([m.F for m in mpms], median; na_rm=na_rm)
    C = _elementwise_stat([m.C for m in mpms], median; na_rm=na_rm)
    return MPM.MatrixProjectionModel(A, U, F, C;
                                     stages=copy(mpms[1].stages),
                                     stage_names=copy(mpms[1].stage_names))
end

function MPM.mpm_median(cdb::CompadreDB; na_rm::Bool=false)
    return MPM.mpm_median(CompadreMat[_as_compadre_mat(m) for m in cdb.data.mat];
                          na_rm=na_rm)
end

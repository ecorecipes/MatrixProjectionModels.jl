"""
Construct a `CompadreDB` from matrices and metadata (`cdb_build_cdb`).
"""

function _coerce_compadre_mat(x::CompadreMat)
    return CompadreMat{Float64}(Matrix{Float64}(x.matA), Matrix{Float64}(x.matU),
                                Matrix{Float64}(x.matF), Matrix{Float64}(x.matC),
                                copy(x.matrixClass))
end

function _coerce_compadre_mat(m::MPM.MatrixProjectionModel)
    return CompadreMat{Float64}(Matrix{Float64}(m.A), Matrix{Float64}(m.U),
                                Matrix{Float64}(m.F), Matrix{Float64}(m.C),
                                copy(m.stages))
end

function _coerce_compadre_mat(A::AbstractMatrix)
    Af = Matrix{Float64}(A)
    Z = zeros(Float64, size(Af))
    return CompadreMat{Float64}(Af, copy(Af), Z, copy(Z), MPM.StageClass[])
end

"""
    cdb_build_cdb(mat_a, mat_u, mat_f, mat_c;
                  metadata=nothing, stage_classes=nothing,
                  version="custom", db_type=:compadre) -> CompadreDB
    cdb_build_cdb(metadata::DataFrame, matrices::AbstractVector;
                  version="custom", db_type=:compadre) -> CompadreDB
    cdb_build_cdb(matrices::AbstractVector;
                  metadata=nothing, version="custom", db_type=:compadre) -> CompadreDB

Construct a [`CompadreDB`](@ref) from component matrix vectors or a vector of
`MatrixProjectionModel`/`CompadreMat` objects plus optional metadata `DataFrame`.
"""
function MPM.cdb_build_cdb(mat_a::AbstractVector{<:AbstractMatrix},
                           mat_u::AbstractVector{<:AbstractMatrix},
                           mat_f::AbstractVector{<:AbstractMatrix},
                           mat_c::AbstractVector{<:AbstractMatrix};
                           metadata::Union{Nothing,DataFrame}=nothing,
                           stage_classes::Union{Nothing,
                                                AbstractVector{<:AbstractVector{MPM.StageClass}}}=nothing,
                           version::AbstractString="custom",
                           db_type::Symbol=:compadre)
    n = length(mat_a)
    length(mat_u) == n && length(mat_f) == n && length(mat_c) == n ||
        throw(DimensionMismatch("mat_a, mat_u, mat_f, and mat_c must have the same length"))
    if stage_classes !== nothing && length(stage_classes) != n
        throw(DimensionMismatch("stage_classes length ($(length(stage_classes))) must match number of matrices ($n)"))
    end

    mats = Vector{CompadreMat{Float64}}(undef, n)
    for i in 1:n
        sc = stage_classes === nothing ? MPM.StageClass[] :
             collect(MPM.StageClass, stage_classes[i])
        mats[i] = CompadreMat(mat_a[i], mat_u[i], mat_f[i], mat_c[i], sc)
    end

    df = metadata === nothing ? DataFrame() : copy(metadata)
    if metadata !== nothing && nrow(df) != n
        throw(DimensionMismatch("metadata has $(nrow(df)) rows, expected $n"))
    end
    return _assemble_cdb(df, mats; version=version, db_type=db_type)
end

function MPM.cdb_build_cdb(metadata::DataFrame, matrices::AbstractVector;
                           version::AbstractString="custom",
                           db_type::Symbol=:compadre)
    n = length(matrices)
    nrow(metadata) == n ||
        throw(DimensionMismatch("metadata has $(nrow(metadata)) rows, expected $n"))
    mats = CompadreMat{Float64}[_coerce_compadre_mat(m) for m in matrices]
    return _assemble_cdb(copy(metadata), mats; version=version, db_type=db_type)
end

function MPM.cdb_build_cdb(matrices::AbstractVector;
                           metadata::Union{Nothing,DataFrame}=nothing,
                           version::AbstractString="custom",
                           db_type::Symbol=:compadre)
    mats = CompadreMat{Float64}[_coerce_compadre_mat(m) for m in matrices]
    n = length(mats)
    df = metadata === nothing ? DataFrame() : copy(metadata)
    if metadata !== nothing && nrow(df) != n
        throw(DimensionMismatch("metadata has $(nrow(df)) rows, expected $n"))
    end
    return _assemble_cdb(df, mats; version=version, db_type=db_type)
end

function _assemble_cdb(df::DataFrame, mats::Vector{CompadreMat{Float64}};
                       version::AbstractString="custom",
                       db_type::Symbol=:compadre)
    n = length(mats)
    if !("MatrixID" in names(df))
        df.MatrixID = ["MPM_$i" for i in 1:n]
    end
    if !("MatrixDimension" in names(df))
        df.MatrixDimension = [size(m.matA, 1) for m in mats]
    end
    df.mat = mats
    return CompadreDB(df, String(version), db_type)
end

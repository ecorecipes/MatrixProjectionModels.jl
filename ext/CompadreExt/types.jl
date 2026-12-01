"""
COMPADRE/COMADRE database types for Julia.
"""

"""
    CompadreMat{T<:Real}

Single MPM entry stored inside a [`CompadreDB`](@ref), holding the full
projection matrix `matA` and its decomposition (`matU`, `matF`, `matC`),
along with optional stage classification metadata (`matrixClass`).
"""
struct CompadreMat{T<:Real}
    matA::Matrix{T}
    matU::Matrix{T}
    matF::Matrix{T}
    matC::Matrix{T}
    matrixClass::Vector{MPM.StageClass}

    function CompadreMat{T}(matA::Matrix{T}, matU::Matrix{T},
                            matF::Matrix{T}, matC::Matrix{T},
                            matrixClass::Vector{MPM.StageClass}) where {T<:Real}
        n = size(matA, 1)
        size(matA, 2) == n || throw(DimensionMismatch("matA must be square"))
        size(matU) == (n, n) || throw(DimensionMismatch("matU must match matA dimensions"))
        size(matF) == (n, n) || throw(DimensionMismatch("matF must match matA dimensions"))
        size(matC) == (n, n) || throw(DimensionMismatch("matC must match matA dimensions"))
        if !isempty(matrixClass) && length(matrixClass) != n
            throw(DimensionMismatch("matrixClass length ($(length(matrixClass))) must match matrix dimension ($n)"))
        end
        return new{T}(matA, matU, matF, matC, matrixClass)
    end
end

function CompadreMat(matA::AbstractMatrix, matU::AbstractMatrix,
                     matF::AbstractMatrix, matC::AbstractMatrix,
                     matrixClass::Vector{MPM.StageClass}=MPM.StageClass[])
    T = promote_type(Float64, eltype(matA), eltype(matU), eltype(matF), eltype(matC))
    return CompadreMat{T}(Matrix{T}(matA), Matrix{T}(matU),
                          Matrix{T}(matF), Matrix{T}(matC),
                          copy(matrixClass))
end

function CompadreMat(mpm::MPM.MatrixProjectionModel)
    return CompadreMat(mpm.A, mpm.U, mpm.F, mpm.C, copy(mpm.stages))
end

function MPM.MatrixProjectionModel(cm::CompadreMat)
    n = size(cm.matA, 1)
    stage_names = if length(cm.matrixClass) == n
        raw = [Symbol(isempty(strip(s.author)) ? "stage_$(s.number)" : strip(s.author))
               for s in cm.matrixClass]
        length(unique(raw)) == n ? raw : [Symbol("stage_$i") for i in 1:n]
    else
        [Symbol("stage_$i") for i in 1:n]
    end
    return MPM.MatrixProjectionModel(copy(cm.matA), copy(cm.matU),
                                     copy(cm.matF), copy(cm.matC);
                                     stages=copy(cm.matrixClass),
                                     stage_names=stage_names)
end

Base.size(cm::CompadreMat) = size(cm.matA)
Base.size(cm::CompadreMat, d::Integer) = size(cm.matA, d)

function Base.:(==)(a::CompadreMat, b::CompadreMat)
    return isequal(a.matA, b.matA) &&
           isequal(a.matU, b.matU) &&
           isequal(a.matF, b.matF) &&
           isequal(a.matC, b.matC) &&
           a.matrixClass == b.matrixClass
end

"""
    CompadreDB <: AbstractCompadreDB

Container for a COMPADRE or COMADRE database, storing metadata and a `:mat`
column of [`CompadreMat`](@ref) records in `data::DataFrame`.
"""
struct CompadreDB <: MPM.AbstractCompadreDB
    data::DataFrame
    version::String
    db_type::Symbol  # :compadre or :comadre
end

function CompadreDB(data::DataFrame; version::AbstractString="unknown",
                    db_type::Symbol=:compadre)
    return CompadreDB(data, String(version), db_type)
end

DataFrames.nrow(cdb::CompadreDB) = nrow(getfield(cdb, :data))
DataFrames.ncol(cdb::CompadreDB) = ncol(getfield(cdb, :data))
Base.length(cdb::CompadreDB) = nrow(getfield(cdb, :data))
Base.size(cdb::CompadreDB) = size(getfield(cdb, :data))
Base.size(cdb::CompadreDB, d::Integer) = size(getfield(cdb, :data), d)
Base.names(cdb::CompadreDB) = names(getfield(cdb, :data))

function Base.getindex(cdb::CompadreDB, idx::AbstractVector)
    return CompadreDB(getfield(cdb, :data)[idx, :], getfield(cdb, :version),
                      getfield(cdb, :db_type))
end

function Base.getindex(cdb::CompadreDB, idx::Integer)
    return CompadreDB(getfield(cdb, :data)[[idx], :], getfield(cdb, :version),
                      getfield(cdb, :db_type))
end

function Base.getindex(cdb::CompadreDB, ::Colon)
    return CompadreDB(copy(getfield(cdb, :data)), getfield(cdb, :version),
                      getfield(cdb, :db_type))
end

function Base.getproperty(cdb::CompadreDB, name::Symbol)
    if name === :data || name === :version || name === :db_type
        return getfield(cdb, name)
    end
    return getproperty(getfield(cdb, :data), name)
end

function Base.propertynames(cdb::CompadreDB, private::Bool=false)
    return (fieldnames(CompadreDB)..., propertynames(getfield(cdb, :data), private)...)
end

function Base.show(io::IO, cdb::CompadreDB)
    n = nrow(cdb)
    db_label = uppercase(string(getfield(cdb, :db_type)))
    ver = getfield(cdb, :version)
    return print(io, "CompadreDB($db_label v$ver, $n matrices, $(ncol(cdb)) columns)")
end

# Stage class parsing / serialization helpers
function _parse_stage_class_type(s::AbstractString)
    low = lowercase(strip(s))
    if low in ("prop", "propagule", "propagulestage")
        return MPM.PropaguleStage
    elseif low in ("dorm", "dormant", "dormantstage")
        return MPM.DormantStage
    elseif low in ("active", "activestage")
        return MPM.ActiveStage
    else
        throw(ArgumentError("Unrecognized stage class type: $(repr(s))"))
    end
end

function _stage_class_type_str(t::MPM.StageClassType)
    if t == MPM.PropaguleStage
        return "prop"
    elseif t == MPM.DormantStage
        return "dorm"
    else
        return "active"
    end
end

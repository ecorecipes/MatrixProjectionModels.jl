"""
COMPADRE database accessors: extract matrices, metadata, and record IDs.
"""

_as_compadre_mat(cm::CompadreMat) = cm
_as_compadre_mat(mpm::MPM.MatrixProjectionModel) = CompadreMat(mpm)

"""
    cdb_matA(cdb::CompadreDB) -> Vector{Matrix{Float64}}

Return the vector of full projection matrices `A` from `cdb`.
"""
function MPM.cdb_matA(cdb::CompadreDB)
    return Matrix{Float64}[Matrix{Float64}(_as_compadre_mat(m).matA) for m in cdb.data.mat]
end
MPM.cdb_matA(cm::CompadreMat) = Matrix{Float64}(cm.matA)
MPM.cdb_matA(mpm::MPM.MatrixProjectionModel) = Matrix{Float64}(mpm.A)

"""
    cdb_matU(cdb::CompadreDB) -> Vector{Matrix{Float64}}

Return the vector of survival/growth matrices `U` from `cdb`.
"""
function MPM.cdb_matU(cdb::CompadreDB)
    return Matrix{Float64}[Matrix{Float64}(_as_compadre_mat(m).matU) for m in cdb.data.mat]
end
MPM.cdb_matU(cm::CompadreMat) = Matrix{Float64}(cm.matU)
MPM.cdb_matU(mpm::MPM.MatrixProjectionModel) = Matrix{Float64}(mpm.U)

"""
    cdb_matF(cdb::CompadreDB) -> Vector{Matrix{Float64}}

Return the vector of sexual reproduction matrices `F` from `cdb`.
"""
function MPM.cdb_matF(cdb::CompadreDB)
    return Matrix{Float64}[Matrix{Float64}(_as_compadre_mat(m).matF) for m in cdb.data.mat]
end
MPM.cdb_matF(cm::CompadreMat) = Matrix{Float64}(cm.matF)
MPM.cdb_matF(mpm::MPM.MatrixProjectionModel) = Matrix{Float64}(mpm.F)

"""
    cdb_matC(cdb::CompadreDB) -> Vector{Matrix{Float64}}

Return the vector of clonal reproduction matrices `C` from `cdb`.
"""
function MPM.cdb_matC(cdb::CompadreDB)
    return Matrix{Float64}[Matrix{Float64}(_as_compadre_mat(m).matC) for m in cdb.data.mat]
end
MPM.cdb_matC(cm::CompadreMat) = Matrix{Float64}(cm.matC)
MPM.cdb_matC(mpm::MPM.MatrixProjectionModel) = Matrix{Float64}(mpm.C)

"""
    cdb_metadata(cdb::CompadreDB) -> DataFrame

Return a `DataFrame` containing all metadata columns of `cdb` (excluding `:mat`).
"""
function MPM.cdb_metadata(cdb::CompadreDB)
    df = getfield(cdb, :data)
    if "mat" in names(df)
        return select(df, Not(:mat); copycols = true)
    end
    return copy(df)
end

"""
    cdb_id(cdb::CompadreDB) -> Vector
    cdb_id(cdb::CompadreDB, columns::AbstractVector) -> Vector{Int}

Return identifiers for each entry in `cdb`.

- With no `columns` argument, returns the `:MatrixID` column if present, or
  `1:nrow(cdb)` otherwise.
- With `columns` (e.g., `[:SpeciesAuthor, :MatrixPopulation]`), assigns an
  integer group ID `1..k` identifying rows that share identical metadata values
  across `columns` (matching `Rcompadre::cdb_id`).
"""
function MPM.cdb_id(cdb::CompadreDB)
    df = getfield(cdb, :data)
    if "MatrixID" in names(df)
        return copy(df.MatrixID)
    end
    return collect(1:nrow(df))
end

function MPM.cdb_id(cdb::CompadreDB, columns::AbstractVector)
    df = getfield(cdb, :data)
    cols = Symbol.(columns)
    for c in cols
        String(c) in names(df) ||
            throw(ArgumentError("Column :$c not found in CompadreDB metadata"))
    end
    seen = Dict{Any, Int}()
    ids = Vector{Int}(undef, nrow(df))
    next_id = 0
    for i in 1:nrow(df)
        key = Tuple(df[i, c] for c in cols)
        id = get(seen, key, 0)
        if id == 0
            next_id += 1
            seen[key] = next_id
            id = next_id
        end
        ids[i] = id
    end
    return ids
end

function MPM.cdb_id(cdb::CompadreDB, column::Union{Symbol, AbstractString})
    return MPM.cdb_id(cdb, [Symbol(column)])
end

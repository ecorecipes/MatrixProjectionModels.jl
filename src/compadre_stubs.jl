"""
Stub functions for COMPADRE/COMADRE database extension.
Implementations provided by `MatrixProjectionModelsCompadreExt` when
`CSV`, `DataFrames`, `Downloads`, and `RData` are loaded.
"""

"""
    AbstractCompadreDB

Abstract supertype for COMPADRE/COMADRE matrix population database containers
(implemented by `MatrixProjectionModelsCompadreExt`).
"""
abstract type AbstractCompadreDB end

"""
    cdb_fetch(db = :COMPADRE; kwargs...)

Download and load a COMPADRE or COMADRE database release (provided by
`MatrixProjectionModelsCompadreExt`).
"""
function cdb_fetch end

"""
    cdb_load(path; kwargs...)

Load a COMPADRE/COMADRE database file from disk (provided by
`MatrixProjectionModelsCompadreExt`).
"""
function cdb_load end

"""
    cdb_save(path, db; kwargs...)

Save a COMPADRE/COMADRE database object to disk (provided by
`MatrixProjectionModelsCompadreExt`).
"""
function cdb_save end

"""
    cdb_matA(db)

Extract the projection matrices `A` from a COMPADRE/COMADRE database (provided
by `MatrixProjectionModelsCompadreExt`).
"""
function cdb_matA end

"""
    cdb_matU(db)

Extract the survival/growth matrices `U` from a COMPADRE/COMADRE database
(provided by `MatrixProjectionModelsCompadreExt`).
"""
function cdb_matU end

"""
    cdb_matF(db)

Extract the sexual-reproduction matrices `F` from a COMPADRE/COMADRE database
(provided by `MatrixProjectionModelsCompadreExt`).
"""
function cdb_matF end

"""
    cdb_matC(db)

Extract the clonal-reproduction matrices `C` from a COMPADRE/COMADRE database
(provided by `MatrixProjectionModelsCompadreExt`).
"""
function cdb_matC end

"""
    cdb_metadata(db)

Return the metadata table of a COMPADRE/COMADRE database (provided by
`MatrixProjectionModelsCompadreExt`).
"""
function cdb_metadata end

"""
    cdb_id(db)

Return unique study/matrix identifiers in a COMPADRE/COMADRE database (provided
by `MatrixProjectionModelsCompadreExt`).
"""
function cdb_id end

"""
    cdb_flag(db; checks = ...)

Compute data-quality flags for matrices in a COMPADRE/COMADRE database
(provided by `MatrixProjectionModelsCompadreExt`).
"""
function cdb_flag end

"""
    cdb_collapse(db, columns; kwargs...)

Collapse matrices within groups of a COMPADRE/COMADRE database (provided by
`MatrixProjectionModelsCompadreExt`).
"""
function cdb_collapse end

"""
    cdb_rbind(dbs...)

Vertically concatenate multiple COMPADRE/COMADRE databases (provided by
`MatrixProjectionModelsCompadreExt`).
"""
function cdb_rbind end

"""
    cdb_flatten(db)

Flatten nested matrix columns in a COMPADRE/COMADRE database into a tabular
representation (provided by `MatrixProjectionModelsCompadreExt`).
"""
function cdb_flatten end

"""
    cdb_subset(db, pred)

Subset records of a COMPADRE/COMADRE database matching predicate `pred`
(provided by `MatrixProjectionModelsCompadreExt`).
"""
function cdb_subset end

"""
    cdb_build_cdb(mats, metadata)

Construct a COMPADRE/COMADRE database container from matrices and metadata
(provided by `MatrixProjectionModelsCompadreExt`).
"""
function cdb_build_cdb end

"""
    mpm_mean(mats)

Element-wise mean matrix across a collection of MPMs (provided by
`MatrixProjectionModelsCompadreExt`).
"""
function mpm_mean end

"""
    mpm_sd(mats)

Element-wise standard deviation matrix across a collection of MPMs (provided by
`MatrixProjectionModelsCompadreExt`).
"""
function mpm_sd end

"""
    mpm_median(mats)

Element-wise median matrix across a collection of MPMs (provided by
`MatrixProjectionModelsCompadreExt`).
"""
function mpm_median end

"""
    mpm_has_prop(mpm)

Return `true` if `mpm` contains at least one propagule stage (provided by
`MatrixProjectionModelsCompadreExt`).
"""
function mpm_has_prop end

"""
    mpm_has_active(mpm)

Return `true` if `mpm` contains at least one active stage (provided by
`MatrixProjectionModelsCompadreExt`).
"""
function mpm_has_active end

"""
    mpm_has_dorm(mpm)

Return `true` if `mpm` contains at least one dormant stage (provided by
`MatrixProjectionModelsCompadreExt`).
"""
function mpm_has_dorm end

"""
    mpm_first_active(mpm)

Return the index of the first active stage in `mpm` (provided by
`MatrixProjectionModelsCompadreExt`).
"""
function mpm_first_active end

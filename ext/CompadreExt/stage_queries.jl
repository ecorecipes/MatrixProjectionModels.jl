"""
Stage-class queries for COMPADRE matrices and databases.
"""

function _effective_stage_types(cm::CompadreMat)
    if !isempty(cm.matrixClass)
        return [s.organized for s in cm.matrixClass]
    end
    return MPM.standard_stages(cm.matF)
end

function _effective_stage_types(mpm::MPM.MatrixProjectionModel)
    if !isempty(mpm.stages)
        return [s.organized for s in mpm.stages]
    end
    return MPM.standard_stages(mpm.F)
end

"""
    mpm_has_prop(x)

Return `true` if the MPM (or a `BitVector` across a `CompadreDB`) has at least
one propagule stage (`PropaguleStage`).
"""
MPM.mpm_has_prop(stages::AbstractVector{MPM.StageClass}) = any(s -> s.organized == MPM.PropaguleStage, stages)
MPM.mpm_has_prop(cm::CompadreMat) = any(==(MPM.PropaguleStage), _effective_stage_types(cm))
MPM.mpm_has_prop(mpm::MPM.MatrixProjectionModel) = any(==(MPM.PropaguleStage), _effective_stage_types(mpm))
MPM.mpm_has_prop(cdb::CompadreDB) = BitVector(MPM.mpm_has_prop(_as_compadre_mat(m)) for m in cdb.data.mat)

"""
    mpm_has_active(x)

Return `true` if the MPM (or a `BitVector` across a `CompadreDB`) has at least
one active stage (`ActiveStage`).
"""
MPM.mpm_has_active(stages::AbstractVector{MPM.StageClass}) = any(s -> s.organized == MPM.ActiveStage, stages)
MPM.mpm_has_active(cm::CompadreMat) = any(==(MPM.ActiveStage), _effective_stage_types(cm))
MPM.mpm_has_active(mpm::MPM.MatrixProjectionModel) = any(==(MPM.ActiveStage), _effective_stage_types(mpm))
MPM.mpm_has_active(cdb::CompadreDB) = BitVector(MPM.mpm_has_active(_as_compadre_mat(m)) for m in cdb.data.mat)

"""
    mpm_has_dorm(x)

Return `true` if the MPM (or a `BitVector` across a `CompadreDB`) has at least
one dormant stage (`DormantStage`).
"""
MPM.mpm_has_dorm(stages::AbstractVector{MPM.StageClass}) = any(s -> s.organized == MPM.DormantStage, stages)
MPM.mpm_has_dorm(cm::CompadreMat) = any(==(MPM.DormantStage), _effective_stage_types(cm))
MPM.mpm_has_dorm(mpm::MPM.MatrixProjectionModel) = any(==(MPM.DormantStage), _effective_stage_types(mpm))
MPM.mpm_has_dorm(cdb::CompadreDB) = BitVector(MPM.mpm_has_dorm(_as_compadre_mat(m)) for m in cdb.data.mat)

"""
    mpm_first_active(x)

Return the 1-based stage index of the first `ActiveStage` (or `missing` if no
active stage is present). For a `CompadreDB`, returns a vector of indices.
"""
function MPM.mpm_first_active(stages::AbstractVector{MPM.StageClass})
    idx = findfirst(s -> s.organized == MPM.ActiveStage, stages)
    return idx === nothing ? missing : idx
end

function MPM.mpm_first_active(cm::CompadreMat)
    idx = findfirst(==(MPM.ActiveStage), _effective_stage_types(cm))
    return idx === nothing ? missing : idx
end

function MPM.mpm_first_active(mpm::MPM.MatrixProjectionModel)
    idx = findfirst(==(MPM.ActiveStage), _effective_stage_types(mpm))
    return idx === nothing ? missing : idx
end

function MPM.mpm_first_active(cdb::CompadreDB)
    return Union{Int,Missing}[MPM.mpm_first_active(_as_compadre_mat(m)) for m in cdb.data.mat]
end

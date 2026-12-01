"""
Analysis functions specific to MatrixProjectionModels.
Matrix-level and solution-level dispatches come from StructuredPopulationCore.
"""

# --- MatrixProjectionModel forwarding dispatches ---
# Extend StructuredPopulationCore functions with MatrixProjectionModel methods

StructuredPopulationCore.lambda(mpm::MatrixProjectionModel) = lambda(mpm.A)
function StructuredPopulationCore.stable_distribution(mpm::MatrixProjectionModel)
    return stable_distribution(mpm.A)
end
function StructuredPopulationCore.reproductive_value(mpm::MatrixProjectionModel)
    return reproductive_value(mpm.A)
end
StructuredPopulationCore.sensitivity(mpm::MatrixProjectionModel) = sensitivity(mpm.A)
StructuredPopulationCore.elasticity(mpm::MatrixProjectionModel) = elasticity(mpm.A)
StructuredPopulationCore.damping_ratio(mpm::MatrixProjectionModel) = damping_ratio(mpm.A)

# --- Net reproductive rate forwarding ---

"""
    net_repro_rate(mpm::MatrixProjectionModel; kwargs...)

Net reproductive rate ``R_0`` of `mpm`, computed from its `U` (survival/growth)
and `F + C` (reproduction) components.
"""
function StructuredPopulationCore.net_repro_rate(mpm::MatrixProjectionModel; kwargs...)
    return net_repro_rate(mpm.U, mpm.F .+ mpm.C; kwargs...)
end

# --- LTRE forwarding for MatrixProjectionModel ---

function StructuredPopulationCore.ltre(treatment::MatrixProjectionModel,
                                       reference::MatrixProjectionModel;
                                       method::Symbol=:midpoint)
    return ltre(treatment.A, reference.A; method=method)
end

function StructuredPopulationCore.ltre(treatments::AbstractVector{<:MatrixProjectionModel},
                                       reference::MatrixProjectionModel;
                                       method::Symbol=:midpoint)
    return [ltre(t.A, reference.A; method=method) for t in treatments]
end

function StructuredPopulationCore.ltre(mpms::AbstractVector{<:MatrixProjectionModel};
                                       ref::Union{Symbol,Int}=:mean,
                                       method::Symbol=:midpoint)
    return ltre([m.A for m in mpms]; ref=ref, method=method)
end

function StructuredPopulationCore.ltre_random(mpms::AbstractVector{<:MatrixProjectionModel})
    return ltre_random([m.A for m in mpms])
end

# --- Transient attenuation and inertia (Stott et al. 2011) forwarding ---

function StructuredPopulationCore.first_step_amplification(mpm::MatrixProjectionModel)
    return first_step_amplification(mpm.A)
end
function StructuredPopulationCore.first_step_amplification(prob::MPMProblem)
    return first_step_amplification(_get_matrix(prob))
end

function StructuredPopulationCore.attenuation_envelope(mpm::MatrixProjectionModel,
                                                       t::Integer)
    return attenuation_envelope(mpm.A, t)
end
function StructuredPopulationCore.attenuation_envelope(prob::MPMProblem, t::Integer)
    return attenuation_envelope(_get_matrix(prob), t)
end

function StructuredPopulationCore.first_step_attenuation(mpm::MatrixProjectionModel)
    return first_step_attenuation(mpm.A)
end
function StructuredPopulationCore.first_step_attenuation(prob::MPMProblem)
    return first_step_attenuation(_get_matrix(prob))
end

function StructuredPopulationCore.max_attenuation(mpm::MatrixProjectionModel; kwargs...)
    return max_attenuation(mpm.A; kwargs...)
end
function StructuredPopulationCore.max_attenuation(prob::MPMProblem; kwargs...)
    return max_attenuation(_get_matrix(prob); kwargs...)
end

StructuredPopulationCore.upper_inertia(mpm::MatrixProjectionModel) = upper_inertia(mpm.A)
StructuredPopulationCore.upper_inertia(prob::MPMProblem) = upper_inertia(_get_matrix(prob))

StructuredPopulationCore.lower_inertia(mpm::MatrixProjectionModel) = lower_inertia(mpm.A)
StructuredPopulationCore.lower_inertia(prob::MPMProblem) = lower_inertia(_get_matrix(prob))

function StructuredPopulationCore.case_inertia(mpm::MatrixProjectionModel,
                                               n0::AbstractVector)
    return case_inertia(mpm.A, n0)
end
function StructuredPopulationCore.case_inertia(prob::MPMProblem, n0::AbstractVector=prob.n0)
    return case_inertia(_get_matrix(prob), n0)
end

function StructuredPopulationCore.case_attenuation(mpm::MatrixProjectionModel,
                                                   n0::AbstractVector; kwargs...)
    return case_attenuation(mpm.A, n0; kwargs...)
end
function StructuredPopulationCore.case_attenuation(prob::MPMProblem,
                                                   n0::AbstractVector=prob.n0; kwargs...)
    return case_attenuation(_get_matrix(prob), n0; kwargs...)
end

function StructuredPopulationCore.transient_summary(mpm::MatrixProjectionModel,
                                                    n0::Union{AbstractVector,Nothing}=nothing;
                                                    kwargs...)
    return transient_summary(mpm.A, n0; kwargs...)
end
function StructuredPopulationCore.transient_summary(prob::MPMProblem,
                                                    n0::Union{AbstractVector,Nothing}=prob.n0;
                                                    kwargs...)
    return transient_summary(_get_matrix(prob), n0; kwargs...)
end

# --- Backward-compatible alias ---

"""
    mean_matrix(sol::AbstractProjectionSolution)

Alias for `mean_kernel` — returns the mean matrix from a stochastic simulation.
"""
mean_matrix(sol::AbstractProjectionSolution) = mean_kernel(sol)

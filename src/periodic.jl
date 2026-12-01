"""
Periodic (seasonal) matrix projection models (Caswell 2001, Section 13.1).

Represents a cyclic sequence of `p` seasonal projection matrices `[A_1, ..., A_p]`,
computes phase-specific annual monodromy matrices
`B_k = A_{k-1} * ... * A_1 * A_p * ... * A_k`, annual and per-step asymptotic
growth rates, periodic stable stage distributions `w^(k)`, periodic reproductive
values `v^(k)`, and Caswell's seasonal matrix sensitivities and elasticities
`∂λ_annual / ∂A_k`.
"""

"""
    PeriodicMPM{T<:Real, M<:AbstractMatrix{T}}

A periodic (seasonal) matrix projection model with `p` phases `[A_1, ..., A_p]`.

Starting from phase `k`, one step applies `A_k` to advance from phase `k` to
phase `mod1(k + 1, p)`. One full cycle of length `p` starting at phase `k` is
governed by the annual monodromy matrix
``B_k = A_{k-1} \\cdots A_1 A_p \\cdots A_{k+1} A_k``.

# Fields
- `matrices::Vector{M}`: Seasonal projection matrices `[A_1, ..., A_p]`
- `phase_names::Vector{Symbol}`: Labels for each phase in the cycle
- `stage_names::Vector{Symbol}`: Labels for each demographic stage
"""
struct PeriodicMPM{T<:Real,M<:AbstractMatrix{T}}
    matrices::Vector{M}
    phase_names::Vector{Symbol}
    stage_names::Vector{Symbol}

    function PeriodicMPM{T,M}(matrices::Vector{M}, phase_names::Vector{Symbol},
                              stage_names::Vector{Symbol}) where {T<:Real,
                                                                  M<:AbstractMatrix{T}}
        isempty(matrices) &&
            throw(ArgumentError("PeriodicMPM requires at least one matrix"))
        n = size(matrices[1], 1)
        size(matrices[1], 2) == n ||
            throw(DimensionMismatch("Projection matrices must be square"))
        for (k, A) in enumerate(matrices)
            size(A) == (n, n) ||
                throw(DimensionMismatch("Matrix $k has size $(size(A)), expected ($n, $n)"))
        end
        length(phase_names) == length(matrices) ||
            throw(DimensionMismatch("phase_names length ($(length(phase_names))) must match number of phases ($(length(matrices)))"))
        length(stage_names) == n ||
            throw(DimensionMismatch("stage_names length ($(length(stage_names))) must match number of stages ($n)"))
        return new{T,M}(matrices, phase_names, stage_names)
    end
end

function PeriodicMPM(matrices::AbstractVector{<:AbstractMatrix};
                     phase_names::Vector{Symbol}=Symbol[],
                     stage_names::Vector{Symbol}=Symbol[])
    isempty(matrices) && throw(ArgumentError("PeriodicMPM requires at least one matrix"))
    T = float(promote_type(map(eltype, matrices)...))
    mats = [Matrix{T}(A) for A in matrices]
    p = length(mats)
    n = size(mats[1], 1)
    pnames = isempty(phase_names) ? [Symbol("phase_$k") for k in 1:p] : copy(phase_names)
    snames = isempty(stage_names) ? [Symbol("stage_$i") for i in 1:n] : copy(stage_names)
    return PeriodicMPM{T,Matrix{T}}(mats, pnames, snames)
end

function PeriodicMPM(mpms::AbstractVector{<:MatrixProjectionModel};
                     phase_names::Vector{Symbol}=Symbol[],
                     stage_names::Vector{Symbol}=Symbol[])
    isempty(mpms) &&
        throw(ArgumentError("PeriodicMPM requires at least one MatrixProjectionModel"))
    snames = isempty(stage_names) ? copy(mpms[1].stage_names) : copy(stage_names)
    return PeriodicMPM([m.A for m in mpms]; phase_names=phase_names, stage_names=snames)
end

StructuredPopulationCore.period(pm::PeriodicMPM) = length(pm.matrices)
Base.length(pm::PeriodicMPM) = length(pm.matrices)
n_stages(pm::PeriodicMPM) = size(pm.matrices[1], 1)

function Base.show(io::IO, pm::PeriodicMPM{T}) where {T}
    return print(io, "PeriodicMPM{", T, "}(", period(pm), " phases, ", n_stages(pm),
                 " stages)")
end

"""
    periodic_monodromy(pm::PeriodicMPM, phase::Int = 1)

Compute the annual monodromy matrix
``B_{\\text{phase}} = A_{\\text{phase}-1} \\cdots A_1 A_p \\cdots A_{\\text{phase}}``
for one full cycle starting at `phase`.
"""
function StructuredPopulationCore.periodic_monodromy(pm::PeriodicMPM, phase::Int=1)
    return periodic_monodromy(pm.matrices, phase)
end

"""
    lambda(pm::PeriodicMPM; per_step = false)

Asymptotic periodic growth rate of `pm`: the annual dominant eigenvalue
``\\lambda_{\\text{annual}} = \\rho(B_k)`` by default, or the per-step geometric
mean ``\\lambda_{\\text{annual}}^{1/p}`` when `per_step = true`.
"""
function StructuredPopulationCore.lambda(pm::PeriodicMPM; per_step::Bool=false)
    λ_ann = lambda(periodic_monodromy(pm, 1))
    return per_step ? λ_ann^(1.0 / period(pm)) : λ_ann
end

"""
    stable_distribution(pm::PeriodicMPM, phase::Int)
    stable_distribution(pm::PeriodicMPM)

Periodic stable stage distribution ``w^{(k)}`` at the start of `phase`, or the
vector `[w^(1), ..., w^(p)]` across all phases.
"""
function StructuredPopulationCore.stable_distribution(pm::PeriodicMPM, phase::Int)
    return stable_distribution(periodic_monodromy(pm, phase))
end

function StructuredPopulationCore.stable_distribution(pm::PeriodicMPM)
    return [stable_distribution(pm, k) for k in 1:period(pm)]
end

"""
    reproductive_value(pm::PeriodicMPM, phase::Int)
    reproductive_value(pm::PeriodicMPM)

Periodic reproductive value ``v^{(k)}`` at the start of `phase` (normalised so
``(v^{(k)})^\\top w^{(k)} = 1``), or the vector `[v^(1), ..., v^(p)]` across
all phases.
"""
function StructuredPopulationCore.reproductive_value(pm::PeriodicMPM, phase::Int)
    return reproductive_value(periodic_monodromy(pm, phase))
end

function StructuredPopulationCore.reproductive_value(pm::PeriodicMPM)
    return [reproductive_value(pm, k) for k in 1:period(pm)]
end

"""
    sensitivity(pm::PeriodicMPM, phase::Int)
    sensitivity(pm::PeriodicMPM)

Caswell (2001) seasonal matrix sensitivity
``S^{(k)} = \\partial \\lambda_{\\text{annual}} / \\partial A_k`` for `phase`,
or the vector `[S^(1), ..., S^(p)]` across all phases.
"""
function StructuredPopulationCore.sensitivity(pm::PeriodicMPM, phase::Int)
    return _periodic_phase_sensitivity(pm.matrices, phase)
end

function StructuredPopulationCore.sensitivity(pm::PeriodicMPM)
    return [sensitivity(pm, k) for k in 1:period(pm)]
end

"""
    elasticity(pm::PeriodicMPM, phase::Int)
    elasticity(pm::PeriodicMPM)

Seasonal matrix elasticity
``E^{(k)} = (A_k / \\lambda_{\\text{annual}}) \\odot S^{(k)}`` for `phase`
(whose entries sum to 1), or the vector `[E^(1), ..., E^(p)]` across all phases.
"""
function StructuredPopulationCore.elasticity(pm::PeriodicMPM, phase::Int)
    return _periodic_phase_elasticity(pm.matrices, phase)
end

function StructuredPopulationCore.elasticity(pm::PeriodicMPM)
    return [elasticity(pm, k) for k in 1:period(pm)]
end

function StructuredPopulationCore.damping_ratio(pm::PeriodicMPM)
    return damping_ratio(periodic_monodromy(pm, 1))
end

"""
    project(pm::PeriodicMPM, n0::AbstractVector, n_steps::Int;
            start_phase = 1, normalize = false) -> MPMSolution

Project an initial population vector `n0` through `n_steps` seasonal transitions
of `pm`, starting at `start_phase` and cycling through `1:period(pm)`.
"""
function StructuredPopulationCore.project(pm::PeriodicMPM, n0::AbstractVector, n_steps::Int;
                                          start_phase::Int=1, normalize::Bool=false)
    p = period(pm)
    1 <= start_phase <= p ||
        throw(ArgumentError("start_phase ($start_phase) must lie in 1:$p"))
    length(n0) == n_stages(pm) ||
        throw(DimensionMismatch("n0 length ($(length(n0))) must match number of stages ($(n_stages(pm)))"))
    n_steps >= 0 || throw(ArgumentError("n_steps must be non-negative, got $n_steps"))

    u = Vector{Vector{Float64}}(undef, n_steps + 1)
    u[1] = Float64.(n0)
    lambdas = Vector{Float64}(undef, n_steps)
    used_mats = Vector{Matrix{Float64}}(undef, n_steps)

    for t in 1:n_steps
        phase = mod1(start_phase + t - 1, p)
        A = Matrix{Float64}(pm.matrices[phase])
        used_mats[t] = A
        u_next = A * u[t]
        prev_tot = sum(u[t])
        next_tot = sum(u_next)
        lambdas[t] = prev_tot > 0 ? next_tot / prev_tot : 0.0
        if normalize && next_tot > 0
            u_next ./= next_tot
        end
        u[t + 1] = u_next
    end

    ea = eigenanalysis_full(periodic_monodromy(pm, start_phase))
    return MPMSolution(collect(0:n_steps), u, used_mats, ea, :Success, lambdas)
end

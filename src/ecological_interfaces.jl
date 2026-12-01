"""
EcologicalInterfaces.jl adapter for MatrixProjectionModels.jl.

Implements `with_parameters`, `apply_action`, `simulate`, and `outcome`
for `MPMProblem` and `MPMSolution`, enabling direct integration with
`DecisionAnalysis.jl` without depending on it.
"""

# ------------------------------------------------------------------------------
# Internal matrix-scaling helpers (never mutate inputs)
# ------------------------------------------------------------------------------

function _scale_columns(M::AbstractMatrix, s::Real)
    return Float64.(M) .* Float64(s)
end

function _scale_columns(M::AbstractMatrix, s::AbstractVector)
    length(s) == size(M, 2) ||
        throw(DimensionMismatch("scaling vector length ($(length(s))) must match number of stages ($(size(M, 2)))"))
    return Float64.(M) * Diagonal(Float64.(s))
end

function _rebuild_mpm(mpm::MatrixProjectionModel;
                      U=mpm.U, F=mpm.F, C=mpm.C)
    U_f = Matrix{Float64}(U)
    F_f = Matrix{Float64}(F)
    C_f = Matrix{Float64}(C)
    return MatrixProjectionModel(U_f, F_f, C_f;
                                 stages=copy(mpm.stages),
                                 stage_names=copy(mpm.stage_names))
end

function _apply_matrix_mod(m::MatrixProjectionModel, mod::NamedTuple)
    U = haskey(mod, :U) ? Matrix{Float64}(mod.U) : Matrix{Float64}(m.U)
    F = haskey(mod, :F) ? Matrix{Float64}(mod.F) : Matrix{Float64}(m.F)
    C = haskey(mod, :C) ? Matrix{Float64}(mod.C) : Matrix{Float64}(m.C)

    if haskey(mod, :survival_scale)
        U = _scale_columns(U, mod.survival_scale)
    end
    if haskey(mod, :survival_multiplier)
        U = _scale_columns(U, mod.survival_multiplier)
    end
    if haskey(mod, :fecundity_scale)
        F = _scale_columns(F, mod.fecundity_scale)
    end
    if haskey(mod, :fecundity_multiplier)
        F = _scale_columns(F, mod.fecundity_multiplier)
    end
    if haskey(mod, :clonal_scale)
        C = _scale_columns(C, mod.clonal_scale)
    end
    if haskey(mod, :clonal_multiplier)
        C = _scale_columns(C, mod.clonal_multiplier)
    end
    if haskey(mod, :matrix_scale)
        U = _scale_columns(U, mod.matrix_scale)
        F = _scale_columns(F, mod.matrix_scale)
        C = _scale_columns(C, mod.matrix_scale)
    end
    if haskey(mod, :scale)
        U = _scale_columns(U, mod.scale)
        F = _scale_columns(F, mod.scale)
        C = _scale_columns(C, mod.scale)
    end

    for hkey in (:harvest, :harvest_fraction, :cull, :cull_fraction)
        if haskey(mod, hkey)
            h = getfield(mod, hkey)
            _validate_harvest(h)
            keep = h isa Real ? (1.0 - Float64(h)) : (1.0 .- Float64.(h))
            U = _scale_columns(U, keep)
            F = _scale_columns(F, keep)
            C = _scale_columns(C, keep)
        end
    end

    if haskey(mod, :A) && !haskey(mod, :U) && !haskey(mod, :F) && !haskey(mod, :C)
        return MatrixProjectionModel(Matrix{Float64}(mod.A);
                                     stages=copy(m.stages),
                                     stage_names=copy(m.stage_names))
    end

    return _rebuild_mpm(m; U=U, F=F, C=C)
end

function _apply_matrix_mod(A::AbstractMatrix, mod::NamedTuple)
    if haskey(mod, :U) || haskey(mod, :F) || haskey(mod, :C)
        n = size(A, 1)
        U = haskey(mod, :U) ? Matrix{Float64}(mod.U) : Matrix{Float64}(A)
        F = haskey(mod, :F) ? Matrix{Float64}(mod.F) : zeros(Float64, n, n)
        C = haskey(mod, :C) ? Matrix{Float64}(mod.C) : zeros(Float64, n, n)
        return _apply_matrix_mod(MatrixProjectionModel(U, F, C),
                                 Base.structdiff(mod, NamedTuple{(:U, :F, :C)}))
    end

    M = haskey(mod, :A) ? Matrix{Float64}(mod.A) : Matrix{Float64}(A)
    for skey in (:matrix_scale, :scale, :survival_scale, :survival_multiplier)
        if haskey(mod, skey)
            M = _scale_columns(M, getfield(mod, skey))
        end
    end
    for hkey in (:harvest, :harvest_fraction, :cull, :cull_fraction)
        if haskey(mod, hkey)
            h = getfield(mod, hkey)
            _validate_harvest(h)
            keep = h isa Real ? (1.0 - Float64(h)) : (1.0 .- Float64.(h))
            M = _scale_columns(M, keep)
        end
    end
    return M
end

function _apply_matrix_mod(mats::AbstractVector{<:MatrixProjectionModel}, mod::NamedTuple)
    return [_apply_matrix_mod(m, mod) for m in mats]
end

function _apply_matrix_mod(mats::AbstractVector{<:AbstractMatrix}, mod::NamedTuple)
    return [_apply_matrix_mod(m, mod) for m in mats]
end

function _apply_matrix_mod(f::Function, mod::NamedTuple)
    return (args...) -> _apply_matrix_mod(f(args...), mod)
end

function _validate_harvest(h::Real)
    (0.0 <= h <= 1.0) || throw(ArgumentError("harvest fraction must lie in [0, 1], got $h"))
    return nothing
end

function _validate_harvest(h::AbstractVector)
    all(x -> 0.0 <= x <= 1.0, h) ||
        throw(ArgumentError("all harvest fractions must lie in [0, 1], got $h"))
    return nothing
end

function _apply_supplementation(n0::AbstractVector, supp::Real)
    supp >= 0 ||
        throw(ArgumentError("supplementation amount must be nonnegative, got $supp"))
    out = Float64.(n0)
    out[1] += Float64(supp)
    return out
end

function _apply_supplementation(n0::AbstractVector, supp::AbstractVector)
    length(supp) == length(n0) ||
        throw(DimensionMismatch("supplementation vector length ($(length(supp))) must match n0 length ($(length(n0)))"))
    all(x -> x >= 0, supp) ||
        throw(ArgumentError("supplementation amounts must be nonnegative"))
    return Float64.(n0) .+ Float64.(supp)
end

function _apply_supplementation(n0::AbstractVector, supp::Pair{<:Integer,<:Real})
    stage, amount = supp
    1 <= stage <= length(n0) ||
        throw(ArgumentError("supplementation stage $stage out of bounds 1:$(length(n0))"))
    amount >= 0 ||
        throw(ArgumentError("supplementation amount must be nonnegative, got $amount"))
    out = Float64.(n0)
    out[stage] += Float64(amount)
    return out
end

function _merge_params(old_p, new_nt::NamedTuple)
    isempty(new_nt) && return old_p
    if old_p === nothing
        return new_nt
    elseif old_p isa NamedTuple
        return merge(old_p, new_nt)
    elseif old_p isa AbstractDict
        merged = copy(old_p)
        for (k, v) in pairs(new_nt)
            merged[k] = v
        end
        return merged
    else
        return new_nt
    end
end

const _MPM_MOD_KEYS = (:A, :U, :F, :C,
                       :survival_scale, :survival_multiplier,
                       :fecundity_scale, :fecundity_multiplier,
                       :clonal_scale, :clonal_multiplier,
                       :matrix_scale, :scale,
                       :harvest, :harvest_fraction, :cull, :cull_fraction)

# ------------------------------------------------------------------------------
# EcologicalInterfaces.with_parameters
# ------------------------------------------------------------------------------

EcologicalInterfaces.with_parameters(prob::MPMProblem, ::Nothing) = prob

function EcologicalInterfaces.with_parameters(prob::MPMProblem, m::MatrixProjectionModel)
    return remake(prob; matrix=m)
end

function EcologicalInterfaces.with_parameters(prob::MPMProblem, A::AbstractMatrix)
    return remake(prob; matrix=Matrix{Float64}(A))
end

function EcologicalInterfaces.with_parameters(prob::MPMProblem, θ::NamedTuple)
    isempty(θ) && return prob

    mat = prob.matrix
    n0 = prob.n0
    tspan = prob.tspan
    p = prob.p

    if haskey(θ, :matrix)
        mat = θ.matrix
    elseif haskey(θ, :mpm)
        mat = θ.mpm
    end

    if haskey(θ, :n0)
        n0 = collect(Float64, θ.n0)
    end
    if haskey(θ, :tspan)
        tspan = θ.tspan
    end

    has_mod = any(k -> haskey(θ, k), _MPM_MOD_KEYS)
    if has_mod && !(mat isa Function)
        mat = _apply_matrix_mod(mat, θ)
    end

    # Store all parameter draws in `p` (used by density-dependent / custom function matrices,
    # and available to `outcome(prob, sol)` for e.g. `quasi_extinction_threshold`).
    extra_keys = Tuple(k for k in keys(θ) if !(k in (:matrix, :mpm, :n0, :tspan)))
    if !isempty(extra_keys)
        extra_nt = NamedTuple{extra_keys}(Tuple(getfield(θ, k) for k in extra_keys))
        p = _merge_params(p, extra_nt)
    end

    return remake(prob; matrix=mat, n0=n0, tspan=tspan, p=p)
end

# ------------------------------------------------------------------------------
# EcologicalInterfaces.apply_action
# ------------------------------------------------------------------------------

EcologicalInterfaces.apply_action(prob::MPMProblem, ::Nothing) = prob
function EcologicalInterfaces.apply_action(prob::MPMProblem,
                                           ::EcologicalInterfaces.NoIntervention)
    return prob
end

function EcologicalInterfaces.apply_action(prob::MPMProblem, f::Function)
    res = f(prob)
    if res isa MPMProblem
        return res
    elseif res isa MatrixProjectionModel || res isa AbstractMatrix
        return remake(prob; matrix=res)
    else
        throw(ArgumentError("action function must return an MPMProblem, MatrixProjectionModel, or AbstractMatrix; got $(typeof(res))"))
    end
end

function EcologicalInterfaces.apply_action(prob::MPMProblem, action::NamedTuple)
    isempty(action) && return prob

    mat = prob.matrix
    n0 = copy(float.(prob.n0))
    p = prob.p

    if haskey(action, :matrix)
        mat = action.matrix
    elseif haskey(action, :mpm)
        mat = action.mpm
    end

    has_mod = any(k -> haskey(action, k), _MPM_MOD_KEYS)
    if has_mod
        mat = _apply_matrix_mod(mat, action)
    end

    for skey in (:supplementation, :supplement, :release)
        if haskey(action, skey)
            n0 = _apply_supplementation(n0, getfield(action, skey))
        end
    end

    if haskey(action, :n0)
        n0 = collect(Float64, action.n0)
    end

    if haskey(action, :p)
        p_act = action.p
        p = p_act isa NamedTuple ? _merge_params(p, p_act) : p_act
    else
        # Forward any non-matrix/non-state action keys into `p` for custom/DD models
        handled = (_MPM_MOD_KEYS..., :matrix, :mpm, :supplementation, :supplement, :release,
                   :n0, :p)
        extra_keys = Tuple(k for k in keys(action) if !(k in handled))
        if !isempty(extra_keys)
            extra_nt = NamedTuple{extra_keys}(Tuple(getfield(action, k) for k in extra_keys))
            p = _merge_params(p, extra_nt)
        end
    end

    return remake(prob; matrix=mat, n0=n0, p=p)
end

# ------------------------------------------------------------------------------
# EcologicalInterfaces.simulate
# ------------------------------------------------------------------------------

function EcologicalInterfaces.simulate(prob::MPMProblem;
                                       rng::AbstractRNG=Random.default_rng(),
                                       alg=DirectIteration(),
                                       kwargs...)
    return CommonSolve.solve(prob, alg; rng=rng, kwargs...)
end

# ------------------------------------------------------------------------------
# EcologicalInterfaces.outcome
# ------------------------------------------------------------------------------

const _MPM_RESERVED_OUTCOME_KEYS = (:final_abundance, :total_abundance, :min_abundance,
                                    :lambda, :growth_rate, :quasi_extinct)

function _mpm_outcome(sol::MPMSolution, stage_names::Vector{Symbol}, threshold::Float64)
    totals = [Float64(sum(u)) for u in sol.u]
    initial_n = totals[1]
    final_n = totals[end]
    total_n = sum(totals)
    min_n = minimum(totals)
    n_steps = max(length(sol.t) - 1, 0)

    realized_gr = if n_steps > 0 && initial_n > 0.0
        final_n > 0.0 ? (final_n / initial_n)^(1.0 / n_steps) : 0.0
    else
        1.0
    end

    lam = if sol.eigenanalysis !== nothing && hasproperty(sol.eigenanalysis, :lambda) &&
             isfinite(sol.eigenanalysis.lambda)
        Float64(sol.eigenanalysis.lambda)
    else
        realized_gr
    end

    q_extinct = any(n -> n < threshold, totals) ? 1.0 : 0.0

    u_final = Float64.(sol.u[end])
    n_st = length(u_final)
    resolved_names = Vector{Symbol}(undef, n_st)
    for i in 1:n_st
        nm = i <= length(stage_names) ? stage_names[i] : Symbol("stage_$i")
        if nm in _MPM_RESERVED_OUTCOME_KEYS ||
           (i > 1 && nm in @view(resolved_names[1:(i - 1)]))
            nm = Symbol("stage_", nm)
        end
        resolved_names[i] = nm
    end

    base_keys = (:final_abundance, :total_abundance, :min_abundance,
                 :lambda, :growth_rate, :quasi_extinct)
    base_vals = (final_n, total_n, min_n, lam, realized_gr, q_extinct)
    all_keys = (base_keys..., resolved_names...)
    all_vals = (base_vals..., u_final...)
    return NamedTuple{all_keys}(all_vals)
end

function EcologicalInterfaces.outcome(sol::MPMSolution)
    n_st = length(sol.u[end])
    stage_names = [Symbol("stage_$i") for i in 1:n_st]
    return _mpm_outcome(sol, stage_names, 1.0)
end

function EcologicalInterfaces.outcome(prob::MPMProblem, sol::MPMSolution)
    n_st = length(sol.u[end])
    stage_names = if prob.matrix isa MatrixProjectionModel
        prob.matrix.stage_names
    elseif prob.matrix isa AbstractVector{<:MatrixProjectionModel} && !isempty(prob.matrix)
        prob.matrix[1].stage_names
    else
        [Symbol("stage_$i") for i in 1:n_st]
    end

    threshold = if prob.p isa NamedTuple && haskey(prob.p, :quasi_extinction_threshold)
        Float64(prob.p.quasi_extinction_threshold)
    elseif prob.p isa AbstractDict && haskey(prob.p, :quasi_extinction_threshold)
        Float64(prob.p[:quasi_extinction_threshold])
    else
        1.0
    end

    return _mpm_outcome(sol, stage_names, threshold)
end

# ------------------------------------------------------------------------------
# EcologicalInterfaces.evaluate_resilience
# ------------------------------------------------------------------------------

function EcologicalInterfaces.evaluate_resilience(def::EcologicalInterfaces.AsymptoticResilience,
                                                  m::Union{MatrixProjectionModel,MPMProblem,
                                                           PeriodicMPM})
    return EcologicalInterfaces.evaluate_resilience(def, linearise(m))
end

function EcologicalInterfaces.evaluate_resilience(def::EcologicalInterfaces.TransientReactivity,
                                                  m::Union{MatrixProjectionModel,
                                                           MPMProblem})
    return EcologicalInterfaces.evaluate_resilience(def, linearise(m))
end

function EcologicalInterfaces.evaluate_resilience(def::EcologicalInterfaces.TransientAttenuation,
                                                  m::Union{MatrixProjectionModel,
                                                           MPMProblem};
                                                  kwargs...)
    return EcologicalInterfaces.evaluate_resilience(def, linearise(m); kwargs...)
end

function EcologicalInterfaces.evaluate_resilience(def::EcologicalInterfaces.TransientInertia,
                                                  m::MatrixProjectionModel;
                                                  x0::Union{AbstractVector,Nothing}=nothing)
    return EcologicalInterfaces.evaluate_resilience(def, linearise(m); x0=x0)
end

function EcologicalInterfaces.evaluate_resilience(def::EcologicalInterfaces.TransientInertia,
                                                  prob::MPMProblem;
                                                  x0::Union{AbstractVector,Nothing}=nothing)
    v0 = def.mode == :case && x0 === nothing ? prob.n0 : x0
    return EcologicalInterfaces.evaluate_resilience(def, linearise(prob); x0=v0)
end

function EcologicalInterfaces.evaluate_resilience(def::EcologicalInterfaces.PersistenceResilience,
                                                  prob::MPMProblem;
                                                  n_reps::Int=100,
                                                  initial_state::Union{Int,Nothing}=nothing,
                                                  rng::AbstractRNG=Random.default_rng())
    horizon_steps = max(1, round(Int, def.horizon))
    run_prob = remake(prob; tspan=(prob.tspan[1], prob.tspan[1] + horizon_steps))
    qe = quasi_extinction(run_prob; threshold=def.threshold, n_reps=n_reps,
                          initial_state=initial_state, rng=rng)
    return EcologicalInterfaces.ResilienceEstimate(1.0 - qe.prob_extinct,
                                                   def,
                                                   :persistence_probability;
                                                   horizon=Float64(horizon_steps),
                                                   metadata=(;
                                                             prob_extinct=qe.prob_extinct,
                                                             mean_time_to_extinction=qe.mean_time_to_extinction,
                                                             threshold=def.threshold,
                                                             n_reps=n_reps,))
end

# ------------------------------------------------------------------------------
# EcologicalInterfaces.effective_size
# ------------------------------------------------------------------------------

function _mpm_ur(prob::MPMProblem)
    M = prob.matrix
    M isa MatrixProjectionModel && return M.U, M.F .+ M.C
    return throw(ArgumentError("demographic effective_size requires `prob.matrix` to be a MatrixProjectionModel " *
                               "with a U + F + C decomposition; got $(typeof(M))"))
end

function EcologicalInterfaces.effective_size(def::EcologicalInterfaces.ProportionalEffectiveSize,
                                             mpm::MatrixProjectionModel;
                                             N::Real,
                                             scope::Symbol=:local,
                                             ploidy::Int=2)
    return _demographic_effective_size(def, N; scope=scope, ploidy=ploidy)
end

function EcologicalInterfaces.effective_size(def::EcologicalInterfaces.ProportionalEffectiveSize,
                                             prob::MPMProblem;
                                             N::Real=sum(prob.n0),
                                             scope::Symbol=:local,
                                             ploidy::Int=2)
    return _demographic_effective_size(def, N; scope=scope, ploidy=ploidy)
end

function EcologicalInterfaces.effective_size(def::Union{EcologicalInterfaces.VarianceEffectiveSize,
                                                        EcologicalInterfaces.InbreedingEffectiveSize,
                                                        EcologicalInterfaces.EigenvalueEffectiveSize},
                                             mpm::MatrixProjectionModel;
                                             N::Real,
                                             repro_variance_ratio::Real=1.0,
                                             scope::Symbol=:local,
                                             ploidy::Int=2)
    return _demographic_effective_size(def, mpm.U, mpm.F .+ mpm.C, N;
                                       repro_variance_ratio=repro_variance_ratio,
                                       scope=scope, ploidy=ploidy)
end

function EcologicalInterfaces.effective_size(def::Union{EcologicalInterfaces.VarianceEffectiveSize,
                                                        EcologicalInterfaces.InbreedingEffectiveSize,
                                                        EcologicalInterfaces.EigenvalueEffectiveSize},
                                             prob::MPMProblem;
                                             N::Real=sum(prob.n0),
                                             repro_variance_ratio::Real=1.0,
                                             scope::Symbol=:local,
                                             ploidy::Int=2)
    U, R = _mpm_ur(prob)
    return _demographic_effective_size(def, U, R, N;
                                       repro_variance_ratio=repro_variance_ratio,
                                       scope=scope, ploidy=ploidy)
end

"""
Stochastic perturbation analysis.
Based on Rage::perturb_stochastic.
"""

"""
    perturb_stochastic(matrices::AbstractVector{<:AbstractMatrix};
                       pert::Real=1e-6, type::Symbol=:sensitivity,
                       n_sim::Int=50000, burn::Int=div(n_sim, 10),
                       rng::AbstractRNG=Random.default_rng())

Stochastic perturbation analysis for a set of environment-specific matrices.
Computes sensitivity of ``\\log(\\lambda_s)`` or elasticity of ``\\lambda_s``
to mean matrix elements ``\\mu_{ij}``:

- `:sensitivity`: ``\\frac{\\partial \\log \\lambda_s}{\\partial \\mu_{ij}}``
- `:elasticity`: ``\\frac{\\mu_{ij}}{\\lambda_s} \\frac{\\partial \\lambda_s}{\\partial \\mu_{ij}} = \\mu_{ij} \\frac{\\partial \\log \\lambda_s}{\\partial \\mu_{ij}}``

# Arguments
- `matrices`: Vector of projection matrices (one per environment)
- `pert`: Perturbation magnitude
- `type`: `:sensitivity` or `:elasticity`
- `n_sim`: Total simulation timesteps (must be `> burn`)
- `burn`: Number of initial burn-in timesteps discarded before averaging
- `rng`: Random number generator (common random numbers are shared across
  base and perturbed simulations)

# Returns
Matrix of stochastic sensitivities or elasticities.
"""
function perturb_stochastic(matrices::AbstractVector{<:AbstractMatrix};
                            pert::Real=1e-6,
                            type::Symbol=:sensitivity,
                            n_sim::Int=50000,
                            burn::Int=div(n_sim, 10),
                            rng::AbstractRNG=Random.default_rng())
    type in (:sensitivity, :elasticity) ||
        throw(ArgumentError("type must be :sensitivity or :elasticity, got :$type"))
    isempty(matrices) && throw(ArgumentError("matrices must not be empty"))
    0 <= burn < n_sim ||
        throw(ArgumentError("burn ($burn) must satisfy 0 <= burn < n_sim ($n_sim)"))

    n_env = length(matrices)
    n = size(matrices[1], 1)

    # Sample the environment sequence once so base and all perturbed runs share
    # identical environmental draws (common random numbers).
    env_seq = rand(rng, 1:n_env, n_sim)

    base_mats = [Matrix{Float64}(m) for m in matrices]
    base_log_λs = _stochastic_log_lambda(base_mats, env_seq; burn=burn)

    result = zeros(Float64, n, n)
    A_mean = mean(base_mats)
    perturbed = [copy(m) for m in base_mats]

    for j in 1:n, i in 1:n
        # Perturb the mean of element [i, j] by adding pert to all matrices
        for k in 1:n_env
            perturbed[k][i, j] = base_mats[k][i, j] + pert
        end

        pert_log_λs = _stochastic_log_lambda(perturbed, env_seq; burn=burn)
        sens = (pert_log_λs - base_log_λs) / pert

        # Restore perturbed matrices for next element
        for k in 1:n_env
            perturbed[k][i, j] = base_mats[k][i, j]
        end

        if type == :elasticity
            # Elasticity of λ_s: (μ_ij / λ_s) * (∂λ_s / ∂μ_ij) = μ_ij * (∂log(λ_s) / ∂μ_ij)
            result[i, j] = sens * A_mean[i, j]
        else
            result[i, j] = sens
        end
    end

    return result
end

"""
    _stochastic_log_lambda(matrices, env_seq; burn=div(length(env_seq), 10))
    _stochastic_log_lambda(matrices, n_sim; burn=div(n_sim, 10), rng=Random.default_rng())

Compute log stochastic growth rate via simulation, discarding the first `burn`
initial timesteps as burn-in before averaging.
"""
function _stochastic_log_lambda(matrices::AbstractVector{<:AbstractMatrix},
                                env_seq::AbstractVector{Int};
                                burn::Int=div(length(env_seq), 10))
    n_sim = length(env_seq)
    0 <= burn < n_sim ||
        throw(ArgumentError("burn ($burn) must satisfy 0 <= burn < n_sim ($n_sim)"))
    n = size(matrices[1], 1)

    v = fill(1.0 / n, n)
    v_new = Vector{Float64}(undef, n)
    log_λ_sum = 0.0

    for t in 1:n_sim
        A = matrices[env_seq[t]]
        mul!(v_new, A, v)
        norm_v = sum(v_new)
        if norm_v > 0
            if t > burn
                log_λ_sum += log(norm_v)
            end
            @. v = v_new / norm_v
        else
            return -Inf
        end
    end

    return log_λ_sum / (n_sim - burn)
end

function _stochastic_log_lambda(matrices::AbstractVector{<:AbstractMatrix},
                                n_sim::Int;
                                burn::Int=div(n_sim, 10),
                                rng::AbstractRNG=Random.default_rng())
    env_seq = rand(rng, 1:length(matrices), n_sim)
    return _stochastic_log_lambda(matrices, env_seq; burn=burn)
end

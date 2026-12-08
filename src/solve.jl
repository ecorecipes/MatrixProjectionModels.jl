"""
CommonSolve.solve dispatches for MPMProblem → MPMSolution.
"""

"""
    MPMSolution <: AbstractProjectionSolution

Result of solving or projecting an [`MPMProblem`](@ref) or [`PeriodicMPM`](@ref).
"""
struct MPMSolution{T, U, K, E} <: AbstractProjectionSolution
    t::T                         # Time steps
    u::U                         # Population states at each time step
    kernel_matrices::K           # Matrix or vector of matrices used
    eigenanalysis::E             # NamedTuple or nothing
    retcode::Symbol
    lambdas::Vector{Float64}     # Per-timestep growth rates
end

function Base.show(io::IO, sol::MPMSolution)
    nt = length(sol.t)
    ret = sol.retcode
    return print(io, "MPMSolution($nt timesteps, retcode=$ret)")
end

# --- Extract matrix from problem ---

function _get_matrix(prob::MPMProblem)
    m = prob.matrix
    if m isa MatrixProjectionModel
        return m.A
    elseif m isa AbstractMatrix
        return m
    elseif hasmethod(_get_matrix, Tuple{typeof(m)})
        return _get_matrix(m)
    else
        error("Cannot extract matrix from $(typeof(m))")
    end
end

function _get_matrix(mpm::MatrixProjectionModel)
    return mpm.A
end

# --- Main solve dispatch ---

function CommonSolve.solve(prob::MPMProblem, alg::EigenAnalysis = EigenAnalysis(); kwargs...)
    A = _get_matrix(prob)
    ea = eigenanalysis_full(A)
    u = [copy(prob.n0)]
    K = prob.matrix isa MatrixProjectionModel ? prob.matrix.A : A
    return MPMSolution(collect(prob.tspan[1]:prob.tspan[1]), u, K, ea, :Success, Float64[])
end

function CommonSolve.solve(prob::MPMProblem, alg::DirectIteration; kwargs...)
    if _is_lagged_matrix(prob.matrix)
        return _solve_lagged(prob)
    end
    return _solve(prob.structure, prob.density, prob.stochasticity, prob, alg; kwargs...)
end

# Fallback: non-lagged matrices
_is_lagged_matrix(m) = false
# _is_lagged_matrix(::LaggedMPM) = true is defined in time_lag.jl

# --- Deterministic, density-independent ---

function _solve(
        ::AbstractMPMStructure, ::DensityIndependent, ::Deterministic,
        prob::MPMProblem, ::DirectIteration; kwargs...
    )
    A = _get_matrix(prob)
    t0, tf = prob.tspan
    n_steps = tf - t0

    u = Vector{Vector{Float64}}(undef, n_steps + 1)
    u[1] = copy(float.(prob.n0))
    lambdas = Float64[]
    u_new = similar(u[1])

    for t in 1:n_steps
        mul!(u_new, A, u[t])
        n_total = sum(u_new)
        prev_total = sum(u[t])
        push!(lambdas, prev_total > 0 ? n_total / prev_total : 0.0)
        if prob.normalize && n_total > 0
            u_new ./= n_total
        end
        u[t + 1] = copy(u_new)
    end

    ts = collect(t0:tf)
    ea = eigenanalysis_power(A)
    return MPMSolution(ts, u, A, ea, :Success, lambdas)
end

# --- Density-dependent ---

function _solve(
        ::AbstractMPMStructure, ::DensityDependent, ::Deterministic,
        prob::MPMProblem, ::DirectIteration; kwargs...
    )
    t0, tf = prob.tspan
    n_steps = tf - t0

    u = Vector{Vector{Float64}}(undef, n_steps + 1)
    u[1] = copy(float.(prob.n0))
    lambdas = Float64[]
    matrices = Matrix{Float64}[]

    for t in 1:n_steps
        # matrix is a function of (n, p, t)
        A = prob.matrix(u[t], prob.p, t0 + t - 1)
        push!(matrices, A)
        u_new = A * u[t]
        n_total = sum(u_new)
        prev_total = sum(u[t])
        push!(lambdas, prev_total > 0 ? n_total / prev_total : 0.0)
        if prob.normalize && n_total > 0
            u_new ./= n_total
        end
        u[t + 1] = u_new
    end

    ts = collect(t0:tf)
    return MPMSolution(ts, u, matrices, nothing, :Success, lambdas)
end

# --- Stochastic kernel resampled ---

function _solve(
        ::AbstractMPMStructure, ::DensityIndependent, ::StochasticKernelResampled,
        prob::MPMProblem, ::DirectIteration;
        rng::AbstractRNG = Random.default_rng(), kernel_seq = nothing,
        initial_state::Union{Int, Symbol, Nothing} = nothing, kwargs...
    )
    t0, tf = prob.tspan
    n_steps = tf - t0

    matrices = prob.matrix
    if matrices isa AbstractVector{<:MatrixProjectionModel}
        As = [m.A for m in matrices]
    else
        As = matrices
    end

    if kernel_seq === nothing && prob.env_state isa MarkovEnvironment
        length(As) == prob.env_state.n_environments ||
            throw(ArgumentError("Number of matrices ($(length(As))) must match env.n_environments ($(prob.env_state.n_environments))"))
        kernel_seq = simulate_environments(
            rng, prob.env_state, n_steps;
            initial_state = initial_state
        )
    end

    u = Vector{Vector{Float64}}(undef, n_steps + 1)
    u[1] = copy(float.(prob.n0))
    lambdas = Float64[]
    used_matrices = Matrix{Float64}[]

    for t in 1:n_steps
        idx = kernel_seq !== nothing ? kernel_seq[t] : rand(rng, 1:length(As))
        A = As[idx]
        push!(used_matrices, A)
        u_new = A * u[t]
        n_total = sum(u_new)
        prev_total = sum(u[t])
        push!(lambdas, prev_total > 0 ? n_total / prev_total : 0.0)
        if prob.normalize && n_total > 0
            u_new ./= n_total
        end
        u[t + 1] = u_new
    end

    ts = collect(t0:tf)
    return MPMSolution(ts, u, used_matrices, nothing, :Success, lambdas)
end

# --- Demographic stochasticity (finite-population integer counts) ---

function _solve(
        ::AbstractMPMStructure, ::DensityIndependent, ::Demographic,
        prob::MPMProblem, ::DirectIteration;
        rng::AbstractRNG = Random.default_rng(), kwargs...
    )
    mpm = prob.matrix
    mpm isa MatrixProjectionModel ||
        error(
        "Demographic solve requires `matrix` to be a MatrixProjectionModel with an " *
            "A = U + F + C decomposition; got $(typeof(mpm)). Build one with " *
            "MatrixProjectionModel(U, F[, C])."
    )
    U = mpm.U
    FC = mpm.F .+ mpm.C

    # Survival/movement columns must be sub-stochastic for the multinomial draw.
    for j in axes(U, 2)
        s = sum(@view U[:, j])
        s <= 1 + 1.0e-8 ||
            error(
            "Demographic solve requires sub-stochastic survival columns; column $j " *
                "of U sums to $s > 1. Supply a proper U (survival/growth) / F (fecundity) " *
                "decomposition rather than folding fecundity into U."
        )
    end

    t0, tf = prob.tspan
    n_steps = tf - t0
    k = size(U, 1)

    u = Vector{Vector{Float64}}(undef, n_steps + 1)
    counts = round.(Int, prob.n0)
    u[1] = Float64.(counts)
    lambdas = Float64[]
    n_next = zeros(Int, k)

    for _ in 1:n_steps
        prev_total = sum(counts)
        demographic_step!(rng, n_next, counts, U, FC)
        counts = copy(n_next)
        new_total = sum(counts)
        push!(lambdas, prev_total > 0 ? new_total / prev_total : 0.0)
        u[length(lambdas) + 1] = Float64.(counts)
    end

    ts = collect(t0:tf)
    return MPMSolution(ts, u, mpm.A, nothing, :Success, lambdas)
end

"""
    demographic_ensemble(prob::MPMProblem; n_reps=100, rng=Random.default_rng())

Run `n_reps` independent demographic-stochastic realizations of `prob` and return
`(totals, sols)` where `totals` is an `(n_time × n_reps)` matrix of total
population sizes (directly consumable by `quasi_extinction`) and `sols` is the
vector of individual `MPMSolution`s. If `prob` is not already a `Demographic`
problem it is `remake`d as one.
"""
function demographic_ensemble(
        prob::MPMProblem; n_reps::Int = 100,
        rng::AbstractRNG = Random.default_rng()
    )
    dprob = prob.stochasticity isa Demographic ? prob :
        remake(prob; stochasticity = Demographic())
    sols = [solve(dprob, DirectIteration(); rng = rng) for _ in 1:n_reps]
    n_time = length(sols[1].t)
    totals = Matrix{Float64}(undef, n_time, n_reps)
    for (r, s) in enumerate(sols)
        @inbounds for tt in 1:n_time
            totals[tt, r] = sum(s.u[tt])
        end
    end
    return totals, sols
end

# --- Stochastic parameter resampled ---

function _solve(
        ::AbstractMPMStructure, ::DensityIndependent,
        ::StochasticParameterResampled,
        prob::MPMProblem, ::DirectIteration;
        rng::AbstractRNG = Random.default_rng(),
        initial_state::Union{Int, Symbol, Nothing} = nothing, kwargs...
    )
    t0, tf = prob.tspan
    n_steps = tf - t0

    u = Vector{Vector{Float64}}(undef, n_steps + 1)
    u[1] = copy(float.(prob.n0))
    lambdas = Float64[]
    matrices = Matrix{Float64}[]

    env_seq = prob.env_state isa MarkovEnvironment ?
        simulate_environments(
            rng, prob.env_state, n_steps;
            initial_state = initial_state
        ) :
        nothing

    for t in 1:n_steps
        params = env_seq !== nothing ? env_seq[t] : prob.env_state(rng, t0 + t - 1)
        A = prob.matrix(params)
        if A isa MatrixProjectionModel
            A = A.A
        end
        push!(matrices, A)
        u_new = A * u[t]
        n_total = sum(u_new)
        prev_total = sum(u[t])
        push!(lambdas, prev_total > 0 ? n_total / prev_total : 0.0)
        if prob.normalize && n_total > 0
            u_new ./= n_total
        end
        u[t + 1] = u_new
    end

    ts = collect(t0:tf)
    return MPMSolution(ts, u, matrices, nothing, :Success, lambdas)
end

# --- High-level project / stoch_lambda / quasi_extinction dispatches ---

function StructuredPopulationCore.project(
        prob::MPMProblem;
        rng::AbstractRNG = Random.default_rng(),
        kwargs...
    )
    return CommonSolve.solve(prob, DirectIteration(); rng = rng, kwargs...)
end

function StructuredPopulationCore.project(
        mpm::MatrixProjectionModel, n0::AbstractVector,
        n_steps::Int; normalize::Bool = false
    )
    return project(mpm.A, n0, n_steps; normalize = normalize)
end

function StructuredPopulationCore.project(
        mpms::AbstractVector{<:MatrixProjectionModel},
        env::MarkovEnvironment, n0::AbstractVector,
        tspan::Int; n_reps::Int = 1,
        initial_state::Union{Int, Symbol, Nothing} = nothing,
        rng::AbstractRNG = Random.default_rng()
    )
    return project_markov(
        rng, [m.A for m in mpms], env, n0, tspan;
        n_reps = n_reps, initial_state = initial_state
    )
end

function StructuredPopulationCore.stochastic_growth_rate(
        mpms::AbstractVector{<:MatrixProjectionModel};
        n_steps::Int = 10000,
        burn_in::Int = 1000,
        rng::AbstractRNG = Random.default_rng()
    )
    return stochastic_growth_rate(
        [m.A for m in mpms];
        n_steps = n_steps, burn_in = burn_in, rng = rng
    )
end

function StructuredPopulationCore.stochastic_growth_rate(
        mpms::AbstractVector{<:MatrixProjectionModel},
        env::MarkovEnvironment;
        n_steps::Int = 10000,
        burn_in::Int = 1000,
        initial_state::Union{
            Int, Symbol,
            Nothing,
        } = nothing,
        rng::AbstractRNG = Random.default_rng()
    )
    return stochastic_growth_rate(
        [m.A for m in mpms], env;
        n_steps = n_steps, burn_in = burn_in,
        initial_state = initial_state, rng = rng
    )
end

function StructuredPopulationCore.stochastic_growth_rate(
        prob::MPMProblem;
        n_steps::Union{Int, Nothing} = nothing,
        burn_in::Union{Int, Nothing} = nothing,
        initial_state::Union{
            Int, Symbol,
            Nothing,
        } = nothing,
        rng::AbstractRNG = Random.default_rng()
    )
    if prob.stochasticity isa StochasticKernelResampled &&
            prob.density isa DensityIndependent
        As = prob.matrix isa AbstractVector{<:MatrixProjectionModel} ?
            [m.A for m in prob.matrix] : prob.matrix
        steps = something(n_steps, max(prob.tspan[2] - prob.tspan[1], 1000))
        b_in = something(burn_in, div(steps, 10))
        if prob.env_state isa MarkovEnvironment
            return stochastic_growth_rate(
                As, prob.env_state;
                n_steps = steps, burn_in = b_in,
                initial_state = initial_state, rng = rng
            )
        end
        return stochastic_growth_rate(As; n_steps = steps, burn_in = b_in, rng = rng)
    end
    run_prob = n_steps === nothing ? prob :
        remake(prob; tspan = (prob.tspan[1], prob.tspan[1] + n_steps))
    sol = solve(run_prob, DirectIteration(); rng = rng, initial_state = initial_state)
    b_in = something(burn_in, div(length(sol.lambdas), 10))
    return stochastic_growth_rate(sol; burn_in = b_in)
end

function _validate_pgf_counts(n0::AbstractVector, S::Int)
    length(n0) == S ||
        throw(DimensionMismatch("n0 length ($(length(n0))) must match number of stages ($S)"))
    counts = Vector{Float64}(undef, S)
    @inbounds for i in 1:S
        v = Float64(n0[i])
        isfinite(v) || throw(ArgumentError("n0[$i] must be finite, got $(n0[i])"))
        v >= 0.0 || throw(ArgumentError("n0[$i] must be non-negative, got $(n0[i])"))
        counts[i] = round(v)
    end
    return counts
end

function _pgf_quasi_extinction_result(curve::Vector{Float64}, threshold::Float64)
    prob_extinct = curve[end]
    H = length(curve) - 1
    mean_ext_time = if prob_extinct <= 0.0
        NaN
    else
        num = 0.0
        @inbounds for τ in 1:H
            dq = curve[τ + 1] - curve[τ]
            if dq > 0.0
                num += Float64(τ) * dq
            end
        end
        num / prob_extinct
    end
    return QuasiExtinctionResult{Float64}(
        threshold, prob_extinct, mean_ext_time, Float64[], curve
    )
end

function _can_use_pgf(prob::MPMProblem, threshold::Real)
    prob.density isa DensityIndependent || return false
    prob.stochasticity isa Demographic || return false
    prob.normalize && return false
    prob.env_state === nothing || return false
    prob.matrix isa MatrixProjectionModel || return false
    thr = Float64(threshold)
    (isfinite(thr) && 0.0 < thr <= 1.0) || return false
    prob.tspan[2] >= prob.tspan[1] || return false
    return true
end

function _quasi_extinction_pgf(
        prob::MPMProblem;
        threshold::Real = 1.0,
        kernel_seq::Union{Nothing, AbstractVector{<:Integer}} = nothing
    )
    prob.density isa DensityIndependent || throw(
        ArgumentError(
            "quasi_extinction with method = :pgf requires a DensityIndependent MPMProblem; " *
                "got $(typeof(prob.density))"
        )
    )
    prob.stochasticity isa Demographic || throw(
        ArgumentError(
            "quasi_extinction with method = :pgf requires a Demographic MPMProblem " *
                "(Multinomial survival + Poisson fecundity); got $(typeof(prob.stochasticity))"
        )
    )
    prob.normalize && throw(
        ArgumentError(
            "quasi_extinction with method = :pgf does not support normalized projections (`normalize = true`)"
        )
    )
    thr = Float64(threshold)
    (isfinite(thr) && 0.0 < thr <= 1.0) || throw(
        ArgumentError(
            "quasi_extinction with method = :pgf computes exact absorbing extinction (N == 0), " *
                "which under strict `< threshold` on integer counts requires 0 < threshold <= 1; " *
                "got threshold = $threshold. Use method = :mc for non-absorbing thresholds."
        )
    )
    horizon = prob.tspan[2] - prob.tspan[1]
    horizon >= 0 || throw(
        ArgumentError(
            "tspan end ($(prob.tspan[2])) must be >= tspan start ($(prob.tspan[1]))"
        )
    )

    m = prob.matrix
    if m isa MatrixProjectionModel
        prob.env_state === nothing || throw(
            ArgumentError(
                "quasi_extinction with method = :pgf on a single MatrixProjectionModel does not " *
                    "support an attached env_state of type $(typeof(prob.env_state))"
            )
        )
        kernel_seq === nothing || throw(
            ArgumentError(
                "kernel_seq is only supported when prob.matrix is a vector of MatrixProjectionModels"
            )
        )
        S = size(m.U, 1)
        counts = _validate_pgf_counts(prob.n0, S)
        F_total = m.F .+ m.C
        curve = StructuredPopulationCore.extinction_pgf(m.U, F_total, counts, horizon)
        return _pgf_quasi_extinction_result(curve, thr)
    elseif m isa AbstractVector{<:MatrixProjectionModel}
        isempty(m) && throw(ArgumentError("prob.matrix vector must not be empty"))
        kernel_seq !== nothing || throw(
            ArgumentError(
                "quasi_extinction with method = :pgf on a vector of MatrixProjectionModels " *
                    "requires an explicit deterministic `kernel_seq` of length $horizon; " *
                    "unconditional environmental stochasticity is not supported by single-sequence PGF"
            )
        )
        length(kernel_seq) == horizon || throw(
            DimensionMismatch(
                "kernel_seq length ($(length(kernel_seq))) must match horizon ($horizon)"
            )
        )
        n_models = length(m)
        S = size(m[1].U, 1)
        counts = _validate_pgf_counts(prob.n0, S)
        U_pool = [Matrix{Float64}(mt.U) for mt in m]
        F_pool = [Matrix{Float64}(mt.F .+ mt.C) for mt in m]
        Us = Vector{Matrix{Float64}}(undef, horizon)
        Fs = Vector{Matrix{Float64}}(undef, horizon)
        @inbounds for t in 1:horizon
            idx = Int(kernel_seq[t])
            1 <= idx <= n_models || throw(
                ArgumentError(
                    "kernel_seq[$t] = $idx is out of bounds for $n_models models"
                )
            )
            Us[t] = U_pool[idx]
            Fs[t] = F_pool[idx]
        end
        curve = StructuredPopulationCore.extinction_pgf(Us, Fs, counts)
        return _pgf_quasi_extinction_result(curve, thr)
    else
        throw(
            ArgumentError(
                "quasi_extinction with method = :pgf requires `prob.matrix` to be a " *
                    "MatrixProjectionModel (or a vector of MatrixProjectionModels with `kernel_seq`) " *
                    "with an A = U + F + C decomposition; got $(typeof(m))"
            )
        )
    end
end

"""
    quasi_extinction(prob::MPMProblem; threshold = 1.0, n_reps = 100,
                     initial_state = nothing, rng = Random.default_rng(),
                     method = :mc, kernel_seq = nothing) -> QuasiExtinctionResult

Compute quasi-extinction risk for an [`MPMProblem`](@ref) over elapsed times `0:H`
(`H = prob.tspan[2] - prob.tspan[1]`) under the strict `< threshold` crossing convention.

# Methods
- `method = :mc` (default): Estimate quasi-extinction risk from `n_reps` Monte Carlo
  realizations using `rng`.
- `method = :pgf`: Compute the exact absorbing extinction probability curve
  ``q(\\tau) = \\mathbb{P}(N_\\tau = \\mathbf{0})`` for ``\\tau = 0, \\dots, H`` via the
  multitype Galton–Watson backward PGF recursion (`StructuredPopulationCore.extinction_pgf`),
  with zero Monte Carlo variance and exact conditional mean time to extinction.
  Strictly requires a `DensityIndependent`, `Demographic` problem with a
  [`MatrixProjectionModel`](@ref) (`A = U + F + C`, where `F + C` enters as Poisson
  reproduction and `U` has sub-stochastic columns) and an absorbing threshold
  `0 < threshold <= 1` (so integer `N < threshold` iff `N == 0`). For a vector of
  `MatrixProjectionModel`s, pass an explicit deterministic `kernel_seq` of length `H` to
  compute exact extinction conditional on that environment sequence. Throws an
  `ArgumentError` or `DimensionMismatch` whenever preconditions are not met (never falls
  back to `:mc`).
"""
function StructuredPopulationCore.quasi_extinction(
        prob::MPMProblem;
        threshold::Real = 1.0,
        n_reps::Int = 100,
        initial_state::Union{Int, Symbol, Nothing} = nothing,
        rng::AbstractRNG = Random.default_rng(),
        method::Symbol = :mc,
        kernel_seq::Union{Nothing, AbstractVector{<:Integer}} = nothing
    )
    if method === :pgf
        return _quasi_extinction_pgf(prob; threshold = threshold, kernel_seq = kernel_seq)
    elseif method !== :mc
        throw(ArgumentError("method must be :mc or :pgf; got :$method"))
    end
    n_reps >= 1 || throw(ArgumentError("n_reps must be positive, got $n_reps"))
    if prob.stochasticity isa Demographic
        totals, _ = demographic_ensemble(prob; n_reps = n_reps, rng = rng)
        return quasi_extinction(totals; threshold = threshold)
    elseif prob.stochasticity isa StochasticKernelResampled &&
            prob.density isa DensityIndependent &&
            prob.env_state isa MarkovEnvironment
        As = prob.matrix isa AbstractVector{<:MatrixProjectionModel} ?
            [m.A for m in prob.matrix] : prob.matrix
        tspan = prob.tspan[2] - prob.tspan[1]
        res = project_markov(
            rng, As, prob.env_state, prob.n0, tspan;
            n_reps = n_reps, initial_state = initial_state
        )
        return quasi_extinction(res.trajectories; threshold = threshold)
    end
    sols = [
        solve(prob, DirectIteration(); rng = rng, initial_state = initial_state)
            for _ in 1:n_reps
    ]
    return quasi_extinction(sols; threshold = threshold)
end

function StructuredPopulationCore.quasi_extinction(
        mpms::AbstractVector{<:MatrixProjectionModel},
        env::MarkovEnvironment,
        n0::AbstractVector, tspan::Int;
        threshold::Real = 1.0, n_reps::Int = 100,
        initial_state::Union{Int, Symbol, Nothing} = nothing,
        rng::AbstractRNG = Random.default_rng()
    )
    return quasi_extinction(
        [m.A for m in mpms], env, n0, tspan;
        threshold = threshold, n_reps = n_reps,
        initial_state = initial_state, rng = rng
    )
end

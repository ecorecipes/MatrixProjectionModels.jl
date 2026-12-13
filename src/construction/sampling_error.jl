"""
Sampling error simulation for MPMs.
Based on mpmsim::add_mpm_error.
"""

"""
    add_mpm_error(mpm::MatrixProjectionModel, sample_size::Int;
                  rng::AbstractRNG=Random.default_rng())

Add sampling error to an MPM by treating each column as a multinomial draw.
Survival transitions (U) are sampled from Binomial distributions.
Fecundity (F) is sampled from Poisson distributions.

# Arguments
- `mpm`: Input MatrixProjectionModel
- `sample_size`: Number of individuals sampled per stage
- `rng`: Random number generator

# Returns
New `MatrixProjectionModel` with sampling error applied.
"""
function add_mpm_error(
        mpm::MatrixProjectionModel, sample_size::Int;
        rng::AbstractRNG = Random.default_rng()
    )
    sample_size > 0 || throw(ArgumentError("sample_size must be positive"))
    n = n_stages(mpm)

    U_new = zeros(Float64, n, n)
    F_new = zeros(Float64, n, n)
    C_new = zeros(Float64, n, n)

    # Survival transitions: each column j is a Binomial draw of total survivors followed by
    # a Multinomial draw across destination stages (guaranteeing column sums <= 1).
    for j in 1:n
        col = @view mpm.U[:, j]
        col_sum = sum(col)
        if col_sum > 0.0
            σ = min(col_sum, 1.0)
            n_surv = rand(rng, Binomial(sample_size, σ))
            if n_surv > 0
                probs = collect(col) ./ col_sum
                # Guard against floating-point drift in sum(probs)
                probs ./= sum(probs)
                counts = rand(rng, Multinomial(n_surv, probs))
                U_new[:, j] .= counts ./ sample_size
            end
        end
    end

    # Fecundity: Poisson sampling
    for j in 1:n
        for i in 1:n
            if mpm.F[i, j] > 0
                total_offspring = rand(rng, Poisson(mpm.F[i, j] * sample_size))
                F_new[i, j] = total_offspring / sample_size
            end
        end
    end

    # Clonal: same as fecundity
    for j in 1:n
        for i in 1:n
            if mpm.C[i, j] > 0
                total_offspring = rand(rng, Poisson(mpm.C[i, j] * sample_size))
                C_new[i, j] = total_offspring / sample_size
            end
        end
    end

    return MatrixProjectionModel(
        U_new, F_new, C_new;
        stages = mpm.stages, stage_names = mpm.stage_names
    )
end

"""
    add_mpm_error(A::AbstractMatrix, sample_size::Int;
                  rng::AbstractRNG=Random.default_rng())

Add sampling error to a raw projection matrix by splitting it into `U` and `F` via
[`mpm_split`](@ref) before sampling survival transitions (Multinomial) and fecundity (Poisson).
"""
function add_mpm_error(
        A::AbstractMatrix, sample_size::Int;
        rng::AbstractRNG = Random.default_rng()
    )
    mpm = mpm_split(A)
    return add_mpm_error(mpm, sample_size; rng = rng)
end

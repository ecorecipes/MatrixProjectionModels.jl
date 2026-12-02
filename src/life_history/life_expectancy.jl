"""
Life expectancy calculations from MPM.
Based on Rage::life_expect_mean, life_expect_var.
"""

"""
    life_expect_mean(matU::AbstractMatrix; start::Int=1)

Mean life expectancy starting from stage `start`.
Computed from the fundamental matrix ``N = (I - U)^{-1}``, where `N[i, j]` is the
expected time spent in stage `i` starting from stage `j` (column `j`), so total mean
life expectancy is `sum(@view N[:, start])`.
"""
function life_expect_mean(matU::AbstractMatrix; start::Int = 1)
    n = size(matU, 1)
    _validate_start(start, n)

    N = _fundamental_matrix(matU)
    N === nothing && return Inf  # Absorbing: infinite life expectancy

    # Mean life expectancy = sum of column `start` of N
    return sum(@view N[:, start])
end

"""
    life_expect_var(matU::AbstractMatrix; start::Int=1)

Variance in life expectancy starting from stage `start`.
Uses the Caswell (2001) fundamental-matrix identity on column `start` of ``N = (I - U)^{-1}``:
``\\operatorname{Var}(\\eta_j) = 2 \\sum_i (N^2)_{i, j} - \\mu_j - \\mu_j^2``,
where ``\\mu_j = \\sum_i N_{i, j}`` is the mean life expectancy from stage ``j``.
"""
function life_expect_var(matU::AbstractMatrix; start::Int = 1)
    n = size(matU, 1)
    _validate_start(start, n)

    N = _fundamental_matrix(matU)
    N === nothing && return Inf

    # Variance formula from Caswell (2001):
    # E[η_j]   = 1' N e_j           = sum(N[:, start])
    # E[η_j^2] = 1' (2 N^2 - N) e_j = 2 * sum((N^2)[:, start]) - E[η_j]
    # Var(η_j) = 2 * sum(Nsq[:, start]) - mean_life - mean_life^2
    Nsq = N * N
    mean_life = sum(@view N[:, start])
    return 2 * sum(@view Nsq[:, start]) - mean_life - mean_life^2
end

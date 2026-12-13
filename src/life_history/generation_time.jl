"""
Generation time calculations.
Based on Rage::gen_time with 3 methods.
"""

"""
    gen_time(matU::AbstractMatrix, matR::AbstractMatrix;
             start::Int=1, method::Symbol=:R0)

Generation time: mean age of parents of offspring produced by a cohort or stable population.
All three methods use exact fundamental-matrix formulas (no `lx_crit` life-table truncation).

# Methods
- `:R0`: ``T = \\log(R_0) / \\log(\\lambda)`` using the exact fundamental-matrix net
  reproductive rate ``R_0 = \\rho(R (I - U)^{-1})``.
- `:cohort`: exact cohort mean age of reproduction
  ``\\mu_1 = \\sum_{x=0}^{\\infty} x l_x m_x / \\sum_{x=0}^{\\infty} l_x m_x = \\mathbf{1}^\\top R (N^2 - N) e_{\\text{start}} / \\mathbf{1}^\\top R N e_{\\text{start}}``
  with ``N = (I - U)^{-1}``.
- `:age_diff`: exact stable-population mean age of parents (Bienvenu & Legendre 2015 /
  `Rage::gen_time(..., method="age_diff")`), using 1-indexed parent age at offspring
  appearance (``T = \\lambda \\mathbf{v}^\\top \\mathbf{w} / (\\mathbf{v}^\\top R \\mathbf{w})``
  for default `start = 1`, or ``1 + \\mathbf{1}^\\top R (N_\\lambda^2 - N_\\lambda) e_{\\text{start}} / \\mathbf{1}^\\top R N_\\lambda e_{\\text{start}}``
  with ``N_\\lambda = (I - U / \\lambda)^{-1}`` when an explicit starting stage is requested).

# Arguments
- `matU`: Survival matrix
- `matR`: Reproductive matrix
- `start`: Starting stage
"""
function gen_time(
        matU::AbstractMatrix, matR::AbstractMatrix;
        start::Int = 1, method::Symbol = :R0
    )
    n = size(matU, 1)
    _validate_start(start, n)

    if method == :R0
        R0 = net_repro_rate(matU, matR; start = start, method = :fundamental)
        R0 <= 0 && return Inf
        A = matU .+ matR
        λ = lambda(A)
        λ <= 0 && return Inf
        return log(R0) / log(λ)

    elseif method == :cohort
        N = _fundamental_matrix(matU)
        N === nothing && return Inf
        RN = matR * N
        R0_c = sum(@view RN[:, start])
        R0_c <= 0 && return Inf
        num = sum(@view (matR * (N * N - N))[:, start])
        return num / R0_c

    elseif method == :age_diff
        A = matU .+ matR
        λ = lambda(A)
        λ <= 0 && return Inf
        if start == 1
            w = stable_distribution(A)
            v = reproductive_value(A)
            denom = dot(v, matR * w)
            (denom <= 0 || denom ≈ 0) && return Inf
            return λ * dot(v, w) / denom
        end
        N_λ = _fundamental_matrix(matU ./ λ)
        N_λ === nothing && return Inf
        den = sum(@view (matR * N_λ)[:, start])
        (den <= 0 || den ≈ 0) && return Inf
        num = sum(@view (matR * (N_λ * N_λ - N_λ))[:, start])
        return 1.0 + num / den

    else
        throw(ArgumentError("method must be :R0, :cohort, or :age_diff"))
    end
end

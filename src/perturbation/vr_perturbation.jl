"""
Vital rate perturbation analysis.
Based on Rage::perturb_vr.
"""

"""
    perturb_vr(matU::AbstractMatrix, matF::AbstractMatrix;
               pert::Real=1e-6, type::Symbol=:sensitivity,
               demog_stat::Function=lambda,
               matC::Union{Nothing,AbstractMatrix}=nothing)

Lower-level vital-rate perturbation analysis following `Rage::perturb_vr` (Jones et al. 2022).
Perturbs stage-specific survival (column sums of `matU`), conditional growth (sub-diagonal
`i > j`), conditional shrinkage (super-diagonal `i < j`), conditional stasis (diagonal
`i == j`), fecundity (`matF`), and clonality (`matC`) while keeping column survival fixed
during growth/shrinkage/stasis perturbations (by compensating the remaining conditional
fates in each column proportionally).

# Returns
NamedTuple with fields: `survival`, `growth`, `shrinkage`, `stasis`, `fecundity`, `clonality`.
"""
function perturb_vr(
        matU::AbstractMatrix, matF::AbstractMatrix;
        pert::Real = 1.0e-6,
        type::Symbol = :sensitivity,
        demog_stat::Function = lambda,
        matC::Union{Nothing, AbstractMatrix} = nothing
    )
    (type == :sensitivity || type == :elasticity) ||
        throw(ArgumentError("type must be :sensitivity or :elasticity"))
    n = size(matU, 1)
    U = Float64.(matU)
    F = Float64.(matF)
    C = matC === nothing ? zeros(Float64, n, n) : Float64.(matC)
    A = U .+ F .+ C
    base_val = Float64(demog_stat(A))

    σ = vec(sum(U; dims = 1))

    # Helper to compute finite-difference sensitivity or elasticity
    function _eval_delta(A_pert::Matrix{Float64}, has_any::Bool)
        has_any || return 0.0
        pert_val = Float64(demog_stat(A_pert))
        if type == :elasticity
            return base_val != 0.0 ? (pert_val - base_val) / (pert * base_val) : 0.0
        else
            return (pert_val - base_val) / pert
        end
    end

    # 1. Survival: scale all nonzero U columns by (σ_j + pert)/σ_j (sensitivity) or (1 + pert) (elasticity)
    U_surv = copy(U)
    has_surv = false
    for j in 1:n
        if σ[j] > 0.0
            has_surv = true
            scale = type == :elasticity ? (1.0 + pert) : (σ[j] + pert) / σ[j]
            U_surv[:, j] .*= scale
        end
    end
    sens_surv = _eval_delta(U_surv .+ F .+ C, has_surv)

    # Helper for conditional survival fates (growth: i > j, shrinkage: i < j, stasis: i == j).
    # Keeps column survival σ_j fixed by rescaling the complementary fates in column j.
    function _perturb_fate(predicate)
        U_p = copy(U)
        has_fate = false
        for j in 1:n
            σ[j] > 0.0 || continue
            # Conditional fate probabilities g_ij = U_ij / σ_j
            f_sum = 0.0
            o_sum = 0.0
            for i in 1:n
                g = U[i, j] / σ[j]
                if predicate(i, j)
                    f_sum += g
                else
                    o_sum += g
                end
            end
            f_sum > 0.0 || continue
            has_fate = true
            df = type == :elasticity ? f_sum * pert : pert
            # Cap df so perturbed conditional probability stays within [0, 1]
            f_new = f_sum + df
            scale_f = f_new / f_sum
            scale_o = o_sum > 0.0 ? (1.0 - f_new) / o_sum : 0.0
            for i in 1:n
                if predicate(i, j)
                    U_p[i, j] = U[i, j] * scale_f
                elseif o_sum > 0.0
                    U_p[i, j] = U[i, j] * scale_o
                end
            end
        end
        return _eval_delta(U_p .+ F .+ C, has_fate)
    end

    # Growth = progression to larger/later stages (lower triangle: i > j)
    sens_growth = _perturb_fate((i, j) -> i > j)
    # Shrinkage = retrogression to smaller/earlier stages (upper triangle: i < j)
    sens_shrinkage = _perturb_fate((i, j) -> i < j)
    # Stasis = remaining in same stage (diagonal: i == j)
    sens_stasis = _perturb_fate((i, j) -> i == j)

    # Fecundity and clonality
    function _perturb_repro(M::Matrix{Float64}, other::Matrix{Float64})
        M_p = copy(M)
        has_m = false
        for idx in eachindex(M)
            if M[idx] > 0.0
                has_m = true
                M_p[idx] = type == :elasticity ? M[idx] * (1.0 + pert) : M[idx] + pert
            end
        end
        return _eval_delta(U .+ M_p .+ other, has_m)
    end

    sens_fec = _perturb_repro(F, C)
    sens_clon = _perturb_repro(C, F)

    return (
        survival = sens_surv,
        growth = sens_growth,
        shrinkage = sens_shrinkage,
        stasis = sens_stasis,
        fecundity = sens_fec,
        clonality = sens_clon,
    )
end

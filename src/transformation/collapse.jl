"""
MPM collapse: reduce stages by merging.
Based on Rage::mpm_collapse.
"""

"""
    mpm_collapse(matU::AbstractMatrix, matF::AbstractMatrix,
                 collapse::AbstractVector{<:AbstractVector{<:Integer}};
                 matC::Union{Nothing,AbstractMatrix}=nothing)
    mpm_collapse(mpm::MatrixProjectionModel,
                 collapse::AbstractVector{<:AbstractVector{<:Integer}})

Collapse stages of an MPM according to a grouping specification, following
Salguero-Gómez & Plotkin (2010) and `Rage::mpm_collapse`.

# Arguments
- `matU`: Survival matrix
- `matF`: Fecundity matrix
- `collapse`: Vector of vectors, each containing indices of stages to merge.
  E.g., `[[1,2], [3], [4,5]]` merges stages 1&2 and 4&5.
- `matC`: Optional clonal matrix

# Returns
`MatrixProjectionModel` with collapsed stages.

# Method
Uses the stable stage distribution ``w`` of ``A = U + F + C`` to weight columns
within each collapsed stage block, while summing rows within each block:
``M_{\\text{new}} = P M W_\\pi``, where ``P_{k, i} = 1`` if stage ``i`` belongs
to new stage ``k`` (row summation) and ``(W_\\pi)_{i, k} = w_i / \\sum_{j \\in G_k} w_j``
for ``i \\in G_k`` (column weighting). This preserves the dominant eigenvalue ``\\lambda``
exactly when `collapse` partitions `1:n`.
"""
function mpm_collapse(matU::AbstractMatrix, matF::AbstractMatrix,
                      collapse::AbstractVector{<:AbstractVector{<:Integer}};
                      matC::Union{Nothing,AbstractMatrix}=nothing)
    n = size(matU, 1)
    size(matU, 2) == n || throw(DimensionMismatch("matU must be square"))
    size(matF) == (n, n) || throw(DimensionMismatch("matF must match matU dimensions"))
    C = matC === nothing ? zeros(Float64, n, n) : float.(matC)
    size(C) == (n, n) || throw(DimensionMismatch("matC must match matU dimensions"))
    isempty(collapse) &&
        throw(ArgumentError("collapse must contain at least one stage group"))

    for (k, group) in enumerate(collapse)
        isempty(group) && throw(ArgumentError("collapse group $k is empty"))
        for i in group
            1 <= i <= n || throw(ArgumentError("stage index $i out of bounds 1:$n"))
        end
    end

    U = float.(matU)
    F = float.(matF)
    A = U .+ F .+ C
    n_new = length(collapse)

    # Stable stage distribution for weighting columns within each collapsed block
    w = stable_distribution(A)
    w = max.(real.(w), 0.0)

    # Row-summation matrix P (n_new × n): P[k, i] = 1 if old stage i ∈ new stage k
    P_mat = zeros(Float64, n_new, n)
    for (k, group) in enumerate(collapse)
        for i in group
            P_mat[k, i] = 1.0
        end
    end

    # Column-weighting / disaggregation matrix W_π (n × n_new):
    # W_π[i, k] = w[i] / sum(w[j] for j in group_k) if i ∈ group_k
    W_pi = zeros(Float64, n, n_new)
    for (k, group) in enumerate(collapse)
        group_total = sum(w[i] for i in group)
        for i in group
            W_pi[i, k] = group_total > 0 ? w[i] / group_total : 1.0 / length(group)
        end
    end

    # Collapsed matrices: M_new = P * M * W_π (Salguero-Gómez & Plotkin 2010)
    U_new = P_mat * U * W_pi
    F_new = P_mat * F * W_pi
    C_new = P_mat * C * W_pi

    stage_names = [Symbol("stage_$i") for i in 1:n_new]
    return MatrixProjectionModel(U_new, F_new, C_new; stage_names=stage_names)
end

function mpm_collapse(mpm::MatrixProjectionModel,
                      collapse::AbstractVector{<:AbstractVector{<:Integer}})
    return mpm_collapse(mpm.U, mpm.F, collapse; matC=mpm.C)
end

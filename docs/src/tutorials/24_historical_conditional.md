# Historical Conditional Matrices
Simon Frost

## Overview

**Historical (memory) matrices** encode demographic transitions that
depend not only on current state but also on *previous* state. A
historical MPM of size $n^2 \times n^2$ represents transitions
$(s_{t-1}, s_t) \rightarrow (s_t, s_{t+1})$ — a second-order Markov
process on life stages.

This vignette demonstrates how to: - Extract **conditional ahistorical
matrices** from a historical MPM - Compute **conditional differences**
to quantify history-dependence - Measure overall **history dependence
strength**

## Setup

``` julia
using MatrixProjectionModels
using LinearAlgebra
```

## Constructing a Historical Matrix

Consider a 2-stage model (juvenile, adult) where transitions depend on
the previous state. The historical matrix is 4×4, indexed by state pairs
(prev, curr):

- Column (j,a): (juvenile, adult) — currently adult, previously juvenile
- Row (a,a): (adult, adult) — next adult, currently adult

``` julia
# 2-stage model: juvenile (j) and adult (a)
# Historical matrix H[row=(curr,next), col=(prev,curr)]
# Ordering: (j,j)=1, (j,a)=2, (a,j)=3, (a,a)=4

H = [
    # col: (j,j) (j,a)  (a,j)  (a,a)
    0.1    0.0    0.3    0.0   # row (j,j): stay juv | was juv, stay juv | was adult
    0.5    0.0    0.4    0.0   # row (j,a): juv→adult | was juv, juv→adult | was adult
    0.0    0.8    0.0    2.5   # row (a,j): adult→juv (reproduction) | was juv, adult→juv | was adult
    0.0    0.1    0.0    0.6   # row (a,a): stay adult | prev was juv, stay adult | prev was adult
]

println("Historical matrix (4×4):")
display(H)
println("\nλ(H) = ", round(lambda(H), digits=4))
```

    Historical matrix (4×4):

    λ(H) = 0.9414

    4×4 Matrix{Float64}:
     0.1  0.0  0.3  0.0
     0.5  0.0  0.4  0.0
     0.0  0.8  0.0  2.5
     0.0  0.1  0.0  0.6

## Extracting Conditional Matrices

`conditional_ahistorical()` extracts the 2×2 matrix that applies given
the individual was previously in a specific stage:

``` julia
cond_mats = conditional_ahistorical(H, 2)

println("Conditional matrix given PREVIOUSLY JUVENILE:")
display(cond_mats[1])
println("\nλ = ", round(lambda(cond_mats[1]), digits=4))

println("\nConditional matrix given PREVIOUSLY ADULT:")
display(cond_mats[2])
println("\nλ = ", round(lambda(cond_mats[2]), digits=4))
```

    Conditional matrix given PREVIOUSLY JUVENILE:

    λ = 0.7325

    Conditional matrix given PREVIOUSLY ADULT:

    λ = 1.4612

    2×2 Matrix{Float64}:
     0.1  0.8
     0.5  0.1

    2×2 Matrix{Float64}:
     0.3  2.5
     0.4  0.6

This reveals how much the previous state matters: - Individuals who were
previously juvenile face different transition rates - Individuals who
were previously adult have different survival/reproduction

## Conditional Differences

`conditional_difference()` quantifies how different the conditional
matrices are:

``` julia
diffs = conditional_difference(H, 2)
println("Pairwise Frobenius distance between conditional matrices:")
display(diffs)
println("\nInterpretation: off-diagonal value $(round(diffs[1,2], digits=3)) measures")
println("how much transitions differ depending on whether the individual")
println("was previously a juvenile vs previously an adult.")
```

    Pairwise Frobenius distance between conditional matrices:

    Interpretation: off-diagonal value 1.786 measures
    how much transitions differ depending on whether the individual
    was previously a juvenile vs previously an adult.

    2×2 Matrix{Float64}:
     0.0      1.78606
     1.78606  0.0

## History Dependence Metric

`history_dependence()` provides a single normalized measure of memory
strength:

``` julia
hd = history_dependence(H, 2)
println("History dependence = $(round(hd, digits=3))")
println("  0 = no memory (all conditional matrices identical)")
println("  Higher = stronger dependence on previous state")
```

    History dependence = 1.0
      0 = no memory (all conditional matrices identical)
      Higher = stronger dependence on previous state

## Example: No History Dependence

When conditional matrices are identical, the historical matrix contains
no extra information:

``` julia
# Build a historical matrix with NO history dependence
# All conditional matrices = same ahistorical matrix
A_simple = [0.2 2.0; 0.5 0.6]

# Expand to historical (Kronecker structure)
H_no_memory = zeros(4, 4)
for prev in 1:2, curr in 1:2
    col = (prev - 1) * 2 + curr
    for next in 1:2
        row = (curr - 1) * 2 + next
        H_no_memory[row, col] = A_simple[next, curr]
    end
end

println("No-memory historical matrix:")
display(H_no_memory)
println("\nHistory dependence = $(round(history_dependence(H_no_memory, 2), digits=6))")
println("(≈ 0 as expected)")
```

    No-memory historical matrix:

    History dependence = 0.0
    (≈ 0 as expected)

    4×4 Matrix{Float64}:
     0.2  0.0  0.2  0.0
     0.5  0.0  0.5  0.0
     0.0  2.0  0.0  2.0
     0.0  0.6  0.0  0.6

## Biological Applications

History dependence captures important demographic phenomena: -
**Juvenile carry-over effects**: small juveniles become small adults
with lower reproduction - **Reproductive costs**: adults that reproduced
last year have lower survival - **Growth momentum**: individuals that
grew rapidly continue to grow rapidly - **Senescence acceleration**:
declining individuals continue to decline

``` julia
# Extract the single conditional for "previously stage 2" (adult)
cond_adult = conditional_ahistorical(H, 2; condition_stage=2)
println("Conditional matrix given previously adult:")
display(cond_adult)
println("Stable distribution: ", round.(stable_distribution(cond_adult), digits=3))
```

    Conditional matrix given previously adult:
    Stable distribution: [0.683, 0.317]

    2×2 Matrix{Float64}:
     0.3  2.5
     0.4  0.6

## Round-Trip Verification and Distinction from Time-Lagged MPMs

A **historical (second-order Markov) matrix** of size $n^2 \times n^2$
indexes *individual* state pairs $(s_{t-1}, s_t) \to (s_t, s_{t+1})$.
This is structurally distinct from a **population-level time-lagged
MPM** (`LaggedMPM` and `expand_lag_matrix(P, F)` in
`StructuredPopulationCore`, see Vignette 12), which builds a
$(L+1)n \times (L+1)n$ block-companion matrix
$\begin{pmatrix} \mathbf{P} & \mathbf{F} \\ \mathbf{I} & \mathbf{0} \end{pmatrix}$
for delayed cohort equations
$\mathbf{n}(t+1) = \mathbf{P}\mathbf{n}(t) + \mathbf{F}\mathbf{n}(t-1)$.

To round-trip an ahistorical $n \times n$ matrix $\mathbf{A}$ through
`conditional_ahistorical()`, we expand $\mathbf{A}$ into its true
$n^2 \times n^2$ no-memory historical layout where every previous-stage
block applies the same transition matrix $\mathbf{A}$:

``` julia
function expand_historical(A::AbstractMatrix)
    n = size(A, 1)
    H = zeros(eltype(A), n^2, n^2)
    for prev in 1:n, curr in 1:n
        col = (prev - 1) * n + curr
        for next in 1:n
            row = (curr - 1) * n + next
            H[row, col] = A[next, curr]
        end
    end
    return H
end

# Round-trip: ahistorical → historical expansion → conditional extraction
A_base = [0.3 3.0; 0.6 0.5]
H_expanded = expand_historical(A_base)
println("True historical expansion (4×4) from ahistorical A:")
display(H_expanded)

# Extract conditionals — all identical to A_base (no memory)
conds = conditional_ahistorical(H_expanded, 2)
println("\nConditional (prev=1): ", conds[1])
println("Conditional (prev=2): ", conds[2])
println("Matches A_base? ", all(c -> isapprox(c, A_base), conds))
println("λ(A_base) = ", round(lambda(A_base), digits=6),
        ", λ(H_expanded) = ", round(lambda(H_expanded), digits=6))
println("History dep: $(round(history_dependence(H_expanded, 2), digits=8))")
```

    True historical expansion (4×4) from ahistorical A:

    Conditional (prev=1): [0.3 3.0; 0.6 0.5]
    Conditional (prev=2): [0.3 3.0; 0.6 0.5]
    Matches A_base? true
    λ(A_base) = 1.745362, λ(H_expanded) = 1.745362
    History dep: 0.0

    4×4 Matrix{Float64}:
     0.3  0.0  0.3  0.0
     0.6  0.0  0.6  0.0
     0.0  3.0  0.0  3.0
     0.0  0.5  0.0  0.5

By contrast, `expand_lag_matrix(P, F)` takes the two population-level
lag kernels $(\mathbf{P}, \mathbf{F})$ and produces the block-companion
matrix `[[P, F], [I, 0]]` (which is $2n \times 2n$ rather than
$n^2 \times n^2$):

``` julia
P_lag = [0.3 0.0; 0.6 0.5]
F_lag = [0.0 3.0; 0.0 0.0]
K_lag = expand_lag_matrix(P_lag, F_lag)
println("Population-level lag-1 companion matrix (2n × 2n):")
display(K_lag)
```

    Population-level lag-1 companion matrix (2n × 2n):

    4×4 Matrix{Float64}:
     0.3  0.0  0.0  3.0
     0.6  0.5  0.0  0.0
     1.0  0.0  0.0  0.0
     0.0  1.0  0.0  0.0

## References

- Shefferson, R.P. & Ehrlen, J. (2023) lefko3: Historical and
  ahistorical MPMs.
- Caswell, H. (2001) *Matrix Population Models*, Ch. 18 (age × stage).

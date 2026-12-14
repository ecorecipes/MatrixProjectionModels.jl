# Life Table Response Experiments (LTRE)
Simon Frost

## Overview

A **Life Table Response Experiment (LTRE)** decomposes differences or
variation in the population growth rate $\lambda$ into contributions
from individual matrix elements (vital rates). While sensitivity and
elasticity analysis asks “what *would* happen if a vital rate changed?”,
LTRE analysis asks “what *did* contribute to the observed difference?”

This vignette demonstrates four LTRE approaches available in
MatrixProjectionModels.jl:

1.  **Classical fixed-design LTRE** (Caswell 2001) —
    sensitivity-weighted element differences
2.  **Classical random-design LTRE** — covariance-based decomposition of
    Var(λ)
3.  **Exact fixed-design LTRE** (Hernandez et al. 2023) — fANOVA
    decomposition with no linear approximation
4.  **Exact random-design LTRE** — exact decomposition of Var(λ) into
    main effects + interactions
5.  **Small-noise approximation LTRE** (Davison et al. 2019) —
    decomposes stochastic growth rate differences

## Setup

``` julia
using MatrixProjectionModels
using LinearAlgebra
using Plots
```

## Example: Loggerhead Sea Turtle

We use a simplified 5-stage life cycle for loggerhead sea turtles
(*Caretta caretta*), comparing a “baseline” population with a population
where headstarting increases juvenile survival.

``` julia
# Baseline matrix (modified from the 5-stage Crowder et al. 1994 loggerhead matrix; stage-4 fecundity omitted)
A_baseline = [
    0.0   0.0   0.0   0.0   61.9
    0.675 0.703 0.0   0.0   0.0
    0.0   0.047 0.657 0.0   0.0
    0.0   0.0   0.019 0.682 0.0
    0.0   0.0   0.0   0.061 0.809
]

# Treatment: headstarting increases egg-to-juvenile survival
A_headstart = [
    0.0   0.0   0.0   0.0   61.9
    0.85  0.703 0.0   0.0   0.0   # increased from 0.675 to 0.85
    0.0   0.047 0.657 0.0   0.0
    0.0   0.0   0.019 0.750 0.0   # increased from 0.682 to 0.75
    0.0   0.0   0.0   0.061 0.809
]

println("λ baseline   = ", round(lambda(A_baseline), digits=4))
println("λ headstart  = ", round(lambda(A_headstart), digits=4))
println("Δλ           = ", round(lambda(A_headstart) - lambda(A_baseline), digits=4))
```

    λ baseline   = 0.9433
    λ headstart  = 0.9699
    Δλ           = 0.0266

## Classical Fixed-Design LTRE

The classical approach approximates:
$$\lambda_{\text{treat}} - \lambda_{\text{ref}} \approx \sum_{i,j} (a_{ij}^{\text{treat}} - a_{ij}^{\text{ref}}) \times s_{ij}$$

where $s_{ij}$ is the sensitivity evaluated at the midpoint matrix.

``` julia
result = ltre(A_headstart, A_baseline)

println("Sum of contributions = ", round(sum(result.contributions), digits=5))
println("Actual Δλ            = ", round(result.delta_lambda, digits=5))
println("Approximation error  = ", round(abs(sum(result.contributions) - result.delta_lambda), digits=6))
```

    Sum of contributions = 0.02658
    Actual Δλ            = 0.02663
    Approximation error  = 5.3e-5

The sum of contributions closely approximates Δλ. Let’s visualize which
transitions drive the difference:

``` julia
stages = ["Egg", "Sm Juv", "Lg Juv", "Subadult", "Adult"]
C = result.contributions

# Find non-zero contributions
significant = findall(abs.(C) .> 1e-6)
for idx in significant
    i, j = Tuple(idx)
    println("  $(stages[j]) → $(stages[i]): contribution = $(round(C[i,j], digits=5))")
end
```

      Egg → Sm Juv: contribution = 0.01191
      Subadult → Subadult: contribution = 0.01467

``` julia
heatmap(C, 
    xticks=(1:5, stages), yticks=(1:5, stages),
    xlabel="From stage", ylabel="To stage",
    title="LTRE Contributions to Δλ",
    color=:RdBu, clim=(-0.05, 0.05))
```

![](20_ltre_files/figure-commonmark/cell-6-output-1.svg)

## Exact Fixed-Design LTRE

The exact method (Hernandez et al. 2023) uses functional ANOVA to
decompose Δλ **without** the linear (sensitivity) approximation. It
captures interaction effects between vital rates.

``` julia
exact_result = exact_ltre(A_headstart, A_baseline)

println("Number of varying elements: ", length(exact_result.indices_varying))
println("Number of effects (main + interactions): ", length(exact_result.effects))
println("Sum of ALL effects = ", round(sum(exact_result.effects), digits=10))
println("Actual Δλ          = ", round(lambda(A_headstart) - lambda(A_baseline), digits=10))
```

    Number of varying elements: 2
    Number of effects (main + interactions): 4
    Sum of ALL effects = 0.0266339893
    Actual Δλ          = 0.0266339893

The exact method recovers Δλ *perfectly* — no approximation error. Let’s
examine main effects vs interactions:

``` julia
# Main effects are those with single indices
main_effects = [(exact_result.effect_indices[i], exact_result.effects[i]) 
                for i in 1:length(exact_result.effects)
                if length(exact_result.effect_indices[i]) == 1]

interactions = [(exact_result.effect_indices[i], exact_result.effects[i]) 
                for i in 1:length(exact_result.effects)
                if length(exact_result.effect_indices[i]) > 1]

println("Main effects:")
for (idx, eff) in main_effects
    eff == 0 && continue
    println("  Element $(idx[1]): $(round(eff, digits=6))")
end

println("\nInteraction effects:")
for (idx, eff) in interactions
    abs(eff) < 1e-10 && continue
    println("  Elements $idx: $(round(eff, digits=6))")
end

println("\nSum main effects:  ", round(sum(e for (_, e) in main_effects), digits=6))
println("Sum interactions:  ", round(sum(e for (_, e) in interactions), digits=6))
```

    Main effects:
      Element 1: 0.011941
      Element 2: 0.014719

    Interaction effects:
      Elements [1, 2]: -2.6e-5

    Sum main effects:  0.02666
    Sum interactions:  -2.6e-5

## Classical Random-Design LTRE

When we have multiple annual matrices (not a treatment vs. reference), a
random-design LTRE decomposes Var(λ) into contributions from variance
and covariance in matrix elements.

``` julia
# Simulate 5 years of environmental variation
A_years = [
    A_baseline .* (1 .+ 0.05 .* randn(5, 5)),
    A_baseline .* (1 .+ 0.05 .* randn(5, 5)),
    A_baseline .* (1 .+ 0.05 .* randn(5, 5)),
    A_baseline .* (1 .+ 0.05 .* randn(5, 5)),
    A_baseline .* (1 .+ 0.05 .* randn(5, 5)),
]
# Ensure non-negative
A_years = [max.(A, 0) for A in A_years]

rresult = ltre_random(A_years)

println("Observed Var(λ) = ", round(rresult.var_lambda, digits=6))
println("Sum of contributions = ", round(sum(rresult.contributions), digits=6))
println("λ of mean matrix = ", round(rresult.lambda_mean, digits=4))
```

    Observed Var(λ) = 0.00054
    Sum of contributions = 0.00055
    λ of mean matrix = 0.944

The diagonal of the contribution matrix gives variance contributions;
off-diagonal gives covariance contributions:

``` julia
# Top variance contributors (diagonal)
diag_contribs = diag(rresult.contributions)
n2 = length(diag_contribs)
n = Int(sqrt(n2))
top_idx = sortperm(abs.(diag_contribs), rev=true)[1:5]
println("Top 5 variance contributors:")
for idx in top_idx
    j = div(idx - 1, n) + 1
    i = mod(idx - 1, n) + 1
    println("  a[$i,$j] ($(stages[j])→$(stages[i])): $(round(diag_contribs[idx], digits=8))")
end
```

    Top 5 variance contributors:
      a[5,5] (Adult→Adult): 0.00021498
      a[2,2] (Sm Juv→Sm Juv): 2.643e-5
      a[3,3] (Lg Juv→Lg Juv): 7.72e-6
      a[1,5] (Adult→Egg): 6.47e-6
      a[2,1] (Egg→Sm Juv): 6.19e-6

## Exact Random-Design LTRE

The exact random-design LTRE provides fANOVA-based decomposition of
Var(λ):

``` julia
er_random = exact_ltre(A_years)

println("Number of varying elements: ", length(er_random.indices_varying))
println("Number of effects: ", length(er_random.effects))
println("Sum of effects = ", round(sum(er_random.effects), digits=8))
```

    Number of varying elements: 9
    Number of effects: 512
    Sum of effects = 0.00043232

## Small-Noise Approximation LTRE (SNA-LTRE)

When comparing two sets of annual matrices, the SNA-LTRE (Davison et
al. 2019) decomposes the difference in stochastic growth rate into four
components:

1.  **Mean**: shifts in mean vital rates
2.  **Elasticity**: shifts in elasticity structure
3.  **CV**: shifts in temporal variation
4.  **Correlation**: shifts in temporal correlations

``` julia
# "Good" environment: lower variation
A_good = [A_baseline .* (1 .+ 0.02 .* randn(5, 5)) for _ in 1:8]
A_good = [max.(A, 0) for A in A_good]

# "Bad" environment: higher variation
A_bad = [A_baseline .* (1 .+ 0.10 .* randn(5, 5)) .* 0.9 for _ in 1:8]
A_bad = [max.(A, 0) for A in A_bad]

sna = sna_ltre(A_good, A_bad)

println("SNA-LTRE decomposition:")
println("  r_good (log λ_s) = ", round(sna.r_treatment, digits=4))
println("  r_bad  (log λ_s) = ", round(sna.r_reference, digits=4))
println("  Δr               = ", round(sna.delta_r, digits=4))
println()
println("  Component contributions:")
println("    Mean:        ", round(sum(sna.cont_mean), digits=5))
println("    Elasticity:  ", round(sum(sna.cont_elasticity), digits=5))
println("    CV:          ", round(sum(sna.cont_cv), digits=5))
println("    Correlation: ", round(sum(sna.cont_correlation), digits=5))
```

    SNA-LTRE decomposition:
      r_good (log λ_s) = -0.0565
      r_bad  (log λ_s) = -0.1656
      Δr               = 0.109

      Component contributions:
        Mean:        0.10785
        Elasticity:  6.0e-5
        CV:          0.00121
        Correlation: -0.00018

## Comparison: Classical vs Exact

A key advantage of the exact LTRE is that it has **zero approximation
error** and accounts for interactions:

``` julia
# Classical
classical = ltre(A_headstart, A_baseline)
classical_error = abs(sum(classical.contributions) - classical.delta_lambda)

# Exact
exact = exact_ltre(A_headstart, A_baseline)
exact_error = abs(sum(exact.effects) - (lambda(A_headstart) - lambda(A_baseline)))

println("Classical LTRE approximation error: ", round(classical_error, digits=10))
println("Exact LTRE approximation error:     ", round(exact_error, digits=10))
println()
println("The exact method captures interaction effects that the classical")
println("method misses, which is especially important when multiple vital")
println("rates change simultaneously.")
```

    Classical LTRE approximation error: 5.32991e-5
    Exact LTRE approximation error:     0.0

    The exact method captures interaction effects that the classical
    method misses, which is especially important when multiple vital
    rates change simultaneously.

## The G-Matrix

The exact LTRE uses the G-matrix (Poelwijk et al. 2016) to convert
“responses” into “effects” via Möbius inversion:

``` julia
G = gmatrix(3)
println("G-matrix for 3 varying parameters (8×8):")
display(G)
```

    G-matrix for 3 varying parameters (8×8):

    8×8 Matrix{Float64}:
      1.0   0.0   0.0   0.0   0.0   0.0   0.0  0.0
     -1.0   1.0   0.0   0.0   0.0   0.0   0.0  0.0
     -1.0  -0.0   1.0   0.0   0.0   0.0   0.0  0.0
      1.0  -1.0  -1.0   1.0   0.0   0.0   0.0  0.0
     -1.0  -0.0  -0.0  -0.0   1.0   0.0   0.0  0.0
      1.0  -1.0  -0.0  -0.0  -1.0   1.0   0.0  0.0
      1.0   0.0  -1.0  -0.0  -1.0  -0.0   1.0  0.0
     -1.0   1.0   1.0  -1.0   1.0  -1.0  -1.0  1.0

## Summary

| Method           | Decomposes | Approximation             | Interactions      |
|------------------|------------|---------------------------|-------------------|
| Classical fixed  | Δλ         | First-order (sensitivity) | No                |
| Exact fixed      | Δλ         | None (exact)              | Yes               |
| Classical random | Var(λ)     | First-order               | Pairwise only     |
| Exact random     | Var(λ)     | None (exact)              | All orders        |
| SNA-LTRE         | Δlog(λ_s)  | Second-order              | Mean/elas/CV/corr |
| Stochastic LTRE  | Δlog(λ_s)  | Simulation-based          | Mean + SD         |

## References

- Caswell, H. (2001) *Matrix Population Models*, Ch. 10. Sinauer.
- Hernandez, C.M. et al. (2023) An exact method for LTRE. *Methods Ecol
  Evol* 14:1065–1078.
- Davison, R. et al. (2019) Contributions of covariance. *Methods Ecol
  Evol* 10:1656–1672.
- Poelwijk, F.J. et al. (2016) Learning the pattern of epistasis. *PLoS
  Comput Biol* 12:e1004771.

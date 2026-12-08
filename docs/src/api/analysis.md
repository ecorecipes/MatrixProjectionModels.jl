# Analysis

Functions for eigenanalysis, periodic seasonal sensitivities, transient attenuation and
inertia, LTRE, Markov environments, quasi-extinction, and resilience linearisation.

## Demographic and Periodic Analysis

```@docs
lambda
stable_distribution
reproductive_value
sensitivity
elasticity
mean_matrix
linearise
quasi_extinction(::MPMProblem)
```

## Shared Core Analysis, Transient, LTRE, Markov, and Quasi-Extinction Verbs

Re-exported from `StructuredPopulationCore` and extended for `MatrixProjectionModel` and
`MPMProblem`:

- **Eigenanalysis and diagnostics**: `eigenanalysis_power`, `eigenanalysis_full`,
  `damping_ratio`, `stochastic_growth_rate`, `stoch_lambda`, `mean_kernel`,
  `area_under_curve`.
- **Transient attenuation and inertia (Stott et al. 2011)**:
  `first_step_amplification`, `attenuation_envelope`, `first_step_attenuation`,
  `max_attenuation`, `upper_inertia`, `lower_inertia`, `case_attenuation`,
  `case_inertia`, `transient_summary`.
- **Life Table Response Experiments (LTRE)**: `LTREResult`, `StochasticLTREResult`,
  `SNALTREResult`, `ExactLTREResult`, `RandomLTREResult`, `ltre`, `stochastic_ltre`,
  `sna_ltre`, `ltre_random`, `exact_ltre`, `gmatrix`.
- **Markov environments, quasi-extinction, and exact demographic operators**:
  `MarkovEnvironment`, `sample_next`, `sample_initial`, `simulate_environments`,
  `project_markov`, `QuasiExtinctionResult`, `quasi_extinction` (supporting both
  `method = :mc` and exact absorbing PGF `method = :pgf` on `MPMProblem`),
  `extinction_pgf`, `demographic_moments`, `demographic_step_covariance`.

# Changelog

All notable changes to `MatrixProjectionModels.jl` are documented in this file.

## [0.2.3] - 2026-12-08

### Added
- Exact absorbing extinction probability support (`method = :pgf`) in `quasi_extinction(prob::MPMProblem; method = :mc, kernel_seq = nothing)` via `StructuredPopulationCore.extinction_pgf`:
  - Supports stationary `DensityIndependent` + `Demographic` `MPMProblem`s with a `MatrixProjectionModel` (`A = U + F + C`, where `F + C` enters as Poisson reproduction) under absorbing thresholds `0 < threshold <= 1` (strict `< threshold` on integer counts).
  - Supports time-varying `Vector{<:MatrixProjectionModel}` problems conditional on an explicit deterministic `kernel_seq`.
  - Returns an exact `QuasiExtinctionResult` with zero Monte Carlo variance, exact cumulative extinction curve over `0:H`, and exact conditional mean time to extinction.
  - Strictly throws typed `ArgumentError` / `DimensionMismatch` for density-dependent models, non-`Demographic` regimes, non-absorbing thresholds (`threshold > 1` or `threshold <= 0`), missing `U + F + C` decompositions, or unsupported environmental regimes (never silently falling back to Monte Carlo).
- Re-exported `extinction_pgf`, `demographic_moments`, and `demographic_step_covariance` from `StructuredPopulationCore` (`v0.1.6`).
- Added `method = :auto | :mc | :pgf` keyword and `se` / `method` diagnostics in `metadata` for `EcologicalInterfaces.evaluate_resilience(::PersistenceResilience, ::MPMProblem)`, automatically using exact zero-SE PGF when eligible (`DensityIndependent` + `Demographic` + absorbing `0 < threshold <= 1`).

### Fixed
- Replaced unseeded `Random.default_rng()` default in `EcologicalInterfaces.evaluate_resilience(::PersistenceResilience, ::MPMProblem)` with a deterministic seeded `Xoshiro(42)` RNG so repeated calls without an explicit `rng` are reproducible, and recorded Monte Carlo binomial standard error `se = sqrt(p * (1 - p) / n_reps)` (or `0.0` under exact PGF) in `metadata`.

## [0.2.2] - 2026-12-01

### Fixed
- Fixed `life_expect_mean`, `life_expect_var`, and `mature_age` column-sum handling and exact `gen_time`.
- Formatted codebase with `Runic.jl` and enforced `Aqua.jl` + `JET.jl` checks in tests and CI.

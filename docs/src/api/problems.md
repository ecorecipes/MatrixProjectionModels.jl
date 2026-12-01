# Problem & Solution

The SciML-compatible problem/solution interface for running population projections,
including stochastic, Markov-switching, periodic, demographic, and coupled multi-population
models.

```@docs
MPMProblem
remake
solve
MPMSolution
project
demographic_ensemble
```

## Periodic Models

```@docs
periodic_monodromy
```

The shared `period` verb returns the number of seasonal phases of a `PeriodicMPM`.

## Coupled and Stateful Multi-Population Systems

```@docs
PriorityAllocationPool
allocate
allocation_stress
supply_demand_index
CoupledMPMProblem
CoupledMPMSolution
```

Type aliases: `StateDependentMPMProblem`, `HybridMPMProblem` (for `CoupledMPMProblem`),
and `StateDependentMPMSolution`, `HybridMPMSolution` (for `CoupledMPMSolution`).

Shared coupled-system types and verbs re-exported from `StructuredPopulationCore`:
`PopulationComponent`, `PopulationSystem`, `Observable`, `get_state`, `set_state!`,
`has_state`, `total_population`, `component_total`, `component_totals`, `by_species`,
`by_type`, `by_patch`, `inject!`, `remove_fraction!`, `allocate`, `supply_demand_index`,
`AbstractDailySubstep`, `apply_substep!`, `StateUpdateSubstep`, `CustomSubstep`,
`StageFlux`, `StageTransfer`, `RuleEffect`, `AbstractTransitionRule`,
`AbstractInteractionRule`, `AbstractScheduledEvent`, `apply_rule`, `apply_event!`,
`TransferRule`, `ReproductionRule`, `MortalityRule`, `CustomRule`, `PulseRelease`,
`SingleDayRelease`, `SprayEvent`, `CustomEvent`.

# Types

Core types for representing stage classes, matrix projection models, density-dependent
vital-rate responses, historical conditionals, and transition supplements.

## Stage Classification

```@docs
StageClassType
StageClass
```

Enum values of `StageClassType`: `ActiveStage`, `PropaguleStage`, `DormantStage`.

## Model Types

```@docs
MatrixProjectionModel
PeriodicMPM
AbstractMPMStructure
LeslieMPM
LefkovitchMPM
```

Shared projection traits and solution supertypes re-exported from
`StructuredPopulationCore`: `AbstractProjectionStructure`, `AbstractDensityDependence`,
`DensityIndependent`, `DensityDependent`, `AbstractStochasticity`, `Deterministic`,
`StochasticKernelResampled`, `StochasticParameterResampled`, `Demographic`,
`DirectIteration`, `EigenAnalysis`, `AbstractProjectionSolution`, and `n_stages`.

## Density-Dependent Vital-Rate Responses

```@docs
AbstractDensityResponse
RickerDensity
BevertonHoltDensity
UsherDensity
LogisticDensity
ThetaLogisticDensity
ConstantDensity
DensityVitalRateSpec
apply_density
```

## Historical Conditionals and Transition Supplements

```@docs
conditional_ahistorical
conditional_difference
history_dependence
TransitionSupplement
supplement
supplement!
```

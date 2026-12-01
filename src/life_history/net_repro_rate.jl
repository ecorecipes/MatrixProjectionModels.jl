"""
Net reproductive rate (R0).

The matrix-level method `net_repro_rate(matU, matR; ...)` is owned and exported
by `StructuredPopulationCore` and re-exported here; model-specific dispatches
for `MatrixProjectionModel` and `LaggedMPM` live in `analysis.jl` and
`time_lag.jl`.
"""

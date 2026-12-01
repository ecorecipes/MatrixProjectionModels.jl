module MatrixProjectionModelsCompadreExt

import MatrixProjectionModels as MPM
using CSV: CSV
using DataFrames: DataFrames
using DataFrames: DataFrame, nrow, ncol, names, eachrow, select, Not, groupby
using Downloads: Downloads
using JLD2: JLD2
using LinearAlgebra: I, det
using RData: RData
using Statistics: mean, std, median
using TOML: TOML

include("CompadreExt/types.jl")
include("CompadreExt/accessors.jl")
include("CompadreExt/stage_queries.jl")
include("CompadreExt/statistics.jl")
include("CompadreExt/build.jl")
include("CompadreExt/flags.jl")
include("CompadreExt/operations.jl")
include("CompadreExt/io.jl")

end # module MatrixProjectionModelsCompadreExt

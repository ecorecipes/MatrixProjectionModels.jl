module MatrixProjectionModelsCompadreExt

import MatrixProjectionModels as MPM
import CSV
import DataFrames
using DataFrames: DataFrame, nrow, ncol, names, eachrow, select, Not, groupby
import Downloads
import JLD2
using LinearAlgebra: I, det
import RData
using Statistics: mean, std, median
import TOML

include("CompadreExt/types.jl")
include("CompadreExt/accessors.jl")
include("CompadreExt/stage_queries.jl")
include("CompadreExt/statistics.jl")
include("CompadreExt/build.jl")
include("CompadreExt/flags.jl")
include("CompadreExt/operations.jl")
include("CompadreExt/io.jl")

end # module MatrixProjectionModelsCompadreExt

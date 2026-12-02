using Aqua
using MatrixProjectionModels
using Test

@testset "Aqua.jl" begin
    Aqua.test_all(MatrixProjectionModels)
end

using JET
using MatrixProjectionModels
using Test

@testset "JET static analysis" begin
    JET.test_package(MatrixProjectionModels; target_modules = (MatrixProjectionModels,), toplevel_logger = nothing)
end

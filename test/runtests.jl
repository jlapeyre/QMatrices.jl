using QMatrices
using Test

# JET is not in the test dependencies. To run it, add JET to the test environment.
# @testset "JET" begin
#     include("jet_test.jl")
# end

include("test_basic.jl")
include("test_gates.jl")
include("aqua_test.jl")

using QMatrices
using Test

# JET static analysis has its own environment. See test/jet/runtests.jl

include("test_basic.jl")
include("test_gates.jl")
include("aqua_test.jl")

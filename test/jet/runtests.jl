# Static analysis of QMatrices with JET.
#
# JET supports only a narrow range of Julia versions, so it is not part of the
# main test suite. It has its own environment, which requires Julia 1.11 or later.
# Run from the package root with
#
#     julia --startup-file=no --project=test/jet -e 'using Pkg; Pkg.instantiate(); include("test/jet/runtests.jl")'

using Test
using JET
using QMatrices

@testset "JET" begin
    JET.test_package(QMatrices; target_modules = (QMatrices,))
end

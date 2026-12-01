# KIM-243 writes R1's tests on the M13 model here. KIM-241 leaves the file, already
# included by runtests.jl, so that issue writes only its own file.

using Test
using InferCell

@testset "M13 route R1 (KIM-243)" begin
    @test isdefined(InferCell, :m13_models)
end

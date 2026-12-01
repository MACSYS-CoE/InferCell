# KIM-242 writes the exact sampler's tests on the M13 model here. KIM-241 leaves
# the file, already included by runtests.jl, so that issue writes only its own file.

using Test
using InferCell

@testset "M13 exact sampler (KIM-242)" begin
    @test isdefined(InferCell, :m13_dataset)
end

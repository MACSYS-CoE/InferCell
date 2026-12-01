# KIM-242: run test/test_m13_exact.jl alone, as a Slurm job through launch.sh, so
# the new tests can be checked without the whole suite.
include(joinpath(@__DIR__, "..", "..", "..", "test", "test_m13_exact.jl"))

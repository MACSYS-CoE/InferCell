# KIM-242: run test/test_m13_exact.jl alone, as a Slurm job through launch.sh, so
# the new tests can be checked without the whole suite. `slow` as the argument
# turns on the slow law test (INFERCELL_SLOW_TESTS), since a job's environment
# need not carry the launching shell's.
!isempty(ARGS) && ARGS[1] == "slow" && (ENV["INFERCELL_SLOW_TESTS"] = "true")
include(joinpath(@__DIR__, "..", "..", "..", "test", "test_m13_exact.jl"))

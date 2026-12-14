# KIM-306: run test/test_csmc_zero_rate.jl alone, as a Slurm job through launch.sh,
# so the new tests can be read at a commit before the fix and at the fix.
include(joinpath(@__DIR__, "..", "..", "..", "test", "test_csmc_zero_rate.jl"))

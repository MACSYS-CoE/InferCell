# KIM-286: seconds per step of geweke_joint.jl's chains on the new test bed.
#
#   julia --project dev/scripts/m13_exact_mix/testbed_time.jl <scale> <windows> <nchains> <L> [seed0]
#
# One short chain per mode first (compilation), then `nchains` chains of `L` steps per
# mode, timed. For the real modes it prints seconds and nothing else: their draws and
# acceptance are dropped unread, because the reading rule is not frozen yet.

include(joinpath(@__DIR__, "testbed_size.jl"))

const TIME_SEED = 286_900_000

function time_main(scale, windows, nchains, L, seed0 = string(TIME_SEED))
    scale = parse(Float64, scale)
    windows, nchains, L, seed0 = parse.(Int, (windows, nchains, L, seed0))
    g = testbed_setup(scale, windows)
    for mode in ("sabotage_tl", "joint_only", "joint_block2")
        t0 = time()
        joint_chain(Xoshiro(seed0), g, 1, mode)
        println(mode, ": first step ", round(time() - t0; digits = 1), " s (with compilation)")
        flush(stdout)
        for i in 1:nchains
            t0 = time()
            joint_chain(Xoshiro(seed0 + i), g, L, mode)
            println(mode, " chain ", i, ": ", round((time() - t0) / L; digits = 1), " s per step")
            flush(stdout)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    time_main(ARGS...)
end

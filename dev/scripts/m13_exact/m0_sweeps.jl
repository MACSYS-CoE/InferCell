# KIM-242 step 0 and item 3: M0's exact sampler, 3 sweeps from a fixed seed.
#
# Runs `_infer_exact` on `m0_dataset(16_200_001)` (50 cells, M0's 600 s) at the
# production settings (PG at N = 20, the default composition and build) from
# `Xoshiro(SEED)`, and serialises the draws. Run it once at main's commit (the
# baseline, before any src edit) and once on the branch, then compare the two
# files with `compare`: the draws must agree bitwise.
#
#   julia --project=<tree> --threads=5 dev/scripts/m13_exact/m0_sweeps.jl run <out.jls>
#   julia --project dev/scripts/m13_exact/m0_sweeps.jl compare <a.jls> <b.jls>
#
# Only `_infer_exact(models, ds; rng, n_sweeps, N)` is called, which main has at
# 3776257, so the same file runs on both trees. About 0.8 CPU-h a sweep.

using InferCell
using Random
using Serialization
using SHA

const REPLICATE = 16_200_001
const SEED = 24_200_000
const SWEEPS = 3

draw_hash(x) = bytes2hex(sha256(reinterpret(UInt8, vec(collect(Float64, x)))))

function run_sweeps(out)
    t0 = time()
    ds = m0_dataset(REPLICATE)
    tds = time() - t0
    t1 = time()
    ch = InferCell._infer_exact(m0_models(), ds; rng = Xoshiro(SEED), n_sweeps = SWEEPS, N = 20)
    tinf = time() - t1
    draws = Array{Float64}(ch.value.data)
    pnames = string.(Base.names(ch))
    serialize(out, (; draws, names = pnames, start = ch.info.start, threads = Threads.nthreads(),
                    seconds = (dataset = tds, infer = tinf)))
    println("threads ", Threads.nthreads(), "  dataset ", round(tds; digits = 1),
            " s  infer (setup, init, $SWEEPS sweeps) ", round(tinf; digits = 1), " s")
    println("names ", join(pnames, " "))
    for i in axes(draws, 1)
        println("sweep ", i, "  ", join(repr.(draws[i, :, 1]), " "))
    end
    println("draws sha256 ", draw_hash(draws))
end

function compare(a, b)
    x, y = deserialize(a), deserialize(b)
    same = x.names == y.names && size(x.draws) == size(y.draws) && x.draws == y.draws &&
           draw_hash(x.draws) == draw_hash(y.draws)
    println("a ", draw_hash(x.draws), "\nb ", draw_hash(y.draws))
    println(same ? "BITWISE EQUAL" : "DIFFERENT")
    same || exit(1)
end

function main(mode, args...)
    mode == "run" ? run_sweeps(args...) : mode == "compare" ? compare(args...) :
        error("mode must be run or compare, not $mode")
end

main(ARGS...)

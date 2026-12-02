# KIM-229: NUTS's tree length on a 21-dimensional standard normal, at fixed step sizes.
#
# With the metric equal to the target's covariance, every direction of a Gaussian target
# is the same unit-frequency oscillator. One leapfrog step of size ε turns it through
# θ = 2 asin(ε/2), so n steps make one full turn at ε = 2 sin(π/n): 0.3902 (n = 16),
# 0.7654 (8) and 1.4142 (4). Arm A's warm-up (job 22026445) spent most of its steps in a
# few depth 7–10 trees at step sizes 0.769–0.815 and 1.425, just above two of these.
# This script asks whether Turing's own NUTS kernel does the same on an exact Gaussian,
# where the dense Laplace metric is exact: it runs NUTS with the identity metric at each
# step size (no adaptation) and reports the mean leapfrog steps per iteration and the
# share of iterations at depth 7 or more.
#
#   julia --project resonance.jl <outdir>     writes <outdir>/resonance.md and .tsv
#
# Seconds on one core; run through Slurm so that its numbers cite a job.

using Printf
using Random
using Statistics: mean
using Turing
using Turing: NUTS
const AHMC = Turing.Inference.AHMC

const D = 21
const NITER = 2000
const EPS = [0.30, 0.35, 0.38, 0.3902, 0.3927, 0.40, 0.45, 0.50, 0.60, 0.6204, 0.70, 0.75, 0.76,
             0.7654, 0.77, 0.78, 0.785, 0.80, 0.82, 0.85, 0.90, 1.00, 1.10, 1.20, 1.30, 1.40,
             1.41, 1.4142, 1.42, 1.425, 1.43, 1.45, 1.50, 1.55, 1.571, 1.60, 1.65]

function run_resonance(out)
    mkpath(out)
    ℓ(x) = -sum(abs2, x) / 2
    ∂ℓ(x) = (ℓ(x), -x)
    h = AHMC.Hamiltonian(AHMC.DiagEuclideanMetric(D), ℓ, ∂ℓ)
    spl = NUTS(0.8)                      # target acceptance is unused: no adaptation here
    rows = NamedTuple[]
    for (j, ε) in enumerate(EPS)
        rng = Xoshiro(229 + j)
        kernel = Turing.Inference.make_ahmc_kernel(spl, ε)
        _, stats = AHMC.sample(rng, h, kernel, randn(rng, D), NITER; progress = false, verbose = false)
        n = [s.n_steps for s in stats]
        d = [s.tree_depth for s in stats]
        push!(rows, (; ε, mean_steps = mean(n), deep = mean(d .>= 7), max_depth = maximum(d),
                     acc = mean(s.acceptance_rate for s in stats)))
    end
    job = get(ENV, "SLURM_JOB_ID", "none")
    io = IOBuffer()
    println(io, "# NUTS on a $(D)-dimensional standard normal, identity metric, fixed step size\n")
    println(io, "Job ", job, ". Turing's NUTS kernel (`make_ahmc_kernel`, max depth 10), ", NITER,
            " iterations per step size, no adaptation, seed 229 + row. A leapfrog step turns ",
            "the oscillator through 2 asin(ε/2), so n steps make one turn at ε = 2 sin(π/n): ",
            join((@sprintf("%.4f (n = %d)", 2sin(π / n), n) for n in (16, 8, 4)), ", "), ".\n")
    println(io, "| step size | mean leapfrog steps | share at depth ≥ 7 | max depth | mean acceptance |")
    println(io, "|---|---|---|---|---|")
    tsv = IOBuffer()
    println(tsv, "eps\tmean_steps\tshare_depth_ge7\tmax_depth\tacceptance")
    for r in rows
        println(io, @sprintf("| %.4f | %.1f | %.3f | %d | %.3f |", r.ε, r.mean_steps, r.deep, r.max_depth, r.acc))
        println(tsv, r.ε, '\t', r.mean_steps, '\t', r.deep, '\t', r.max_depth, '\t', r.acc)
    end
    write(joinpath(out, "resonance.md"), String(take!(io)))
    write(joinpath(out, "resonance.tsv"), String(take!(tsv)))
    print(read(joinpath(out, "resonance.md"), String))
end

run_resonance(ARGS[1])

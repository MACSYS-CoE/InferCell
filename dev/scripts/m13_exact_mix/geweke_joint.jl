# KIM-265 item 1: the Geweke test of the joint move, on KIM-242's scaled-down M13
# (dev/scripts/m13_exact/geweke_lib.jl says how it is scaled, the statistic and the
# frozen rule: every |z| ≤ 3 over 16).
#
#   julia --project dev/scripts/m13_exact_mix/geweke_joint.jl chains <outdir> <first> <count> <L> <mode> [seed0]
#   julia --project dev/scripts/m13_exact_mix/geweke_joint.jl merge <outdir> <mode> [M]
#
# Each step is geweke_lib.jl's: (X, y) redrawn from p(X, y | θ), then one sweep. The
# modes differ only in the sweep:
# - `control`: the sweep with no joint move (main's sweep), the reference.
# - `joint_only`: block 2 skips k_b and k_chg (`block2_skip`), so the joint move is
#   their only update. This is the test of the move.
# - `joint_block2`: block 2 and the joint move both, as in the pilot's sweep, but at
#   this script's scales and proposal count, not the pilot's.
# - `sabotage`: as `joint_only`, but the move's target drops the prior term, a wrong
#   ratio. It must FAIL, or the test cannot see an error of that size in the move.
#
# Chain i is seeded seed0 + i (default GEWEKE_JOINT_SEED), so modes run at one seed0
# share their starts. Each chain file records its seed0; `merge` pools every chain
# file in the outdir, so each run keeps its own outdir.
#
# The move here takes GEWEKE_JOINT_PROPOSALS steps per sweep at GEWEKE_JOINT_SCALES,
# near the prior's scale, so k_chg and k_b both move along a chain. Invariance holds at
# any fixed scale, so this tests the same move the pilot runs at its smaller scales.
#
# History (post-hoc, Tom's call of 2026-12-07): the first run, at seed0 265_400_000
# with the pilot's scales (0.01 on k_chg, 0.1 on k_b), one step per sweep and a
# sabotage at that scale, failed the rule on σ_b in every mode; its 64 start draws
# alone gave σ_b z = 1.53 and −2.99 (dev/scripts/m13_exact_mix/geweke_result.md).

include(joinpath(@__DIR__, "..", "m13_exact", "geweke_lib.jl"))
using Serialization

const GEWEKE_JOINT_SEED = 265_500_000
const GEWEKE_JOINT_MODES = ("control", "joint_only", "joint_block2", "sabotage")
"Steps of the joint move per sweep in this test."
const GEWEKE_JOINT_PROPOSALS = 3
"The joint move's scales on ln θ in this test, near the prior's scale."
const GEWEKE_JOINT_SCALES = Dict(:k_chg => 0.5, :k_b => 0.5)

# The joint move's target without its prior: a deliberately wrong ratio.
function _sabotaged_target(g, mv, x, logpaths, latents, σ)
    μ, s = params(g.cme_priors[mv.k])
    return joint_log_target(g, mv, x, logpaths, latents, σ) - logpdf(Normal(μ, s), x)
end

# One sweep in `mode`; returns each joint target's accepted steps.
function joint_sweep!(s, g, mode)
    targets = [:k_b, :k_chg]
    kw = (; threads = false, joint_proposals = GEWEKE_JOINT_PROPOSALS,
          joint_scales = GEWEKE_JOINT_SCALES)
    if mode == "control"
        gibbs_sweep!(s, g; threads = false, joint = false)
        return (; k_b = 0, k_chg = 0)
    elseif mode == "joint_only"
        gibbs_sweep!(s, g; block2_skip = targets, kw...)
        return s.trace[end].joint
    elseif mode == "joint_block2"
        gibbs_sweep!(s, g; kw...)
        return s.trace[end].joint
    elseif mode == "sabotage"
        gibbs_sweep!(s, g; threads = false, block2_skip = targets, joint = false)
        return (; (mv.name => joint_rate_move!(s, g, mv; threads = false,
                                               proposals = GEWEKE_JOINT_PROPOSALS,
                                               target = _sabotaged_target)
                   for mv in joint_moves(g; scales = GEWEKE_JOINT_SCALES))...)
    end
    error("mode must be one of $GEWEKE_JOINT_MODES, not $mode")
end

"""
    joint_chain(rng, g, L, mode) -> (draws, accepted)

geweke_lib.jl's `geweke_chain` with the sweep of `mode`. `accepted` counts each
joint target's accepted steps over the chain.
"""
function joint_chain(rng::AbstractRNG, g::GibbsSetup, L::Integer, mode)
    cme, u, σ = geweke_prior(rng, g)
    draws = zeros(L + 1, length(geweke_names(g)))
    draws[1, :] = geweke_theta(cme, u, σ)
    accepted = Dict(:k_b => 0, :k_chg => 0)
    for l in 1:L
        gl, paths, latents, bases = geweke_data(rng, g, cme, u, σ)
        s = GibbsState(copy(cme), copy(u), σ, paths, latents, bases, 0,
                       Xoshiro(rand(rng, UInt64)), NamedTuple[])
        acc = joint_sweep!(s, gl, mode)
        for (k, v) in pairs(acc)
            accepted[k] += v
        end
        cme, u, σ = s.cme, s.u, s.σ
        draws[l + 1, :] = geweke_theta(cme, u, σ)
    end
    return draws, accepted
end

function run_chains(outdir, first, count, L, mode, seed0 = string(GEWEKE_JOINT_SEED))
    mode in GEWEKE_JOINT_MODES || error("mode must be one of $GEWEKE_JOINT_MODES, not $mode")
    first, count, L, seed0 = parse.(Int, (first, count, L, seed0))
    mkpath(outdir)
    g = geweke_setup()
    for i in first:(first + count - 1)
        t = time()
        draws, accepted = joint_chain(Xoshiro(seed0 + i), g, L, mode)
        secs = time() - t
        serialize(joinpath(outdir, "chain_$(lpad(i, 4, '0')).jls"),
                  (; i, L, mode, seed0, draws, accepted, seconds = secs, names = geweke_names(g),
                   proposals = GEWEKE_JOINT_PROPOSALS, scales = GEWEKE_JOINT_SCALES))
        println("chain $i ($mode): $L steps in ", round(secs; digits = 1), " s; accepted ",
                accepted)
        flush(stdout)
    end
end

function merge_chains(outdir, mode, M = "200000")
    M = parse(Int, M)
    files = filter(f -> startswith(basename(f), "chain_") && endswith(f, ".jls"),
                   readdir(outdir; join = true))
    xs = deserialize.(files)
    all(x -> x.mode == mode, xs) || error("the outdir holds chains of another mode")
    g = geweke_setup()
    names = geweke_names(g)
    all(x -> x.names == names, xs) || error("the chains' parameter names differ from the setup's")
    seed0 = only(unique(get(x, :seed0, 265_400_000) for x in xs))
    rng = Xoshiro(seed0 - 1)
    prior = reduce(vcat, (permutedims(geweke_theta(geweke_prior(rng, g)...)) for _ in 1:M))
    chains = [x.draws[2:end, :] for x in xs]
    z = geweke_z(chains, prior)
    steps = sum(x.L for x in xs)
    println("Geweke of the joint move ($mode), scaled-down M13: R = $(length(xs)) chains of ",
            "L = $(first(xs).L) steps, M = $M prior draws, chain i seeded $seed0 + i")
    # Same statistic on the start rows alone: the start draws' own share of any z.
    z0 = geweke_z(Matrix{Float64}[x.draws[1:1, :] for x in xs], prior)
    println("z of the start rows alone, max |z| = ", round(maximum(abs, z0); digits = 2))
    println("| parameter | z (mean of ln θ) | z (mean of (ln θ)²) | start z (1st, 2nd) | SC mean | MC mean | corr(start, last) |")
    println("|---|---|---|---|---|---|---|")
    for j in eachindex(names)
        sc = mean(mean(c[:, j]) for c in chains)
        r = cor([x.draws[1, j] for x in xs], [x.draws[end, j] for x in xs])
        println("| ", names[j], " | ", round(z[j, 1]; digits = 2), " | ", round(z[j, 2]; digits = 2),
                " | ", round(z0[j, 1]; digits = 2), ", ", round(z0[j, 2]; digits = 2),
                " | ", round(sc; digits = 4), " | ", round(mean(prior[:, j]); digits = 4), " | ",
                round(r; digits = 3), " |")
    end
    for k in (:k_b, :k_chg)
        a = sum(x.accepted[k] for x in xs)
        n = sum(x.L * get(x, :proposals, 1) for x in xs)
        mode == "control" || println("joint move acceptance, $k: $a / $n (", round(a / n; digits = 3), ")")
    end
    println("max |z| = ", round(maximum(abs, z); digits = 2), " over ", length(z), " tests")
    println("seconds per step: ", round(sum(x.seconds for x in xs) / steps; digits = 1))
    println("VERDICT (frozen rule, every |z| ≤ $GEWEKE_ZMAX over $GEWEKE_NTESTS): ",
            geweke_pass(z) ? "PASS" : "FAIL")
end

function main(mode, args...)
    mode == "chains" ? run_chains(args...) : mode == "merge" ? merge_chains(args...) :
        error("mode must be chains or merge, not $mode")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS...)
end

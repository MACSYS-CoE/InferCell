# KIM-265 item 1: the Geweke test of the joint move, on KIM-242's scaled-down M13
# (dev/scripts/m13_exact/geweke_lib.jl says how it is scaled, the statistic and the
# frozen rule: every |z| ≤ 3 over 16).
#
#   julia --project dev/scripts/m13_exact_mix/geweke_joint.jl chains <outdir> <first> <count> <L> <mode>
#   julia --project dev/scripts/m13_exact_mix/geweke_joint.jl merge <outdir> <mode> [M]
#
# Each step is geweke_lib.jl's: (X, y) redrawn from p(X, y | θ), then one sweep. The
# modes differ only in the sweep:
# - `joint_only`: block 2 skips k_b and k_chg (`block2_skip`), so the joint move is
#   their only update. This is the test of the move.
# - `joint_block2`: the sweep as the pilot runs it, block 2 and the joint move both.
# - `sabotage`: as `joint_only`, but the move's target drops the prior term, a wrong
#   ratio. It must FAIL, or the test cannot see an error of that size in the move.
#
# Each mode keeps its own outdir, since `merge` pools every chain file it finds.
# Chain i is seeded GEWEKE_JOINT_SEED + i in every mode, so the modes share their
# starts.

include(joinpath(@__DIR__, "..", "m13_exact", "geweke_lib.jl"))
using Serialization

const GEWEKE_JOINT_SEED = 265_400_000
const GEWEKE_JOINT_MODES = ("joint_only", "joint_block2", "sabotage")
"Steps of the joint move per sweep in this test."
const GEWEKE_JOINT_PROPOSALS = 1

# The joint move's target without its prior: a deliberately wrong ratio.
function _sabotaged_target(g, mv, x, logpaths, latents, σ)
    μ, s = params(g.cme_priors[mv.k])
    return joint_log_target(g, mv, x, logpaths, latents, σ) - logpdf(Normal(μ, s), x)
end

# One sweep in `mode`; returns each joint target's accepted steps.
function joint_sweep!(s, g, mode)
    targets = [:k_b, :k_chg]
    if mode == "joint_only"
        gibbs_sweep!(s, g; threads = false, block2_skip = targets,
                     joint_proposals = GEWEKE_JOINT_PROPOSALS)
        return s.trace[end].joint
    elseif mode == "joint_block2"
        gibbs_sweep!(s, g; threads = false, joint_proposals = GEWEKE_JOINT_PROPOSALS)
        return s.trace[end].joint
    elseif mode == "sabotage"
        gibbs_sweep!(s, g; threads = false, block2_skip = targets, joint = false)
        return (; (mv.name => joint_rate_move!(s, g, mv; threads = false,
                                               proposals = GEWEKE_JOINT_PROPOSALS,
                                               target = _sabotaged_target)
                   for mv in joint_moves(g))...)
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

function run_chains(outdir, first, count, L, mode)
    mode in GEWEKE_JOINT_MODES || error("mode must be one of $GEWEKE_JOINT_MODES, not $mode")
    first, count, L = parse.(Int, (first, count, L))
    mkpath(outdir)
    g = geweke_setup()
    for i in first:(first + count - 1)
        t = time()
        draws, accepted = joint_chain(Xoshiro(GEWEKE_JOINT_SEED + i), g, L, mode)
        secs = time() - t
        serialize(joinpath(outdir, "chain_$(lpad(i, 4, '0')).jls"),
                  (; i, L, mode, draws, accepted, seconds = secs, names = geweke_names(g)))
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
    rng = Xoshiro(GEWEKE_JOINT_SEED - 1)
    prior = reduce(vcat, (permutedims(geweke_theta(geweke_prior(rng, g)...)) for _ in 1:M))
    chains = [x.draws[2:end, :] for x in xs]
    z = geweke_z(chains, prior)
    steps = sum(x.L for x in xs)
    println("Geweke of the joint move ($mode), scaled-down M13: R = $(length(xs)) chains of ",
            "L = $(first(xs).L) steps, M = $M prior draws")
    println("| parameter | z (mean of ln θ) | z (mean of (ln θ)²) | SC mean | MC mean | corr(start, last) |")
    println("|---|---|---|---|---|---|")
    for j in eachindex(names)
        sc = mean(mean(c[:, j]) for c in chains)
        r = cor([x.draws[1, j] for x in xs], [x.draws[end, j] for x in xs])
        println("| ", names[j], " | ", round(z[j, 1]; digits = 2), " | ", round(z[j, 2]; digits = 2),
                " | ", round(sc; digits = 4), " | ", round(mean(prior[:, j]); digits = 4), " | ",
                round(r; digits = 3), " |")
    end
    for k in (:k_b, :k_chg)
        a = sum(x.accepted[k] for x in xs)
        println("joint move acceptance, $k: $a / $(steps * GEWEKE_JOINT_PROPOSALS) (",
                round(a / (steps * GEWEKE_JOINT_PROPOSALS); digits = 3), ")")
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

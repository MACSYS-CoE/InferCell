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
# - `sabotage_tl` (KIM-268): as `joint_only`, but k_chg's move, which re-times charging
#   and translation, scores its paths with KIM-265's narrow target. That target counts
#   translation's density in time, as if translation were centred, though it is
#   re-timed from clocks. This is the error a wider S invites, and it must FAIL.
#   On this scaled-down M13 it moves few proposals and passed (KIM-268, z 2.79).
# - `sabotage_tl2` (KIM-268, Tom's call of 2026-12-09): as `joint_only`, but k_chg's
#   target adds one part of translation's re-timed density, SABOTAGE_TL2_PART:
#   `:loglam` adds Σ log λ over translation's firings, `:exposure` subtracts its
#   exposure ∫ λ dt. Either alone is a wrong ratio on most proposals; it must FAIL.
#
# Chain i is seeded seed0 + i (default GEWEKE_JOINT_SEED), so modes run at one seed0
# share their starts. Each chain file records its seed0; `merge` pools every chain
# file in the outdir, so each run keeps its own outdir.
#
# `run_chains` and `merge_chains` take another test bed by keyword (KIM-286,
# testbed_run.jl): `setup` builds it and `bed` names it. Each chain file records its
# bed, and a merge on another bed's prior is refused. A file without one is KIM-268's
# or earlier, on this scaled-down M13.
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
const GEWEKE_JOINT_MODES = ("control", "joint_only", "joint_block2", "sabotage", "sabotage_tl",
                             "sabotage_tl2")
"The part of translation's density `sabotage_tl2` adds to k_chg's target: `:loglam` or `:exposure`."
const SABOTAGE_TL2_PART = :loglam
"Steps of the joint move per sweep in this test."
const GEWEKE_JOINT_PROPOSALS = 3
"The joint move's scales on ln θ in this test, near the prior's scale."
const GEWEKE_JOINT_SCALES = Dict(:k_chg => 0.5, :k_b => 0.5)
"The name of geweke_lib.jl's test bed."
const GEWEKE_BED = "scaled-down M13"

# The joint move's target without its prior: a deliberately wrong ratio.
function _sabotaged_target(g, mv, x, logpaths, latents, σ)
    μ, s = params(g.cme_priors[mv.k])
    return joint_log_target(g, mv, x, logpaths, latents, σ) - logpdf(Normal(μ, s), x)
end

# KIM-268's sabotage: `joint_rate_move!` for target `mv`, but with every path's
# log-density taken over all reactions except `narrow` (KIM-265's S, the charging
# reaction alone), not over all except `mv.channels`. Translation is re-timed from its
# clocks, yet its density in time is counted as if it were centred: a wrong ratio.
function _sabotage_tl_move!(s, g, mv, narrow; proposals)
    C = length(s.paths)
    T = size(g.bulk, 2)
    labels = first(s.bases).events.labels
    interval = first(s.bases).interval
    seeds = [rand(s.rng, UInt64) for _ in 1:C]
    ext = [InferCell._nc_extract(s.bases[c], join_path(s.paths[c], labels), mv.channels, T,
                                 g.window, g.rows, Xoshiro(seeds[c])) for c in 1:C]
    narrowlp(bases, ps) = [InferCell._nc_extract(bases[c], ps[c], narrow, T, g.window, g.rows,
                                                 Xoshiro(0))[4] for c in 1:C]
    x = log(s.cme[mv.k])
    current = joint_log_target(g, mv, x, narrowlp(s.bases, [join_path(p, labels) for p in s.paths]),
                               [e[5] for e in ext], s.σ)
    accepted = 0
    for _ in 1:proposals
        x1 = x + mv.w * randn(s.rng)
        logu = log(rand(s.rng))
        cme1 = copy(s.cme)
        cme1[mv.k] = exp(x1)
        bases1 = InferCell._gibbs_bases(g, cme1, s.u; threads = false)
        rt = [InferCell._nc_retime(bases1[c], ext[c][2], ext[c][3], mv.channels, ext[c][1], T,
                                   g.window, g.rows) for c in 1:C]
        any(r -> !isfinite(r[3]), rt) && continue
        paths1 = [JumpPath(r[1], r[2], labels) for r in rt]
        proposed = joint_log_target(g, mv, x1, narrowlp(bases1, paths1), [r[4] for r in rt], s.σ)
        if logu < proposed - current
            x, current = x1, proposed
            s.cme = cme1
            s.bases = bases1
            s.paths = [window_events(p, T; window = g.window * interval) for p in paths1]
            s.latents = [r[4] for r in rt]
            accepted += 1
        end
    end
    return accepted
end

# Σ log λ at the firings of reactions `tl`, and their exposure ∫ λ dt, over a replay
# of `path` from `base` for `nsteps` handshake intervals (as `_nc_extract` replays).
function _tl_parts(base, path, tl::Vector{Int}, nsteps::Int)
    d = InferCell.restore(base)
    rates, affects = d.events.rates, d.events.affects
    intl = falses(length(rates))
    intl[tl] .= true
    ls, ex = 0.0, 0.0
    pt, pk = path.times, path.reactions
    nxt = searchsortedfirst(pt, d.jump.t)
    accrue(t0, t1) = (u = d.jump.u; p = d.jump.p;
                      sum(rates[j](u, p, t0) for j in tl) * (t1 - t0))
    for _ in 1:nsteps
        _, drained, clipped = InferCell._exchange!(d)
        target = d.jump.t + d.interval
        t = d.jump.t
        while nxt <= length(pt) && pt[nxt] < target
            τ, r = pt[nxt], pk[nxt]
            τ > t && (ex += accrue(t, τ))
            if intl[r]
                λ = rates[r](d.jump.u, d.jump.p, τ)
                ls += λ > 0 ? log(λ) : -Inf
            end
            affects[r](d.jump)
            t = τ
            nxt += 1
        end
        target > t && (ex += accrue(t, target))
        d.jump.tprev = d.jump.t
        d.jump.t = target
        InferCell._close_handshake!(d, drained, clipped)
    end
    return ls, ex
end

# sabotage_tl2's extra term over the cells: + Σ log λ, or − exposure, of reactions tl.
function _tl2_extra(part, bases, paths, tl, nsteps)
    tot = 0.0
    for c in eachindex(paths)
        ls, ex = _tl_parts(bases[c], paths[c], tl, nsteps)
        tot += part === :loglam ? ls : part === :exposure ? -ex : error("part is $part")
    end
    return tot
end

# KIM-268's second translation sabotage: `joint_rate_move!` for k_chg, unthreaded,
# with SABOTAGE_TL2_PART's term (`_tl2_extra`) added to the correct target at the
# current and the proposed paths. `tl` is translation: S less the charging reaction.
function _sabotage_tl2_move!(s, g, mv, tl, part; proposals)
    C = length(s.paths)
    T = size(g.bulk, 2)
    nsteps = T * g.window
    labels = first(s.bases).events.labels
    interval = first(s.bases).interval
    seeds = [rand(s.rng, UInt64) for _ in 1:C]
    cur_paths = [join_path(p, labels) for p in s.paths]
    ext = [InferCell._nc_extract(s.bases[c], cur_paths[c], mv.channels, T, g.window, g.rows,
                                 Xoshiro(seeds[c])) for c in 1:C]
    x = log(s.cme[mv.k])
    current = joint_log_target(g, mv, x, [e[4] for e in ext], [e[5] for e in ext], s.σ) +
              _tl2_extra(part, s.bases, cur_paths, tl, nsteps)
    accepted = 0
    for _ in 1:proposals
        x1 = x + mv.w * randn(s.rng)
        logu = log(rand(s.rng))
        cme1 = copy(s.cme)
        cme1[mv.k] = exp(x1)
        bases1 = InferCell._gibbs_bases(g, cme1, s.u; threads = false)
        rt = [InferCell._nc_retime(bases1[c], ext[c][2], ext[c][3], mv.channels, ext[c][1], T,
                                   g.window, g.rows) for c in 1:C]
        any(r -> !isfinite(r[3]), rt) && continue
        paths1 = [JumpPath(r[1], r[2], labels) for r in rt]
        proposed = joint_log_target(g, mv, x1, [r[3] for r in rt], [r[4] for r in rt], s.σ) +
                   _tl2_extra(part, bases1, paths1, tl, nsteps)
        if logu < proposed - current
            x, current = x1, proposed
            s.cme = cme1
            s.bases = bases1
            s.paths = [window_events(p, T; window = g.window * interval) for p in paths1]
            s.latents = [r[4] for r in rt]
            accepted += 1
        end
    end
    return accepted
end

# Translation's reactions in k_chg's S: S less block 2's k_chg reactions (charging).
function _tl_channels(g, mv, labels)
    setdiff(mv.channels, InferCell.block2_reactions(g.models, labels, g.tmap, :k_chg))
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
    elseif mode == "sabotage_tl"
        gibbs_sweep!(s, g; threads = false, block2_skip = targets, joint = false)
        labels = first(s.bases).events.labels
        acc = Dict{Symbol, Int}()
        for mv in joint_moves(g; scales = GEWEKE_JOINT_SCALES)
            acc[mv.name] = mv.name === :k_chg ?
                _sabotage_tl_move!(s, g, mv,
                                   InferCell.block2_reactions(g.models, labels, g.tmap, :k_chg);
                                   proposals = GEWEKE_JOINT_PROPOSALS) :
                joint_rate_move!(s, g, mv; threads = false, proposals = GEWEKE_JOINT_PROPOSALS)
        end
        return (; k_chg = acc[:k_chg], k_b = acc[:k_b])
    elseif mode == "sabotage_tl2"
        gibbs_sweep!(s, g; threads = false, block2_skip = targets, joint = false)
        labels = first(s.bases).events.labels
        acc = Dict{Symbol, Int}()
        for mv in joint_moves(g; scales = GEWEKE_JOINT_SCALES)
            acc[mv.name] = mv.name === :k_chg ?
                _sabotage_tl2_move!(s, g, mv, _tl_channels(g, mv, labels), SABOTAGE_TL2_PART;
                                    proposals = GEWEKE_JOINT_PROPOSALS) :
                joint_rate_move!(s, g, mv; threads = false, proposals = GEWEKE_JOINT_PROPOSALS)
        end
        return (; k_chg = acc[:k_chg], k_b = acc[:k_b])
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

function run_chains(outdir, first, count, L, mode, seed0 = string(GEWEKE_JOINT_SEED);
                    setup = geweke_setup, bed = GEWEKE_BED)
    mode in GEWEKE_JOINT_MODES || error("mode must be one of $GEWEKE_JOINT_MODES, not $mode")
    first, count, L, seed0 = parse.(Int, (first, count, L, seed0))
    mkpath(outdir)
    g = setup()
    for i in first:(first + count - 1)
        t = time()
        draws, accepted = joint_chain(Xoshiro(seed0 + i), g, L, mode)
        secs = time() - t
        serialize(joinpath(outdir, "chain_$(lpad(i, 4, '0')).jls"),
                  (; i, L, mode, seed0, bed, draws, accepted, seconds = secs, names = geweke_names(g),
                   proposals = GEWEKE_JOINT_PROPOSALS, scales = GEWEKE_JOINT_SCALES,
                   tl2_part = mode == "sabotage_tl2" ? SABOTAGE_TL2_PART : nothing))
        println("chain $i ($mode): $L steps in ", round(secs; digits = 1), " s; accepted ",
                accepted)
        flush(stdout)
    end
end

function merge_chains(outdir, mode, M = "200000"; setup = geweke_setup, bed = GEWEKE_BED)
    M = parse(Int, M)
    files = filter(f -> startswith(basename(f), "chain_") && endswith(f, ".jls"),
                   readdir(outdir; join = true))
    xs = deserialize.(files)
    all(x -> x.mode == mode, xs) || error("the outdir holds chains of another mode")
    all(x -> get(x, :bed, GEWEKE_BED) == bed, xs) || error("the outdir holds chains of another test bed")
    g = setup()
    names = geweke_names(g)
    all(x -> x.names == names, xs) || error("the chains' parameter names differ from the setup's")
    seed0 = only(unique(get(x, :seed0, 265_400_000) for x in xs))
    rng = Xoshiro(seed0 - 1)
    prior = reduce(vcat, (permutedims(geweke_theta(geweke_prior(rng, g)...)) for _ in 1:M))
    chains = [x.draws[2:end, :] for x in xs]
    z = geweke_z(chains, prior)
    steps = sum(x.L for x in xs)
    println("Geweke of the joint move ($mode), $bed: R = $(length(xs)) chains of ",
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
    return z
end

function main(mode, args...)
    mode == "chains" ? run_chains(args...) : mode == "merge" ? merge_chains(args...) :
        error("mode must be chains or merge, not $mode")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS...)
end

# KIM-268: how much do `sabotage_tl` and `sabotage_tl2` change k_chg's joint move? On
# the scaled-down M13 of the Geweke test (geweke_joint.jl), at its scale (w = 0.5).
#
#   julia --project dev/scripts/m13_exact_mix/sabotage_tl_size.jl <out.md> [nstates] [nprop] [seed0]
#
# For each of `nstates` Geweke states (θ from the prior, then (X, y) from p(X, y | θ),
# as one Geweke step starts; state i seeded seed0 + i) it draws k_chg's clocks once
# and scores `nprop` proposals x1 = x + w ε from the same x, none accepted. Each is
# scored by each target:
# - correct: joint_log_target with the path log-density over the centred reactions,
#   as joint_rate_move! does;
# - tl: the same, but with the path log-density over every reaction except KIM-265's
#   narrow S (charging alone), as geweke_joint.jl's `_sabotage_tl_move!`;
# - tl2_loglam and tl2_exposure: the correct target plus translation's Σ log λ, or
#   minus its exposure, as `_sabotage_tl2_move!` with either SABOTAGE_TL2_PART.
# Δ = log α_correct − log α_sabotage, per proposal.
#
# The predicted shift of the stationary mean of x = ln k_chg is −2 γ̂ s², with s the
# prior SD and γ̂ = E[δ (α_c − α_s)] / E[δ² α_c] (α = min(1, exp log α), δ = x1 − x):
# the sabotage's drift per proposal over the correct move's mixing. The factor 2 is
# the first-order (small-error) result: the correct chain's restoring drift on x is
# E[δ² α_c] / (2 s²) per unit x, and the sabotage's drift balances it. A tilt
# exp(−γ x) in a 1-D Gaussian gives γ̂/γ = 0.500. KIM-268's first runs (jobs
# 22520413, 22526859) left the 2 out; corrected 2026-12-10 (Decision log,
# "Correction: KIM-268's sabotage-size estimate was low by 2×"). It is also given
# without the 5% of proposals with the largest |Δ|, and with a 5–95% bootstrap over
# the states.

include(joinpath(@__DIR__, "geweke_joint.jl"))
using Printf

const SIZE_SEED = 268_600_000
const W = 0.5   # GEWEKE_JOINT_SCALES[:k_chg]
const VARIANTS = (:tl, :tl2_loglam, :tl2_exposure)

# A Geweke state (θ from the prior, then (X, y) from p(X, y | θ)) and k_chg's move on it.
function geweke_state(rng, g)
    cme, u, σ = geweke_prior(rng, g)
    gl, paths, latents, bases = geweke_data(rng, g, cme, u, σ)
    s = GibbsState(copy(cme), copy(u), σ, paths, latents, bases, 0,
                   Xoshiro(rand(rng, UInt64)), NamedTuple[])
    mv = only(m for m in joint_moves(gl; scales = Dict(:k_chg => W, :k_b => W)) if m.name === :k_chg)
    return gl, s, mv
end

function score_state(rng, g)
    gl, s, mv = geweke_state(rng, g)
    C = length(s.paths)
    T = size(gl.bulk, 2)
    nsteps = T * gl.window
    labels = first(s.bases).events.labels
    narrow = InferCell.block2_reactions(gl.models, labels, gl.tmap, :k_chg)
    tl = _tl_channels(gl, mv, labels)
    cur = [join_path(p, labels) for p in s.paths]
    ext = [InferCell._nc_extract(s.bases[c], cur[c], mv.channels, T, gl.window, gl.rows,
                                 Xoshiro(rand(rng, UInt64))) for c in 1:C]
    narrowlp(bs, ps) = [InferCell._nc_extract(bs[c], ps[c], narrow, T, gl.window, gl.rows,
                                              Xoshiro(0))[4] for c in 1:C]
    parts(bs, ps) = reduce((a, b) -> a .+ b, (_tl_parts(bs[c], ps[c], tl, nsteps) for c in 1:C))
    x = log(s.cme[mv.k])
    lat0 = [e[5] for e in ext]
    cur_c = joint_log_target(gl, mv, x, [e[4] for e in ext], lat0, s.σ)
    cur_s = joint_log_target(gl, mv, x, narrowlp(s.bases, cur), lat0, s.σ)
    return (; gl, s, mv, ext, narrowlp, parts, labels, T, C, x, cur_c, cur_s,
            parts0 = parts(s.bases, cur))
end

function score_proposal(rng, st)
    (; gl, s, mv, ext, narrowlp, parts, labels, T, C, x, cur_c, cur_s, parts0) = st
    x1 = x + mv.w * randn(rng)
    cme1 = copy(s.cme)
    cme1[mv.k] = exp(x1)
    bases1 = InferCell._gibbs_bases(gl, cme1, s.u; threads = false)
    rt = [InferCell._nc_retime(bases1[c], ext[c][2], ext[c][3], mv.channels, ext[c][1], T,
                               gl.window, gl.rows) for c in 1:C]
    any(r -> !isfinite(r[3]), rt) && return (; δ = x1 - x, ac = -Inf, finite = false,
                                             as = Dict(v => -Inf for v in VARIANTS))
    paths1 = [JumpPath(r[1], r[2], labels) for r in rt]
    lat1 = [r[4] for r in rt]
    ac = joint_log_target(gl, mv, x1, [r[3] for r in rt], lat1, s.σ) - cur_c
    ls1, ex1 = parts(bases1, paths1)
    as = Dict(:tl => joint_log_target(gl, mv, x1, narrowlp(bases1, paths1), lat1, s.σ) - cur_s,
              :tl2_loglam => ac + (ls1 - parts0[1]),
              :tl2_exposure => ac - (ex1 - parts0[2]))
    return (; δ = x1 - x, ac, as, finite = true)
end

_acc(v) = min(1.0, exp(v))
function _shift(rs, v, s)
    d = sum(r.δ * (_acc(r.ac) - _acc(r.as[v])) for r in rs) / length(rs)
    m = sum(r.δ^2 * _acc(r.ac) for r in rs) / length(rs)
    return -2 * (d / m) * s^2
end

function main(out, nstates = "32", nprop = "4", seed0 = string(SIZE_SEED))
    nstates, nprop, seed0 = parse.(Int, (nstates, nprop, seed0))
    g = geweke_setup()
    rows = NamedTuple[]
    prior_sd = 0.0
    t0 = time()
    for i in 1:nstates
        rng = Xoshiro(seed0 + i)
        st = score_state(rng, g)
        prior_sd = params(st.gl.cme_priors[st.mv.k])[2]
        for j in 1:nprop
            r = score_proposal(rng, st)
            push!(rows, (; i, j, x = st.x, r...))
            @printf("state %d (ln k_chg %.3f) proposal %d: δ %+.4f, log α correct %.4f; Δ tl %+.4f, tl2_loglam %+.4f, tl2_exposure %+.4f; %.0f s\n",
                    i, st.x, j, r.δ, r.ac, (r.ac - r.as[v] for v in VARIANTS)..., time() - t0)
            flush(stdout)
        end
    end
    fin = filter(r -> r.finite, rows)
    io = open(out, "w")
    say(xs...) = (println(io, xs...); println(xs...))
    say("# sabotage_tl and sabotage_tl2: their size on the scaled-down M13 (KIM-268)\n")
    say("Commit ", strip(read(`git rev-parse --short HEAD`, String)), ", job ",
        get(ENV, "SLURM_JOB_ID", "none"), ". ", nstates, " Geweke states (seed ", seed0,
        " + i) × ", nprop, " proposals at w = ", W, "; ", length(fin), " of ", length(rows),
        " proposals have finite targets. Prior SD of ln k_chg ", @sprintf("%.3f", prior_sd),
        @sprintf("; %.0f s.", time() - t0), "\n")
    say("Δ = log α_correct − log α_sabotage, in nats. Shift: the predicted shift of the mean of ln k_chg, ",
        "−2 γ̂ s² (header); 'trimmed' leaves out the 5% of proposals with the largest |Δ|; z at R = 64 is |shift| / 0.036.\n")
    say("| variant | mean | SD | 5% | 25% | 50% | 75% | 95% | P(|Δ|>0.1) | P(|Δ|>1) | acc. sabotage (correct) | shift | trimmed | bootstrap 5–95% | z at R = 64 |")
    say("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    states = [filter(r -> r.i == i, fin) for i in 1:nstates]
    for v in VARIANTS
        Δ = [r.ac - r.as[v] for r in fin]
        sh = _shift(fin, v, prior_sd)
        keep = sortperm(abs.(Δ))[1:(length(Δ) - ceil(Int, 0.05 * length(Δ)))]
        tr = _shift(fin[keep], v, prior_sd)
        brng = Xoshiro(seed0)
        bs = sort([_shift(reduce(vcat, rand(brng, states, nstates)), v, prior_sd) for _ in 1:2000])
        say(@sprintf("| %s | %.3f | %.3f | %.3f | %.3f | %.3f | %.3f | %.3f | %.2f | %.2f | %.3f (%.3f) | %+.3f | %+.3f | %+.3f to %+.3f | %.1f |",
                     v, mean(Δ), std(Δ), quantile(Δ, 0.05), quantile(Δ, 0.25), quantile(Δ, 0.5),
                     quantile(Δ, 0.75), quantile(Δ, 0.95), mean(abs.(Δ) .> 0.1), mean(abs.(Δ) .> 1),
                     mean(_acc(r.as[v]) for r in fin), mean(_acc(r.ac) for r in fin), sh, tr,
                     bs[100], bs[1900], abs(sh) / 0.036))
    end
    close(io)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS...)
end

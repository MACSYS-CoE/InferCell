# KIM-268: how much does `sabotage_tl` change k_chg's joint move? On the scaled-down
# M13 of the Geweke test (geweke_joint.jl), at its scale (w = 0.5).
#
#   julia --project dev/scripts/m13_exact_mix/sabotage_tl_size.jl <out.md> [nstates] [nprop] [seed0]
#
# For each of `nstates` Geweke states (θ from the prior, then (X, y) from p(X, y | θ),
# as one Geweke step starts; state i seeded seed0 + i) it draws k_chg's clocks once
# and scores `nprop` proposals x1 = x + w ε from the same x, none accepted. Each is
# scored by both targets:
# - correct: joint_log_target with the path log-density over the centred reactions,
#   as joint_rate_move! does;
# - sabotage_tl: the same, but with the path log-density over every reaction except
#   KIM-265's narrow S (charging alone), as geweke_joint.jl's `_sabotage_tl_move!`.
# Δ = log α_correct − log α_sabotage_tl = L_tl(x1) − L_tl(x), where L_tl is the
# translation reactions' own path log-density, summed over the cells.
#
# If Δ ≈ γ δ (δ = x1 − x), the sabotaged target is the correct one tilted by
# exp(−γ x), and a Gibbs sampler whose θ-update targets the tilted posterior has its
# stationary mean of x shifted by about −γ s², where s is the prior SD of ln k_chg
# (exactly so in a linear-Gaussian model). The report gives that prediction beside the
# shift the Geweke run saw.

include(joinpath(@__DIR__, "..", "m13_exact", "geweke_lib.jl"))
using Printf

const SIZE_SEED = 268_600_000
const W = 0.5   # GEWEKE_JOINT_SCALES[:k_chg]

function score_state(rng, g)
    cme, u, σ = geweke_prior(rng, g)
    gl, paths, latents, bases = geweke_data(rng, g, cme, u, σ)
    s = GibbsState(copy(cme), copy(u), σ, paths, latents, bases, 0,
                   Xoshiro(rand(rng, UInt64)), NamedTuple[])
    mv = only(m for m in joint_moves(gl; scales = Dict(:k_chg => W, :k_b => W)) if m.name === :k_chg)
    C = length(s.paths)
    T = size(gl.bulk, 2)
    labels = first(s.bases).events.labels
    narrow = InferCell.block2_reactions(gl.models, labels, gl.tmap, :k_chg)
    ext = [InferCell._nc_extract(s.bases[c], join_path(s.paths[c], labels), mv.channels, T,
                                 gl.window, gl.rows, Xoshiro(rand(rng, UInt64))) for c in 1:C]
    narrowlp(bs, ps) = [InferCell._nc_extract(bs[c], ps[c], narrow, T, gl.window, gl.rows,
                                              Xoshiro(0))[4] for c in 1:C]
    x = log(s.cme[mv.k])
    lat0 = [e[5] for e in ext]
    cur_c = joint_log_target(gl, mv, x, [e[4] for e in ext], lat0, s.σ)
    cur_s = joint_log_target(gl, mv, x, narrowlp(s.bases, [join_path(p, labels) for p in s.paths]),
                             lat0, s.σ)
    return (; gl, s, mv, ext, narrowlp, labels, T, C, x, cur_c, cur_s)
end

function score_proposal(rng, st)
    (; gl, s, mv, ext, narrowlp, labels, T, C, x, cur_c, cur_s) = st
    x1 = x + mv.w * randn(rng)
    cme1 = copy(s.cme)
    cme1[mv.k] = exp(x1)
    bases1 = InferCell._gibbs_bases(gl, cme1, s.u; threads = false)
    rt = [InferCell._nc_retime(bases1[c], ext[c][2], ext[c][3], mv.channels, ext[c][1], T,
                               gl.window, gl.rows) for c in 1:C]
    if any(r -> !isfinite(r[3]), rt)
        return (; δ = x1 - x, ac = -Inf, as = -Inf, finite = false)
    end
    paths1 = [JumpPath(r[1], r[2], labels) for r in rt]
    lat1 = [r[4] for r in rt]
    ac = joint_log_target(gl, mv, x1, [r[3] for r in rt], lat1, s.σ) - cur_c
    as = joint_log_target(gl, mv, x1, narrowlp(bases1, paths1), lat1, s.σ) - cur_s
    return (; δ = x1 - x, ac, as, finite = true)
end

q(v, p) = quantile(v, p)

function main(out, nstates = "16", nprop = "4", seed0 = string(SIZE_SEED))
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
            @printf("state %d (ln k_chg %.3f) proposal %d: δ %+.4f, log α correct %.4f, sabotage_tl %.4f, Δ %+.4f; %.0f s\n",
                    i, st.x, j, r.δ, r.ac, r.as, r.ac - r.as, time() - t0)
            flush(stdout)
        end
    end
    fin = filter(r -> r.finite, rows)
    Δ = [r.ac - r.as for r in fin]
    δ = [r.δ for r in fin]
    γ = sum(Δ .* δ) / sum(δ .^ 2)               # least squares through the origin
    resid = Δ .- γ .* δ
    pc = [min(1.0, exp(r.ac)) for r in fin]
    ps = [min(1.0, exp(r.as)) for r in fin]
    shift = -γ * prior_sd^2
    io = open(out, "w")
    say(xs...) = (println(io, xs...); println(xs...))
    say("# sabotage_tl's size on the scaled-down M13 (KIM-268)\n")
    say("Commit ", strip(read(`git rev-parse --short HEAD`, String)), ", job ",
        get(ENV, "SLURM_JOB_ID", "none"), ". ", nstates, " Geweke states (seed ", seed0,
        " + i) × ", nprop, " proposals at w = ", W, "; ", length(fin), " of ", length(rows),
        " proposals have finite targets. ", @sprintf("%.0f s.", time() - t0), "\n")
    say("Δ = log α_correct − log α_sabotage_tl, in nats:\n")
    say("| mean | SD | min | 5% | 25% | 50% | 75% | 95% | max | P(|Δ| > 0.1) | P(|Δ| > 1) |")
    say("|---|---|---|---|---|---|---|---|---|---|---|")
    say(@sprintf("| %.3f | %.3f | %.3f | %.3f | %.3f | %.3f | %.3f | %.3f | %.3f | %.2f | %.2f |",
                 mean(Δ), std(Δ), minimum(Δ), q(Δ, 0.05), q(Δ, 0.25), q(Δ, 0.5), q(Δ, 0.75),
                 q(Δ, 0.95), maximum(Δ), mean(abs.(Δ) .> 0.1), mean(abs.(Δ) .> 1)))
    say(@sprintf("\nAcceptance probability, mean over proposals: correct %.3f, sabotage_tl %.3f; mean |difference| %.3f.\n",
                 mean(pc), mean(ps), mean(abs.(pc .- ps))))
    say(@sprintf("Δ against δ: γ = %.3f nats per unit ln k_chg (through the origin); residual SD %.3f; corr(Δ, δ) = %.3f.",
                 γ, std(resid), cor(Δ, δ)))
    say(@sprintf("Prior SD of ln k_chg %.3f, so the predicted shift of the stationary mean is −γ s² = %+.3f.\n",
                 prior_sd, shift))
    say("Per state, Δ / δ:\n")
    say("| state | ln k_chg | Δ/δ per proposal |")
    say("|---|---|---|")
    for i in 1:nstates
        rs = filter(r -> r.i == i && r.finite, rows)
        say("| ", i, " | ", @sprintf("%.3f", isempty(rs) ? NaN : first(rs).x), " | ",
            join([@sprintf("%+.2f", (r.ac - r.as) / r.δ) for r in rs], ", "), " |")
    end
    close(io)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS...)
end

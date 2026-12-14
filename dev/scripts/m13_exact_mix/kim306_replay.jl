# KIM-306 item 5: replay KIM-245's exact chain ref_3/4 from its sweep-34 checkpoint
# through sweep 35, the sweep that crashed at 09cabd1 (job 23061713), at this tree's
# src.
#
#     julia --project --threads=5 dev/scripts/m13_exact_mix/kim306_replay.jl <run> <checkpoint> <out.jls>
#
# `<run>` holds KIM-245's `data/ref_3.jls`; `<checkpoint>` is a copy of
# `chain_4_sweep34_archive.jls`, read only. It prints:
#
# - the reference's weight at cell 25, window [420, 480) s, where the crash was,
#   computed by `advance_window!` on the reference replayed to 420 s;
# - the total number of window proposals and of gene-windows proposed forward
#   (not broken down by cell or window);
# - the sweep's completion, its seconds and θ, as `run_exact` prints them.
#
# The chain state after the sweep goes to `<out.jls>`, never to the checkpoint.
# Settings are KIM-245's run_exact for ref_3 (dev/scripts/m13_exact_check/check.jl at
# 09cabd1): N = 20, horizon M0_HORIZON_S, k_chg's joint scale 0.03.

using InferCell
using InferCell: _only
using Serialization
using Printf
using Dates
using Random

const NCALLS = Threads.Atomic{Int}(0)
const NFWD = Threads.Atomic{Int}(0)
@eval InferCell function _forward_genes(pieces)
    g = Int[g for g in eachindex(pieces) if pieces[g].k == 0 && pieces[g].k2 == 0]
    Threads.atomic_add!($NCALLS, 1)
    Threads.atomic_add!($NFWD, length(g))
    return g
end

function main(run, ckpt, out)
    ds = deserialize(joinpath(run, "data", "ref_3.jls")).ds
    g = gibbs_setup(ds; models = m13_models(), build = build_m13, targets = M13_TARGETS,
                    N = 20, horizon = M0_HORIZON_S)
    saved = deserialize(ckpt)
    s = gibbs_resume(saved.state, g)
    @printf("%s resumed ref_3/4 at sweep %d\n", now(), s.sweep)

    # The crash window, by hand: cell 25's reference replayed to 420 s, then window 8.
    c, m = 25, 8
    tm = g.path_tmap
    d = InferCell.restore(s.bases[c])
    labels = d.events.labels
    r = PathReplay(join_path(s.paths[c][1:(m - 1)], labels), d)
    for _ in 1:((m - 1) * g.window)
        replay_step!(d, r)
    end
    spec = InferCell._gibbs_spec(g, s.σ)
    yprev = g.transcripts[c][:, m - 1]
    total = sum(s.latents)
    bulk = bulk_window_observations(g.bulk, total .- s.latents[c], length(s.paths))
    lw, _ = advance_window!(Xoshiro(1), d, spec, yprev, g.transcripts[c][:, m], bulk[m];
                            fixed = s.paths[c][m])
    @printf("cell %d window %d [%g, %g): reference log weight %.6f (finite: %s)\n", c, m,
            (m - 1) * 60.0, m * 60.0, lw, isfinite(lw))
    flush(stdout)

    JOINT_SCALES[:k_chg] = 0.03
    NCALLS[] = 0
    NFWD[] = 0
    gibbs_sweep!(s, g)
    t = s.trace[end]
    @printf("%s sweep %d completed: %.0f s (b3 %.0f, b1 %.0f, b2 %.2f, rebuild %.1f, joint %.0f)\n",
            now(), s.sweep, sum(t.seconds), t.seconds.b3, t.seconds.b1, t.seconds.b2,
            t.seconds.rebuild, t.seconds.joint)
    println("θ cme = ", t.cme, "; u = ", t.u, "; σ = ", t.σ, "; joint accepted ", t.joint)
    println("KIM-306: window proposals ", NCALLS[], ", gene-windows proposed forward ", NFWD[])
    serialize(out, (; state = gibbs_checkpoint(s), source = ckpt))
end

length(ARGS) == 3 || error("usage: kim306_replay.jl <run> <checkpoint> <out.jls>")
main(ARGS...)

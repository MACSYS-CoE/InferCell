# KIM-241: print each handshake at which a deferred debit clamps in one full M13
# cell, with the pool and the deficit. Run at 2904879 for seeds 241000015 and
# 241000654 of run 1 (both: translation's debit on M_trna_chg_c).
#
#   julia --project dev/scripts/m13_model/clip_trace.jl <seed>
using InferCell, Random
function main(seed)
    ms = m13_models(); on = InferCell._block_names(ms, :ode)
    Random.seed!(seed); d = build_m13(); Random.seed!(seed)
    for k in 1:600
        handshake_step!(d)
        for b in d.debits
            b.clipped && println("t=$k clipped pool ", b.pool_idx == 0 ? :chemostat : on[b.pool_idx], " deficit ", b.deficit)
        end
    end
end
main(parse(Int, ARGS[1]))

# KIM-241: count the handshakes whose deferred debits clamp, by pool, in M13 and its
# reduced compositions (the diagnosis behind 5a51ee5; ensemble_result.md).
#
#   julia --project dev/scripts/m13_model/clip_count.jl <variant> <first seed> <n>
#
# variant: m0 (both switches off), copy (copy number on, ODE charging), charge (jump
# charging, no replication), m13 (both on). Cells are seeded as ensemble.jl's,
# 600 s each. Run at 2904879 for jobs 22125171-3 (m0 and copy: 241000001, 1000;
# charge: 241000001, 100).
using InferCell, Random
function main(variant, first, n)
    repl, chg = variant == "m0" ? (false, :ode) : variant == "copy" ? (true, :ode) :
                variant == "charge" ? (false, :jump) : variant == "m13" ? (true, :jump) :
                error("variant must be m0, copy, charge or m13, not $variant")
    ms = m13_models(replication = repl, charging = chg); on = InferCell._block_names(ms, :ode)
    tot = 0; cells = 0; bypool = Dict{Symbol,Int}()
    for s in first:first+n-1
        Random.seed!(s); d = build_m13(replication = repl, charging = chg); Random.seed!(s)
        for k in 1:600
            handshake_step!(d)
            for b in d.debits
                b.clipped && (bypool[on[b.pool_idx]] = get(bypool, on[b.pool_idx], 0) + 1)
            end
        end
        tot += d.n_clipped; cells += d.n_clipped > 0
    end
    println("variant $variant seeds $first..$(first+n-1): clamped handshakes $tot, cells with any $cells, by pool $bypool")
end
main(ARGS[1], parse(Int, ARGS[2]), parse(Int, ARGS[3]))

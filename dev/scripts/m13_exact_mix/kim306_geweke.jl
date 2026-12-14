# KIM-306: KIM-242's Geweke run on the scaled-down M13 (dev/scripts/m13_exact/geweke.jl,
# same arguments, same frozen rule), with a count of the gene-windows the window
# proposal sent forward rather than bridged.
#
#   julia --project dev/scripts/m13_exact_mix/kim306_geweke.jl [force] chains <outdir> <first> <count> <L> [control]
#   julia --project dev/scripts/m13_exact_mix/kim306_geweke.jl merge <outdir> [M] [control]
#
# With `force` as the first argument every gene of every window is proposed
# forward over its first 59 s, whatever its birth rate. That is a valid proposal
# wherever the rate is positive too (its first 59 s are the target's own law), so
# the Geweke rule applies unchanged, and it exercises the forward branch in every
# window, which the unforced run almost never reaches.
using InferCell
# An argument, not an environment variable: KIM306_FORCE=1 set on launch.sh did not
# reach the jobs (all 16 of the first forced run logged it false); the cause was
# not found.
const FORCE = !isempty(ARGS) && ARGS[1] == "force"
FORCE && popfirst!(ARGS)
const NCALLS = Threads.Atomic{Int}(0)
const NFWD = Threads.Atomic{Int}(0)
@eval InferCell function _forward_genes(pieces)
    g = $FORCE ? collect(Int, eachindex(pieces)) :
        Int[g for g in eachindex(pieces) if pieces[g].k == 0 && pieces[g].k2 == 0]
    Threads.atomic_add!($NCALLS, 1)
    Threads.atomic_add!($NFWD, length(g))
    return g
end
println("forced = ", FORCE)
include(joinpath(@__DIR__, "..", "m13_exact", "geweke.jl"))
println("KIM-306: window proposals ", NCALLS[], ", gene-windows proposed forward ", NFWD[],
        FORCE ? " (forced)" : "")

# KIM-194, post hoc: how far apart the gradients the `time` stage stored are, at the
# working tolerances over the whole window (combined.jl stores the first repeat's gradient
# of each configuration). max|a − b| / max|b|, over the block's coordinates.
#   julia dev/scripts/fullcell_chain_cost/combined/agreement.jl <out>/time.jls
using Serialization, Printf
function main(path)
    t = deserialize(path)
    g(B, n) = only(r.grad for r in t.rows if r.B == B && r.name == n)
    rel(a, b) = maximum(abs.(a .- b)) / maximum(abs, b)
    pairs = [(6, "composite adjoint, 16 workers", "composite duals (one pass of width 6), 16 workers"),
             (6, "adjoint alone", "KIM-195 duals"), (20, "adjoint alone", "KIM-195 duals"),
             (6, "composite adjoint, 16 workers", "composite adjoint, 1 worker"),
             (20, "composite adjoint, 16 workers", "composite adjoint, 1 worker")]
    println("| B | a | b | max\\|a − b\\| / max\\|b\\| |\n|---|---|---|---|")
    for (B, a, b) in pairs
        println(@sprintf("| %d | %s | %s | %.2e |", B, a, b, rel(g(B, a), g(B, b))))
    end
end
main(ARGS[1])

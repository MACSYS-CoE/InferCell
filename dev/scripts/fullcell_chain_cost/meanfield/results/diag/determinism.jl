# KIM-227 review (PR #218): is the adjoint's gradient reproducible? Same configuration,
# different jobs: (a) the working tolerances at θ*, GE and MET, B = 20, in the adjoint's
# timing job (time_adjoint) and its tolerance job k = 1; (b) pair 7 likewise, in item 8's
# job (time_adjoint_a6) and tolerance job k = 7; (c) the steps of the working-tolerance
# "pair" each tolerance job ran at θ* (k = 1–9). KIM-195's duals for contrast: their
# gradient in each timing job (k195_grad) against tolerance job k = 1. Reads the stored
# .jls files on /fred; Julia 1.11.9, stdlib only.
using Serialization, Printf
D = "/fred/oz022/tkimpson/infercell-kim227-2026-11-29"
ld(p) = deserialize(joinpath(D, p))
star(t) = only(filter(x -> x.point == :star, t.rows))
b20(s) = only(filter(x -> x.B == 20, s.rows))
for P in ("GE", "MET")
    sc = maximum(abs, star(ld("run1/reference_$P.jls")).grad)
    rel(a, b) = maximum(abs.(a .- b)) / sc
    w = b20(ld("run2/time_adjoint_$P.jls")); a6 = b20(ld("run2/time_adjoint_a6_$P.jls"))
    t1 = star(ld("run2/tol_adjoint_$(P)_1.jls")); t7 = star(ld("run2/tol_adjoint_$(P)_7.jls"))
    n1 = star(ld("run1/tol_none_$(P)_1.jls"))
    @printf("%s adjoint, working: time_adjoint vs tol k=1: %.2e of max|g_ref|; steps %s vs %s\n", P, rel(w.lever_grad, t1.grad), w.lever_steps, t1.steps)
    @printf("%s adjoint, pair 7:  time_adjoint_a6 vs tol k=7: %.2e; steps %s vs %s\n", P, rel(a6.lever_grad, t7.grad), a6.lever_steps, t7.steps)
    @printf("%s duals, working: time_adjoint's k195_grad vs tol_none k=1: %.2e; vs time_adjoint_a6's: %.2e\n", P,
            rel(w.k195_grad, n1.grad), rel(w.k195_grad, a6.k195_grad))
    pairs = [ld(joinpath(k == 9 ? "run3" : "run2", "tol_adjoint_$(P)_$k.jls")).pair.steps for k in 1:9]
    println("$P adjoint, working pair at θ* in tol jobs k = 1–9, steps: ", pairs)
end

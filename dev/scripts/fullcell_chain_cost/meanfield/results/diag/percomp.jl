# KIM-227 review (PR #218): per-point and per-component gradient errors against the tight
# reference, from the stored .jls files on /fred (GE and MET, B = 20; the duals at working,
# the adjoint at pairs 1, 7 and 9). Login node, Julia 1.11.9, no packages beyond stdlib.
using Serialization, Printf
D = "/fred/oz022/tkimpson/infercell-kim227-2026-11-29"
for P in ("GE", "MET")
    ref = deserialize(joinpath(D, "run1", "reference_$P.jls"))
    for (lab, f) in (("none1", "run1/tol_none_$(P)_1.jls"), ("adj1", "run2/tol_adjoint_$(P)_1.jls"), ("adj7", "run2/tol_adjoint_$(P)_7.jls"), ("adj9", "run3/tol_adjoint_$(P)_9.jls"))
        t = deserialize(joinpath(D, f))
        for (x, y) in zip(ref.rows, t.rows)
            x.point == :zero && continue
            rc = abs.(y.grad .- x.grad) ./ abs.(x.grad)
            @printf("%s %s %s: max|g| %.2e min|g| %.2e; scale-rel %.2e; worst per-comp rel %.2e (comp %d, |g| %.2e); median per-comp %.2e\n",
                P, lab, x.point, maximum(abs, x.grad), minimum(abs, x.grad), maximum(abs.(y.grad .- x.grad)) / maximum(abs, x.grad),
                maximum(rc), argmax(rc), abs(x.grad[argmax(rc)]), sort(rc)[10])
        end
    end
end

# KIM-227 item 4 plumbing: the pull-back check, then the adjoint against the duals at the
# working tolerances over 120 s, GE and MET, B = 20 at θ*. Not a result.
include("/fred/oz022/tkimpson/InferCell/.claude/worktrees/kim-227/dev/scripts/fullcell_chain_cost/meanfield/levers.jl")
function adjplumb(m)
    r = deserialize(joinpath(K195_RUN, "ranking.jls"))
    pb = pullback_check(m, r)
    oc = first(lever_opts(m, "colour"))
    for place in (:GE, :MET), te in (60.0, 120.0)
        blk = make_block(m, r, place, B_MAIN); data = make_data(m, blk; tend = te); θ = θstar(B_MAIN)
        gd = gradient2(m, blk, data, θ, oc; tend = te)
        ga = gradient_adjoint(m, blk, data, θ, oc; tend = te)
        ga = gradient_adjoint(m, blk, data, θ, oc; tend = te)
        say(@sprintf("%s %.0f s: adjoint vs dual %.3e, |Δlogp| %.2e; dual %.2f s, adjoint %.2f s, steps fwd/bwd %s",
                     place, te, maxrel(ga.grad, gd.grad), abs(ga.value - gd.value), gd.wall, ga.wall,
                     [nsteps(p.stats) for p in ga.passes]))
        println("  dual    ", round.(gd.grad[1:5]; sigdigits = 8)); println("  adjoint ", round.(ga.grad[1:5]; sigdigits = 8))
    end
end
const M = load_model(); MODEL_REF[] = M
invokelatest(adjplumb, M)

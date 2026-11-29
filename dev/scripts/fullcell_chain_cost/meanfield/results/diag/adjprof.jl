# KIM-227 item 4: where the adjoint's time goes (GE, B = 20, θ*, 120 s, working tolerances).
include("/fred/oz022/tkimpson/InferCell/.claude/worktrees/kim-227/dev/scripts/fullcell_chain_cost/meanfield/levers.jl")
using Profile
function adjprof(m)
    r = deserialize(joinpath(K195_RUN, "ranking.jls"))
    oc = first(lever_opts(m, "colour"))
    blk = make_block(m, r, :GE, B_MAIN); te = 120.0; data = make_data(m, blk; tend = te); θ = θstar(B_MAIN)
    gradient_adjoint(m, blk, data, θ, oc; tend = te)
    t_prim = @elapsed simulate2(m, blk, θ, oc; tend = te)
    t_fwd = @elapsed (segs = forward_store(m, blk, θ, oc; tend = te))
    t_ap = @elapsed (ap = adj_params(m, blk)); t_tp = @elapsed transpose_perm(m.proto)
    t_all = @elapsed gradient_adjoint(m, blk, data, θ, oc; tend = te)
    gd = gradient2(m, blk, data, θ, oc; tend = te); ga = gradient_adjoint(m, blk, data, θ, oc; tend = te); say(@sprintf("adjoint vs dual %.3e", maxrel(ga.grad, gd.grad)))
    say(@sprintf("primal %.2f s; forward_store %.2f s; adj_params %.3f s; transpose_perm %.3f s; whole adjoint %.2f s", t_prim, t_fwd, t_ap, t_tp, t_all))
    Profile.init(n = 10^7, delay = 0.002)
    @profile gradient_adjoint(m, blk, data, θ, oc; tend = te)
    Profile.print(IOContext(stdout, :displaysize => (200, 250)); format = :flat, sortedby = :count, mincount = 40, noisefloor = 2)
end
const M = load_model(); MODEL_REF[] = M
invokelatest(adjprof, M)

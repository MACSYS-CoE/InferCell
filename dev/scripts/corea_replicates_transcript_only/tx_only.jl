# KIM-225: transcript-only fits on KIM-92's dataset and KIM-178's replicates 005 and 011
# (Linear M13). The question is whether the promoters' downward offset follows the
# transcript factor's mean-field rates. The arms and the reading rule are frozen in
# README.md, committed before any job of this issue ran. This script implements them
# and changes neither.
#
# Usage: julia --project dev/scripts/corea_replicates_transcript_only/tx_only.jl <stage> <out> [<args>]
# Submit through tx_only.sh, from a worktree at a pushed commit.
#
# Stages:
#   fit <out> <dataset> <arm>
#       One arm on one dataset, in <out>/<dataset>/<arm>/: the MAP from KIM-178's θ_ref
#       (map.jls), −H at it by central differences of the gradient (laplace.jls), then
#       the promoters' z, log error and SE (fit.jls, fit.md). A step whose .jls exists
#       is skipped, so a killed job resumes. <dataset> is `kim92` or a KIM-178 seed.
#   kim92cmp <out>
#       Item 1's check: the `cut` arm on KIM-92's dataset beside KIM-116's cut stage-1
#       NUTS draws and KIM-178's joint MAP and Laplace on the same dataset (kim92cmp.md).
#
# Arms: `cut` is KIM-116's factor cut, stage 1: the transcript factor alone, over all
# 21 coordinates, solving route (ii) at each θ.
#
# SMOKE=1: 3 MAP iterations, written under the smoke out-dir. A plumbing pass, never a
# result.

include(joinpath(@__DIR__, "..", "pilot_common.jl"))
using InferCell: _mixed_solve, _state_at, _route_geometry, _mixed_writes, _tx_factor, _primal,
                 successful_retcode
using ForwardDiff
using Printf
using LinearAlgebra
using Statistics: mean, median, std, cor
using Turing
using MCMCChains

const KIM178 = "/fred/oz022/tkimpson/infercell-kim178-archive-2026-11-28"
const KIM92 = "/fred/oz022/tkimpson/infercell-kim92-archive-2026-11-17"
const KIM116_CUT = "/fred/oz022/tkimpson/infercell-kim116-archive-2026-11-26/run/cut"
const KIM92_SEED = 17_200_001
const FIT_DATASETS = ("kim92", "17200005", "17200011")
const ALL_DATASETS = vcat("kim92", string.(17_200_002:17_200_011))
const ARMS = ("cut",)
const MAP_ITERS = SMOKE ? 3 : 200        # KIM-178's (prereg/kim-178 §2)
const FD_STEP = 1e-3                     # × the coordinate's prior SD, as KIM-178's
const BOX_MARGIN = 0.01                  # prior SDs from the support box, as KIM-178's
const NCHAIN116 = 4

pilot_setup(ds; kw...) = mixed_setup(ds; models = d11_models(), targets = COREA_TARGETS, kw...)
has(dir, name) = isfile(joinpath(dir, "$name.jls"))
promoters(names) = findall(n -> startswith(string(n), "log_S_"), names)

function truth_x(ds, s)
    tv = Dict(ds.truth.values)
    return vcat([log(tv[n]) for n in s.names], log(ds.sigma))
end

# A dataset's archived inputs: KIM-92's from its own archive, a replicate's from KIM-178's.
srcdir(name) = name == "kim92" ? KIM92 : joinpath(KIM178, "seed_$name")
function inputs(name)
    name in ALL_DATASETS || error("unknown dataset $name; one of $(ALL_DATASETS)")
    d = srcdir(name)
    ds = deserialize(joinpath(d, "dataset.jls")).result
    p = deserialize(joinpath(d, "prep.jls")).result
    seed = name == "kim92" ? KIM92_SEED : parse(Int, name)
    ds.replicate_seed == seed || error("$d holds seed $(ds.replicate_seed), not $seed")
    p.ref.method === :map || error("$name's θ_ref fell back to the prior median")
    return (; ds, p, x_ref = Vector{Float64}(p.ref.x))
end

# KIM-178's `hessian_fd`, copied unchanged: central differences of the gradient, then
# symmetrised. The asymmetry before symmetrising shows the differences' noise.
function hessian_fd(grad, x, h)
    P = length(x)
    H = zeros(P, P)
    for j in 1:P
        e = zeros(P); e[j] = h[j]
        H[:, j] = (grad(x .+ e) .- grad(x .- e)) ./ (2h[j])
        say(@sprintf("laplace: column %d of %d", j, P))
    end
    asym = maximum(abs, H .- H') / maximum(abs, H)
    return (H .+ H') ./ 2, asym
end

# ---------------------------------------------------------------- the arms

# The arm's stage: its density over its free coordinates, with the rest at θ_ref.
function arm_stage(arm, inp)
    txo = pilot_setup(inp.ds; streams = (:tx,))
    arm == "cut" && return modular_stage(txo, eachindex(mixed_parameter_names(txo)), inp.x_ref)
    error("unknown arm $arm; one of $(ARMS)")
end

# The MAP, by reference_theta's call (src/mixed_likelihood.jl) on the stage's model, from
# θ_ref, inside the support box. A failure is recorded, never replaced by a fallback.
function arm_map(st)
    lo, hi = mixed_box(st.s)
    z0 = stage_x0(st)
    lp0 = stage_logdensity(st, z0)
    res = try
        maximum_a_posteriori(modular_model(st); initial_params = collect(Float64, z0),
                             lb = lo[st.free], ub = hi[st.free], maxiters = MAP_ITERS,
                             reltol = 1e-10, outer_f_reltol = 1e-10, x_abstol = 1e-6,
                             outer_x_abstol = 1e-6)
    catch e
        e isa InterruptException && rethrow()
        @warn "the MAP threw" exception = e
        nothing
    end
    res === nothing && return (; ok = false, z = z0, lp = lp0, lp0, retcode = "threw")
    z = collect(Float64, res.values.array)
    ok = successful_retcode(res.optim_result) && isfinite(res.lp)
    return (; ok, z, lp = stage_logdensity(st, z), lp0, retcode = string(res.optim_result.retcode))
end

function step_map(dir, st)
    has(dir, "map") && return
    t = @elapsed m = arm_map(st)
    save(dir, "map", (; m..., seconds = t); stage = "map")
    say(@sprintf("map: %s (%s) in %.0f s; log density %.4f at the MAP, %.4f at θ_ref",
                 m.ok ? "ok" : "FAILED", m.retcode, t, m.lp, m.lp0))
end

function step_laplace(dir, st)
    has(dir, "laplace") && return
    z = load(dir, "map").z
    sd = mixed_prior_sd(st.s)[st.free]
    grad(y) = ForwardDiff.gradient(w -> stage_logdensity(st, w), y)
    t = @elapsed (H, asym) = hessian_fd(grad, z, FD_STEP .* sd)
    ev = eigvals(Symmetric(-H))
    pd = ev[1] > 0
    lap_sd = pd ? sqrt.(diag(inv(Symmetric(-H)))) : fill(NaN, length(z))
    save(dir, "laplace", (; H, asym, eigenvalues = ev, positive_definite = pd, lap_sd,
                          fd_step = FD_STEP, seconds = t); stage = "laplace")
    say(@sprintf("laplace: %.0f s; eigenvalues of −H %.4g to %.4g; asymmetry %.2g",
                 t, ev[1], ev[end], asym))
end

# KIM-178's judgement (its `judge`), over the arm's free coordinates. e is the
# promoters' mean log error, which the reading rule reads (README.md).
function judge(inp, st, m, l)
    names = mixed_parameter_names(st.s)[st.free]
    sd = mixed_prior_sd(st.s)[st.free]
    lb, ub = mixed_box(st.s)
    x = m.z
    reasons = String[]
    m.ok || push!(reasons, "the MAP did not converge ($(m.retcode))")
    m.lp >= m.lp0 || push!(reasons, "the MAP's log density is below θ_ref's")
    edge = min.(x .- lb[st.free], ub[st.free] .- x) ./ sd
    near = findall(<(BOX_MARGIN), edge)
    isempty(near) || push!(reasons, "within $BOX_MARGIN prior SD of the box: " * join(names[near], ", "))
    l.positive_definite || push!(reasons, @sprintf("−H is not positive definite (smallest eigenvalue %.4g)",
                                                    l.eigenvalues[1]))
    all(isfinite, l.lap_sd) || push!(reasons, "a Laplace SD is not finite")
    xt = truth_x(inp.ds, st.s)[st.free]
    z = (x .- xt) ./ l.lap_sd
    prom = promoters(names)
    se_corr = if l.positive_definite
        C = inv(Symmetric(-l.H))
        Z = Diagonal(1 ./ l.lap_sd[prom]) * C[prom, prom] * Diagonal(1 ./ l.lap_sd[prom])
        sqrt(sum(Z)) / length(prom)
    else
        NaN
    end
    return (; ok = isempty(reasons), reasons, names, truth = xt, x, x_ref = stage_x0(st), z, prom,
            m = mean(z[prom]), e = mean(x[prom] .- xt[prom]), nneg = count(<(0), z[prom]),
            se_corr, mean_sd = mean(l.lap_sd[prom]), lap_sd = l.lap_sd, edge_min = minimum(edge))
end

function report(dir, name, arm, m, l, j)
    io = IOBuffer()
    pr(xs...) = println(io, xs...)
    pr("# KIM-225: arm `", arm, "` on dataset ", name, "\n")
    pr(@sprintf("Commit `%s`, job %s%s. Reading rule: README.md.\n", COMMIT, JOB,
                SMOKE ? ", **SMOKE (not a result)**" : ""))
    pr("**Fit: ", j.ok ? "succeeded" : "FAILED", ".**", j.ok ? "" : " " * join(j.reasons, "; ") * ".", "\n")
    pr(@sprintf("- the MAP (%s) in %.0f s; log density %.4f at the MAP, %.4f at θ_ref",
                m.retcode, m.seconds, m.lp, m.lp0))
    pr(@sprintf("- −H: %.0f s, eigenvalues %.4g to %.4g, asymmetry %.2g; nearest the box %.2f prior SD",
                l.seconds, l.eigenvalues[1], l.eigenvalues[end], l.asym, j.edge_min))
    pr(@sprintf("- promoters: mean z %.3f, %d of %d below the truth, correlation-aware SE %.3f; mean log error e %.4f; mean Laplace SD %.4f\n",
                j.m, j.nneg, length(j.prom), j.se_corr, j.e, j.mean_sd))
    pr("| coordinate | truth | θ_ref | MAP | Laplace SD | z |")
    pr("|---|---|---|---|---|---|")
    for i in eachindex(j.names)
        pr(@sprintf("| %s | %.4f | %.4f | %.4f | %.4f | %+.2f |", j.names[i], j.truth[i], j.x_ref[i],
                    j.x[i], j.lap_sd[i], j.z[i]))
    end
    write(joinpath(dir, "fit.md"), String(take!(io)))
    print(read(joinpath(dir, "fit.md"), String))
end

function run_fit(out, name, arm)
    arm in ARMS || error("unknown arm $arm; one of $(ARMS)")
    name in FIT_DATASETS || error("the fits run on $(FIT_DATASETS) only (README.md)")
    dir = joinpath(out, name, arm)
    mkpath(dir)
    inp = inputs(name)
    st = arm_stage(arm, inp)
    step_map(dir, st)
    step_laplace(dir, st)
    m, l = load(dir, "map"), load(dir, "laplace")
    j = judge(inp, st, m, l)
    save(dir, "fit", (; name, arm, j...); stage = "fit")
    report(dir, name, arm, m, l, j)
end

# ---------------------------------------------------------------- item 1's check

chain_draws(ch, P; skip = 0) = Array(ch[(skip + 1):end, [Symbol("z[$i]") for i in 1:P], 1])

# KIM-116's cut stage-1 draws, pooled over its four chains after adaptation, with the
# extension (KIM-116's `stage1_draws`).
function kim116_cut_draws(P)
    X = map(1:NCHAIN116) do c
        r = deserialize(joinpath(KIM116_CUT, "chain_$c.jls")).result
        a = chain_draws(r.chain, P; skip = r.nadapt)
        vcat(a, chain_draws(deserialize(joinpath(KIM116_CUT, "extend_$c.jls")).result.chain, P))
    end
    return reduce(vcat, X)
end

function run_kim92cmp(out)
    j = load(joinpath(out, "kim92", "cut"), "fit")
    P = length(j.names)
    P == 21 || error("the cut arm has $P free coordinates, not 21")
    D = kim116_cut_draws(P)
    pm, ps = vec(mean(D; dims = 1)), vec(std(D; dims = 1))
    z_nuts = (pm .- j.truth) ./ ps
    ratio = j.lap_sd ./ ps
    shift = (j.x .- pm) ./ ps                  # the MAP against the NUTS mean, in NUTS SD
    k178 = deserialize(joinpath(KIM178, "kim92", "kim92.jls")).result
    k178_sd = deserialize(joinpath(KIM178, "kim92", "laplace.jls")).result.lap_sd
    string.(k178.names) == string.(j.names) || error("KIM-178's kim92 coordinates differ from the cut's")
    vs_joint = (j.x .- k178.x) ./ k178_sd      # the cut's MAP against the joint MAP, in joint Laplace SD
    pr_ = j.prom
    io = IOBuffer()
    pr(xs...) = println(io, xs...)
    pr("# KIM-225 item 1: the cut arm on KIM-92's dataset, beside KIM-116 and KIM-178\n")
    pr(@sprintf("Commit `%s`, job %s%s.\n", COMMIT, JOB, SMOKE ? ", **SMOKE (not a result)**" : ""))
    pr(@sprintf("- **This arm (MAP + Laplace, transcripts only):** promoters' mean z %.3f, %d of 17 below the truth; e %.4f.",
                j.m, j.nneg, j.e))
    pr(@sprintf("- **KIM-116's cut stage 1 (NUTS, %d pooled draws):** mean z %.3f, %d of 17 below the truth; e %.4f.",
                size(D, 1), mean(z_nuts[pr_]), count(<(0), z_nuts[pr_]), mean(pm[pr_] .- j.truth[pr_])))
    pr(@sprintf("- **KIM-178's joint MAP and Laplace (job 21727400):** mean z %.3f, %d of 17 below the truth; e %.4f.",
                k178.m, k178.nneg, mean(k178.x[pr_] .- k178.truth[pr_])))
    pr(@sprintf("- **Laplace SD / NUTS SD:** %.3f to %.3f over the 21 coordinates; %.3f to %.3f over the promoters.",
                extrema(ratio)..., extrema(ratio[pr_])...))
    pr(@sprintf("- **MAP − NUTS mean, in NUTS SD:** %.3f to %.3f over the promoters (mean %.3f).",
                extrema(shift[pr_])..., mean(shift[pr_])))
    pr(@sprintf("- **Cut MAP − joint MAP, in joint Laplace SD:** %.3f to %.3f over the promoters (mean %.3f).\n",
                extrema(vs_joint[pr_])..., mean(vs_joint[pr_])))
    pr("| coordinate | truth | cut MAP | Laplace SD | NUTS mean | NUTS SD | ratio | z MAP | z NUTS | joint MAP | vs joint |")
    pr("|---|---|---|---|---|---|---|---|---|---|---|")
    for i in 1:P
        pr(@sprintf("| %s | %.4f | %.4f | %.4f | %.4f | %.4f | %.3f | %+.2f | %+.2f | %.4f | %+.2f |", j.names[i],
                    j.truth[i], j.x[i], j.lap_sd[i], pm[i], ps[i], ratio[i], j.z[i], z_nuts[i],
                    k178.x[i], vs_joint[i]))
    end
    save(out, "kim92cmp", (; pm, ps, z_nuts, ratio, shift, vs_joint, ndraws = size(D, 1)); stage = "kim92cmp")
    write(joinpath(out, "kim92cmp.md"), String(take!(io)))
    print(read(joinpath(out, "kim92cmp.md"), String))
end

# ---------------------------------------------------------------- main

function main(args)
    length(args) >= 2 || error("usage: tx_only.jl <fit|kim92cmp> <out> [<args>]")
    stage, out = args[1], abspath(args[2])
    mkpath(out)
    if stage == "fit"
        length(args) == 4 || error("usage: tx_only.jl fit <out> <dataset> <arm>")
        run_fit(out, args[3], args[4])
    elseif stage == "kim92cmp"
        run_kim92cmp(out)
    else
        error("unknown stage $stage")
    end
end

main(ARGS)

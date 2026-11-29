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
#       (map.jls), −H at it by central differences of the gradient (laplace.jls), the
#       Newton check of that MAP with up to NEWTON_MAX polishing steps (polish.jls), then
#       the promoters' z, log error and SE (fit.jls, fit.md). A step whose .jls exists
#       is skipped, so a killed job resumes. <dataset> is `kim92` or a KIM-178 seed.
#   kim92cmp <out>
#       Item 1's check: the `cut` arm on KIM-92's dataset beside KIM-116's cut stage-1
#       NUTS draws and KIM-178's joint MAP and Laplace on the same dataset (kim92cmp.md).
#   rates <out>
#       Item 2's unit checks and the rates diagnostic at θ_ref, with no fit, on KIM-92's
#       dataset and all ten KIM-178 replicates (rates.md). It fails if a unit check fails.
#   read <out>
#       The fits' table, and the reading rule applied as README.md freezes it (read.md).
#
# Arms (README.md):
#   cut           KIM-116's factor cut, stage 1: the transcript factor alone, over all 21
#                 coordinates, solving route (ii) at each θ;
#   frozen_mf     the factor at rates rebuilt from route (ii)'s states at θ_ref, held fixed,
#                 over the 18 coordinates the transcripts reach (the promoters, krnadeg);
#   ens_meanpool  as frozen_mf, with the panel replaced by the 800-cell ensemble's mean pools;
#   ens_meanrate  as frozen_mf, with each rate scaled by R = mean_c k(θ_ref, cell c) /
#                 k(θ_ref, mean field): the mean over the cells of each cell's rate.
# The frozen arms read save 60m's state for the switch at 60m − 1 s, as the data plug-in does
# (`panel_plugin_states`), and keep t = 0's fixed initial condition.
#
# SMOKE=1: 3 MAP iterations, written under the smoke out-dir. A plumbing pass, never a
# result.

include(joinpath(@__DIR__, "..", "pilot_common.jl"))
using InferCell: _mixed_solve, _state_at, _route_geometry, _mixed_writes, _tx_factor, _primal,
                 successful_retcode, mean_field_parameters
using Random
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
const ARMS = ("cut", "frozen_mf", "ens_meanpool", "ens_meanrate")
const ENSEMBLE_ARMS = ("ens_meanrate", "ens_meanpool")   # the primary reading first (README.md)
const PHI_NAMES = [Symbol(:log_, n) for n in COREA_TARGETS if !(n in (:kcatF_R_ENO, :kcatF_R_FBA))]
const RATE_POOLS = (:M_atp_c, :M_gtp_c)   # the panel pools the rate law reads (CTP, UTP are chemostats)
const TOL_STATES, TOL_LOGLIK, TOL_FACTOR = 1e-14, 1e-12, 1e-12
const JITTER_SEED, JITTER_SD = 225, 0.5
const MAP_ITERS = SMOKE ? 3 : 200        # KIM-178's (prereg/kim-178 §2)
const FD_STEP = 1e-3                     # × the coordinate's prior SD, as KIM-178's
const BOX_MARGIN = 0.01                  # prior SDs from the support box, as KIM-178's
const NEWTON_TOL = 0.05                  # the MAP is converged when its Newton step is below this many Laplace SD
const NEWTON_MAX = SMOKE ? 1 : 3                     # Newton steps after the optimiser, each with a fresh −H
const NCHAIN116 = 4
# This job as sacct names it: an array task as <array>_<task>, else SLURM_JOB_ID.
const JOBID = RAN_ON.array_job == "none" ? JOB : "$(RAN_ON.array_job)_$(RAN_ON.array_task)"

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

# The states a frozen arm rebuilds its rates from, one per switch in `s.switches`' order:
# t = 0's fixed initial condition, then route (ii)'s state at save 60m for the switch at
# 60m − 1 s. With `panel` (pools × saves, in particles, the panel's order), the panel rows
# of each save's state are replaced by it, over the state's particles-per-mM factor, as
# `panel_plugin_states` does with the observed panel.
function frozen_states(s, sol; panel = nothing)
    rt = s.route
    panel === nothing || size(panel) == (length(s.rows), length(s.saves)) ||
        throw(DimensionMismatch("panel is $(size(panel)), not pools × saves"))
    u0 = Vector{Float64}(_state_at(sol, 0.0))
    cols = map(enumerate(s.saves)) do (m, t)
        u = Vector{Float64}(_state_at(sol, t))
        if panel !== nothing
            f = _route_geometry(rt, rt.n_idx == 0 ? 0.0 : u[rt.n_idx]).factor
            for (q, row) in enumerate(s.rows)
                u[row] = panel[q, m] / f
            end
        end
        u
    end
    return vcat([u0], cols)
end

# The mean field's own panel at the saves, in particles (what `frozen_states` reads back).
function mf_panel(s, sol)
    rt = s.route
    reduce(hcat, map(s.saves) do t
        u = _state_at(sol, t)
        f = _route_geometry(rt, rt.n_idx == 0 ? 0.0 : u[rt.n_idx]).factor
        [u[row] * f for row in s.rows]
    end)
end

rates_at(s, θ, states) =
    transcription_rates_from_states(s, mean_field_parameters(s.route, _mixed_writes(s, θ)), states)
theta(s, x) = exp.(x[1:length(s.names)])

# The mean over the ensemble's cells of each cell's rates at θ: each cell's panel in place
# of the mean field's.
function cell_mean_rates(s, θ, sol, cells)
    p = mean_field_parameters(s.route, _mixed_writes(s, θ))
    K = zeros(length(s.loci), length(s.switches))
    for c in axes(cells, 1)
        K .+= transcription_rates_from_states(s, p, frozen_states(s, sol; panel = cells[c, :, :]))
    end
    return K ./ size(cells, 1)
end

# The mean-rate arm's log-likelihood: plugin_loglik's, with the rates scaled by R.
function meanrate_loglik(s, states, R, x)
    n = length(s.names)
    lo, hi = mixed_box(s)
    all(i -> lo[i] <= _primal(x[i]) <= hi[i], eachindex(lo)) || return oftype(exp(x[n + 1]), -Inf)
    θ = exp.(x[1:n])
    σ = exp(x[n + 1])
    p = mean_field_parameters(s.route, _mixed_writes(s, θ))
    return _tx_factor(s, transcription_rates_from_states(s, p, states) .* R, θ, σ)
end

ensemble_cells(s, p) = (size(p.cells)[2:3] == (length(s.rows), length(s.saves)) ||
                        error("the ensemble is $(size(p.cells)), not cells × panel × saves"); p.cells)
mean_pools(cells) = dropdims(mean(cells; dims = 1); dims = 1)

# What every frozen arm shares: the transcript-only setup, route (ii) at θ_ref, its states.
function frozen_base(inp)
    txo = pilot_setup(inp.ds; streams = (:tx,))
    r = _mixed_solve(txo, theta(txo, inp.x_ref))
    r === nothing && error("route (ii) cannot run at θ_ref")
    return (; txo, sol = r.sol, p = r.p, states = frozen_states(txo, r.sol))
end

# The arm's stage: its density over its free coordinates, with the rest at θ_ref.
function arm_stage(arm, inp)
    arm in ARMS || error("unknown arm $arm; one of $(ARMS)")
    if arm == "cut"
        txo = pilot_setup(inp.ds; streams = (:tx,))
        return modular_stage(txo, eachindex(mixed_parameter_names(txo)), inp.x_ref)
    end
    b = frozen_base(inp)
    s = b.txo
    loglik = if arm == "frozen_mf"
        (q, y) -> plugin_loglik(q, b.states, y)
    elseif arm == "ens_meanpool"
        st = frozen_states(s, b.sol; panel = mean_pools(ensemble_cells(s, inp.p)))
        (q, y) -> plugin_loglik(q, st, y)
    else
        θr = theta(s, inp.x_ref)
        R = cell_mean_rates(s, θr, b.sol, ensemble_cells(s, inp.p)) ./ rates_at(s, θr, b.states)
        (q, y) -> meanrate_loglik(q, b.states, R, y)
    end
    return modular_stage(s, PHI_NAMES, inp.x_ref; loglik)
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

stage_grad(st) = y -> ForwardDiff.gradient(w -> stage_logdensity(st, w), y)

# −H at z by KIM-178's central differences, with what the judgement needs from it.
function laplace_at(st, z)
    sd = mixed_prior_sd(st.s)[st.free]
    (H, asym) = hessian_fd(stage_grad(st), z, FD_STEP .* sd)
    ev = eigvals(Symmetric(-H))
    pd = ev[1] > 0
    lap_sd = pd ? sqrt.(diag(inv(Symmetric(-H)))) : fill(NaN, length(z))
    return (; H, asym, eigenvalues = ev, positive_definite = pd, lap_sd, fd_step = FD_STEP)
end

function step_laplace(dir, st)
    has(dir, "laplace") && return
    t = @elapsed l = laplace_at(st, load(dir, "map").z)
    save(dir, "laplace", (; l..., seconds = t); stage = "laplace")
    say(@sprintf("laplace: %.0f s; eigenvalues of −H %.4g to %.4g; asymmetry %.2g",
                 t, l.eigenvalues[1], l.eigenvalues[end], l.asym))
end

# The optimiser's stopping tests can fire before the optimum where the transcripts barely
# reach a coordinate, so the MAP is checked by its Newton step, (−H)⁻¹g, in Laplace SD. If
# the step's largest coordinate passes NEWTON_TOL, up to NEWTON_MAX Newton steps follow,
# each halved until the density rises and each with −H recomputed at the new point. The
# judgement reads the point and the −H this ends on (polish.jls).
function step_polish(dir, st)
    has(dir, "polish") && return
    t0 = time()
    z = load(dir, "map").z
    l = load(dir, "laplace")
    lp = stage_logdensity(st, z)
    sizes, lps = Float64[], [lp]
    k = 0
    while true
        l.positive_definite || break
        Δ = Symmetric(-l.H) \ stage_grad(st)(z)
        push!(sizes, maximum(abs.(Δ) ./ l.lap_sd))
        say(@sprintf("polish: Newton step %.4g Laplace SD after %d steps", sizes[end], k))
        (sizes[end] <= NEWTON_TOL || k == NEWTON_MAX) && break
        a = 1.0
        while a >= 1 / 32 && !(stage_logdensity(st, z .+ a .* Δ) > lp)
            a /= 2
        end
        a >= 1 / 32 || break
        z = z .+ a .* Δ
        lp = stage_logdensity(st, z)
        push!(lps, lp)
        l = laplace_at(st, z)
        k += 1
    end
    converged = !isempty(sizes) && sizes[end] <= NEWTON_TOL
    save(dir, "polish", (; l..., z, lp, steps = k, newton = sizes, lps, converged,
                         seconds = time() - t0); stage = "polish")
    say(@sprintf("polish: %s after %d Newton steps in %.0f s; log density %.4f",
                 converged ? "converged" : "NOT converged", k, time() - t0, lp))
end

# KIM-178's judgement (its `judge`), over the arm's free coordinates. e is the
# promoters' mean log error, which the reading rule reads (README.md).
function judge(inp, st, m, l)
    names = mixed_parameter_names(st.s)[st.free]
    sd = mixed_prior_sd(st.s)[st.free]
    lb, ub = mixed_box(st.s)
    x = l.z
    reasons = String[]
    l.converged || push!(reasons, @sprintf("the MAP did not converge (Newton step %.3g Laplace SD after %d steps)",
                                           isempty(l.newton) ? NaN : l.newton[end], l.steps))
    l.lp >= m.lp0 || push!(reasons, "the MAP's log density is below θ_ref's")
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
    pr(@sprintf("Commit `%s`, job %s%s. Reading rule: README.md.\n", COMMIT, JOBID,
                SMOKE ? ", **SMOKE (not a result)**" : ""))
    pr("**Fit: ", j.ok ? "succeeded" : "FAILED", ".**", j.ok ? "" : " " * join(j.reasons, "; ") * ".", "\n")
    pr(@sprintf("- the optimiser (%s) in %.0f s; log density %.4f there, %.4f at θ_ref",
                m.retcode, m.seconds, m.lp, m.lp0))
    pr(@sprintf("- Newton check: %d steps in %.0f s, step sizes %s Laplace SD; log density %.4f at the MAP",
                l.steps, l.seconds, join([@sprintf("%.3g", v) for v in l.newton], " → "), l.lp))
    pr(@sprintf("- −H at the MAP: eigenvalues %.4g to %.4g, asymmetry %.2g; nearest the box %.2f prior SD",
                l.eigenvalues[1], l.eigenvalues[end], l.asym, j.edge_min))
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
    step_polish(dir, st)
    m, l = load(dir, "map"), load(dir, "polish")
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
    pr(@sprintf("Commit `%s`, job %s%s.\n", COMMIT, JOBID, SMOKE ? ", **SMOKE (not a result)**" : ""))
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

# ---------------------------------------------------------------- item 2: rates at θ_ref

relmax(a, b) = maximum(abs.(a .- b) ./ max.(abs.(b), floatmin()))
summ(v) = (mean = mean(v), median = median(v), maxabs = maximum(abs, v))

# KIM-178's promoters' mean log error on a dataset, from its archived fit (the joint MAP).
function kim178_e(name)
    j = name == "kim92" ? deserialize(joinpath(KIM178, "kim92", "kim92.jls")).result :
                          deserialize(joinpath(KIM178, "seed_$name", "fit.jls")).result
    return (e = mean(j.x[j.prom] .- j.truth[j.prom]), m = j.m)
end

# One dataset's unit checks and rates diagnostic at θ_ref.
function rates_one(name)
    inp = inputs(name)
    b = frozen_base(inp)
    s = b.txo
    cells = ensemble_cells(s, inp.p)
    θr = theta(s, inp.x_ref)
    sd = mixed_prior_sd(s)
    phi = [findfirst(==(n), mixed_parameter_names(s)) for n in PHI_NAMES]
    # 1. The builder, fed the mean field's own panel, returns frozen_mf's states and density.
    st1 = frozen_states(s, b.sol; panel = mf_panel(s, b.sol))
    c1_states = maximum(relmax(a, c) for (a, c) in zip(st1, b.states))
    c1_ll = relmax(plugin_loglik(s, st1, inp.x_ref), plugin_loglik(s, b.states, inp.x_ref))
    # 2. The mean-rate arm's factorisation, at θ_ref and at a jittered θ (φ only).
    Kmf = rates_at(s, θr, b.states)
    Kcell = cell_mean_rates(s, θr, b.sol, cells)
    R = Kcell ./ Kmf
    xj = copy(inp.x_ref)
    xj[phi] .+= JITTER_SD .* sd[phi] .* randn(Xoshiro(JITTER_SEED), length(phi))
    θj = theta(s, xj)
    c2_ref = relmax(Kmf .* R, Kcell)
    c2_jit = relmax(rates_at(s, θj, b.states) .* R, cell_mean_rates(s, θj, b.sol, cells))
    # 3. At R = 1 the mean-rate density is frozen_mf's: the arms differ only through the rates.
    c3 = relmax(meanrate_loglik(s, b.states, ones(size(R)), xj), plugin_loglik(s, b.states, xj))
    # 4. frozen_mf's rates against route (ii)'s own (the 1 s between switch and save). Reported.
    Kroute = route_transcription_rates(s, b.sol, b.p)
    d_route = vec(log.(Kmf[:, 2:end] ./ Kroute[:, 2:end]))
    # The diagnostic: Δ log k of each ensemble reading against frozen_mf, past t = 0.
    Kpool = rates_at(s, θr, frozen_states(s, b.sol; panel = mean_pools(cells)))
    dpool = log.(Kpool[:, 2:end] ./ Kmf[:, 2:end])
    drate = log.(R[:, 2:end])
    P = length(s.rows)
    δ = reshape(inp.p.delta, P, :)
    qi = Dict(o => findfirst(==(o), M0_PANEL) for o in RATE_POOLS)
    imax = argmax(abs.(δ))
    k178 = kim178_e(name)
    checks = (; c1_states, c1_ll, c2_ref, c2_jit, c3,
              pass = c1_states <= TOL_STATES && c1_ll <= TOL_LOGLIK && c2_ref <= TOL_FACTOR &&
                     c2_jit <= TOL_FACTOR && c3 == 0 && all(isfinite, R))
    return (; name, checks, d_route = summ(d_route),
            dpool = summ(vec(dpool)), drate = summ(vec(drate)),
            dpool_gene = vec(mean(dpool; dims = 2)), drate_gene = vec(mean(drate; dims = 2)),
            delta_atp = mean(δ[qi[:M_atp_c], :]), delta_gtp = mean(δ[qi[:M_gtp_c], :]),
            delta_rate_maxabs = maximum(abs, δ[[qi[o] for o in RATE_POOLS], :]),
            delta_maxabs = abs(δ[imax]), delta_maxpool = M0_PANEL[imax[1]],
            e178 = k178.e, m178 = k178.m, ncells = size(cells, 1), loci = s.loci)
end

function run_rates(out)
    names = SMOKE ? ["kim92", "17200005"] : ALL_DATASETS
    rows = map(names) do n
        t = @elapsed r = rates_one(n)
        say(@sprintf("rates: %s in %.0f s; unit checks %s", n, t, r.checks.pass ? "pass" : "FAIL"))
        r
    end
    save(out, "rates", rows; stage = "rates")
    io = IOBuffer()
    pr(xs...) = println(io, xs...)
    pr("# KIM-225: the rates at θ_ref, and item 2's unit checks\n")
    pr(@sprintf("Commit `%s`, job %s%s. No fit. Δ log k is past t = 0, over genes × switches.\n", COMMIT, JOBID,
                SMOKE ? ", **SMOKE (not a result)**" : ""))
    pr("## Unit checks\n")
    pr(@sprintf("Pass lines: (1) states ≤ %.0e and density ≤ %.0e relative; (2) the factorisation ≤ %.0e; (3) exactly 0.\n",
                TOL_STATES, TOL_LOGLIK, TOL_FACTOR))
    pr("| dataset | (1) states | (1) density | (2) at θ_ref | (2) jittered | (3) R = 1 | pass |")
    pr("|---|---|---|---|---|---|---|")
    for r in rows
        c = r.checks
        pr(@sprintf("| %s | %.2g | %.2g | %.2g | %.2g | %.2g | %s |", r.name, c.c1_states, c.c1_ll,
                    c.c2_ref, c.c2_jit, c.c3, c.pass ? "yes" : "**NO**"))
    end
    pr("\n## Δ log k at θ_ref, and δ on the pools the rate law reads\n")
    pr("The prediction for a frozen arm is a shift in e of about −(mean Δ log k) (README.md).\n")
    pr("| dataset | KIM-178 e | KIM-178 mean z | meanrate Δ mean | max abs | meanpool Δ mean | max abs | frozen_mf vs route (ii) max abs | δ ATP | δ GTP | max abs δ (pool) |")
    pr("|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows
        pr(@sprintf("| %s | %+.4f | %+.3f | %+.4f | %.4f | %+.4f | %.4f | %.4f | %+.4f | %+.4f | %.3f (%s) |",
                    r.name, r.e178, r.m178, r.drate.mean, r.drate.maxabs, r.dpool.mean, r.dpool.maxabs,
                    r.d_route.maxabs, r.delta_atp, r.delta_gtp, r.delta_maxabs, r.delta_maxpool))
    end
    reps = filter(r -> r.name != "kim92", rows)
    if length(reps) >= 3
        pr(@sprintf("\nAcross the %d replicates (descriptive): r(KIM-178 e, −meanrate Δ) = %.2f; r(KIM-178 e, −meanpool Δ) = %.2f.",
                    length(reps), cor([r.e178 for r in reps], [-r.drate.mean for r in reps]),
                    cor([r.e178 for r in reps], [-r.dpool.mean for r in reps])))
    end
    pr("\n## Per gene, mean Δ log k over the switches\n")
    pr("| dataset | reading | " * join(string.(rows[1].loci), " | ") * " |")
    pr("|---|---|" * repeat("---|", length(rows[1].loci)))
    for r in rows, (lab, v) in (("meanrate", r.drate_gene), ("meanpool", r.dpool_gene))
        pr("| ", r.name, " | ", lab, " | ", join([@sprintf("%+.4f", x) for x in v], " | "), " |")
    end
    write(joinpath(out, "rates.md"), String(take!(io)))
    print(read(joinpath(out, "rates.md"), String))
    all(r -> r.checks.pass, rows) || error("a unit check failed; see rates.md")
end

# ---------------------------------------------------------------- item 3: the reading

# The Slurm id a record was made under: an array task as <array>_<task>, as sacct names it.
job_of(raw) = raw.ran_on.array_job == "none" ? raw.job : "$(raw.ran_on.array_job)_$(raw.ran_on.array_task)"

function run_read(out)
    fits = Dict((n, a) => load(joinpath(out, n, a), "fit") for n in FIT_DATASETS, a in ARMS
                if has(joinpath(out, n, a), "fit"))
    io = IOBuffer()
    pr(xs...) = println(io, xs...)
    pr("# KIM-225: the fits, and the reading rule\n")
    pr(@sprintf("Commit `%s`, job %s%s. The rule is README.md's, frozen at ef18bb4.\n", COMMIT, JOBID,
                SMOKE ? ", **SMOKE (not a result)**" : ""))
    pr("| dataset | arm | fit | mean z | SE | below truth | e (log) | mean Laplace SD | job |")
    pr("|---|---|---|---|---|---|---|---|---|")
    for n in FIT_DATASETS, a in ARMS
        haskey(fits, (n, a)) || (pr("| ", n, " | ", a, " | missing | | | | | | |"); continue)
        j = fits[(n, a)]
        job = job_of(deserialize(joinpath(out, n, a, "map.jls")))
        pr(@sprintf("| %s | %s | %s | %+.3f | %.3f | %d of 17 | %+.4f | %.4f | %s |", n, a,
                    j.ok ? "ok" : "FAILED", j.m, j.se_corr, j.nneg, j.e, j.mean_sd, job))
    end
    reps = ("17200005", "17200011")
    pr("\n## The rule (README.md)\n")
    ready = all(haskey(fits, (n, a)) for n in reps, a in ARMS) &&
            all(fits[(n, a)].ok for n in reps, a in ARMS)
    if !ready
        pr("Not every fit on 005 and 011 is present and succeeded, so the rule is not read.")
    else
        pre = Dict(n => abs(fits[(n, "frozen_mf")].m - fits[(n, "cut")].m) <= fits[(n, "frozen_mf")].se_corr
                   for n in reps)
        for n in reps
            pr(@sprintf("- Precondition on %s: |m(frozen_mf) − m(cut)| = %.3f against SE %.3f: %s.", n,
                        abs(fits[(n, "frozen_mf")].m - fits[(n, "cut")].m), fits[(n, "frozen_mf")].se_corr,
                        pre[n] ? "holds" : "**fails**, so the rule is not read on it"))
        end
        for a in ENSEMBLE_ARMS
            emf = [fits[(n, "frozen_mf")].e for n in reps]
            eens = [fits[(n, a)].e for n in reps]
            follows = all(abs.(eens) .<= 0.5 .* abs.(emf))
            notf = all(abs.(eens .- emf) .< 0.25 .* abs.(emf))
            verdict = !all(values(pre)) ? "not read (precondition)" :
                      follows ? "the offset follows the rates" :
                      notf ? "the offset does not follow the rates" : "partly"
            pr(@sprintf("- **%s%s:** e_mf = %s, e_ens = %s; |e_ens|/|e_mf| = %s; |e_ens − e_mf|/|e_mf| = %s. Verdict: **%s**.",
                        a, a == ENSEMBLE_ARMS[1] ? " (primary)" : "",
                        join([@sprintf("%+.4f", v) for v in emf], ", "), join([@sprintf("%+.4f", v) for v in eens], ", "),
                        join([@sprintf("%.2f", v) for v in abs.(eens) ./ abs.(emf)], ", "),
                        join([@sprintf("%.2f", v) for v in abs.(eens .- emf) ./ abs.(emf)], ", "), verdict))
        end
    end
    write(joinpath(out, "read.md"), String(take!(io)))
    print(read(joinpath(out, "read.md"), String))
end

# ---------------------------------------------------------------- main

function main(args)
    length(args) >= 2 || error("usage: tx_only.jl <fit|kim92cmp|rates|read> <out> [<args>]")
    stage, out = args[1], abspath(args[2])
    mkpath(out)
    if stage == "fit"
        length(args) == 4 || error("usage: tx_only.jl fit <out> <dataset> <arm>")
        run_fit(out, args[3], args[4])
    elseif stage == "kim92cmp"
        run_kim92cmp(out)
    elseif stage == "rates"
        run_rates(out)
    elseif stage == "read"
        run_read(out)
    else
        error("unknown stage $stage")
    end
end

main(ARGS)

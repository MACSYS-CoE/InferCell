# KIM-234: the full-size checks and the timing of src's block gradient (the mean field's
# segment adjoint, src/organisms/syn3a/mean_field/adjoint.jl, and the transcript factor's
# rate gradient, src/transcript_factor.jl).
#
# Usage: julia --project --threads=N --gcthreads=G,1 dev/scripts/kim234_gradient/check.jl <stage> <out>
# Submit through check.sh beside this file, from a detached worktree at a pushed commit.
#
# The block (Decision log (from 2026-12-05), 2026-12-20): KIM-186's six block constants
# and the next 14 by S_default (dev/scripts/fullcell_variance/results/indices.tsv), 20
# named constants: 6 CME and 14 ODE.
#
# The objective for the mean-field checks: KIM-195's Gaussian misfit over every state at
# the whole-minute saves, ℓ = −Σ_i Σ_s (x_s(t_i) − d_si)² w_si / 2, w = 1/max(d, 1), with
# data d from the mean field at θ_data = 1 − 0.05·(−1)^b on the block (the opposite sign
# pattern of θ*), solved at the same tolerances as the check.
#
# The checks, fixed in this header before any number was read (commit 1 of the stage):
#   (e1) `dual`: at θ* = 1 + 0.05·(−1)^b on the block, tight tolerances (abstol 1e-14,
#        reltol 1e-12), over 300 s: the VJP against ForwardDiff through
#        `solve_syn3a_mean_field` under dual θ (two passes of width 10, run side by side),
#        max|g_adj − g_dual| ≤ 1e-6·max|g_dual|.
#   (e2) `fd`: at the published θ (all ones) and at θ*, same tolerances and window: the
#        VJP against central differences on all 20 coordinates, step h·θ_b for h = 1e-4
#        and h = 1e-3; coordinate b passes if |g_adj − FD| ≤ 1e-6·max|g_adj| at either
#        step (both are reported). Every coordinate at both points must pass.
#   (f)  `devcmp`: KIM-227's script (devref.jl: levers.jl and adjoint.jl on KIM-195's
#        model, loaded on main's stack in this process) against src, on the coordinates
#        where the parameterisations coincide (Decision log, 2026-12-20). KIM-195's BOTH
#        ranking at B = 20 (its run2/ranking.jls): 10 reaction-rate coordinates (GE) and
#        10 ODE constants (MET). Data: KIM-195's model at θ*_dev = 0.05·(−1)^b on that
#        block (its `simulate`), w = 1/max(d, 1). Gradient at θ_dev = 0, the published
#        model, where both models are the same: KIM-227's `gradient_adjoint` (coloured
#        Jacobian) and src's VJP with `per_reaction = true, log = true`; GE coordinate j is
#        src's dlogk[j], MET coordinate i is src's ∂ℓ/∂log θ of that ODE constant. Tight
#        tolerances, 300 s. First the two models are checked to be the same (species,
#        reactions, x0, the ODE constants by name). Pass: max|g_src − g_dev| ≤
#        1e-8·max|g_dev|.
#   (g)  `factor`: KIM-185's 455-gene stand-in factor (its run's data.jls), 200 cells, 52
#        windows, at its own pools: src's value equals KIM-185's density −1557198.882524
#        (job 21665221) to 1e-11 relative [amended post hoc, 2026-12-20, after job
#        24581061: KIM-185's density is the factor plus its `log_prior(d, x)`, which the
#        first version left out, so src's value + log_prior is compared]; src's ∂ℓ/∂k (transcript_rate_gradient) and
#        ∂ℓ/∂P (transcript_pool_gradient with KIM-185's rate law) against KIM-228's
#        pool_gradient.jl run in this process, and ∂ℓ/∂P against KIM-228's archived
#        pool_gradient.tsv (run1, serial stage, job 22002728), each to 1e-10·max|ref|; 16 workers equal
#        1 worker bit for bit.
#   time (the gate, Decision log 2026-12-20): one whole milan node, --threads=17
#        --gcthreads=8,1, the block at the published θ, KIM-194's working tolerances
#        (1e-6/1e-8, coloured), the full window (3150 s, 52 saves). The composite as
#        KIM-194 assembled it: the forward store, then KIM-185's factor on all 200 cells
#        and 455 genes reading its pools from the mean field's saves (src's rate gradient
#        on 16 workers and the pool layer), then the VJP with the misfit's jumps plus the
#        factor's pool jumps. A warm-up, then NREPEAT = 3 repeats; the median wall time
#        must lie within ±20% of 25.4 s (PR #246, job 24080687). The split forward /
#        factor / backward is reported beside #246's 6.2 / 1.3 / 17.9 s, not gated.
#
#   fddiag (post hoc, 2026-12-20, after job 24581059, reported, not gated): (e2) failed on
#        one of its 40 rows, FBA.kcatF at the published θ (6.0e-6 at h = 1e-4, 6.2e-4 at
#        h = 1e-3: the error falls 100× for a 10× step, as h² truncation does). The same
#        point, data and tolerances, that coordinate at h = 1e-5, 3e-5, 1e-4, 3e-4, 1e-3,
#        and the h² extrapolation g ≈ (h₁²D(h₂) − h₂²D(h₁))/(h₁² − h₂²) from each adjacent
#        pair, beside the VJP. It does not change (e2)'s rule or verdict. After job 24583633
#        it also takes that coordinate's derivative under a width-1 dual at the same point.
#
# SMOKE=1: the windows cut to 120 s (time: 300 s), the factor to 3 cells and 12 genes,
# FD on 3 coordinates, 2 repeats. A plumbing pass, never a result.

using InferCell
using InferCell: syn3a_model, syn3a_param_names, build_syn3a_mean_field, solve_syn3a_mean_field,
                 syn3a_forward_store, syn3a_mean_field_vjp, syn3a_block, syn3a_adjoint_setup,
                 syn3a_surface!, syn3a_cell_volume, transcript_rate_gradient, transcript_pool_gradient,
                 SYN3A_NA
using ForwardDiff
using Serialization
using Printf
using Statistics: median
using Dates
import LinearSolve, OrdinaryDiffEq

const SMOKE = get(ENV, "SMOKE", "0") == "1"
const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const TIGHT = (abstol = 1e-14, reltol = 1e-12)
const WORK = (abstol = 1e-6, reltol = 1e-8)
const T_CHECK = SMOKE ? 120.0 : 300.0
const T_TIME = SMOKE ? 300.0 : 3150.0
const DUAL_RTOL = 1e-6
const FD_RTOL = 1e-6
const FD_HS = (1e-4, 1e-3)
const DEV_RTOL = 1e-8
const DENSITY = -1557198.882524
const DENSITY_REL = 1e-11
const FACTOR_RTOL = 1e-10
const KIM185_RUN = "/fred/oz022/tkimpson/infercell-kim185-2026-11-26/run"
const KIM228_TSV = joinpath(REPO, "dev", "scripts", "fullcell_chain_cost", "transcript", "results", "run1", "pool_gradient.tsv")
const TIME_REF = 25.4
const TIME_TOL = 0.20
const NREPEAT = SMOKE ? 2 : 3
const W_MAX = 16

say(s...) = (println(Dates.format(now(), "HH:MM:SS"), "  ", s...); flush(stdout))
maxrel(a, b) = maximum(abs.(a .- b)) / maximum(abs, b)

function environment()
    commit = readchomp(`git -C $REPO rev-parse HEAD`)
    dirty = !isempty(readchomp(`git -C $REPO status --porcelain -- src dev/scripts/kim234_gradient Project.toml Manifest.toml`))
    return (commit = commit, dirty = dirty, job = get(ENV, "SLURM_JOB_ID", "none"), host = gethostname(),
            threads = Threads.nthreads(), gc = Threads.ngcthreads(), julia = string(VERSION),
            ode = string(pkgversion(OrdinaryDiffEq)), linsolve = string(pkgversion(LinearSolve)),
            fd = string(pkgversion(ForwardDiff)), smoke = SMOKE)
end

function header(io, stage, env)
    println(io, "# KIM-234 `$stage`", SMOKE ? " (SMOKE: a plumbing pass, not a result)" : "")
    println(io)
    println(io, "- commit `$(env.commit)`$(env.dirty ? " (tree dirty)" : ""); job $(env.job) on $(env.host)")
    println(io, "- Julia $(env.julia), OrdinaryDiffEq $(env.ode), LinearSolve $(env.linsolve), ForwardDiff $(env.fd)")
    println(io, "- threads $(env.threads), GC threads $(env.gc)")
    println(io)
end

# ---------------------------------------------------------------------------------------
# The block and the objective

"KIM-186's top 20 by S_default; the first six must be its block."
function block20(m)
    rows = [split(l, '\t') for l in readlines(joinpath(REPO, "dev", "scripts", "fullcell_variance", "results", "indices.tsv"))[2:end]]
    order = sortperm([parse(Float64, r[3]) for r in rows]; rev = true)
    top = rows[order[1:20]]
    all(r[16] == "true" for r in top[1:6]) && count(r -> r[16] == "true", rows) == 6 ||
        error("the top six by S_default are not KIM-186's block")
    names = String[r[1] for r in top]
    return names, syn3a_block(names; m)
end

θstar(n, blk; s = 1) = (θ = ones(n); θ[blk] .= [1 + s * 0.05 * (-1)^b for b in eachindex(blk)]; θ)

function make_data(mf, blk, tend, tol)
    θd = θstar(length(syn3a_param_names(mf.model)), blk; s = -1)
    r = solve_syn3a_mean_field(mf; θ = θd, tend, tol...)
    d = r.saves
    return (d = d, w = [1 ./ max.(s, 1.0) for s in d])
end

function misfit(saves, data)
    ℓ = zero(eltype(first(saves)))
    for (i, u) in enumerate(saves)
        @inbounds for s in eachindex(u)
            r = u[s] - data.d[i][s]
            ℓ -= r * r * data.w[i][s] / 2
        end
    end
    return ℓ
end
misfit_jumps(saves, data) = [-(saves[i] .- data.d[i]) .* data.w[i] for i in eachindex(saves)]

ℓ_at(mf, θ, data, tend, tol) = misfit(solve_syn3a_mean_field(mf; θ, tend, tol...).saves, data)

function vjp_at(mf, θ, blk, data, tend, tol; kw...)
    fwd = syn3a_forward_store(mf, θ; tend, tol...)
    r = syn3a_mean_field_vjp(fwd, blk, misfit_jumps(fwd.saves, data); kw...)
    return (; r..., value = misfit(fwd.saves, data))
end

# ---------------------------------------------------------------------------------------
# (e1) the VJP against dual θ

function stage_dual(out, env)
    m = syn3a_model(); mf = build_syn3a_mean_field(m)
    names, blk = block20(m)
    n = length(syn3a_param_names(m))
    data = make_data(mf, blk, T_CHECK, TIGHT)
    θ = θstar(n, blk)
    ta = @elapsed ga = vjp_at(mf, θ, blk, data, T_CHECK, TIGHT)
    say(@sprintf("VJP: %.1f s, steps %s", ta, ga.steps))
    passes = [1:10, 11:20]
    parts = Vector{Vector{Float64}}(undef, 2)
    td = @elapsed @sync for (q, idx) in enumerate(passes)
        Threads.@spawn begin
            f(u) = (th = convert(Vector{eltype(u)}, θ); th[blk[idx]] .= u; ℓ_at(mf, th, data, T_CHECK, TIGHT))
            cfg = ForwardDiff.GradientConfig(f, θ[blk[idx]], ForwardDiff.Chunk{10}())
            parts[q] = ForwardDiff.gradient(f, θ[blk[idx]], cfg)
        end
    end
    gd = vcat(parts...)
    rel = maxrel(ga.grad, gd)
    pass = rel <= DUAL_RTOL
    say(@sprintf("dual: %.1f s; max|Δg|/max|g| %.3e  %s", td, rel, pass ? "PASS" : "FAIL"))
    serialize(joinpath(out, "dual.jls"), (env = env, names = names, blk = blk, θ = θ, adj = ga.grad, dual = gd, rel = rel,
                                          pass = pass, adj_s = ta, dual_s = td, steps = ga.steps))
    open(joinpath(out, "dual.md"), "w") do io
        header(io, "dual", env)
        println(io, "(e1): the VJP against dual θ through `solve_syn3a_mean_field`, at θ* on the block, abstol $(TIGHT.abstol), " *
                    "reltol $(TIGHT.reltol), over $(T_CHECK) s. Criterion (fixed before any number): max|Δg| ≤ $DUAL_RTOL·max|g_dual|.")
        println(io)
        println(io, "| b | constant | VJP | dual | \\|Δ\\|/max\\|g\\| |")
        println(io, "|---|---|---|---|---|")
        s = maximum(abs, gd)
        for b in eachindex(blk)
            println(io, @sprintf("| %d | `%s` | %.12e | %.12e | %.2e |", b, names[b], ga.grad[b], gd[b], abs(ga.grad[b] - gd[b]) / s))
        end
        println(io, @sprintf("\nVJP %.1f s (steps forward/backward %s); dual %.1f s (two passes of width 10, side by side).", ta, ga.steps, td))
        println(io, @sprintf("\n**max|Δg|/max|g| = %.3e: %s**", rel, pass ? "PASS" : "FAIL"))
    end
    pass || error("(e1) failed")
end

# ---------------------------------------------------------------------------------------
# (e2) the VJP against central differences

function stage_fd(out, env)
    m = syn3a_model(); mf = build_syn3a_mean_field(m)
    names, blk = block20(m)
    n = length(syn3a_param_names(m))
    data = make_data(mf, blk, T_CHECK, TIGHT)
    coords = SMOKE ? (1:3) : eachindex(blk)
    rows = []
    allpass = true
    for (label, θ) in (("published", ones(n)), ("θ*", θstar(n, blk)))
        ga = vjp_at(mf, θ, blk, data, T_CHECK, TIGHT)
        jobs = [(b, h, sg) for b in coords for h in FD_HS for sg in (1, -1)]
        vals = Vector{Float64}(undef, length(jobs))
        t = @elapsed Threads.@threads :dynamic for q in eachindex(jobs)
            b, h, sg = jobs[q]
            th = copy(θ); th[blk[b]] += sg * h * θ[blk[b]]
            vals[q] = ℓ_at(mf, th, data, T_CHECK, TIGHT)
        end
        lookup = Dict(jobs[q] => vals[q] for q in eachindex(jobs))
        s = maximum(abs, ga.grad)
        for b in coords
            fds = [(lookup[(b, h, 1)] - lookup[(b, h, -1)]) / (2 * h * θ[blk[b]]) for h in FD_HS]
            errs = [abs(ga.grad[b] - f) / s for f in fds]
            ok = minimum(errs) <= FD_RTOL
            allpass &= ok
            push!(rows, (point = label, b = b, name = names[b], adj = ga.grad[b], fd = fds, errs = errs, pass = ok))
            say(@sprintf("%s b=%d %-36s adj % .10e FD(1e-4) % .10e (%.1e) FD(1e-3) % .10e (%.1e) %s", label, b, names[b],
                         ga.grad[b], fds[1], errs[1], fds[2], errs[2], ok ? "pass" : "FAIL"))
        end
        say(@sprintf("%s: %d central differences in %.1f s", label, length(jobs), t))
    end
    serialize(joinpath(out, "fd.jls"), (env = env, names = names, blk = blk, rows = rows, pass = allpass))
    open(joinpath(out, "fd.md"), "w") do io
        header(io, "fd", env)
        println(io, "(e2): the VJP against central differences (step h·θ_b), abstol $(TIGHT.abstol), reltol $(TIGHT.reltol), " *
                    "over $(T_CHECK) s. Criterion (fixed before any number): each coordinate within $FD_RTOL·max|g_adj| at h = 1e-4 or h = 1e-3.")
        println(io)
        println(io, "| point | b | constant | VJP | FD h=1e-4 | err | FD h=1e-3 | err | pass |")
        println(io, "|---|---|---|---|---|---|---|---|---|")
        for r in rows
            println(io, @sprintf("| %s | %d | `%s` | %.10e | %.10e | %.1e | %.10e | %.1e | %s |", r.point, r.b, r.name, r.adj,
                                 r.fd[1], r.errs[1], r.fd[2], r.errs[2], r.pass))
        end
        println(io, "\n**", allpass ? "PASS" : "FAIL", "**")
    end
    allpass || error("(e2) failed")
end

function stage_fddiag(out, env)
    m = syn3a_model(); mf = build_syn3a_mean_field(m)
    names, blk = block20(m)
    n = length(syn3a_param_names(m))
    data = make_data(mf, blk, T_CHECK, TIGHT)
    b = findfirst(==("FBA.kcatF"), names)
    hs = (1e-5, 3e-5, 1e-4, 3e-4, 1e-3)
    θ = ones(n)
    ga = vjp_at(mf, θ, blk, data, T_CHECK, TIGHT)
    jobs = [(h, sg) for h in hs for sg in (1, -1)]
    vals = Vector{Float64}(undef, length(jobs))
    Threads.@threads :dynamic for q in eachindex(jobs)
        h, sg = jobs[q]
        th = copy(θ); th[blk[b]] += sg * h
        vals[q] = ℓ_at(mf, th, data, T_CHECK, TIGHT)
    end
    lk = Dict(jobs[q] => vals[q] for q in eachindex(jobs))
    D = [(lk[(h, 1)] - lk[(h, -1)]) / (2h) for h in hs]
    # A non-FD number at the same point: the derivative in that one coordinate under a
    # width-1 dual through `solve_syn3a_mean_field`, as (e1) does at θ*.
    td = @elapsed gdual = ForwardDiff.derivative(u -> (th = convert(Vector{typeof(u)}, θ); th[blk[b]] = u;
                                                        ℓ_at(mf, th, data, T_CHECK, TIGHT)), θ[blk[b]])
    say(@sprintf("dual at the published θ: %.10e (%.1f s)", gdual, td))
    s = maximum(abs, ga.grad)
    ext = [(hs[i]^2 * D[i + 1] - hs[i + 1]^2 * D[i]) / (hs[i]^2 - hs[i + 1]^2) for i in 1:(length(hs) - 1)]
    serialize(joinpath(out, "fddiag.jls"), (env = env, b = b, hs = hs, D = D, ext = ext, adj = ga.grad[b], scale = s, dual = gdual))
    open(joinpath(out, "fddiag.md"), "w") do io
        header(io, "fddiag", env)
        println(io, "Post hoc (see the header), reported, not gated: FBA.kcatF (b = $b) at the published θ, (e2)'s data and tolerances. " *
                    @sprintf("VJP %.10e; max|g| %.4e. ", ga.grad[b], s) *
                    @sprintf("Width-1 dual through `solve_syn3a_mean_field` (added after job 24583633): %.10e, %.2e from the VJP.",
                             gdual, abs(gdual - ga.grad[b]) / s))
        println(io)
        println(io, "| h | central difference | \\|Δ\\|/max\\|g\\| |")
        println(io, "|---|---|---|")
        for (h, d) in zip(hs, D)
            println(io, @sprintf("| %.0e | %.10e | %.2e |", h, d, abs(d - ga.grad[b]) / s))
        end
        println(io)
        println(io, "| pair | h² extrapolation | \\|Δ\\|/max\\|g\\| |")
        println(io, "|---|---|---|")
        for i in eachindex(ext)
            println(io, @sprintf("| %.0e, %.0e | %.10e | %.2e |", hs[i], hs[i + 1], ext[i], abs(ext[i] - ga.grad[b]) / s))
        end
    end
    print(read(joinpath(out, "fddiag.md"), String))
end

# ---------------------------------------------------------------------------------------
# (f) against KIM-227's script

function stage_devcmp(out, env)
    MF = Main.MF            # devref.jl, included at the top level before main (world age)
    md = Base.invokelatest(MF.get_model)
    m = syn3a_model(); mf = build_syn3a_mean_field(m)
    # The two models are the same model.
    same = (names = md.names == m.names, x0 = md.x0 == m.x0, ra = md.ra == m.ra, rb = md.rb == m.rb,
            ptr = md.ptr == m.ptr, row = md.row == m.row, coef = md.coef == m.coef,
            k = Dict(zip(md.ode.k_names, md.ode.k_default)) == Dict(zip(m.k_names, m.k_default)))
    say("models the same: ", same)
    all(values(same)) || error("KIM-195's model and src's differ")
    r = deserialize(joinpath(MF.K195_RUN, "ranking.jls"))
    B = 20
    dblk = Base.invokelatest(MF.make_block, md, r, :BOTH, B)
    ge = [j for j in 1:md.nr if dblk.cme_slot[j] > 0]
    met = [i for i in eachindex(dblk.k_slot) if dblk.k_slot[i] > 0]
    tight = Base.invokelatest(MF.Opts, TIGHT.abstol, TIGHT.reltol, first(Base.invokelatest(MF.lever_opts, md, "colour")).jac, nothing)
    sd, _, _ = Base.invokelatest(MF.simulate, md, dblk, Base.invokelatest(MF.θstar, B);
                                 tend = T_CHECK, abstol = TIGHT.abstol, reltol = TIGHT.reltol)
    D = reduce(hcat, sd)
    ddata = (d = D, w = 1 ./ max.(D, 1.0))
    td = @elapsed gdev = Base.invokelatest(MF.gradient_adjoint, md, dblk, ddata, zeros(B), tight; tend = T_CHECK)
    say(@sprintf("KIM-227's adjoint: %.1f s", td))
    # src at the published θ, the same data.
    names_met = md.ode.k_names[met]
    sblk = syn3a_block(names_met; m)
    data = (d = [D[:, i] for i in axes(D, 2)], w = [ddata.w[:, i] for i in axes(D, 2)])
    ts = @elapsed gs = vjp_at(mf, ones(length(syn3a_param_names(m))), sblk, data, T_CHECK, TIGHT;
                              per_reaction = true, log = true)
    say(@sprintf("src's VJP: %.1f s", ts))
    # Line the coordinates up: dev slot b ↔ src's.
    gsrc = zeros(B)
    for j in ge
        gsrc[dblk.cme_slot[j]] = gs.dlogk[j]
    end
    for (q, i) in enumerate(met)
        gsrc[dblk.k_slot[i]] = gs.grad[q]
    end
    g = gdev.grad
    rel = maxrel(gsrc, g)
    pass = rel <= DEV_RTOL
    say(@sprintf("max|g_src − g_dev|/max|g_dev| = %.3e  %s; |Δℓ| %.2e", rel, pass ? "PASS" : "FAIL", abs(gs.value - gdev.value)))
    serialize(joinpath(out, "devcmp.jls"), (env = env, same = same, ge = ge, met = met, names_met = names_met, dev = g,
                                            src = gsrc, rel = rel, pass = pass, dropped = MF.DROPPED))
    open(joinpath(out, "devcmp.md"), "w") do io
        header(io, "devcmp", env)
        println(io, "(f): KIM-227's `gradient_adjoint` (coloured Jacobian) on KIM-195's model against src's VJP, at the published " *
                    "model, on KIM-195's BOTH B = 20 block, abstol $(TIGHT.abstol), reltol $(TIGHT.reltol), over $(T_CHECK) s. " *
                    "Criterion (fixed before any number): max|g_src − g_dev| ≤ $DEV_RTOL·max|g_dev|.")
        println(io)
        println(io, "- The models are the same: ", join(["$k $(v)" for (k, v) in pairs(same)], ", "), ".")
        println(io, "- KIM-227's script loaded on main's stack, with these LinearSolve-3-only statements dropped (devref.jl):")
        foreach(s -> println(io, "  - `", s, "`"), MF.DROPPED)
        println(io, @sprintf("- |ℓ_src − ℓ_dev| = %.3e (ℓ_dev %.12e). KIM-227 %.1f s, src %.1f s.", abs(gs.value - gdev.value), gdev.value, td, ts))
        println(io)
        println(io, "| slot | coordinate | KIM-227 | src | \\|Δ\\|/max\\|g\\| |")
        println(io, "|---|---|---|---|---|")
        s = maximum(abs, g)
        lab = Dict{Int, String}()
        for j in ge; lab[dblk.cme_slot[j]] = "reaction $j (GE)"; end
        for (q, i) in enumerate(met); lab[dblk.k_slot[i]] = "`$(names_met[q])` (MET)"; end
        for b in 1:B
            println(io, @sprintf("| %d | %s | %.12e | %.12e | %.2e |", b, lab[b], g[b], gsrc[b], abs(g[b] - gsrc[b]) / s))
        end
        println(io, @sprintf("\n**max|Δg|/max|g| = %.3e: %s**", rel, pass ? "PASS" : "FAIL"))
    end
    pass || error("(f) failed")
end

# ---------------------------------------------------------------------------------------
# The factor: KIM-185's stand-in, through KIM-228's pool_gradient.jl

# KIM-228's pool_gradient.jl (with KIM-185's driver) as module TX, included at the top
# level before main when the stage needs it (world age).
load_tx() = Main.TX

"""KIM-185's factor on `cells` and `genes`, cut to its first M windows (KIM-194's
`factor`), with the whole factors over cells that src's call takes."""
function factor_for(TX, d; cells = axes(d.y, 1), genes = axes(d.y, 2), M = size(d.y, 3))
    g = collect(genes)
    dd = merge(d, (y = d.y[cells, g, 1:M], y0 = d.y0[g], kmax = d.kmax[g], μmin = d.μmin[g], genes = d.genes[g],
                   lens = d.lens[g], logS = d.logS[g], logS_ref = d.logS_ref[g], times = d.times[1:(M + 1)],
                   pools = d.pools[1:(M + 1)]))
    bs = Base.invokelatest(TX.blocks, dd)
    fs = Base.invokelatest(TX.whole_factors, dd)
    order = sortperm([sum(f.caps[1] for f in b.fs) for b in bs]; rev = true)
    return (bs = bs, fs = fs, d = dd, xf = vcat(dd.logS, log(dd.krnadeg)), order = order, M = M)
end

"src's factor gradient at pools P: the rates from KIM-185's rate law, then the rate gradient and the pool layer."
function src_factor(TX, F, P; workers = 1)
    S = exp.(F.xf[1:(end - 1)])
    kd = exp(F.xf[end])
    rate(g, j, p) = TX.rate_constants([S[g]], F.bs[g].times[j], F.bs[g].mod, p)[1]
    k = [rate(g, j, P[j]) for g in eachindex(F.bs), j in eachindex(P)]
    μ = kd ./ F.d.lens
    r = transcript_rate_gradient(F.fs, k, μ; workers)
    gP = transcript_pool_gradient(r.dk, rate, P)
    return (value = r.value, dk = r.dk, dμ = r.dμ, gP = gP)
end

function stage_factor(out, env)
    TX = load_tx()
    d = deserialize(joinpath(KIM185_RUN, "data.jls")).result
    F = SMOKE ? factor_for(TX, d; cells = 1:3, genes = 1:12) : factor_for(TX, d)
    P = [Vector{Float64}(p) for p in F.d.pools]
    t1 = @elapsed s1 = Base.invokelatest(src_factor, TX, F, P)
    tw = @elapsed sw = Base.invokelatest(src_factor, TX, F, P; workers = W_MAX)
    tw2 = @elapsed Base.invokelatest(src_factor, TX, F, P; workers = W_MAX)
    bitwise = s1.value == sw.value && s1.dk == sw.dk && s1.dμ == sw.dμ && s1.gP == sw.gP
    tt = @elapsed ref = Base.invokelatest(TX.pool_gradient, F.bs, F.d, F.xf, P; workers = W_MAX, order = F.order)
    prior = TX.log_prior(F.d, F.xf)
    dens = abs(s1.value + prior - DENSITY) / abs(DENSITY)
    dval = abs(s1.value - ref.value) / abs(ref.value)
    rk = maxrel(s1.dk, ref.Gk)
    rP = maxrel(s1.gP, ref.gP)
    tsv = [split(l, '\t') for l in readlines(KIM228_TSV)[2:end]]
    pools = ["M_atp_c", "M_ctp_c", "M_gtp_c", "M_utp_c"]
    gtsv = zeros(4, length(P))
    if !SMOKE
        for r in tsv
            gtsv[findfirst(==(r[3]), pools), parse(Int, r[1])] = parse(Float64, r[4])
        end
    end
    pnames = collect(String.(TX.TRANSCRIPTION_POOLS))
    pnames == pools || error("TRANSCRIPTION_POOLS order: $pnames")
    rT = SMOKE ? NaN : maxrel(s1.gP, gtsv)
    pass = bitwise && rk <= FACTOR_RTOL && rP <= FACTOR_RTOL && (SMOKE || (dens <= DENSITY_REL && rT <= FACTOR_RTOL))
    say(@sprintf("value %.6f + log_prior %.6f; value against KIM-228's %.2e", s1.value, prior, dval))
    say(@sprintf("density rel %.2e; ∂ℓ/∂k vs KIM-228 %.2e; ∂ℓ/∂P vs KIM-228 %.2e, vs its tsv %.2e; %d workers bitwise %s",
                 dens, rk, rP, rT, W_MAX, bitwise))
    say(@sprintf("src: 1 worker %.2f s, %d workers %.2f s (warm %.2f s); KIM-228's pool_gradient %d workers %.2f s",
                 t1, W_MAX, tw, tw2, W_MAX, tt))
    serialize(joinpath(out, "factor.jls"), (env = env, dens = dens, rk = rk, rP = rP, rT = rT, bitwise = bitwise, pass = pass,
                                            value = s1.value, gP = s1.gP, times = (t1 = t1, tw = tw, tw2 = tw2, tt = tt)))
    open(joinpath(out, "factor.md"), "w") do io
        header(io, "factor", env)
        println(io, "(g): KIM-185's stand-in factor ($(size(F.d.y, 1)) cells, $(length(F.bs)) genes, $(F.M) windows) at its own pools. " *
                    "Criteria (fixed before any number): value against KIM-185's density to $DENSITY_REL; ∂ℓ/∂k and ∂ℓ/∂P against " *
                    "KIM-228's pool_gradient.jl and its archived tsv to $FACTOR_RTOL·max|ref|; $W_MAX workers bitwise equal to 1.")
        println(io)
        println(io, @sprintf("- value %.6f, plus KIM-185's log_prior %.6f, against its density %.6f: %.2e relative", s1.value, prior, DENSITY, dens),
                " (amended post hoc after job 24581061, which left the prior out)")
        println(io, @sprintf("- value against KIM-228's pool_gradient value: %.2e relative", dval))
        println(io, @sprintf("- ∂ℓ/∂k against KIM-228's: %.2e; ∂ℓ/∂P against KIM-228's: %.2e; against `%s`: %.2e", rk, rP,
                             relpath(KIM228_TSV, REPO), rT))
        println(io, "- $W_MAX workers equal 1 worker bit for bit: $bitwise")
        println(io, @sprintf("- seconds: src 1 worker %.2f, %d workers %.2f (again %.2f); KIM-228's pool_gradient on %d workers %.2f",
                             t1, W_MAX, tw, tw2, W_MAX, tt))
        println(io, "\n**", pass ? "PASS" : "FAIL", "**")
    end
    pass || error("(g) failed")
end

# ---------------------------------------------------------------------------------------
# time: the composite on one node

ntp_index(m, TX) = [findfirst(==(String(s)), m.names) for s in TX.TRANSCRIPTION_POOLS]

"The 4 NTP pools (mM) the minute rebuilt at state x reads (KIM-194's pools_from_state, on src's model)."
function pools_from_state(m, x, ntp; first = false)
    y = copy(x)
    first || syn3a_surface!(y, m)
    V, _ = syn3a_cell_volume(y[m.i_cellsa])
    c = V * SYN3A_NA / 1000
    return [y[i] / c for i in ntp]
end

pool_reads(m, ntp) = sort(unique(vcat(ntp, first.(m.lipids), m.memprot)))

function pool_jump(m, x, ntp, Rp, w)
    f(xr) = (y = convert(Vector{eltype(xr)}, copy(x)); y[Rp] .= xr; sum(w .* pools_from_state(m, y, ntp)))
    j = zeros(length(x))
    j[Rp] .= ForwardDiff.gradient(f, x[Rp])
    return j
end

function composite(mf, blk, θ, data, F, TX, ntp, Rp, setup; workers = W_MAX)
    m = mf.model
    local fwd, fac, r
    tf = @elapsed fwd = syn3a_forward_store(mf, θ; tend = T_TIME, WORK...)
    tx = @elapsed begin
        P = vcat([pools_from_state(m, m.x0, ntp; first = true)], [pools_from_state(m, u, ntp) for u in fwd.saves])
        fac = src_factor(TX, F, P; workers)
        jumps = misfit_jumps(fwd.saves, data)
        for i in eachindex(fwd.saves)
            jumps[i] .+= pool_jump(m, fwd.saves[i], ntp, Rp, fac.gP[:, i + 1])
        end
    end
    tb = @elapsed r = syn3a_mean_field_vjp(fwd, blk, jumps; setup)
    return (grad = r.grad, wall = tf + tx + tb, forward = tf, factor = tx, backward = tb, steps = r.steps,
            value = misfit(fwd.saves, data) + fac.value)
end

function stage_time(out, env)
    TX = load_tx()
    m = syn3a_model(); mf = build_syn3a_mean_field(m)
    names, blk = block20(m)
    n = length(syn3a_param_names(m))
    θ = ones(n)
    data = make_data(mf, blk, T_TIME, WORK)
    d = deserialize(joinpath(KIM185_RUN, "data.jls")).result
    M = length(data.d)
    F = SMOKE ? factor_for(TX, d; cells = 1:3, genes = 1:12, M) : factor_for(TX, d; M)
    ntp = ntp_index(m, TX)
    Rp = pool_reads(m, ntp)
    setup = syn3a_adjoint_setup(mf, blk)
    tsetup = @elapsed syn3a_adjoint_setup(mf, blk)
    say("warm-up")
    Base.invokelatest(composite, mf, blk, θ, data, F, TX, ntp, Rp, setup)
    rows = [Base.invokelatest(composite, mf, blk, θ, data, F, TX, ntp, Rp, setup) for _ in 1:NREPEAT]
    for (q, r) in enumerate(rows)
        say(@sprintf("repeat %d: %.2f s (forward %.2f, factor %.2f, backward %.2f), steps %s", q, r.wall, r.forward, r.factor,
                     r.backward, r.steps))
    end
    med = median(r.wall for r in rows)
    lo, hi = TIME_REF * (1 - TIME_TOL), TIME_REF * (1 + TIME_TOL)
    pass = lo <= med <= hi
    same = all(r.grad == rows[1].grad for r in rows)
    cot = try readchomp(`squeue -h -w $(gethostname()) -o "%i %u %C %j"`) catch e; sprint(showerror, e) end
    say(@sprintf("median %.2f s against %.1f s ± %d%%: %s; repeats bitwise equal %s", med, TIME_REF, round(Int, 100TIME_TOL),
                 pass ? "PASS" : "FAIL", same))
    serialize(joinpath(out, "time.jls"), (env = env, names = names, rows = rows, median = med, pass = pass, same = same,
                                          setup_s = tsetup, cotenants = cot))
    open(joinpath(out, "time.md"), "w") do io
        header(io, "time", env)
        println(io, "The composite gradient on the B = 20 block at the published θ, abstol $(WORK.abstol), reltol $(WORK.reltol), " *
                    "coloured, over $(T_TIME) s ($M saves); the factor on $(size(F.d.y, 1)) cells and $(length(F.bs)) genes, " *
                    "$W_MAX workers. Gate (Decision log 2026-12-20, fixed before any number): the median within ±$(round(Int, 100TIME_TOL))% " *
                    "of $TIME_REF s, i.e. [$(round(lo; digits = 2)), $(round(hi; digits = 2))] s.")
        println(io)
        println(io, "| repeat | wall (s) | forward | factor | backward | steps fwd/bwd |")
        println(io, "|---|---|---|---|---|---|")
        for (q, r) in enumerate(rows)
            println(io, @sprintf("| %d | %.2f | %.2f | %.2f | %.2f | %s |", q, r.wall, r.forward, r.factor, r.backward, r.steps))
        end
        println(io, "\nPR #246's split, for comparison (not gated): forward 6.2, factor 1.3, backward 17.9 s. ",
                @sprintf("The adjoint's fixed setup (`syn3a_adjoint_setup`, once per block) took %.2f s and is outside the timed composite.", tsetup))
        println(io, "\nRepeats bitwise equal: $same. Other jobs on the node: `$(replace(cot, '\n' => "; "))`")
        println(io, @sprintf("\n**median %.2f s: %s**", med, pass ? "PASS" : "FAIL"))
    end
    pass || error("time gate failed")
end

# ---------------------------------------------------------------------------------------

function main()
    length(ARGS) == 2 || error("usage: check.jl <dual|fd|fddiag|devcmp|factor|time> <out>")
    stage, out = ARGS
    mkpath(out)
    env = environment()
    say("KIM-234 $stage on $(env.host), job $(env.job), $(env.threads) threads, commit $(env.commit)$(env.dirty ? " (dirty)" : "")")
    f = Dict("dual" => stage_dual, "fd" => stage_fd, "fddiag" => stage_fddiag, "devcmp" => stage_devcmp, "factor" => stage_factor, "time" => stage_time)
    haskey(f, stage) || error("unknown stage $stage")
    Base.invokelatest(f[stage], out, env)
    say("done")
end

# What the stage needs from the dev scripts, loaded before main runs (world age).
const _STAGE = isempty(ARGS) ? "" : ARGS[1]
_STAGE == "devcmp" && include(joinpath(@__DIR__, "devref.jl"))
_STAGE in ("factor", "time") && @eval module TX
    include($(joinpath(REPO, "dev", "scripts", "fullcell_chain_cost", "transcript", "pool_gradient.jl")))
end

main()

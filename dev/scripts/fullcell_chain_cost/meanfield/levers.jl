# KIM-227: the mean-field gradient's levers on KIM-195's full-cell system, each timed
# beside KIM-195's own gradient in the same job.
#
# Usage: julia --project=dev/scripts/fullcell_route_cost \
#            dev/scripts/fullcell_chain_cost/meanfield/levers.jl <stage> <out>
# Submit through levers.sh, from a detached worktree at a pushed commit. Julia 1.11.9.
#
# KIM-195's model.jl and route_cost_meanfield.jl are included unchanged (the latter
# includes the former, and runs its own main() only as a program). Nothing here adds a
# method to their functions or types: a lever is a new type or a new keyword of this
# file's own solve loop, so KIM-195's gradient in the same process stays KIM-195's.
#
# The objective is KIM-195's (route_cost_meanfield.jl's header): a Gaussian misfit over
# every state at the 52 minute saves, against the solution at θ = 0 (its make_data, at
# the working tolerances), at θ*_b = 0.05·(−1)^b, on KIM-195's GE and MET blocks.
#
# Stages (each writes <out>/<stage>.md and <stage>.jls):
#   baseline   the ranking recomputed and checked against KIM-195's (run2/ranking.jls);
#              for GE and MET at B = 20, KIM-195's own gradient_passes and this file's
#              loop at its defaults, interleaved, NREPEAT each: seconds, steps per pass,
#              the two gradients against each other and against KIM-195's job 21842557
#              (run2/time.jls); the primal at θ* (its steps are what a value-only norm
#              aims at); one pass at widths 1, 2, 5 and 10 (seconds and steps), since
#              with no core cap a gradient's wall-clock is its slowest pass
#   reference  the log-density and gradient at tight tolerances (1e-14/1e-12) over the
#              whole window, for GE and MET at B = 20, at the five points of the
#              tolerance table: θ = 0, θ*, and three points in a 0.1 box (POINTS); the
#              data serialized with them. Every lever's gradient error is read against it.
# SMOKE=1: the window cut to 300 s and 2 repeats; a plumbing pass, never a result.

include(joinpath(@__DIR__, "..", "..", "fullcell_route_cost", "route_cost_meanfield.jl"))

const K195_RUN = "/fred/oz022/tkimpson/infercell-kim195-2026-11-27/run2"   # jobs 21842554–60
const K195_TIME_JOB = "21842557"
const WIDTHS = (1, 2, 5, 10)
const B_MAIN = 20
const TIGHT = (abstol = ABSTOL_TIGHT, reltol = RELTOL_TIGHT)

# ---------------------------------------------------------------------------------------
# This file's solve loop. At its defaults it is KIM-195's simulate step for step: the same
# rebuilds, RHS, Jacobian, prototype, solver and solve keywords. The levers enter as
# keywords: `jac` (a constructor from the SegRHS to the Jacobian callable) and `norm`
# (an internalnorm, or nothing for the solver's default).

struct Opts
    abstol::Float64
    reltol::Float64
    jac::Any            # f::SegRHS -> callable (J, x, p, t)
    norm::Any           # nothing, or (u, t) -> Real
end
Opts(; abstol = ABSTOL, reltol = RELTOL, jac = SegJac, norm = nothing) = Opts(abstol, reltol, jac, norm)

function simulate2(m::Model, blk::Block, θ, o::Opts; tend = T_END)
    T = eltype(θ) <: Dual ? eltype(θ) : Float64
    x = convert(Vector{T}, copy(m.x0))
    kode = ode_constants(m, blk, θ)
    saves = Vector{Vector{T}}()
    st = Stats()
    t0 = 0.0
    nk = o.norm === nothing ? (;) : (internalnorm = o.norm,)
    for (s, t1) in enumerate(segment_ends(tend))
        mn = rebuild!(x, m, blk, θ, kode; first = s == 1, smooth = true)
        f = SegRHS(m, mn)
        fun = ODEFunction{true, SciMLBase.FullSpecialize}(f; jac = o.jac(f),
                                                         jac_prototype = copy(m.proto), tgrad = seg_tgrad!)
        prob = ODEProblem(fun, x, (t0, t1))
        sol = solve(prob, solver(T); abstol = o.abstol, reltol = o.reltol, maxiters = MAXITERS,
                    dense = false, save_everystep = false, save_start = false, nk...)
        SciMLBase.successful_retcode(sol) || error("segment $(s) ($(t0)–$(t1) s): $(sol.retcode)")
        addstats!(st, sol.stats)
        x = copy(sol.u[end])
        issave(t1) && push!(saves, copy(x))
        t0 = t1
    end
    return saves, x, st
end

function objective2(m, blk, data, θ, o::Opts; kw...)
    saves, _, st = simulate2(m, blk, θ, o; kw...)
    ℓ = zero(eltype(θ))
    for (i, u) in enumerate(saves)
        @inbounds for s in eachindex(u)
            r = u[s] - data.d[s, i]
            ℓ -= r * r * data.w[s, i] / 2
        end
    end
    return ℓ, st
end

passes_w(B, W) = [i:min(i + W - 1, B) for i in 1:W:B]
seed_w(θ, idx, ::Val{W}) where {W} =
    [Dual{TAG}(θ[i], Partials(ntuple(c -> (c <= length(idx) && idx[c] == i) ? 1.0 : 0.0, Val(W)))) for i in eachindex(θ)]

function dual_pass2(m, blk, data, θ, idx, o::Opts; width = CHUNK, kw...)
    t = @elapsed begin
        v, st = objective2(m, blk, data, seed_w(θ, idx, Val(width)), o; kw...)
    end
    return (value = value(v), partials = collect(partials(v))[1:length(idx)], seconds = t, stats = st)
end

function gradient2(m, blk, data, θ, o::Opts; width = CHUNK, kw...)
    ps = passes_w(length(θ), width)
    out = Vector{Any}(undef, length(ps))
    wall = @elapsed for c in eachindex(ps)
        out[c] = dual_pass2(m, blk, data, θ, ps[c], o; width, kw...)
    end
    g = zeros(length(θ))
    for (c, idx) in enumerate(ps)
        g[idx] .= out[c].partials
    end
    return (grad = g, wall = wall, passes = out, value = out[1].value)
end

nsteps(st) = get(st, :naccept, 0) + get(st, :nreject, 0)
maxrel(a, b) = maximum(abs.(a .- b)) / maximum(abs, b)

"""The five points of the tolerance table: θ = 0, θ*, and three points in [−0.1, 0.1]^B,
from a fixed integer hash (no RNG, so no stream depends on a library version)."""
function points(B)
    box(k) = [0.1 * (((b * 7919 + k * 104729) % 1000) / 500 - 1) for b in 1:B]
    return [(:zero, zeros(B)), (:star, θstar(B)), (:box1, box(1)), (:box2, box(2)), (:box3, box(3))]
end

# ---------------------------------------------------------------------------------------
# Output

function header2(io, stage, env)
    println(io, "# KIM-227 `$stage`", SMOKE ? " (SMOKE: a plumbing pass, not a result)" : "")
    println(io)
    println(io, "- job $(env.job) on $(env.host), $(env.cpu); Julia $(env.julia); LinearSolve $(env.linearsolve)")
    println(io, "- InferCell $(env.infercell); syn3a-ensemble $(env.syn3a) (data/model unmodified)")
    println(io, "- threads $(env.threads), BLAS threads $(env.blas), GC threads $(env.ngc)")
    println(io, "- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–$(env.t_end) s " *
                "in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)")
    println(io)
end

function blocks_checked(m, env)
    r = rank_blocks(m)
    k195 = deserialize(joinpath(K195_RUN, "ranking.jls"))
    same = r.ge == k195.ge && r.met == k195.met
    say("ranking recomputed: GE and MET orders equal to KIM-195's run2/ranking.jls: $same")
    # Under SMOKE the window is 300 s, so the ranking is over a different integral.
    same || SMOKE || error("the ranking differs from KIM-195's")
    SMOKE && (r = deserialize(joinpath(K195_RUN, "ranking.jls")))
    return (ge = r.ge, met = r.met), same
end

# ---------------------------------------------------------------------------------------
# Stages

function stage_baseline(out)
    env = environment()
    say("baseline on $(env.host) ($(env.cpu)), job $(env.job)")
    m = get_model()
    r, rank_same = blocks_checked(m, env)
    k195 = deserialize(joinpath(K195_RUN, "time.jls"))
    k195row(place) = only(filter(x -> x.place == place && x.B == B_MAIN, k195.rows))
    o = Opts()
    rows = Any[]
    for place in (:GE, :MET)
        blk = make_block(m, r, place, B_MAIN)
        data = make_data(m, blk)
        θ = θstar(B_MAIN)
        # Warm-up: one segment each, to compile.
        dw = make_data(m, blk; tend = T_WARM)
        gradient_passes(m, blk, dw, θ; tend = T_WARM); gradient2(m, blk, dw, θ, o; tend = T_WARM)
        # The primal at θ*: the step count a value-only norm aims at.
        tp = @elapsed (sp = simulate2(m, blk, θ, o))
        say(@sprintf("%s primal at θ*: %.3f s, %s", place, tp, statline(sp[3])))
        k_reps = Any[]; o_reps = Any[]
        for rep in 1:NREPEAT                       # interleaved: KIM-195's, then this loop's
            push!(k_reps, gradient_passes(m, blk, data, θ))
            push!(o_reps, gradient2(m, blk, data, θ, o))
            say(@sprintf("%s B = %d rep %d: KIM-195 %.3f s, this loop %.3f s", place, B_MAIN, rep,
                         k_reps[end].wall, o_reps[end].wall))
        end
        gk = k_reps[1].grad; go = o_reps[1].grad
        ksteps = [nsteps(p.stats) for p in k_reps[1].passes]; osteps = [nsteps(p.stats) for p in o_reps[1].passes]
        ref = k195row(place)
        refsteps = [nsteps(s) for s in ref.stats]
        loop_same = gk == go
        loop_steps_same = ksteps == osteps
        vs195 = SMOKE ? NaN : maxrel(gk, ref.grad)
        say(@sprintf("%s: KIM-195 median %.3f s, this loop median %.3f s; steps per pass %s vs %s (job %s: %s); loop gradient == KIM-195's %s; vs job %s max|Δ|/max|g| %.2e",
                     place, median(x.wall for x in k_reps), median(x.wall for x in o_reps), ksteps, osteps,
                     K195_TIME_JOB, refsteps, loop_same, K195_TIME_JOB, vs195))
        # Width scan: one pass of the first `w` parameters at each width, this loop.
        wid = Any[]
        for w in WIDTHS
            dual_pass2(m, blk, dw, θ, 1:w, o; width = w, tend = T_WARM)
            p = dual_pass2(m, blk, data, θ, 1:w, o; width = w)
            say(@sprintf("%s width %d: one pass %.3f s, %s", place, w, p.seconds, statline(p.stats)))
            push!(wid, (width = w, seconds = p.seconds, stats = p.stats, partials = p.partials))
        end
        push!(rows, (place = place, B = B_MAIN, primal_star_s = tp, primal_star = sp[3],
                     k195_walls = [x.wall for x in k_reps], loop_walls = [x.wall for x in o_reps],
                     k195_steps = ksteps, loop_steps = osteps, job_steps = refsteps, job_median = ref.median,
                     loop_same = loop_same, loop_steps_same = loop_steps_same, vs_job = vs195,
                     grad = gk, widths = wid))
    end
    serialize(joinpath(out, "baseline.jls"), (env = env, rank_same = rank_same, rows = rows))
    open(joinpath(out, "baseline.md"), "w") do io
        header2(io, "baseline", env)
        println(io, "Ranking recomputed, equal to KIM-195's (run2/ranking.jls): $rank_same.")
        println(io)
        println(io, "| block | B | KIM-195 gradient, median (s) | repeats (s) | this loop, median (s) | repeats (s) | " *
                    "job $K195_TIME_JOB median (s) | steps per pass: KIM-195 / this loop / job $K195_TIME_JOB | " *
                    "loop gradient == KIM-195's | vs job $K195_TIME_JOB, max\\|Δ\\|/max\\|g\\| | primal at θ* |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|---|")
        for x in rows
            println(io, @sprintf("| %s | %d | %.3f | %s | %.3f | %s | %.3f | %s / %s / %s | %s | %.2e | %.3f s, %s |",
                                 x.place, x.B, median(x.k195_walls), join((@sprintf("%.3f", w) for w in x.k195_walls), ", "),
                                 median(x.loop_walls), join((@sprintf("%.3f", w) for w in x.loop_walls), ", "),
                                 x.job_median, x.k195_steps, x.loop_steps, x.job_steps, x.loop_same, x.vs_job,
                                 x.primal_star_s, statline(x.primal_star)))
        end
        println(io)
        println(io, "One pass at each width (this loop, the first `width` parameters, one repeat):")
        println(io)
        println(io, "| block | width | seconds | stats |")
        println(io, "|---|---|---|---|")
        for x in rows, w in x.widths
            println(io, @sprintf("| %s | %d | %.3f | %s |", x.place, w.width, w.seconds, statline(w.stats)))
        end
    end
    say("wrote baseline.md")
end

function stage_reference(out, place::Symbol)
    env = environment()
    say("reference $place on $(env.host), job $(env.job), $(env.threads) threads")
    m = get_model()
    r = deserialize(joinpath(K195_RUN, "ranking.jls"))   # the baseline stage checks it is recomputed equal
    blk = make_block(m, r, place, B_MAIN)
    data = make_data(m, blk)                       # KIM-195's: at the working tolerances
    pts = points(B_MAIN)
    ps = passes(B_MAIN)
    jobs = [(i, c) for i in eachindex(pts) for c in eachindex(ps)]
    res = Vector{Any}(undef, length(jobs))
    Threads.@threads :dynamic for q in eachindex(jobs)
        i, c = jobs[q]
        res[q] = dual_pass(m, blk, data, pts[i][2], ps[c]; TIGHT...)
        say(@sprintf("%s %s pass %d: %.1f s, %s", place, pts[i][1], c, res[q].seconds, statline(res[q].stats)))
    end
    rows = Any[]
    for (i, (nm, θ)) in enumerate(pts)
        g = zeros(B_MAIN)
        qs = [q for q in eachindex(jobs) if jobs[q][1] == i]
        for q in qs
            g[ps[jobs[q][2]]] .= res[q].partials
        end
        push!(rows, (point = nm, θ = θ, value = res[qs[1]].value, grad = g,
                     seconds = [res[q].seconds for q in qs], stats = [res[q].stats for q in qs]))
    end
    serialize(joinpath(out, "reference_$(place).jls"), (env = env, place = place, data = data, tol = TIGHT, rows = rows))
    open(joinpath(out, "reference_$(place).md"), "w") do io
        header2(io, "reference $place", env)
        println(io, "abstol $(TIGHT.abstol), reltol $(TIGHT.reltol); B = $B_MAIN; data at the working tolerances " *
                    "($ABSTOL/$RELTOL), serialized with the rows.")
        println(io)
        println(io, "| point | log-density | max\\|g\\| | seconds per pass | pass 1 stats |")
        println(io, "|---|---|---|---|---|")
        for x in rows
            println(io, @sprintf("| %s | %.12e | %.6e | %s | %s |", x.point, x.value, maximum(abs, x.grad),
                                 join((@sprintf("%.1f", s) for s in x.seconds), ", "), statline(x.stats[1])))
        end
    end
    say("wrote reference_$(place).md")
end

function levers_main()
    length(ARGS) == 2 || error("usage: levers.jl <baseline|reference_GE|reference_MET> <out>")
    stage, out = ARGS[1], abspath(ARGS[2])
    mkpath(out)
    MODEL_REF[] = load_model()
    Base.invokelatest(levers_stage, stage, out)
end

function levers_stage(stage, out)
    stage == "baseline" ? stage_baseline(out) :
    stage == "reference_GE" ? stage_reference(out, :GE) :
    stage == "reference_MET" ? stage_reference(out, :MET) : error("unknown stage $stage")
end

if abspath(PROGRAM_FILE) == @__FILE__
    levers_main()
end

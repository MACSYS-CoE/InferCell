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
#   check_<L>  lever L (LEVERS): KIM-195's FD check through this loop with it; for a
#              coloured Jacobian also the Jacobian against the dense one (Float64 and
#              under duals); for the value-only norm also every dual pass's steps
#              against the primal's
#   time_<L>_<P>  KIM-195's gradient and lever L's, interleaved, on block P (GE, MET,
#              BOTH) at B = 10, 20 and 40
#   procs_<L>_<P>  item 5 (procs.jl): a gradient's passes one per worker process, under
#              lever L (none: this loop at its defaults), on block P
#   where      item 7: the primal at θ = 0, and which species sets each step
#   tol_<L>_<P>_<k>  item 6: tolerance pair TOLS[k] under lever L (none: this loop at its
#              defaults) on block P, at the reference's five points against it, and
#              the working tolerances at θ* in the same job as its pair
# The levers: colour (item 2, a coloured flux Jacobian), vnorm (item 3, the error norm
# on the values alone), colour_vnorm (both), adjoint (item 4, adjoint.jl: check_adjoint
# and time_adjoint_<P>), adjoint_a6 (item 8: the adjoint at abstol 1e-6, reltol 1e-8;
# time_adjoint_a6_<P> only).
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
# Lever (a), item 2: a coloured flux Jacobian

struct ColourTag end

"""A column colouring of the fluxes' Jacobian ∂V/∂y (rows the 175 fluxes, columns the
ODE species): two species share a colour only if no flux reads both (`o.reads`, the
structural pattern KIM-195's check found no entry outside). Greedy, largest-first."""
function flux_colouring(o)
    ns = length(o.cme)
    readers = [Int[] for _ in 1:ns]
    for (j, rs) in enumerate(o.reads), r in rs
        push!(readers[r], j)
    end
    order = sortperm(collect(zip(-length.(readers), 1:ns)))
    col = zeros(Int, ns)
    used = [Set{Int}() for _ in o.reads]
    for r in order
        c = 1
        while any(c in used[j] for j in readers[r]); c += 1; end
        col[r] = c
        for j in readers[r]; push!(used[j], c); end
    end
    for rs in o.reads   # valid: within every flux, its species have distinct colours
        length(unique(col[rs])) == length(rs) || error("colouring invalid")
    end
    return col, maximum(col)
end

"""KIM-195's SegJac with the fluxes' part from one evaluation of the fluxes under NC
seeded partials (the colours) instead of a dense ForwardDiff Jacobian."""
struct SegJacColour{F, NC}
    f::F
    colour::Vector{Int}
end
colour_jac(col, nc) = f -> SegJacColour{typeof(f), nc}(f, col)

"""The seeded fluxes' inputs y = x/c, species r carrying partial col[r]. The tag and the
number type are type parameters here, so the closure in it is concrete (as a local
`typeof` it captured them as DataType values: dynamic dispatch on every evaluation,
job 21913805's profile)."""
function colour_seed(::Type{Tg}, x::AbstractVector{T}, c, cme, col, ::Val{NC}) where {Tg, T, NC}
    return [Dual{Tg}(x[i] / c, Partials(ntuple(k -> k == col[r] ? one(T) : zero(T), Val(NC)))) for (r, i) in enumerate(cme)]
end

function (jf::SegJacColour{F, NC})(J, x, _, t) where {F, NC}
    m = jf.f.m; mn = jf.f.mn
    nz = nonzeros(J)
    fill!(nz, zero(eltype(nz)))
    @inbounds for j in 1:m.nr
        kj = mn.k[j]
        for e in m.ptr[j]:(m.ptr[j + 1] - 1)
            c = m.coef[e] * kj
            if m.rb[j] > 0
                nz[m.pos_a[e]] += c * x[m.rb[j]]
                nz[m.pos_b[e]] += c * x[m.ra[j]]
            else
                nz[m.pos_a[e]] += c
            end
        end
    end
    @inbounds for (q, (c, p, ch)) in enumerate(m.pay)
        _, dc, dp = pay_rate(x[c], p > 0 ? x[p] : zero(eltype(x)), p > 0)
        for (e, (r, d)) in enumerate(ch)
            sc, sp_ = m.pay_pos[q][e]
            nz[sc] += d * dc
            sp_ > 0 && (nz[sp_] += d * dp)
        end
    end
    o = m.ode
    col = jf.colour
    y = colour_seed(typeof(ForwardDiff.Tag(ColourTag(), eltype(x))), x, mn.c, o.cme, col, Val(NC))
    V = similar(y, promote_type(eltype(y), eltype(mn.p), eltype(mn.kode)), size(o.S, 2))
    o.flux!(V, y, mn.p, mn.kode)
    @inbounds for (slot, j, r, s) in m.ode_pos
        nz[slot] += s * partials(V[j])[col[r]]
    end
    return nothing
end

# ---------------------------------------------------------------------------------------
# Lever (b), item 3: the error norm on the values alone

const DEFAULT_NORM = OrdinaryDiffEq.OrdinaryDiffEqCore.DiffEqBase.ODE_DEFAULT_NORM

"""DiffEqBase's norm on duals is sqrt(v² + Σ p²), in the per-element scale and in the
error both, so a dual pass's steps depend on its partials and its width. This one is
DiffEqBase's default applied to the values: on Float64 it is the default call for call,
so a dual pass's step control sees what the primal's does."""
value_norm(u::Number, t) = DEFAULT_NORM(value(u), t)
value_norm(u::AbstractArray, t) = DEFAULT_NORM(value.(u), t)

const LEVERS = ("colour", "vnorm", "colour_vnorm")

"""Lever `name`'s options and a line saying what it is."""
function lever_opts(m, name)
    col, nc = flux_colouring(m.ode)
    name == "colour" && return Opts(; jac = colour_jac(col, nc)), "the coloured flux Jacobian ($nc colours)"
    name == "vnorm" && return Opts(; norm = value_norm), "the error norm on the values alone"
    name == "colour_vnorm" && return (Opts(; jac = colour_jac(col, nc), norm = value_norm),
                                      "the coloured flux Jacobian ($nc colours) and the error norm on the values alone")
    error("unknown lever $name")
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

"""The blocks are KIM-195's (run2/ranking.jls). The ranking recomputed here must give the
same blocks: its top maximum(BLOCKS) in GE and MET equal to KIM-195's. Further down the
order is roundoff among near-equal fluxes (job 21910753: GE's first difference at rank
2203 of 2365, fluxes equal to 14 digits), which no block reaches; the first difference
is reported. Under SMOKE the window is 300 s, a different integral, so it is reported
and not checked."""
function blocks_checked(m, env)
    r = rank_blocks(m)
    k195 = deserialize(joinpath(K195_RUN, "ranking.jls"))
    nb = maximum(BLOCKS)
    same = r.ge[1:nb] == k195.ge[1:nb] && r.met[1:nb] == k195.met[1:nb]
    fd(a, b) = something(findfirst(i -> a[i] != b[i], eachindex(a)), 0)
    say("ranking recomputed: top $nb of GE and MET equal to KIM-195's run2/ranking.jls: $same; " *
        "first difference in the full order: GE rank $(fd(r.ge, k195.ge)), MET rank $(fd(r.met, k195.met)) (0: none)")
    same || SMOKE || error("the recomputed blocks differ from KIM-195's")
    return (ge = k195.ge, met = k195.met), same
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
        println(io, "Blocks from KIM-195's ranking (run2/ranking.jls); recomputed here, its top $(maximum(BLOCKS)) equal to KIM-195's: $rank_same.")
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

"""The lever's Jacobian against the dense one: at x1 = x0 .+ 1 (KIM-195's reference
point, where every term is live), J against ForwardDiff's dense Jacobian of the RHS, row
by row (JAC_RTOL of the row's largest entry); then under a dual state (B = 20, the first
pass's seeds) on GE and MET, the coloured J's values and partials against SegJac's, row
by row. Returns the rows and a pass flag."""
function jac_against_dense(m, r, jac)
    x1 = parse.(Float64, readlines(joinpath(K195_RUN, "reference", "x1.csv")))
    blk0 = Block(m); kode0 = ode_constants(m, blk0, Float64[])
    xr = copy(x1); mn1 = rebuild!(xr, m, blk0, Float64[], kode0; first = true, smooth = false)
    f1 = SegRHS(m, mn1)
    Jc = copy(m.proto); jac(f1)(Jc, xr, nothing, 0.0)
    Jad = ForwardDiff.jacobian((d_, x_) -> f1(d_, x_, nothing, 0.0), zeros(m.n), xr)
    Jd = Matrix(Jc)
    rowrel = [(sc = maximum(abs, view(Jad, i, :)); sc > 0 ? maximum(abs.(view(Jd, i, :) .- view(Jad, i, :))) / sc : 0.0)
              for i in 1:m.n]
    out = Any[(case = "x1, Float64, vs ForwardDiff dense", max_row_rel = maximum(rowrel))]
    for place in (:GE, :MET)
        blk = make_block(m, r, place, B_MAIN)
        θd = seed(θstar(B_MAIN), 1:CHUNK)
        xd = convert(Vector{eltype(θd)}, copy(x1))
        mnd = rebuild!(xd, m, blk, θd, ode_constants(m, blk, θd); first = true, smooth = false)
        fd = SegRHS(m, mnd)
        A = similar(m.proto, eltype(θd)); B_ = similar(m.proto, eltype(θd))
        SegJac(fd)(A, xd, nothing, 0.0); jac(fd)(B_, xd, nothing, 0.0)
        worst_v = 0.0; worst_p = 0.0
        for i in 1:m.n
            ks = [k for c in 1:m.n for k in nzrange(A, c) if rowvals(A)[k] == i]
            isempty(ks) && continue
            sv = maximum(abs(value(nonzeros(A)[k])) for k in ks)
            sp = maximum(maximum(abs, partials(nonzeros(A)[k])) for k in ks)
            dv = maximum(abs(value(nonzeros(A)[k]) - value(nonzeros(B_)[k])) for k in ks)
            dp = maximum(maximum(abs, partials(nonzeros(A)[k]) .- partials(nonzeros(B_)[k])) for k in ks)
            sv > 0 && (worst_v = max(worst_v, dv / sv)); sp > 0 && (worst_p = max(worst_p, dp / sp))
        end
        push!(out, (case = "x1, duals ($place, B = $B_MAIN, pass 1), vs SegJac: values", max_row_rel = worst_v))
        push!(out, (case = "x1, duals ($place, B = $B_MAIN, pass 1), vs SegJac: partials", max_row_rel = worst_p))
    end
    return out, all(x.max_row_rel <= JAC_RTOL for x in out)
end

"""KIM-195's finite-difference check with this loop under options `o`: tight tolerances,
the first T_FD s, B = 20 at θ*, θ_1, θ_10 and θ_20 by central differences (h = FD_H) of
the same loop; pass if |dual − FD| ≤ FD_RTOL · max|g| over the block. Also the gradient
against KIM-195's own at the same tolerances. The blocks run as parallel tasks."""
function fd_check(m, r, o::Opts)
    ot = Opts(; abstol = ABSTOL_TIGHT, reltol = RELTOL_TIGHT, jac = o.jac, norm = o.norm)
    B = B_MAIN; θ = θstar(B); fdidx = [1, 10, 20]
    rows = Vector{Any}(undef, length(PLACEMENTS))
    Threads.@threads :dynamic for k in eachindex(PLACEMENTS)   # one task a block
        place = PLACEMENTS[k]
        blk = make_block(m, r, place, B)
        data = make_data(m, blk; abstol = ABSTOL_TIGHT, reltol = RELTOL_TIGHT, tend = T_FD)
        g = gradient2(m, blk, data, θ, ot; tend = T_FD)
        gk = gradient_passes(m, blk, data, θ; abstol = ABSTOL_TIGHT, reltol = RELTOL_TIGHT, tend = T_FD)
        cfd(b) = (e = zeros(B); e[b] = FD_H;
                  (first(objective2(m, blk, data, θ .+ e, ot; tend = T_FD)) -
                   first(objective2(m, blk, data, θ .- e, ot; tend = T_FD))) / (2FD_H))
        fdv = [cfd(b) for b in fdidx]
        scale = maximum(abs, g.grad)
        srel = [abs(g.grad[b] - fdv[i]) / scale for (i, b) in enumerate(fdidx)]
        vsk = maxrel(g.grad, gk.grad)
        say(@sprintf("FD %s: |Δ|/max|g| %s; vs KIM-195's gradient at the same tolerances %.2e",
                     place, join((@sprintf("%.2e", x) for x in srel), ", "), vsk))
        rows[k] = (place = place, idx = fdidx, dual = g.grad[fdidx], fd = fdv, scale = scale, scale_rel = srel,
                   vs_k195 = vsk, pass = maximum(srel) <= FD_RTOL)
    end
    return rows, all(x.pass for x in rows)
end

"""Each B in BLOCKS on one block: KIM-195's gradient and the lever's (this loop under
`o`, or `grad(blk, data, θ; tend)` when given), interleaved, NREPEAT each after a
one-segment warm-up."""
function paired_time(m, r, place, o::Opts; Bs = BLOCKS, width = CHUNK,
                     grad = (blk, data, θ; kw...) -> gradient2(m, blk, data, θ, o; width, kw...))
    rows = Any[]
    for B in Bs
        blk = make_block(m, r, place, B)
        data = make_data(m, blk)
        θ = θstar(B)
        dw = make_data(m, blk; tend = T_WARM)
        gradient_passes(m, blk, dw, θ; tend = T_WARM); grad(blk, dw, θ; tend = T_WARM)
        k_reps = Any[]; l_reps = Any[]
        for rep in 1:NREPEAT
            push!(k_reps, gradient_passes(m, blk, data, θ))
            push!(l_reps, grad(blk, data, θ))
            say(@sprintf("%s B = %d rep %d: KIM-195 %.3f s, lever %.3f s", place, B, rep, k_reps[end].wall, l_reps[end].wall))
        end
        x = (place = place, B = B, k195_walls = [y.wall for y in k_reps], lever_walls = [y.wall for y in l_reps],
             k195_steps = [nsteps(p.stats) for p in k_reps[1].passes], lever_steps = [nsteps(p.stats) for p in l_reps[1].passes],
             k195_grad = k_reps[1].grad, lever_grad = l_reps[1].grad, lever_vs_k195 = maxrel(l_reps[1].grad, k_reps[1].grad),
             k195_stats = [p.stats for p in k_reps[1].passes], lever_stats = [p.stats for p in l_reps[1].passes])
        say(@sprintf("%s B = %d: KIM-195 median %.3f s, lever median %.3f s (%.2f×); steps %s vs %s; lever vs KIM-195 %.2e",
                     place, B, median(x.k195_walls), median(x.lever_walls), median(x.k195_walls) / median(x.lever_walls),
                     x.k195_steps, x.lever_steps, x.lever_vs_k195))
        push!(rows, x)
    end
    return rows
end

function write_paired(io, rows)
    println(io, "| block | B | KIM-195, median (s) | repeats (s) | lever, median (s) | repeats (s) | speed-up | steps per pass, KIM-195 / lever | lever's gradient vs KIM-195's, max\\|Δ\\|/max\\|g\\| |")
    println(io, "|---|---|---|---|---|---|---|---|---|")
    for x in rows
        println(io, @sprintf("| %s | %d | %.3f | %s | %.3f | %s | %.2f× | %s / %s | %.2e |", x.place, x.B,
                             median(x.k195_walls), join((@sprintf("%.3f", w) for w in x.k195_walls), ", "),
                             median(x.lever_walls), join((@sprintf("%.3f", w) for w in x.lever_walls), ", "),
                             median(x.k195_walls) / median(x.lever_walls), x.k195_steps, x.lever_steps, x.lever_vs_k195))
    end
end

"""The value-only norm's step check: on GE and MET at B = 20 and θ*, every dual pass's
accepted and rejected steps against the primal's at the same θ (default norm), at the
working tolerances."""
function steps_against_primal(m, r, o::Opts)
    rows = Any[]
    ar(st) = (get(st, :naccept, 0), get(st, :nreject, 0))
    for place in (:GE, :MET)
        blk = make_block(m, r, place, B_MAIN)
        data = make_data(m, blk)
        θ = θstar(B_MAIN)
        _, _, sp = simulate2(m, blk, θ, Opts())
        g = gradient2(m, blk, data, θ, o)
        ps = [ar(p.stats) for p in g.passes]
        x = (place = place, primal = ar(sp), passes = ps, equal = all(==(ar(sp)), ps))
        say("steps $place: primal $(x.primal), dual passes $(x.passes): equal $(x.equal)")
        push!(rows, x)
    end
    return rows, all(x.equal for x in rows)
end

function stage_check(out, lever)
    env = environment()
    say("check_$lever on $(env.host), job $(env.job), $(Threads.nthreads()) threads")
    m = get_model(); r = deserialize(joinpath(K195_RUN, "ranking.jls"))
    o, desc = lever_opts(m, lever)
    nnzV = sum(length, m.ode.reads)
    jrows, jpass = o.jac === SegJac ? (Any[], true) : jac_against_dense(m, r, o.jac)
    foreach(x -> say(@sprintf("J %s: max per-row rel %.3e", x.case, x.max_row_rel)), jrows)
    srows, spass = o.norm === nothing ? (Any[], true) : steps_against_primal(m, r, o)
    frows, fpass = fd_check(m, r, o)
    # The steps' equality is item 3's result, reported, not a gate: a single flipped
    # accept must not hold back the timing jobs. The Jacobian and FD checks gate.
    pass = jpass && fpass
    serialize(joinpath(out, "check_$(lever).jls"), (env = env, lever = lever, desc = desc, nnz = nnzV,
                                                   jac = jrows, steps = srows, steps_equal = spass, fd = frows, pass = pass))
    open(joinpath(out, "check_$(lever).md"), "w") do io
        header2(io, "check_$lever", env)
        println(io, "Lever: $desc. Flux Jacobian: $(length(m.ode.reads)) fluxes × $(length(m.ode.cme)) ODE species, $nnzV structural non-zeros.")
        println(io)
        if !isempty(jrows)
            println(io, "| Jacobian check | max per-row rel | tolerance |"); println(io, "|---|---|---|")
            foreach(x -> println(io, @sprintf("| %s | %.3e | %g |", x.case, x.max_row_rel, JAC_RTOL)), jrows)
            println(io)
        end
        if !isempty(srows)
            println(io, "Steps (accepted, rejected) at θ*, B = $B_MAIN, abstol $ABSTOL, reltol $RELTOL (reported, not a gate):")
            println(io)
            println(io, "| block | primal | dual passes | equal |"); println(io, "|---|---|---|---|")
            foreach(x -> println(io, "| $(x.place) | $(x.primal) | $(join(x.passes, ", ")) | $(x.equal) |"), srows)
            println(io)
        end
        println(io, "KIM-195's FD check (abstol $ABSTOL_TIGHT, reltol $RELTOL_TIGHT, first $(T_FD) s, B = $B_MAIN at θ*, h = $FD_H):")
        println(io)
        println(io, "| block | θ | dual | FD | \\|Δ\\|/max\\|g\\| | vs KIM-195's gradient | pass |"); println(io, "|---|---|---|---|---|---|---|")
        for x in frows, (i, b) in enumerate(x.idx)
            println(io, @sprintf("| %s | %d | %.12e | %.12e | %.2e | %.2e | %s |", x.place, b, x.dual[i], x.fd[i], x.scale_rel[i], x.vs_k195, x.pass))
        end
        println(io, "\n**", pass ? "PASS" : "FAIL", "**")
    end
    say(pass ? "check_$lever PASS" : "check_$lever FAIL")
    pass || error("check_$lever failed")
end

function stage_time(out, lever, place)
    env = environment()
    say("time_$(lever)_$place on $(env.host), job $(env.job)")
    m = get_model(); r = deserialize(joinpath(K195_RUN, "ranking.jls"))
    if startswith(lever, "adjoint")
        o, d0 = lever_opts(m, "colour")
        desc = "the segment adjoint (adjoint.jl) with $d0; steps per pass are forward / backward"
        if lever == "adjoint_a6"      # item 8: tolerance pair 7, the fastest whose error is no larger than the working pair's, within the run-to-run spread (jobs 21927167, 21927175); a rule chosen after the results
            o = Opts(1e-6, RELTOL, o.jac, o.norm)
            desc *= "; abstol 1e-6, reltol $RELTOL (forward and backward reltol), KIM-195's gradient at abstol $ABSTOL"
        end
        rows = paired_time(m, r, place, o; grad = (blk, data, θ; kw...) -> gradient_adjoint(m, blk, data, θ, o; kw...))
    else
        o, desc = lever_opts(m, lever)
        rows = paired_time(m, r, place, o)
    end
    serialize(joinpath(out, "time_$(lever)_$(place).jls"), (env = env, lever = lever, desc = desc, rows = rows))
    open(joinpath(out, "time_$(lever)_$(place).md"), "w") do io
        header2(io, "time_$(lever)_$place", env)
        println(io, "Lever: $desc, this loop; KIM-195's gradient (abstol $ABSTOL, reltol $RELTOL) beside it in the same job, interleaved; chunk $CHUNK.")
        println(io)
        write_paired(io, rows)
    end
end

# ---------------------------------------------------------------------------------------
# Item 6: the tolerance–speed trade-off, no rule set in advance (Tom, 2026-11-29)

# 7 and 8 loosen abstol alone: the dATP pool, held at fractions of a count, sets 59% of
# the primal's error estimates (job 21916508, stage where), so abstol may be what costs.
const TOLS = ((1e-10, 1e-8), (1e-9, 1e-7), (1e-8, 1e-6), (1e-7, 1e-6), (1e-6, 1e-6), (1e-5, 1e-5),
              (1e-6, 1e-8), (1e-3, 1e-8),
              (1e-12, 1e-10))   # 9: tighter than working, to tell the adjoint's tolerance error from a floor
# The tight reference: jobs 21905338–9 (full window); under SMOKE, smoke1's (300 s).
const REF_RUN = joinpath("/fred/oz022/tkimpson/infercell-kim227-2026-11-29", SMOKE ? "smoke1" : "run1")

"""Tolerance pair TOLS[k] under lever `lever` ("none": this loop at its defaults) on block
`place`, B = 20: the gradient at each of the reference's five points, on the reference's
data, against the tight reference (log-density and gradient error), with seconds and
steps; then the working tolerances at θ* in the same job, as the pair for its seconds."""
function stage_tol(out, lever, place, k)
    env = environment()
    at, rt = TOLS[k]
    say("tol $lever $place $k ($at/$rt) on $(env.host), job $(env.job)")
    m = get_model(); r = deserialize(joinpath(K195_RUN, "ranking.jls"))
    ref = deserialize(joinpath(REF_RUN, "reference_$(place).jls"))
    blk = make_block(m, r, place, B_MAIN)
    # adjoint: the segment adjoint (adjoint.jl) with the coloured Jacobian; its backward
    # reltol is the pair's reltol
    o0 = lever == "none" ? Opts() : first(lever_opts(m, lever == "adjoint" ? "colour" : lever))
    o = Opts(at, rt, o0.jac, o0.norm)
    ow = Opts(ABSTOL, RELTOL, o0.jac, o0.norm)
    gf(data, θ, oo; kw...) = lever == "adjoint" ? gradient_adjoint(m, blk, data, θ, oo; kw...) : gradient2(m, blk, data, θ, oo; kw...)
    dw = make_data(m, blk; tend = T_WARM)
    gf(dw, θstar(B_MAIN), o; tend = T_WARM)
    rows = Any[]
    for x in ref.rows
        g = gf(ref.data, x.θ, o)
        sc = maximum(abs, x.grad)
        y = (point = x.point, value = g.value, ref_value = x.value, dlogp = abs(g.value - x.value),
             dgrad = maximum(abs.(g.grad .- x.grad)), ref_scale = sc, dgrad_rel = maximum(abs.(g.grad .- x.grad)) / sc,
             wall = g.wall, steps = [nsteps(p.stats) for p in g.passes], grad = g.grad)
        say(@sprintf("%s: %.3f s, steps %s; |Δlogp| %.3e; max|Δg| %.3e (rel to max|g_ref| %.3e: %.3e)",
                     x.point, y.wall, y.steps, y.dlogp, y.dgrad, sc, y.dgrad_rel))
        push!(rows, y)
    end
    gw = gf(ref.data, θstar(B_MAIN), ow)
    say(@sprintf("pair: working tolerances at θ*, %.3f s, steps %s", gw.wall, [nsteps(p.stats) for p in gw.passes]))
    nm = "tol_$(lever)_$(place)_$(k)"
    serialize(joinpath(out, "$nm.jls"), (env = env, lever = lever, place = place, tol = (at, rt), rows = rows,
                                        pair = (wall = gw.wall, steps = [nsteps(p.stats) for p in gw.passes])))
    open(joinpath(out, "$nm.md"), "w") do io
        header2(io, nm, env)
        println(io, "Lever $lever; abstol $at, reltol $rt; B = $B_MAIN; against the tight reference ($REF_RUN, " *
                    "abstol $ABSTOL_TIGHT, reltol $RELTOL_TIGHT) on its data. Pair in this job: the working tolerances " *
                    @sprintf("at θ*, %.3f s.", gw.wall))
        println(io)
        println(io, "| point | seconds | steps per pass | log-density | \\|Δ log-density\\| | max\\|Δg\\| | max\\|g_ref\\| | max\\|Δg\\|/max\\|g_ref\\| |")
        println(io, "|---|---|---|---|---|---|---|---|")
        for y in rows
            println(io, @sprintf("| %s | %.3f | %s | %.10e | %.3e | %.3e | %.3e | %.3e |", y.point, y.wall, y.steps,
                                 y.value, y.dlogp, y.dgrad, y.ref_scale, y.dgrad_rel))
        end
    end
end

# ---------------------------------------------------------------------------------------
# Item 7: where the steps go

"""DiffEqBase's default norm, recording on every call over a full state (the error
estimate: the scaled residuals) which entry is largest, and the minute it fell in."""
struct RecordingNorm
    n::Int
    hits::Vector{Tuple{Int, Int}}     # (species, minute)
end
(r::RecordingNorm)(u::Number, t) = DEFAULT_NORM(u, t)
function (r::RecordingNorm)(u::AbstractArray, t)
    if length(u) == r.n
        _, i = findmax(abs, u)
        push!(r.hits, (i, Int(fld(t, 60)) + 1))
    end
    return DEFAULT_NORM(u, t)
end

"""The primal at θ = 0 over the window, at the working tolerances: for every error
estimate, the species with the largest scaled residual (the one setting the step), by
species and by minute; and which of them are ODE species (the metabolic pools)."""
function stage_where(out)
    env = environment()
    say("where on $(env.host), job $(env.job)")
    m = get_model()
    rec = RecordingNorm(m.n, Tuple{Int, Int}[])
    blk = Block(m)
    _, _, st = simulate2(m, blk, Float64[], Opts(; norm = rec))
    _, _, st0 = simulate2(m, blk, Float64[], Opts())
    say("primal at θ = 0: steps $(nsteps(st)) with the recording norm, $(nsteps(st0)) without; $(length(rec.hits)) error estimates")
    isode = falses(m.n); isode[m.ode.cme] .= true
    cnt = Dict{Int, Int}()
    for (i, _) in rec.hits; cnt[i] = get(cnt, i, 0) + 1; end
    top = sort(collect(cnt); by = x -> -x[2])
    nmin = maximum(last, rec.hits)
    ode_share = count(x -> isode[x[1]], rec.hits) / length(rec.hits)
    say(@sprintf("ODE species set %.1f%% of the error estimates", 100ode_share))
    foreach(x -> say(@sprintf("  %-28s %6d (%.1f%%)%s", m.names[x[1]], x[2], 100x[2] / length(rec.hits), isode[x[1]] ? "  ODE" : "")), top[1:min(25, end)])
    permin = [count(x -> x[2] == k, rec.hits) for k in 1:nmin]
    topk = first.(top[1:min(5, end)])
    bymin = [[count(x -> x[2] == k && x[1] == i, rec.hits) for i in topk] for k in 1:nmin]
    serialize(joinpath(out, "where.jls"), (env = env, hits = rec.hits, names = m.names, isode = isode, steps = nsteps(st),
                                           steps_default = nsteps(st0)))
    open(joinpath(out, "where.md"), "w") do io
        header2(io, "where", env)
        println(io, "The primal at θ = 0, abstol $ABSTOL, reltol $RELTOL. On every error estimate (a call of the norm on the full " *
                    "scaled residual), the species with the largest entry: the one setting the step. Steps $(nsteps(st)) with the " *
                    "recording norm, $(nsteps(st0)) with the default (the recording norm returns the default's value). " *
                    "$(length(rec.hits)) estimates; ODE species set $(round(100ode_share; digits = 1))% of them.")
        println(io)
        println(io, "| species | estimates | share | ODE species |"); println(io, "|---|---|---|---|")
        foreach(x -> println(io, @sprintf("| %s | %d | %.1f%% | %s |", m.names[x[1]], x[2], 100x[2] / length(rec.hits), isode[x[1]] ? "yes" : "")),
                top[1:min(40, end)])
        println(io)
        println(io, "By minute: estimates, and those set by the top five species (" * join(m.names[topk], ", ") * ").")
        println(io)
        println(io, "| minute | estimates | " * join(m.names[topk], " | ") * " |"); println(io, "|---|---|" * repeat("---|", length(topk)))
        for k in 1:nmin
            println(io, "| $k | $(permin[k]) | " * join(bymin[k], " | ") * " |")
        end
    end
end

include(joinpath(@__DIR__, "adjoint.jl"))
include(joinpath(@__DIR__, "procs.jl"))

function levers_main()
    length(ARGS) == 2 || error("usage: levers.jl <stage> <out>")
    stage, out = ARGS[1], abspath(ARGS[2])
    mkpath(out)
    MODEL_REF[] = load_model()
    Base.invokelatest(levers_stage, stage, out)
end

function levers_stage(stage, out)
    stage == "baseline" ? stage_baseline(out) :
    stage == "reference_GE" ? stage_reference(out, :GE) :
    stage == "reference_MET" ? stage_reference(out, :MET) :
    stage == "check_adjoint" ? stage_check_adjoint(out) :
    stage == "where" ? stage_where(out) :
    startswith(stage, "procs_") ? (i = findlast('_', stage); stage_procs(out, stage[7:i-1], Symbol(stage[i+1:end]))) :
    startswith(stage, "check_") ? stage_check(out, stage[7:end]) :
    startswith(stage, "tol_") ? (q = split(stage, '_'); stage_tol(out, join(q[2:end-2], '_'), Symbol(q[end-1]), parse(Int, q[end]))) :
    startswith(stage, "time_") ? (i = findlast('_', stage); stage_time(out, stage[6:i-1], Symbol(stage[i+1:end]))) :
    error("unknown stage $stage")
end

if abspath(PROGRAM_FILE) == @__FILE__
    levers_main()
end

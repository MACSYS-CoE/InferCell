# KIM-194: R1's whole gradient end to end on KIM-195's full-cell system: the mean field
# (KIM-227's segment adjoint, coloured flux Jacobian) and the transcript factor (KIM-228's
# pool gradient on KIM-185's 455-gene stand-in) in one process, with the factor reading
# its pools from the mean field's state.
#
# Usage: julia --project=dev/scripts/fullcell_chain_cost/combined \
#            dev/scripts/fullcell_chain_cost/combined/combined.jl <stage> <out>
# Submit through combined.sh beside this file, from a detached worktree at a pushed commit.
# Julia 1.11.9; this directory's environment holds KIM-195's pins (Manifest diff in the
# KIM-194 note) with InferCell dev'ed from this tree.
#
# The two sides are included unchanged, each in its own module, since both define
# `environment`, `say`, `SMOKE` and `fd_check`: MF holds KIM-195's model.jl and
# route_cost_meanfield.jl, and KIM-227's levers.jl and adjoint.jl; TX holds KIM-228's
# pool_gradient.jl, which includes KIM-185's driver. Nothing here adds a method to their
# functions, so MF.gradient_passes is KIM-195's gradient and MF.gradient_adjoint KIM-227's.
#
# The objective. ℓ(θ) = ℓ_mis(θ) + ℓ_tx(P(θ)), on KIM-195's BOTH ranking at B = 6 and 20
# (Decision log 2026-12-03), at θ*_b = 0.05·(−1)^b:
#   ℓ_mis  KIM-195's Gaussian misfit over every state at the minute saves (make_data);
#   ℓ_tx   KIM-185's factor at its truth (log S_g, log krnadeg held fixed: they are not
#          in this block), its pools read from the mean field: column 1 at t = 0, column
#          j + 1 at save j (60·j s). The pools are mM, as `rate_constants` reads them:
#          P_j = x_NTP(t_j) / c(x(t_j)), c = NA·V/1000 with V from the surface area that
#          rebuild! computes at t_j (surface! and cell_volume), i.e. the concentration the
#          next minute's ODE reads; column 1 takes x0's given surface areas, as the first
#          rebuild does, and is constant in θ. The factor's own switch falls 1 s before
#          each save (src/transcript_factor.jl); reading the pools at the save is a
#          1 s offset, argued in the note, not measured. KIM-185's counts were drawn at
#          KIM-92's panel pools, not these, so ℓ_tx's value is a stand-in for timing; its
#          cost follows the rates, so the mean-field pools are reported beside KIM-185's.
#          On a window shorter than 3150 s the factor keeps its first M windows, M the
#          number of saves.
#
# The gradients.
#   composite adjoint  KIM-227's gradient_adjoint with one change: at each save the λ jump
#          is the misfit's plus ∇_x Σ_i (∂ℓ_tx/∂P_j)_i P_j,i(x), over the NTP, lipid and
#          membrane-protein states P reads; ∂ℓ_tx/∂P from TX.pool_gradient (workers W).
#          Forward, factor and backward seconds are recorded apart.
#   composite duals    KIM-227's simulate2 under θ-duals (passes of `width`), ℓ_mis's
#          partials, and ∂ℓ_tx/∂θ = Σ_j (∂ℓ_tx/∂P_j)ᵀ ∂P_j/∂θ, with ∂P/∂θ the pools'
#          partials and ∂ℓ_tx/∂P from TX.pool_gradient at that pass's pool values.
#   density            the primal (simulate2) and ℓ_tx's value, gene by gene on W workers.
#
# The checks, fixed in this header before any number was read (commit 2 of KIM-194):
#   (a) identity: TX.density on KIM-185's data at its truth and its own pools equals
#       −1557198.882524 (KIM-185 job 21665221) to < 1e-11 relative, on this environment;
#   (b) at tight tolerances (abstol 1e-14, reltol 1e-12) over the first T_FD s, BOTH at θ*,
#       B = 6 and 20, all 455 genes and 200 cells, the factor cut to the window's saves:
#       the composite adjoint against the composite duals, max|Δg| ≤ 1e-6·max|g_dual|,
#       for each term on its own (misfit only, factor only: the adjoint is linear in its
#       jumps) and for the sum. A sum alone could hide a wrong small term;
#   (c) the composite duals of (b) at B = 6 against central differences (both terms from
#       the same tight primal solves, the factor's difference summed gene by gene) on two
#       coordinates: the one with the largest |∂ℓ_tx/∂θ| in (b)'s B = 6 duals, and the one
#       with the largest |∂ℓ_mis/∂θ| (if the same, the second-largest |∂ℓ_tx/∂θ|);
#       |dual − FD| ≤ 1e-6·max|g_dual| for each term on its own, KIM-195's scale-relative
#       FD criterion. Each term is gated at its own step: the misfit at h = 1e-4, the
#       factor at h = 1e-3; both steps are reported for both terms. Amended after smoke
#       job 22224466 (KIM-194 Decision log entry, 2026-12-03): as first fixed, both terms
#       were gated at h = 1e-4, and the factor failed there on roundoff (2.33e-6; 2.28e-7
#       at h = 1e-3) while the misfit failed at h = 1e-3 on truncation;
#   (d) at the full window and KIM-227's working tolerances (abstol 1e-6, reltol 1e-8),
#       B = 6 at θ*: TX.pool_gradient on 16 workers equals 1 worker bit for bit (value
#       and ∂ℓ_tx/∂P), and ℓ_tx is finite at the mean-field pools.
# The adjoint is not bit-reproducible (KIM-227), so (d) is the factor side only.
#
# Stages (each writes <out>/<stage>.md and <stage>.jls):
#   check  (a)–(d), in that order; an error on any FAIL
#   time   one whole milan node (all 64 cores reserved; the site refuses --exclusive), B = 6 and 20 on BOTH, NREPEAT interleaved repeats after
#          a warm-up over T_WARM: KIM-195's dual gradient (its defaults); KIM-227's adjoint
#          alone (abstol 1e-6, reltol 1e-8, coloured); the pool gradient alone at the
#          mean-field pools on 1 and 16 workers; the composite adjoint on 1 and 16 workers;
#          the composite duals (one pass of width B) at B = 6 on 16 workers; the density
#          on 1 and 16 workers. The node and its other jobs are recorded.
#   cells  the pool gradient alone at 50, 100 and 200 cells (all genes, every window), on 1
#          and 16 workers, at the mean-field pools at θ* (B = 6)
#   factor (added after the full run, post hoc: the factor took 76–83 s serial and 21–22 s
#          on 16 workers there, against KIM-228's 52.6 s and 7.3–8.3 s on the same data)
#          the pool gradient alone on all 200 cells at the mean-field pools at θ* (B = 6)
#          and at KIM-185's own pools, on 1 and 16 workers, NREPEAT interleaved repeats;
#          and, at 50, 100 and 200 cells and both pool sets, the work the factor's cache
#          leaves: the distinct (window, start count, cap) keys, and Σ over them of
#          (cap + 1) × the uniformisation terms of the window's two halves
#          (src/transcript_factor.jl's _poisson_terms on (k + μ·cap)·t). One whole node.
# SMOKE=1: the window cut to 300 s (KIM-195's SMOKE), the factor to 3 cells and 12 genes,
# 2 repeats, cells (1, 2, 3); a plumbing pass, never a result.

using ForwardDiff
using ForwardDiff: Dual, value, partials
using Serialization
using Printf
using Statistics: median
using Dates
import InferCell   # stage factor reads its internal _poisson_terms

module MF
include(joinpath(@__DIR__, "..", "meanfield", "levers.jl"))
end

module TX
include(joinpath(@__DIR__, "..", "transcript", "pool_gradient.jl"))
end

const SMOKE = MF.SMOKE
const say = MF.say
const TIGHT = (abstol = MF.ABSTOL_TIGHT, reltol = MF.RELTOL_TIGHT)
const WORK = (abstol = 1e-6, reltol = MF.RELTOL)    # KIM-227 item 8 (adjoint_a6)
const BS = (6, 20)
const W_MAX = 16
const CHK_REL = 1e-6
const FD_H = MF.FD_H
const FD_H_WIDE = MF.FD_H_WIDE
const DENSITY_REL = 1e-11
const NREPEAT = SMOKE ? 2 : 3
const CELLS = SMOKE ? (1, 2, 3) : (50, 100, 200)
const SMOKE_FACTOR = (cells = 3, genes = 12)

# ---------------------------------------------------------------------------------------
# The pools from the state

ntp_index(m) = [findfirst(==(String(s)), m.names) for s in TX.TRANSCRIPTION_POOLS]

"""The 4 NTP pools (mM, TRANSCRIPTION_POOLS order) that the minute rebuilt at state x
reads: counts over c(x). `first`: x0, whose surface areas are given."""
function pools_from_state(m, x, ntp; first = false)
    y = copy(x)
    first || MF.surface!(y, m)
    V, _ = MF.cell_volume(y[m.i_cellsa])
    c = V * MF.NA / 1000
    return [y[i] / c for i in ntp]
end

"The states P reads at a save: the NTPs, and what surface! reads."
pool_reads(m, ntp) = sort(unique(vcat(ntp, first.(m.lipids), m.memprot)))

"The 53 (or M + 1) pool columns: t = 0, then each save."
all_pools(m, saves, ntp) = vcat([pools_from_state(m, m.x0, ntp; first = true)],
                                [pools_from_state(m, u, ntp) for u in saves])

"""∇_x Σ_i w_i P_i(x) at x, over the states P reads: the factor's λ jump at a save."""
function pool_jump(m, x, ntp, Rp, w)
    f(xr) = (y = convert(Vector{eltype(xr)}, copy(x)); y[Rp] .= xr; sum(w .* pools_from_state(m, y, ntp)))
    j = zeros(length(x))
    j[Rp] .= ForwardDiff.gradient(f, x[Rp])
    return j
end

# ---------------------------------------------------------------------------------------
# The factor

"""KIM-185's factor on `cells` and `genes`, cut to its first M windows."""
function factor(d; cells = axes(d.y, 1), genes = axes(d.y, 2), M = size(d.y, 3))
    g = collect(genes)
    dd = merge(d, (y = d.y[cells, g, 1:M], y0 = d.y0[g], kmax = d.kmax[g], μmin = d.μmin[g], genes = d.genes[g],
                   lens = d.lens[g], logS = d.logS[g], logS_ref = d.logS_ref[g], times = d.times[1:(M + 1)],
                   pools = d.pools[1:(M + 1)]))
    bs = TX.blocks(dd)
    order = sortperm([sum(f.caps[1] for f in b.fs) for b in bs]; rev = true)
    return (bs = bs, d = dd, xf = vcat(dd.logS, log(dd.krnadeg)), order = order, M = M,
            cells = length(cells), genes = length(g))
end

factor_grad(F, P; workers = 1) = TX.pool_gradient(F.bs, F.d, F.xf, P; workers, order = F.order)

"Each gene's ℓ_g at pools P, in gene order."
function factor_terms(F, P; workers = 1)
    kd = exp(F.xf[end])
    v = TX.over_genes(g -> TX.gene_ll_pools(F.bs[g], exp(F.xf[g]), kd / F.bs[g].len, P), length(F.bs), workers, F.order)
    return Float64.(v)
end
factor_value(F, P; workers = 1) = foldl(+, factor_terms(F, P; workers))

function misfit(saves, data)
    ℓ = zero(eltype(first(saves)))
    for (i, u) in enumerate(saves)
        @inbounds for s in eachindex(u)
            r = u[s] - data.d[s, i]
            ℓ -= r * r * data.w[s, i] / 2
        end
    end
    return ℓ
end

# ---------------------------------------------------------------------------------------
# The composite gradients

"""The composite adjoint: KIM-227's gradient_adjoint (adjoint.jl) with the factor's λ
jumps at the saves. `terms`: :both, :misfit or :factor (the other term's jumps zero)."""
function gradient_composite_adjoint(m, blk, data, θ, o::MF.Opts, F, ntp; tend = MF.T_END, workers = 1,
                                    terms = :both, breltol = o.reltol)
    R, W = MF.rebuild_sets(m)
    ap = MF.adj_params(m, blk)
    PT, perm = MF.transpose_perm(m.proto)
    Rp = pool_reads(m, ntp)
    stb = MF.Stats()
    mis, fac = terms !== :factor, terms !== :misfit
    local ℓmis, ℓtx, g, stf, tf, tx, tb
    wall = @elapsed begin
        tf = @elapsed begin
            segs, saves, stf, kode = MF.forward_store(m, blk, θ, o; tend)
        end
        length(saves) == F.M || error("$(length(saves)) saves for a factor of $(F.M) windows")
        ℓmis = misfit(saves, data)
        jumps = [mis ? -(saves[i] .- data.d[:, i]) .* data.w[:, i] : zeros(m.n) for i in eachindex(saves)]
        tx = @elapsed begin
            pg = factor_grad(F, all_pools(m, saves, ntp); workers)
            if fac
                for i in eachindex(saves)
                    jumps[i] .+= pool_jump(m, saves[i], ntp, Rp, pg.gP[:, i + 1])
                end
            end
        end
        ℓtx = pg.value
        Λ = maximum(maximum(abs, j) for j in jumps; init = 0.0)
        ob = (abstol = breltol * MF.ADJ_ABS_REL * max(Λ, floatmin()), reltol = breltol)
        tb = @elapsed begin
            g = zeros(blk.B); μkode = zeros(length(kode))
            λ = zeros(m.n); si = length(saves)
            for s in reverse(eachindex(segs))
                seg = segs[s]
                if MF.issave(seg.t1)
                    λ .+= jumps[si]; si -= 1
                end
                λ0, acc, sb = MF.backward_segment(m, seg, λ, o, ob, ap, PT, perm, Val(ap.nc))
                MF.addstats!(stb, sb)
                μkode .+= acc.kode
                mult = ones(m.nr)
                for j in 1:m.nr
                    sl = blk.cme_slot[j]
                    sl > 0 || continue
                    g[sl] += acc.k[j] * seg.mn.k[j]
                    mult[j] = exp(θ[sl])
                end
                λ = seg.first ? λ0 : MF.rebuild_pullback(m, seg.xm, λ0, acc.k .* mult, acc.p, acc.c[], R, W)
            end
            for i in eachindex(kode)
                sl = blk.k_slot[i]
                sl > 0 && (g[sl] += μkode[i] * kode[i])
            end
        end
    end
    return (grad = g, wall = wall, forward = tf, factor = tx, backward = tb, value_mis = ℓmis, value_tx = ℓtx,
            steps = (MF.nsteps(stf), MF.nsteps(stb)))
end

"""The composite duals: passes of `width` through KIM-227's simulate2, ℓ_mis's partials,
and ∂ℓ_tx/∂θ by contracting ∂ℓ_tx/∂P (at the pass's pool values) with the pools' partials."""
function gradient_composite_dual(m, blk, data, θ, o::MF.Opts, F, ntp; tend = MF.T_END, width = MF.CHUNK, workers = 1)
    B = length(θ)
    gm = zeros(B); gt = zeros(B)
    vm = 0.0; vt = 0.0; tx = 0.0; steps = Int[]
    wall = @elapsed for idx in MF.passes_w(B, width)
        θd = MF.seed_w(θ, idx, Val(width))
        saves, _, st = MF.simulate2(m, blk, θd, o; tend)
        push!(steps, MF.nsteps(st))
        length(saves) == F.M || error("$(length(saves)) saves for a factor of $(F.M) windows")
        ℓ = misfit(saves, data)
        gm[idx] .= collect(partials(ℓ))[1:length(idx)]
        vm = value(ℓ)
        P = all_pools(m, saves, ntp)
        tx += @elapsed begin
            pg = factor_grad(F, [value.(p) for p in P]; workers)
        end
        vt = pg.value
        for j in 2:length(P), i in 1:4
            pj = partials(P[j][i])
            for (c, b) in enumerate(idx)
                gt[b] += pg.gP[i, j] * pj[c]
            end
        end
    end
    return (grad = gm .+ gt, grad_mis = gm, grad_tx = gt, wall = wall, factor = tx, value_mis = vm, value_tx = vt,
            steps = steps)
end

"""The density's parts at θ: ℓ_mis, and ℓ_g for every gene (summed in gene order)."""
function density_parts(m, blk, data, θ, o::MF.Opts, F, ntp; tend = MF.T_END, workers = 1)
    saves, _, st = MF.simulate2(m, blk, θ, o; tend)
    P = all_pools(m, saves, ntp)
    return (mis = misfit(saves, data), tx = factor_terms(F, P; workers), P = P, steps = MF.nsteps(st))
end
function density_composite(args...; kw...)
    q = density_parts(args...; kw...)
    return q.mis + foldl(+, q.tx)
end

# ---------------------------------------------------------------------------------------
# Setup and output

maxrel(a, b) = maximum(abs.(a .- b)) / maximum(abs, b)
fmt(v) = join((@sprintf("%.2f", x) for x in v), ", ")

# The model is loaded in combined_main, before the stage runs under invokelatest: load_model
# evals the flux function, which a function already running cannot call (world age).
function setup()
    m = MF.get_model()
    r = deserialize(joinpath(MF.K195_RUN, "ranking.jls"))
    d = TX.deserialize(joinpath(TX.KIM185_RUN, "data.jls")).result
    oc, desc = MF.lever_opts(m, "colour")
    return m, r, d, ntp_index(m), oc, desc
end

"""The factor for a window of `tend` s: every save a window; SMOKE: 3 cells, 12 genes."""
function factor_for(d, tend; cells = nothing)
    M = count(MF.issave, MF.segment_ends(tend))
    if SMOKE
        return factor(d; cells = 1:something(cells, SMOKE_FACTOR.cells), genes = 1:SMOKE_FACTOR.genes, M)
    end
    return factor(d; cells = 1:something(cells, size(d.y, 1)), M)
end

function cotenants()
    try
        readchomp(`squeue -h -w $(gethostname()) -o "%i %u %C %j"`)
    catch e
        "squeue failed: $(sprint(showerror, e))"
    end
end

function header(io, stage, env)
    println(io, "# KIM-194 `$stage`", SMOKE ? " (SMOKE: a plumbing pass, not a result)" : "")
    println(io)
    println(io, "- job $(env.job) on $(env.host), $(env.cpu); Julia $(env.julia); LinearSolve $(env.linearsolve); " *
                "ForwardDiff $(pkgversion(ForwardDiff))")
    println(io, "- InferCell $(env.infercell); syn3a-ensemble $(env.syn3a) (data/model unmodified)")
    println(io, "- threads $(env.threads), BLAS threads $(env.blas), GC threads $(env.ngc)")
    println(io, "- KIM-195's model and objective, window 0–$(env.t_end) s in minute segments; KIM-185's factor " *
                "(`$(TX.KIM185_RUN)/data.jls`) reading the mean field's NTP pools")
    println(io)
end

# ---------------------------------------------------------------------------------------
# Stages

function stage_check(out)
    env = MF.environment()
    say("check on $(env.host), job $(env.job), $(Threads.nthreads()) threads")
    m, r, d, ntp, oc, desc = setup()
    W = min(W_MAX, Threads.nthreads())
    # (a) identity
    bsa = TX.blocks(d)
    xa = vcat(d.logS, log(d.krnadeg))
    ta = @elapsed (dens = TX.density(bsa, d, xa; workers = W))
    arel = abs(dens - TX.KIM185_DENSITY) / abs(TX.KIM185_DENSITY)
    apass = arel < DENSITY_REL
    say(@sprintf("(a) density at KIM-185's truth %.6f, KIM-185's %.6f, rel %.2e (%.1f s, %d workers): %s",
                 dens, TX.KIM185_DENSITY, arel, ta, W, apass ? "PASS" : "FAIL"))
    # (b) and (c) at tight tolerances over T_FD
    ot = MF.Opts(TIGHT.abstol, TIGHT.reltol, oc.jac, nothing)
    te = MF.T_FD
    F = factor_for(d, te)
    brows = Any[]; crow = nothing
    for B in BS
        blk = MF.make_block(m, r, :BOTH, B)
        data = MF.make_data(m, blk; abstol = TIGHT.abstol, reltol = TIGHT.reltol, tend = te)
        θ = MF.θstar(B)
        gd = gradient_composite_dual(m, blk, data, θ, ot, F, ntp; tend = te, width = min(B, MF.CHUNK), workers = W)
        ga = Dict(t => gradient_composite_adjoint(m, blk, data, θ, ot, F, ntp; tend = te, workers = W, terms = t)
                  for t in (:both, :misfit, :factor))
        rel = (both = maxrel(ga[:both].grad, gd.grad), mis = maxrel(ga[:misfit].grad, gd.grad_mis),
               tx = maxrel(ga[:factor].grad, gd.grad_tx))
        pass = all(<=(CHK_REL), values(rel))
        say(@sprintf("(b) B = %d: adjoint vs duals, max|Δ|/max|g|: sum %.3e, misfit %.3e, factor %.3e; max|g_mis| %.4g, max|g_tx| %.4g; values Δ %.2e, %.2e: %s", B, rel.both, rel.mis, rel.tx,
                     maximum(abs, gd.grad_mis), maximum(abs, gd.grad_tx), abs(ga[:both].value_mis - gd.value_mis),
                     abs(ga[:both].value_tx - gd.value_tx), pass ? "PASS" : "FAIL"))
        push!(brows, (B = B, rel = rel, pass = pass, dual = gd, adj = ga, F = (M = F.M, cells = F.cells, genes = F.genes)))
        if B == 6   # (c)
            itx = sortperm(abs.(gd.grad_tx); rev = true)
            imis = argmax(abs.(gd.grad_mis))
            coords = [itx[1], imis == itx[1] ? itx[2] : imis]
            function fd(b, h)
                e = zeros(B); e[b] = h
                p = density_parts(m, blk, data, θ .+ e, ot, F, ntp; tend = te, workers = W)
                q = density_parts(m, blk, data, θ .- e, ot, F, ntp; tend = te, workers = W)
                return ((p.mis - q.mis) / 2h, foldl(+, (p.tx .- q.tx)) / 2h)
            end
            sm, st = maximum(abs, gd.grad_mis), maximum(abs, gd.grad_tx)
            rows = map(coords) do b
                f1, f2 = fd(b, FD_H), fd(b, FD_H_WIDE)
                (b = b, dual_mis = gd.grad_mis[b], dual_tx = gd.grad_tx[b], fd_mis = f1[1], fd_tx = f1[2],
                 rel_mis = abs(gd.grad_mis[b] - f1[1]) / sm, rel_tx = abs(gd.grad_tx[b] - f1[2]) / st,
                 wide_rel_mis = abs(gd.grad_mis[b] - f2[1]) / sm, wide_rel_tx = abs(gd.grad_tx[b] - f2[2]) / st)
            end
            # The misfit is gated at FD_H, the factor at FD_H_WIDE (the header's (c)).
            cpass = all(x -> x.rel_mis <= CHK_REL && x.wide_rel_tx <= CHK_REL, rows)
            foreach(x -> say(@sprintf("(c) coordinate %d: misfit dual %.8g FD %.8g (|Δ|/max %.2e gated; h=1e-3 %.2e); factor dual %.8g FD %.8g (|Δ|/max %.2e; h=1e-3 %.2e gated)", x.b, x.dual_mis, x.fd_mis,
                                      x.rel_mis, x.wide_rel_mis, x.dual_tx, x.fd_tx, x.rel_tx, x.wide_rel_tx)), rows)
            say("(c) " * (cpass ? "PASS" : "FAIL"))
            crow = (coords = coords, rows = rows, pass = cpass)
        end
    end
    # (d) the factor at the mean-field pools over the whole window
    blk = MF.make_block(m, r, :BOTH, 6)
    ow = MF.Opts(WORK.abstol, WORK.reltol, oc.jac, nothing)
    saves, _, _ = MF.simulate2(m, blk, MF.θstar(6), ow)
    Ff = factor_for(d, MF.T_END)
    P = all_pools(m, saves, ntp)
    p1 = factor_grad(Ff, P; workers = 1)
    pW = factor_grad(Ff, P; workers = W)
    dpass = p1.value == pW.value && p1.gP == pW.gP && isfinite(p1.value)
    ratio = [[P[j][i] / Ff.d.pools[j][i] for j in eachindex(P)] for i in 1:4]
    say(@sprintf("(d) factor at the mean-field pools: value %.6f; 1 vs %d workers bitwise %s; finite %s: %s",
                 p1.value, W, p1.value == pW.value && p1.gP == pW.gP, isfinite(p1.value), dpass ? "PASS" : "FAIL"))
    for (i, s) in enumerate(TX.TRANSCRIPTION_POOLS)
        say(@sprintf("pools: %s mean field / KIM-185 at the switch times: min %.3f, max %.3f (t = 0: %.4g vs %.4g mM)",
                     s, minimum(ratio[i]), maximum(ratio[i]), P[1][i], Ff.d.pools[1][i]))
    end
    pass = apass && all(x -> x.pass, brows) && crow.pass && dpass
    serialize(joinpath(out, "check.jls"), (env = env, a = (dens = dens, rel = arel, pass = apass), b = brows, c = crow,
                                          d = (value = p1.value, pass = dpass, P = P, kim185_pools = Ff.d.pools, ratio = ratio),
                                          pass = pass))
    open(joinpath(out, "check.md"), "w") do io
        header(io, "check", env)
        println(io, "Checks as fixed in combined.jl's header before any number was read. Coloured flux Jacobian ($desc).")
        println(io)
        println(io, @sprintf("**(a)** KIM-185's density at its truth: %.6f against %.6f, relative %.2e (tolerance %g): %s",
                             dens, TX.KIM185_DENSITY, arel, DENSITY_REL, apass ? "PASS" : "FAIL"))
        println(io)
        println(io, "**(b)** tight tolerances (abstol $(TIGHT.abstol), reltol $(TIGHT.reltol)), first $(te) s, BOTH at θ*; " *
                    "factor $(F.genes) genes × $(F.cells) cells × $(F.M) windows. max|g_adj − g_dual| / max|g_dual| (tolerance $CHK_REL):")
        println(io)
        println(io, "| B | sum | misfit only | factor only | max\\|g_mis\\| | max\\|g_tx\\| | pass |")
        println(io, "|---|---|---|---|---|---|---|")
        for x in brows
            println(io, @sprintf("| %d | %.3e | %.3e | %.3e | %.4g | %.4g | %s |", x.B, x.rel.both, x.rel.mis, x.rel.tx,
                                 maximum(abs, x.dual.grad_mis), maximum(abs, x.dual.grad_tx), x.pass))
        end
        println(io)
        println(io, "**(c)** B = 6 duals against central differences, |Δ| / max|g_dual| of the term (tolerance $CHK_REL); the misfit gated at h = $FD_H, the factor at h = $FD_H_WIDE (amended after smoke job 22224466). FD columns are at h = $FD_H:")
        println(io)
        println(io, "| coordinate | misfit dual | misfit FD | rel (gated) | rel (h = 1e-3) | factor dual | factor FD | rel | rel (h = 1e-3, gated) |")
        println(io, "|---|---|---|---|---|---|---|---|---|")
        for x in crow.rows
            println(io, @sprintf("| %d | %.8g | %.8g | %.2e | %.2e | %.8g | %.8g | %.2e | %.2e |", x.b, x.dual_mis, x.fd_mis,
                                 x.rel_mis, x.wide_rel_mis, x.dual_tx, x.fd_tx, x.rel_tx, x.wide_rel_tx))
        end
        println(io, "\n", crow.pass ? "PASS" : "FAIL")
        println(io)
        println(io, @sprintf("**(d)** whole window, abstol %g, reltol %g, B = 6 at θ*: ℓ_tx %.6f at the mean-field pools; 1 vs %d workers bitwise %s; finite %s: %s", WORK.abstol, WORK.reltol, p1.value, W,
                             p1.value == pW.value && p1.gP == pW.gP, isfinite(p1.value), dpass ? "PASS" : "FAIL"))
        println(io)
        println(io, "The mean-field pools against KIM-185's (KIM-92's panel), ratio over the $(length(P)) switch columns:")
        println(io)
        println(io, "| pool | min | max | t = 0, mean field (mM) | t = 0, KIM-185 (mM) |"); println(io, "|---|---|---|---|---|")
        for (i, s) in enumerate(TX.TRANSCRIPTION_POOLS)
            println(io, @sprintf("| %s | %.3f | %.3f | %.4g | %.4g |", s, minimum(ratio[i]), maximum(ratio[i]), P[1][i], Ff.d.pools[1][i]))
        end
        println(io, "\n**", pass ? "PASS" : "FAIL", "**")
    end
    say(pass ? "check PASS" : "check FAIL")
    pass || error("check failed")
end

function stage_time(out)
    env = MF.environment()
    co = cotenants()
    say("time on $(env.host), job $(env.job), $(Threads.nthreads()) threads; node's jobs:\n$co")
    m, r, d, ntp, oc, desc = setup()
    W = min(W_MAX, Threads.nthreads())
    ow = MF.Opts(WORK.abstol, WORK.reltol, oc.jac, nothing)
    F = factor_for(d, MF.T_END)
    Fw = factor_for(d, MF.T_WARM; cells = 1)
    rows = Any[]
    for B in BS
        blk = MF.make_block(m, r, :BOTH, B)
        data = MF.make_data(m, blk)
        dw = MF.make_data(m, blk; tend = MF.T_WARM)
        θ = MF.θstar(B)
        P0 = all_pools(m, first(MF.simulate2(m, blk, θ, ow)), ntp)
        cfg = Pair{String, Any}[
            "KIM-195 duals" => (dd, FF, te) -> MF.gradient_passes(m, blk, dd, θ; tend = te),
            "adjoint alone" => (dd, FF, te) -> MF.gradient_adjoint(m, blk, dd, θ, ow; tend = te),
            "pool gradient, 1 worker" => (dd, FF, te) -> (w = @elapsed(q = factor_grad(FF, te == MF.T_END ? P0 : P0[1:(FF.M + 1)]; workers = 1)); (wall = w, value = q.value)),
            "pool gradient, $W workers" => (dd, FF, te) -> (w = @elapsed(q = factor_grad(FF, te == MF.T_END ? P0 : P0[1:(FF.M + 1)]; workers = W)); (wall = w, value = q.value)),
            "composite adjoint, 1 worker" => (dd, FF, te) -> gradient_composite_adjoint(m, blk, dd, θ, ow, FF, ntp; tend = te, workers = 1),
            "composite adjoint, $W workers" => (dd, FF, te) -> gradient_composite_adjoint(m, blk, dd, θ, ow, FF, ntp; tend = te, workers = W),
            "density, 1 worker" => (dd, FF, te) -> (w = @elapsed(v = density_composite(m, blk, dd, θ, ow, FF, ntp; tend = te, workers = 1)); (wall = w, value = v)),
            "density, $W workers" => (dd, FF, te) -> (w = @elapsed(v = density_composite(m, blk, dd, θ, ow, FF, ntp; tend = te, workers = W)); (wall = w, value = v)),
        ]
        B == 6 && insert!(cfg, 7, "composite duals (one pass of width $B), $W workers" =>
                              (dd, FF, te) -> gradient_composite_dual(m, blk, dd, θ, ow, FF, ntp; tend = te, width = B, workers = W))
        for (name, f) in cfg       # warm-up: one segment each, to compile
            f(dw, Fw, MF.T_WARM)
        end
        reps = Dict(name => Any[] for (name, _) in cfg)
        for rep in 1:NREPEAT, (name, f) in cfg   # interleaved
            GC.gc()
            q = f(data, F, MF.T_END)
            push!(reps[name], q)
            say(@sprintf("B = %d rep %d: %s %.2f s", B, rep, name, q.wall))
        end
        for (name, _) in cfg
            v = reps[name]
            walls = [q.wall for q in v]
            parts = hasproperty(v[1], :forward) ? (forward = median([q.forward for q in v]), factor = median([q.factor for q in v]),
                                                   backward = median([q.backward for q in v])) : nothing
            push!(rows, (B = B, name = name, walls = walls, median = median(walls), parts = parts,
                         grad = hasproperty(v[1], :grad) ? v[1].grad : nothing))
            say(@sprintf("B = %d: %s median %.2f s (%s)%s", B, name, median(walls), fmt(walls),
                         parts === nothing ? "" : @sprintf("; forward %.2f, factor %.2f, backward %.2f", parts...)))
        end
    end
    serialize(joinpath(out, "time.jls"), (env = env, cotenants = co, rows = rows, factor = (M = F.M, cells = F.cells, genes = F.genes)))
    open(joinpath(out, "time.md"), "w") do io
        header(io, "time", env)
        println(io, "BOTH at θ*; mean field at abstol $(WORK.abstol), reltol $(WORK.reltol) with $desc, except KIM-195's duals " *
                    "(its defaults, abstol $(MF.ABSTOL), reltol $(MF.RELTOL), chunk $(MF.CHUNK)); factor $(F.genes) genes × " *
                    "$(F.cells) cells × $(F.M) windows at the mean-field pools. Median of $NREPEAT interleaved repeats after a " *
                    "one-minute warm-up. The node's jobs at the start:")
        println(io, "\n```\n", co, "\n```\n")
        println(io, "| B | configuration | median (s) | repeats (s) | forward / factor / backward (s) |")
        println(io, "|---|---|---|---|---|")
        for x in rows
            println(io, @sprintf("| %d | %s | %.2f | %s | %s |", x.B, x.name, x.median, fmt(x.walls),
                                 x.parts === nothing ? "" : @sprintf("%.2f / %.2f / %.2f", x.parts...)))
        end
    end
end

function stage_cells(out)
    env = MF.environment()
    co = cotenants()
    say("cells on $(env.host), job $(env.job), $(Threads.nthreads()) threads; node's jobs:\n$co")
    m, r, d, ntp, oc, desc = setup()
    W = min(W_MAX, Threads.nthreads())
    ow = MF.Opts(WORK.abstol, WORK.reltol, oc.jac, nothing)
    blk = MF.make_block(m, r, :BOTH, 6)
    P = all_pools(m, first(MF.simulate2(m, blk, MF.θstar(6), ow)), ntp)
    rows = Any[]
    for n in CELLS
        F = factor_for(d, MF.T_END; cells = n)
        factor_grad(factor_for(d, MF.T_WARM; cells = 1), P[1:2]; workers = W)
        for w in unique((1, W))
            walls = [(GC.gc(); @elapsed factor_grad(F, P; workers = w)) for _ in 1:NREPEAT]
            push!(rows, (cells = n, workers = w, walls = walls, median = median(walls), genes = F.genes, M = F.M))
            say(@sprintf("%d cells, %d workers: median %.2f s (%s)", n, w, median(walls), fmt(walls)))
        end
    end
    serialize(joinpath(out, "cells.jls"), (env = env, cotenants = co, rows = rows))
    open(joinpath(out, "cells.md"), "w") do io
        header(io, "cells", env)
        println(io, "The pool gradient alone (KIM-228's TX.pool_gradient) at the mean-field pools at θ* (BOTH, B = 6, abstol " *
                    "$(WORK.abstol), reltol $(WORK.reltol)), on the first n cells of KIM-185's 200. Median of $NREPEAT. The node's jobs:")
        println(io, "\n```\n", co, "\n```\n")
        println(io, "| cells | genes | windows | workers | median (s) | repeats (s) |"); println(io, "|---|---|---|---|---|---|")
        foreach(x -> println(io, @sprintf("| %d | %d | %d | %d | %.2f | %s |", x.cells, x.genes, x.M, x.workers, x.median, fmt(x.walls))), rows)
    end
end

# The work proxy of `factor`: keys and Σ (cap + 1) × terms over the distinct keys, all genes.
function factor_work(F, P)
    keys, work = 0, 0
    for (g, b) in enumerate(F.bs)
        k = TX.gene_rates(b, exp(F.xf[g]), P)
        μ = exp(F.xf[end]) / b.len
        seen = Set{NTuple{3, Int}}()
        for f in b.fs, m in 1:F.M
            cap = only(f.caps)
            key = (m, m == 1 ? f.y0[1] : f.y[1, m - 1], cap)
            key in seen && continue
            push!(seen, key)
            n0 = InferCell._poisson_terms((k[m] + μ * cap) * (f.τ - f.switch))
            n1 = InferCell._poisson_terms((k[m + 1] + μ * cap) * f.switch)
            work += (cap + 1) * (n0 + n1)
        end
        keys += length(seen)
    end
    return (keys = keys, work = work)
end

function stage_factor(out)
    env = MF.environment()
    co = cotenants()
    say("factor on $(env.host), job $(env.job), $(Threads.nthreads()) threads; node's jobs:\n$co")
    m, r, d, ntp, oc, desc = setup()
    W = min(W_MAX, Threads.nthreads())
    ow = MF.Opts(WORK.abstol, WORK.reltol, oc.jac, nothing)
    blk = MF.make_block(m, r, :BOTH, 6)
    F = factor_for(d, MF.T_END)
    pools = ["mean field" => all_pools(m, first(MF.simulate2(m, blk, MF.θstar(6), ow)), ntp),
             "KIM-185" => TX.pool_inputs(F.d)]
    work = Any[]
    for n in CELLS, (pn, P) in pools
        w = factor_work(factor_for(d, MF.T_END; cells = n), P)
        push!(work, (cells = n, pools = pn, keys = w.keys, work = w.work))
        say(@sprintf("work: %d cells, %s pools: %d keys, Σ (cap + 1) × terms %d", n, pn, w.keys, w.work))
    end
    factor_grad(factor_for(d, MF.T_WARM; cells = 1), pools[1][2][1:2]; workers = W)
    cfg = [(pn, w) for (pn, _) in pools for w in unique((1, W))]
    walls = Dict(c => Float64[] for c in cfg)
    for _ in 1:NREPEAT, (pn, w) in cfg   # interleaved
        P = Dict(pools)[pn]
        push!(walls[(pn, w)], (GC.gc(); @elapsed factor_grad(F, P; workers = w)))
        say(@sprintf("%s pools, %d workers: %.2f s", pn, w, walls[(pn, w)][end]))
    end
    rows = [(pools = pn, workers = w, walls = walls[(pn, w)], median = median(walls[(pn, w)])) for (pn, w) in cfg]
    serialize(joinpath(out, "factor.jls"), (env = env, cotenants = co, rows = rows, work = work))
    open(joinpath(out, "factor.md"), "w") do io
        header(io, "factor", env)
        println(io, "The pool gradient alone (KIM-228's TX.pool_gradient), $(F.genes) genes × $(F.cells) cells × $(F.M) " *
                    "windows, at the mean-field pools at θ* (BOTH, B = 6, abstol $(WORK.abstol), reltol $(WORK.reltol)) and " *
                    "at KIM-185's own pools. Median of $NREPEAT interleaved repeats. Post hoc (combined.jl's header). The node's jobs:")
        println(io, "\n```\n", co, "\n```\n")
        println(io, "| pools | workers | median (s) | repeats (s) |"); println(io, "|---|---|---|---|")
        foreach(x -> println(io, @sprintf("| %s | %d | %.2f | %s |", x.pools, x.workers, x.median, fmt(x.walls))), rows)
        println(io, "\nThe work the cache leaves, all genes: distinct (window, start count, cap) keys, and " *
                    "Σ (cap + 1) × uniformisation terms over them:\n")
        println(io, "| cells | pools | keys | Σ (cap + 1) × terms |"); println(io, "|---|---|---|---|")
        foreach(x -> println(io, @sprintf("| %d | %s | %d | %d |", x.cells, x.pools, x.keys, x.work)), work)
    end
end

function combined_main()
    length(ARGS) == 2 || error("usage: combined.jl <stage> <out>")
    stage, out = ARGS[1], abspath(ARGS[2])
    mkpath(out)
    MF.MODEL_REF[] = MF.load_model()
    Base.invokelatest(combined_stage, stage, out)
end

function combined_stage(stage, out)
    stage == "check" ? stage_check(out) :
    stage == "time" ? stage_time(out) :
    stage == "cells" ? stage_cells(out) :
    stage == "factor" ? stage_factor(out) :
    error("unknown stage $stage")
end

if abspath(PROGRAM_FILE) == @__FILE__
    combined_main()
end

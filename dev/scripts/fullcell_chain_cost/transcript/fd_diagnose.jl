# KIM-228: a diagnosis of check (a)'s failure in job 22002728, written after reading it.
#
# Job 22002728 (commit 059b0be) ran check (a) as frozen in pool_gradient.jl's header:
# central differences of ℓ, h = 1e-4 · |P_j|, one Richardson step, each difference summed
# gene by gene, |FD − AD| / |AD| ≤ 1e-6. Four inputs passed (1.09e-7 to 5.41e-7); (ATP,
# switch 53) failed at 6.06e-6. That record stands; this script adds nothing to it and
# changes no tolerance. It asks why, before any rerun.
#
# What the log already shows. At (ATP, 53), D(h) and D(h/2) fall on opposite sides of AD
# (−7.6e-6, +2.7e-6 relative, as (D − AD) / |AD|), so the error is not truncation, which keeps its sign and
# shrinks fourfold. Across the five inputs |FD − AD| · h is 1e-11 to 1e-10: an error in the
# difference of two ℓ values of that size, roundoff-like. (ATP, 53) has the smallest
# derivative of the five (k[g, 53] acts only on window 52's last second), so the same noise
# is the largest relative error. The other candidate is a kink in the function. In src,
# `_propagate`'s term count depends on the primal Λt, so ℓ is piecewise; but the tail it
# drops is below 1e-16, far under the noise above.
#
# Three measurements, read as fixed here before the job runs:
#   (i)   the step series. D(h) of ℓ (as in check (a): differences summed gene by gene, by
#         src's public call) at h / |P_j| in FD_STEPS, on all five FD_INPUTS. Roundoff shows
#         as an error that grows like 1/h as h falls, with its sign scattered; truncation as
#         an error that falls like h² as h falls, with a fixed sign. At h / |P_j| = 1e-4 the
#         values must equal job 22002728's D(h) bit for bit (the sums run in gene order at
#         any W), or this job is not measuring the same thing.
#   (ii)  the windows alone. Only windows j − 1 and j read k[:, j], so ℓ's change with P_j
#         is exactly the change in those windows' terms. D(h) of those terms alone (Float64,
#         src's internal `_window_distribution`, per gene, summed in gene order), at the
#         same steps. The terms are far smaller than ℓ_g, so roundoff falls; a kink would
#         not. Reading: if at some step the windows' D(h) is within 1e-7 of AD on all five
#         inputs, and within 1e-7 at (ATP, 53) in particular, AD is confirmed by differences
#         and check (a)'s failure is roundoff in the full sum. If (ATP, 53) stays near
#         6e-6 at every step, it is not roundoff, and the AD or the function is in question.
#   (iii) unit seeds. The five entries of ∂ℓ/∂P by src's public `transcript_loglik` on the
#         whole factors, with P as Dual width 5 seeded on those five inputs. Against the
#         pool gradient's entries: ≤ 1e-12 relative on each. This is AD against AD: it
#         confirms the entries the contraction check (b) mixed together, not the derivative.
# The pool gradient here must equal job 22002728's gP bit for bit.
#
# Added 2026-11-30, after jobs 22009007 and PR #221's review, so not part of the rules above:
#   - The windows' cache was keyed on (window, start count) in job 22009007. src keys it on
#     the cap too, and caps differ over cells for 453 of the 455 genes, so 22009007's
#     "windows" column was not exactly ℓ's window terms. It is keyed on (window, start
#     count, cap) now, as in src and pool_gradient.jl.
#   - Check (a) as amended, post-hoc (Tom's call; Decision log 2026-11-30, "KIM-228: check
#     (a)'s finite differences met on the windows that read the input"): on the windows
#     alone, one Richardson step on the truncation branch, (9 D(h/3) − D(h)) / 8 with
#     h / |P_j| = AMEND_STEPS[1] and h / 3 = AMEND_STEPS[2], |FD − AD| / |AD| ≤ FD_REL on
#     all five inputs. The same step on the full sum is printed for comparison only.
#
#   julia --project --threads=16 dev/scripts/fullcell_chain_cost/transcript/fd_diagnose.jl <out>
# <out> holds job 22002728's data.jls and pg_serial.jls; this writes pg_fd_diag.jls/md there.

include(joinpath(@__DIR__, "pool_gradient.jl"))

const FD_STEPS = [1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5]
const AMEND_STEPS = (3e-3, 1e-3)   # h and h / 3, both in FD_STEPS

# Gene g's terms from the windows that read k[g, j], at pools P (Float64).
function gene_window_terms(b::GeneBlock, S, μ, P, j)
    k = gene_rates(b, S, P)
    M = length(k) - 1
    ws = filter(m -> 1 <= m <= M, [j - 1, j])
    cache = Dict{NTuple{3, Int}, Vector{Float64}}()
    s = 0.0
    for f in b.fs, m in ws
        a = m == 1 ? f.y0[1] : f.y[1, m - 1]
        v = get!(() -> _window_distribution(f, 1, a, k[m], k[m + 1], μ), cache, (m, a, only(f.caps)))
        s += log(v[f.y[1, m] + 1])
    end
    return s
end

function diff_sum(term, bs, x, P, i, j, h; workers)
    kd = exp(x[end])
    Pp, Pm = perturbed(P, i, j, h), perturbed(P, i, j, -h)
    r = over_genes(length(bs), workers, eachindex(bs)) do g
        b = bs[g]
        term(b, exp(x[g]), kd / b.len, Pp) - term(b, exp(x[g]), kd / b.len, Pm)
    end
    return foldl(+, r) / (2h)
end

function run_fd_diag(out)
    W = Threads.nthreads()
    env = environment()
    say("fd_diag: ", env)
    d = load(out, "data")
    bs = blocks(d)
    x = vcat(d.logS, log(d.krnadeg))
    P = pool_inputs(d)
    old = load(out, "pg_serial")
    pg = pool_gradient(bs, d, x, P; workers = W)
    same_gP = pg.gP == old.gP
    say("pool gradient equals job 22002728's bit for bit: ", same_gP)
    rows = []
    sw = [(sp, min(j0, length(P))) for (sp, j0) in FD_INPUTS]   # SMOKE has fewer switches, as in fd_check
    for (sp, j) in sw
        i = findfirst(==(sp), TRANSCRIPTION_POOLS)
        ad = pg.gP[i, j]
        prev = only(filter(c -> c.pool == sp && c.switch == j, old.check_a))
        for r in FD_STEPS
            h = r * abs(P[j][i])
            full = diff_sum(gene_ll_pools, bs, x, P, i, j, h; workers = W)
            win = diff_sum((b, S, μ, Q) -> gene_window_terms(b, S, μ, Q, j), bs, x, P, i, j, h; workers = W)
            row = (; pool = sp, switch = j, step = r, h, ad, full, win,
                   rel_full = (full - ad) / abs(ad), rel_win = (win - ad) / abs(ad),
                   same_as_job = r == FD_STEP ? full == prev.fd_h : missing)
            say(@sprintf("%s %d h/P %.0e: full %+.2e, windows %+.2e%s", sp, j, r, row.rel_full, row.rel_win,
                         r == FD_STEP ? " (full equals job 22002728's D(h): $(row.same_as_job))" : ""))
            push!(rows, row)
        end
    end
    # Check (a) as amended, post-hoc: (9 D(h/3) − D(h)) / 8 on the windows alone.
    amended = map(sw) do (sp, j)
        at(r) = only(filter(x -> x.pool == sp && x.switch == j && x.step == r, rows))
        a, b = at(AMEND_STEPS[1]), at(AMEND_STEPS[2])
        win, full = (9b.win - a.win) / 8, (9b.full - a.full) / 8
        rel_win, rel_full = abs(win - a.ad) / abs(a.ad), abs(full - a.ad) / abs(a.ad)
        say(@sprintf("check (a) as amended, %s %d: AD %.12e, windows %.12e, rel. %.2e (full sum %.2e)", sp, j, a.ad, win, rel_win, rel_full))
        (; pool = sp, switch = j, ad = a.ad, win, full, rel_win, rel_full, pass = rel_win <= FD_REL)
    end
    say("check (a) as amended: ", all(c.pass for c in amended) ? "PASS" : "FAIL")
    # (iii) unit seeds through src's public call
    fs = whole_factors(d)
    E = zeros(4 * length(P), length(FD_INPUTS))
    for (c, (sp, j)) in enumerate(sw)
        E[pidx(findfirst(==(sp), TRANSCRIPTION_POOLS), j), c] = 1.0
    end
    w = wide_whole(fs, bs, d, x, seeded_pools(P, E, Val(length(FD_INPUTS))))
    unit = map(enumerate(sw)) do (c, (sp, j))
        ad = pg.gP[findfirst(==(sp), TRANSCRIPTION_POOLS), j]
        src = ForwardDiff.partials(w, c)
        (; pool = sp, switch = j, ad, src, rel = abs(src - ad) / abs(ad))
    end
    for u in unit
        say(@sprintf("unit seed %s %d: src %.12e, pool gradient %.12e, rel. %.2e", u.pool, u.switch, u.src, u.ad, u.rel))
    end
    s = (; env, same_gP, rows, amended, unit)
    save(out, "pg_fd_diag", s; stage = "fd_diag")
    write_fd_diag_md(out, s)
end

function write_fd_diag_md(out, s)
    io = IOBuffer()
    p(xs...) = println(io, xs...)
    e = s.env
    p("# KIM-228: why check (a) failed at (ATP, 53) in job 22002728\n")
    p("Commit `", COMMIT, "`, job ", JOB, ", on ", e.host, " (", e.cpu, "), ", e.threads, " threads. SMOKE = ", SMOKE,
      ". The reading rules are in `fd_diagnose.jl`'s header, written before this job ran. Check (a) as frozen stays FAIL ",
      "(job 22002728); nothing here changes it.\n")
    p("The pool gradient here equals job 22002728's bit for bit: ", s.same_gP, ".\n")
    p("## (i) and (ii): signed relative error of D(h) against AD\n")
    p("Full: ℓ's differences summed gene by gene, as in check (a). Windows: only the windows that read k[:, j].\n")
    p("| pool | switch | h / P | full | windows | full = job 22002728's D(h) |")
    p("|---|---|---|---|---|---|")
    for r in s.rows
        p(@sprintf("| %s | %d | %.0e | %+.2e | %+.2e | %s |", r.pool, r.switch, r.step, r.rel_full, r.rel_win,
                   r.same_as_job === missing ? "" : string(r.same_as_job)))
    end
    p("\n## Check (a) as amended, post-hoc\n")
    p("On the windows alone, (9 D(h/3) − D(h)) / 8 with h / |P_j| = ", AMEND_STEPS[1], " and h / 3 = ", AMEND_STEPS[2],
      "; tolerance ", FD_REL, " relative. Chosen after reading jobs 22002728 and 22009007 (Decision log 2026-11-30). ",
      "The full-sum column is for comparison only.\n")
    p("| pool | switch | ∂ℓ/∂P (AD) | windows, Richardson | rel. diff | full sum, rel. diff | verdict |")
    p("|---|---|---|---|---|---|---|")
    for c in s.amended
        p(@sprintf("| %s | %d | %.12e | %.12e | %.2e | %.2e | %s |", c.pool, c.switch, c.ad, c.win, c.rel_win, c.rel_full, c.pass ? "PASS" : "FAIL"))
    end
    p("\n**", all(c.pass for c in s.amended) ? "PASS" : "FAIL", "** on all five inputs.")
    p("\n## (iii): unit seeds through src's public call\n")
    p("| pool | switch | src, Dual width 5 | pool gradient | rel. diff |")
    p("|---|---|---|---|---|")
    for u in s.unit
        p(@sprintf("| %s | %d | %.12e | %.12e | %.2e |", u.pool, u.switch, u.src, u.ad, u.rel))
    end
    write(joinpath(out, "pg_fd_diag.md"), String(take!(io)))
    print(read(joinpath(out, "pg_fd_diag.md"), String))
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 || error("usage: julia --project --threads=16 $(PROGRAM_FILE) <out>")
    run_fd_diag(abspath(ARGS[1]))
end

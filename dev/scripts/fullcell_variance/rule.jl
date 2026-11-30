# KIM-186 stage 4: prereg/kim-180 §4 (with Amendment 1) on KIM-58's draws, the block,
# the module shares and §6's report. Decision log 2026-11-30 fixes the readings.
#
#   julia --project=<repo> dev/scripts/fullcell_variance/rule.jl <KIM-58 outdir> <results dir>
#
# It refuses to run unless <results dir>/synthetic_check.md records the gate's PASS,
# so u is never joined to T before the check (prereg §5).
include(joinpath(@__DIR__, "common.jl"))

const WIDTHS = ("default", "half", "double")
# KIM-58's committed per-draw table: its `censored` flag, for §3's rank fallback.
kim58_draws(w) = joinpath(@__DIR__, "..", "fullcell_prior_predictive", "results", "production", "draws_$w.csv")

function load(outdir, resdir, w, ids)
    vd = read_vd(joinpath(resdir, "vd_$w.csv"))
    alld = read_draws_all(joinpath(resdir, "vd_$w.csv"))
    draws, uids, U = read_u(joinpath(outdir, "draws", w, "u.csv"))
    uids == ids || error("$w: u.csv's columns are not modules.tsv's constants in order")
    row = Dict(d => k for (k, d) in enumerate(draws))
    h, rows = read_table(kim58_draws(w))
    col(n) = findfirst(==(n), h)
    ranked = filter(r -> isempty(r[col("dropped")]), rows)
    parse.(Int, getindex.(ranked, col("draw"))) == vd.draw ||
        error("$w: KIM-58's ranked draws are not vd_$w.csv's")
    censored = count(r -> r[col("censored")] == "True", ranked)
    return (; vd, U = U[[row[d] for d in vd.draw], :], all = alld,
            Uall = U[[row[d] for d in alld.draw], :], censored)
end

# §6: the collapse share's own ranking, over every draw at the width (a dropped draw's
# share is 1). Reported beside T's; it is not used.
function collapse_ranking(x)
    c, v = x.all.collapse, x.all.v
    pt = first_order_indices(x.Uall, c, v; bins = BINS)
    bs = first_order_bootstrap(x.Uall, c, v; bins = BINS, reps = BOOT, rng = Xoshiro(SEED))
    pm = permutation_threshold(x.Uall, c, v; bins = BINS, reps = PERMS, rng = Xoshiro(SEED))
    return (; N = length(c), S = pt.S, V = pt.V, se = vec(std(bs.S; dims = 1)), c = pm.c)
end

function main()
    outdir, resdir = ARGS
    check = read(joinpath(resdir, "synthetic_check.md"), String)
    occursin("## Gate (N = 836): **PASS**", check) ||
        error("the synthetic check has not passed; §4 is not read (prereg §5)")
    ids, groups = read_modules(joinpath(resdir, "modules.tsv"))
    data = Dict(w => load(outdir, resdir, w, ids) for w in WIDTHS)
    # §3: more than 10% of the default width's ranked draws censored sends §4 to ranks,
    # which this script does not implement.
    d0 = data["default"]
    d0.censored / length(d0.vd.T) <= 0.10 ||
        error("§3's rank fallback applies at the default width ($(d0.censored) of $(length(d0.vd.T)) censored)")
    res = Dict{String, Any}()
    for w in WIDTHS
        x = data[w]
        res[w] = analyse(x.U, x.vd.T, x.vd.v, groups)
        @printf("%s: N %d, V %.3f, c %.4f, eligible %d\n", w, res[w].N, res[w].V, res[w].c, count(>(res[w].c), res[w].S))
    end
    a, h, d = res["default"], res["half"], res["double"]
    col = collapse_ranking(data["default"])
    tri(x) = (x.U, x.vd.T, x.vd.v)
    st2 = stage2(tri(data["half"]), tri(data["double"]))
    st2.point == (h.S .+ d.S) ./ 2 || error("stage 2's point differs from the analysed widths")
    blk = select_block(a.S, a.c; target = TARGET, cap = CAP, boot = a.Sboot, stage2 = st2)

    # Per constant, all three widths.
    open(joinpath(resdir, "indices.tsv"), "w") do io
        println(io, join(["ID", "module", ("$(q)_$w" for w in WIDTHS for q in ("S", "S_se", "L", "L_se"))..., "eligible_default", "in_block"], '\t'))
        for i in eachindex(ids)
            vals = [@sprintf("%.6f", getfield(res[w], q)[i]) for w in WIDTHS for q in (:S, :se, :L, :Lse)]
            println(io, join([ids[i], groups[i], vals..., a.S[i] > a.c, i in blk.block], '\t'))
        end
    end

    open(joinpath(resdir, "rule.md"), "w") do io
        println(io, "# KIM-186: prereg/kim-180 §4 on KIM-58's draws\n")
        x = data["default"].vd
        @printf(io, "Default width (gSD 1.3): N = %d ranked draws; Var(T) = %.3f (divisor N); mean v_d = %.3f; **V = %.3f**; ranked draws with 3 or fewer healthy cells: %d.\n\n",
                a.N, var(x.T; corrected = false), mean(x.v), a.V, count(<=(3), x.healthy))
        @printf(io, "- Permutation threshold c (§4.3, 95th percentile of %d maxima): **%.4f**\n", PERMS, a.c)
        el = blk.eligible
        @printf(io, "- Eligible constants: %d, with S summing to %.3f\n", length(el), sum(a.S[el]; init = 0.0))
        @printf(io, "- **Block (§4.4–4.5):** k = %d, %d constants, capped %s, S sum %.3f, shortfall %.3f\n", blk.k, length(blk.block), blk.capped, blk.sum, blk.shortfall)
        println(io, "- Tie at the edge: ", blk.tie, "\n")
        println(io, "| rank | constant | module | S | SE | 90% interval | L (linear) | in block |\n|---|---|---|---|---|---|---|---|")
        for (r, i) in enumerate(el)
            lo, hi = normal_interval(a.S[i], a.se[i])
            @printf(io, "| %d | %s | %s | %.4f | %.4f | (%.4f, %.4f) | %.4f | %s |\n", r, ids[i], groups[i], a.S[i], a.se[i], lo, hi, a.L[i], i in blk.block ? "yes" : "")
        end
        println(io, "\n## Module shares (default width; Decision log 2026-11-30)\n")
        println(io, "The share with an interval is ΣL, the sum of the debiased linear indices L_i: the module's linear part, with a bootstrap SE on §4.2's 1,000 replicates and a normal interval that is 90% joint over the 6 modules (Bonferroni, z = 2.394; Tom's call of 2026-11-30, made after the synthetic check's module intervals missed narrowly in 3 of 4 cases, job 21990473, and before §4 was read). The per-module 90% interval is beside it. ΣS, the sum of binned S_i, is a point only: its bootstrap SE overstates its spread about 7× for the largest modules (synthetic pilots, jobs 21983574 and 21983575; Tom's call of 2026-11-30).\n")
        println(io, "| module | constants | ΣL | SE | 90% joint interval | 90% per module | ΣS (point) |\n|---|---|---|---|---|---|---|")
        for m in sort(a.mods; by = m -> -m.L)
            j1, j2 = normal_interval(m.L, m.L_se; z = Z_JOINT)
            l1, l2 = normal_interval(m.L, m.L_se)
            @printf(io, "| %s | %d | %.3f | %.3f | (%.3f, %.3f) | (%.3f, %.3f) | %.3f |\n", m.name, m.n, m.L, m.L_se, j1, j2, l1, l2, m.S)
        end
        r1, r2 = normal_interval(a.resid, a.resid_se)
        @printf(io, "\n- Residual, 1 − ΣL over all 838 (interactions, non-linear effects and what L misses): %.3f, SE %.3f, 90%% (%.3f, %.3f)\n", a.resid, a.resid_se, r1, r2)
        println(io, "\n## §6: per width\n")
        println(io, "| width | draws | ranked | ranked with T = 180 | censored (KIM-58's flag) | censored share | mean collapse share, all draws |\n|---|---|---|---|---|---|---|")
        for w in WIDTHS
            x = data[w]
            @printf(io, "| %s | %d | %d | %d | %d | %.3f | %.3f |\n", w, length(x.all.draw), length(x.vd.T), count(==(180.0), x.vd.T),
                    x.censored, x.censored / length(x.vd.T), mean(x.all.collapse))
        end
        println(io, "\nA censored draw has T = 180; a ranked draw can also reach T = 180 uncensored, when its median healthy cell reaches SA2 at the window's end. §3's rank fallback is judged at the default width only (more than 10% censored), and does not apply. T at the 120-min cut and the cost of KIM-58's run are in KIM-58's `result.md`.\n")
        @printf(io, "### The collapse share's own ranking (default width, all %d draws; not used)\n\nV = %.4f, threshold c = %.4f, eligible %d.\n\n| rank | constant | module | S | SE |\n|---|---|---|---|---|\n",
                col.N, col.V, col.c, count(>(col.c), col.S))
        for (k, i) in enumerate(sortperm(col.S; rev = true)[1:50])
            @printf(io, "| %d | %s | %s | %.4f | %.4f |\n", k, ids[i], groups[i], col.S[i], col.se[i])
        end
        println(io, "\n## §6: the top 50 at each width\n")
        for w in WIDTHS
            r = res[w]
            @printf(io, "### %s (N = %d, V = %.3f, c = %.4f, eligible %d)\n\n| rank | constant | module | S | SE | L |\n|---|---|---|---|---|---|\n", w, r.N, r.V, r.c, count(>(r.c), r.S))
            for (k, i) in enumerate(sortperm(r.S; rev = true)[1:50])
                @printf(io, "| %d | %s | %s | %.4f | %.4f | %.4f |\n", k, ids[i], groups[i], r.S[i], r.se[i], r.L[i])
            end
            println(io)
        end
    end
    println("block: ", ids[blk.block])
    println("-> ", joinpath(resdir, "rule.md"))
end

main()

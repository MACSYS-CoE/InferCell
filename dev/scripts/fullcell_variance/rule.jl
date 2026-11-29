# KIM-186 stage 4: prereg/kim-180 §4 (with Amendment 1) on KIM-58's draws, the block,
# the module shares and §6's report. Decision log 2026-11-30 fixes the readings.
#
#   julia --project=<repo> dev/scripts/fullcell_variance/rule.jl <KIM-58 outdir> <results dir>
#
# It refuses to run unless <results dir>/synthetic_check.md records the gate's PASS,
# so u is never joined to T before the check (prereg §5).
include(joinpath(@__DIR__, "common.jl"))

const WIDTHS = ("default", "half", "double")

function load(outdir, resdir, w, ids)
    vd = read_vd(joinpath(resdir, "vd_$w.csv"))
    draws, uids, U = read_u(joinpath(outdir, "draws", w, "u.csv"))
    uids == ids || error("$w: u.csv's columns are not modules.tsv's constants in order")
    row = Dict(d => k for (k, d) in enumerate(draws))
    return (; vd, U = U[[row[d] for d in vd.draw], :])
end

# The tie rule's second stage (Amendment 1 item 5): one stream, seed 20261128; each
# replicate resamples the half width's ranked draws and then the double width's.
function stage2_boot(h, d; reps = BOOT)
    rng = Xoshiro(SEED)
    Nh, Nd = length(h.vd.T), length(d.vd.T)
    mh, md = zeros(Int, Nh, reps), zeros(Int, Nd, reps)
    for r in 1:reps
        for _ in 1:Nh
            mh[rand(rng, 1:Nh), r] += 1
        end
        for _ in 1:Nd
            md[rand(rng, 1:Nd), r] += 1
        end
    end
    bh = first_order_bootstrap(h.U, h.vd.T, h.vd.v; bins = BINS, mults = mh)
    bd = first_order_bootstrap(d.U, d.vd.T, d.vd.v; bins = BINS, mults = md)
    return (bh.S .+ bd.S) ./ 2
end

function main()
    outdir, resdir = ARGS
    check = read(joinpath(resdir, "synthetic_check.md"), String)
    occursin("## Gate (N = 836): **PASS**", check) ||
        error("the synthetic check has not passed; §4 is not read (prereg §5)")
    ids, groups = read_modules(joinpath(resdir, "modules.tsv"))
    data = Dict(w => load(outdir, resdir, w, ids) for w in WIDTHS)
    res = Dict{String, Any}()
    for w in WIDTHS
        x = data[w]
        res[w] = analyse(x.U, x.vd.T, x.vd.v, groups)
        @printf("%s: N %d, V %.3f, c %.4f, eligible %d\n", w, res[w].N, res[w].V, res[w].c, count(>(res[w].c), res[w].S))
    end
    a, h, d = res["default"], res["half"], res["double"]
    st2 = (; point = (h.S .+ d.S) ./ 2, boot = stage2_boot(data["half"], data["double"]))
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
        println(io, "Sum of binned S_i (additive first-order part) and sum of linear indices L_i (lower bound on the linear part), each with a bootstrap SE on §4.2's 1,000 replicates and a 90% normal interval.\n")
        println(io, "| module | constants | ΣS | SE | 90% interval | ΣL | SE | 90% interval |\n|---|---|---|---|---|---|---|---|")
        for m in sort(a.mods; by = m -> -m.L)
            s1, s2 = normal_interval(m.S, m.S_se); l1, l2 = normal_interval(m.L, m.L_se)
            @printf(io, "| %s | %d | %.3f | %.3f | (%.3f, %.3f) | %.3f | %.3f | (%.3f, %.3f) |\n", m.name, m.n, m.S, m.S_se, s1, s2, m.L, m.L_se, l1, l2)
        end
        r1, r2 = normal_interval(a.resid, a.resid_se)
        @printf(io, "\n- Residual, 1 − ΣL over all 838 (interactions, non-linear effects and what L misses): %.3f, SE %.3f, 90%% (%.3f, %.3f)\n", a.resid, a.resid_se, r1, r2)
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

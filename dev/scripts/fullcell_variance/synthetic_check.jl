# KIM-186 stage 3: prereg/kim-180 §5's check of the estimator on known answers, run
# before §4 is read on KIM-58's draws (Amendment 1 item 6; Decision log 2026-11-30).
#
#   julia --project=<repo> dev/scripts/fullcell_variance/synthetic_check.jl <results dir> [pilot R]
#
# It reads only draw-level quantities: Var(T) and the 836 measured v_d at the default
# width (vd_default.csv), and the module map. It never reads u.csv. The inputs u are
# fresh iid N(0, s²) at the default width's s, so the truth is exact.
#
# Gate (N = 836, the default width's ranked draws; N = 10³ is reported):
# - sparse: T linear in 5 constants with true S = SPARSE_S. The block must hold no
#   constant outside the 5 and be the smallest top k of them that reaches 0.80 by their
#   true S (here the top 3), and each recovered S_i must lie within 2 SE of its truth;
# - diffuse: 5 constants at 0.1, 50 at 0.004 and 0.30 in a pure interaction of two
#   constants with no first-order effect. At most 1 constant whose true S_i is 0 may be
#   eligible, and the shortfall is recorded.
# Module shares (reported; a 90% interval that misses its truth is a divergence for Tom).
#
# With `pilot R`, it instead runs R independent realisations of the sparse case on seeds
# 20261200 + r, with 200 bootstrap replicates and 200 permutations, and reports the
# spread of each S_i and of the top-3 sum, to set the margins before the gate.
include(joinpath(@__DIR__, "common.jl"))

const SPARSE_S = [0.38, 0.27, 0.20, 0.10, 0.05]
const S_DEFAULT = log(1.3)

function setup(resdir)
    vd = read_vd(joinpath(resdir, "vd_default.csv"))
    ids, groups = read_modules(joinpath(resdir, "modules.tsv"))
    Vsig = var(vd.T; corrected = false) - mean(vd.v)
    member(g, k) = findall(==(g), groups)[k]
    return (; vd, ids, groups, Vsig, member)
end

# The 5 sparse constants: the first of each of five modules, in SPARSE_S's order.
sparse_idx(st) = [st.member(g, 1) for g in MODULES[1:5]]

function make_case(kind, N, rng, st)
    P = length(st.groups)
    U = S_DEFAULT .* randn(rng, N, P)
    v = st.vd.v[rand(rng, 1:length(st.vd.v), N)]
    truth = zeros(P)
    inter = Int[]
    if kind == :sparse
        truth[sparse_idx(st)] .= SPARSE_S
    else
        for (k, g) in enumerate(MODULES[1:5])
            truth[st.member(g, 2)] = 0.1
        end
        weak = vcat([st.member("ode_central_aa", k) for k in 3:22],
                    [st.member("ode_nucleotide", k) for k in 3:17],
                    [st.member("ode_lipid", k) for k in 3:12],
                    [st.member("ode_transport_other", k) for k in 3:7])
        length(weak) == 50 || error("weak set has $(length(weak))")
        truth[weak] .= 0.004
        inter = [st.member("cme_replication", 1), st.member("ode_transport_other", 107)]
    end
    c = sqrt.(truth .* st.Vsig) ./ S_DEFAULT
    T = 110 .+ U * c
    if !isempty(inter)
        g = sqrt(0.30 * st.Vsig) / S_DEFAULT^2
        T .+= g .* U[:, inter[1]] .* U[:, inter[2]]
    end
    T .+= sqrt.(v) .* randn(rng, N)
    return U, T, v, truth, inter
end

function judge(kind, a, truth, st)
    blk = select_block(a.S, a.c; target = TARGET, cap = CAP, boot = a.Sboot)
    lines = String[]
    mod_ok = true
    for m in a.mods
        t = sum(truth[findall(==(m.name), st.groups)])
        for (lab, x, se) in (("sum S", m.S, m.S_se), ("sum L", m.L, m.L_se))
            lo, hi = normal_interval(x, se)
            ok = lo <= t <= hi
            mod_ok &= ok
            push!(lines, @sprintf("| %s | %s | %.3f | %.3f | %.3f (%.3f, %.3f) | %s |", m.name, lab, t, x, se, lo, hi, ok ? "yes" : "**no**"))
        end
    end
    if kind == :sparse
        five = sparse_idx(st)
        within = [abs(a.S[i] - truth[i]) <= 2a.se[i] for i in five]
        inside = all(in(five), blk.block)
        exact = Set(blk.block) == Set(five[1:3])
        pass = inside && exact && all(within)
        detail = (; five, within, inside, exact)
    else
        zero_elig = count(i -> truth[i] == 0, blk.eligible)
        pass = zero_elig <= 1
        detail = (; zero_elig)
    end
    return (; blk, pass, detail, lines, mod_ok)
end

function report(io, kind, N, a, truth, st, j)
    println(io, "### $(kind), N = $N\n")
    @printf(io, "- V = %.3f (target %.3f), threshold c = %.4f, eligible %d, block %s, k = %d, capped %s, sum %.3f, shortfall %.3f\n",
            a.V, st.Vsig, a.c, length(j.blk.eligible), string(st.ids[j.blk.block]), j.blk.k, j.blk.capped, j.blk.sum, j.blk.shortfall)
    if kind == :sparse
        for (n, i) in enumerate(j.detail.five)
            @printf(io, "- %s: true S %.2f, estimate %.4f, SE %.4f, within 2 SE: %s\n", st.ids[i], truth[i], a.S[i], a.se[i], j.detail.within[n])
        end
        @printf(io, "- block inside the 5: %s; block is the top 3: %s\n", j.detail.inside, j.detail.exact)
    else
        @printf(io, "- eligible with true S 0: %d (at most 1 passes); eligible sum %.3f\n", j.detail.zero_elig, sum(a.S[j.blk.eligible]; init = 0.0))
    end
    @printf(io, "- linear residual 1 − ΣL: %.3f (SE %.3f)\n", a.resid, a.resid_se)
    println(io, "- **$(j.pass ? "PASS" : "FAIL")**; module intervals all cover: $(j.mod_ok)\n")
    println(io, "| module | estimator | truth | estimate | SE (90% interval) | covers |\n|---|---|---|---|---|---|")
    foreach(l -> println(io, l), j.lines)
    println(io)
end

function gate(resdir)
    st = setup(resdir)
    out = joinpath(resdir, "synthetic_check.md")
    gated = Bool[]
    open(out, "w") do io
        println(io, "# KIM-186 synthetic check (prereg/kim-180 §5, Amendment 1 item 6)\n")
        @printf(io, "Measured at the default width (vd_default.csv): %d ranked draws, Var(T) − mean(v_d) = %.3f, mean v_d %.3f. Inputs iid N(0, s²), s = ln 1.3. Bootstrap B = %d and %d permutations, seed %d.\n\n",
                length(st.vd.T), st.Vsig, mean(st.vd.v), BOOT, PERMS, SEED)
        for (kind, N, dseed) in ((:sparse, 836, 20261130), (:diffuse, 836, 20261131),
                                 (:sparse, 1000, 20261132), (:diffuse, 1000, 20261133))
            U, T, v, truth, _ = make_case(kind, N, Xoshiro(dseed), st)
            a = analyse(U, T, v, st.groups)
            j = judge(kind, a, truth, st)
            N == 836 && push!(gated, j.pass)
            report(io, kind, N, a, truth, st, j)
            flush(io)
            println("$(kind) N=$N: $(j.pass ? "PASS" : "FAIL"), module intervals cover: $(j.mod_ok)")
        end
        println(io, "## Gate (N = 836): **$(all(gated) ? "PASS" : "FAIL")**")
    end
    println("GATE ", all(gated) ? "PASS" : "FAIL", " -> ", out)
end

function pilot(resdir, R)
    st = setup(resdir)
    five = sparse_idx(st)
    est, ses, passes, top3 = zeros(R, 5), zeros(R, 5), falses(R), zeros(R)
    cs = zeros(R)
    for r in 1:R
        U, T, v, truth, _ = make_case(:sparse, 836, Xoshiro(20261200 + r), st)
        a = analyse(U, T, v, st.groups; boot = 200, perms = 200)
        j = judge(:sparse, a, truth, st)
        est[r, :] .= a.S[five]; ses[r, :] .= a.se[five]; passes[r] = j.pass
        top3[r] = sum(a.S[five[1:3]]); cs[r] = a.c
        println("pilot $r: pass $(j.pass), S $(round.(a.S[five]; digits = 4)), c $(round(a.c; digits = 4))")
    end
    out = joinpath(resdir, "synthetic_pilot.md")
    open(out, "w") do io
        println(io, "# KIM-186 synthetic pilot: the sparse case at N = 836, $R realisations (seeds 20261200 + r; B = 200, 200 permutations)\n")
        println(io, "| true S | mean estimate | SD over realisations | mean bootstrap SE | share within 2 SE |\n|---|---|---|---|---|")
        for k in 1:5
            @printf(io, "| %.2f | %.4f | %.4f | %.4f | %.2f |\n", SPARSE_S[k], mean(est[:, k]), std(est[:, k]), mean(ses[:, k]),
                    mean(abs.(est[:, k] .- SPARSE_S[k]) .<= 2 .* ses[:, k]))
        end
        @printf(io, "\n- top-3 sum: mean %.4f, SD %.4f (truth 0.85; distance from 0.80 in SDs: %.1f)\n", mean(top3), std(top3), (0.85 - 0.80) / std(top3))
        @printf(io, "- threshold c: mean %.4f\n- full sparse criterion passed in %d of %d\n", mean(cs), count(passes), R)
    end
    println("-> ", out)
end

function main()
    resdir = ARGS[1]
    length(ARGS) >= 3 && ARGS[2] == "pilot" ? pilot(resdir, parse(Int, ARGS[3])) : gate(resdir)
end

main()

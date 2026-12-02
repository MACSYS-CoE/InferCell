# KIM-186 stage 3: prereg/kim-180 §5's check of the estimator on known answers, run
# before §4 is read on KIM-58's draws (Amendment 1 item 6; Decision log 2026-11-30).
#
#   julia --project=<repo> dev/scripts/fullcell_variance/synthetic_check.jl <results dir> [pilot R]
#
# It reads only draw-level quantities: Var(T) and the measured v_d of each width's
# ranked draws (vd_<width>.csv), and the module map. It never reads u.csv. The inputs u
# are fresh iid N(0, s²) at the default width's s, so the truth is exact.
#
# Each case runs the rule as rule.jl does, second stage included: after the default-
# width set, the same rng makes two more sets with the same truth, 989 draws with the
# half width's v_d and 417 with the double width's, and a tie at the block's edge is
# settled on them by `stage2` (Amendment 1 item 5).
#
# Gate (N = 836, the default width's ranked draws; N = 10³ is reported):
# - sparse: T linear in 5 constants with true S = SPARSE_S. The block must hold no
#   constant outside the 5 and be the smallest top k of them that reaches 0.80 by their
#   true S (K_SPARSE of them), and each recovered S_i must lie within Z_FW = 2.576 SE of
#   its truth, family-wise 95% over the 5 (Decision log 2026-11-30; was 2 SE);
# - diffuse: 5 constants at 0.1, 50 at 0.004 and 0.30 in a pure interaction of two
#   constants with no first-order effect. At most 1 constant whose true S_i is 0 may be
#   eligible, and the shortfall is recorded.
# Module shares: summed L's interval, 90% joint over the 6 modules (Z_JOINT), carries the
# check (a miss is a divergence for Tom); summed S is reported, not judged, as its bootstrap SE overstates its spread
# (pilots 21983574, 21983575; Tom's call of 2026-11-30).
#
# With `pilot R [sparse|diffuse]`, it instead runs R independent realisations of one case
# (seeds below), with 200 bootstrap replicates and 200 permutations, and reports the
# spread and coverage of the S_i, the block and the module shares, to set the margins
# before the gate.
include(joinpath(@__DIR__, "common.jl"))

const SPARSE_S = [0.40, 0.29, 0.22, 0.07, 0.02]
const S_DEFAULT = log(1.3)
const Z_FW = 2.5758293035489004   # the 99.5% normal quantile: 95% family-wise over 5
# The expected block: the smallest top k of the 5 whose true S reaches TARGET.
const K_SPARSE = findfirst(>=(TARGET), cumsum(SPARSE_S))

function setup(resdir)
    vds = Dict(w => read_vd(joinpath(resdir, "vd_$w.csv")) for w in ("default", "half", "double"))
    Vsigs = Dict(w => var(x.T; corrected = false) - mean(x.v) for (w, x) in vds)
    ids, groups = read_modules(joinpath(resdir, "modules.tsv"))
    member(g, k) = findall(==(g), groups)[k]
    return (; vd = vds["default"], Vsig = Vsigs["default"], vds, Vsigs, ids, groups, member)
end

# The 5 sparse constants: the first of each of five modules, in SPARSE_S's order.
sparse_idx(st) = [st.member(g, 1) for g in MODULES[1:5]]

function make_case(kind, N, rng, st; w = "default")
    P = length(st.groups)
    Vsig, vd = st.Vsigs[w], st.vds[w]
    U = S_DEFAULT .* randn(rng, N, P)
    v = vd.v[rand(rng, 1:length(vd.v), N)]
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
    c = sqrt.(truth .* Vsig) ./ S_DEFAULT
    T = 110 .+ U * c
    if !isempty(inter)
        g = sqrt(0.30 * Vsig) / S_DEFAULT^2
        T .+= g .* U[:, inter[1]] .* U[:, inter[2]]
    end
    T .+= sqrt.(v) .* randn(rng, N)
    return U, T, v, truth, inter
end

# The default-width set and, from the same rng, the second stage's two sets.
function make_with_stage2(kind, N, rng, st; boot = BOOT)
    U, T, v, truth, _ = make_case(kind, N, rng, st)
    h = make_case(kind, length(st.vds["half"].T), rng, st; w = "half")
    d = make_case(kind, length(st.vds["double"].T), rng, st; w = "double")
    return U, T, v, truth, stage2(h[1:3], d[1:3]; reps = boot)
end

function judge(kind, a, truth, st, st2)
    blk = select_block(a.S, a.c; target = TARGET, cap = CAP, boot = a.Sboot, stage2 = st2)
    lines = String[]
    mod_ok = true
    for m in a.mods
        t = sum(truth[findall(==(m.name), st.groups)])
        for (lab, x, se) in (("sum S", m.S, m.S_se), ("sum L", m.L, m.L_se))
            lo, hi = normal_interval(x, se; z = Z_JOINT)
            ok = lo <= t <= hi
            judged = lab == "sum L"
            judged && (mod_ok &= ok)
            push!(lines, @sprintf("| %s | %s | %.3f | %.3f | %.3f (%.3f, %.3f) | %s |", m.name, lab, t, x, se, lo, hi,
                                  judged ? (ok ? "yes" : "**no**") : (ok ? "yes (not judged)" : "no (not judged)")))
        end
    end
    if kind == :sparse
        five = sparse_idx(st)
        within = [abs(a.S[i] - truth[i]) <= Z_FW * a.se[i] for i in five]
        inside = all(in(five), blk.block)
        exact = Set(blk.block) == Set(five[1:K_SPARSE])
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
            @printf(io, "- %s: true S %.2f, estimate %.4f, SE %.4f, within %.3f SE: %s\n", st.ids[i], truth[i], a.S[i], a.se[i], Z_FW, j.detail.within[n])
        end
        @printf(io, "- block inside the 5: %s; block is the top %d: %s\n", j.detail.inside, K_SPARSE, j.detail.exact)
    else
        @printf(io, "- eligible with true S 0: %d (at most 1 passes); eligible sum %.3f\n", j.detail.zero_elig, sum(a.S[j.blk.eligible]; init = 0.0))
    end
    println(io, "- tie at the edge: ", j.blk.tie)
    @printf(io, "- linear residual 1 − ΣL: %.3f (SE %.3f)\n", a.resid, a.resid_se)
    println(io, "- **$(j.pass ? "PASS" : "FAIL")**; summed-L module intervals all cover: $(j.mod_ok)\n")
    println(io, "| module | estimator | truth | estimate | SE (90% joint interval) | covers |\n|---|---|---|---|---|---|")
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
            U, T, v, truth, st2 = make_with_stage2(kind, N, Xoshiro(dseed), st)
            a = analyse(U, T, v, st.groups)
            j = judge(kind, a, truth, st, st2)
            N == 836 && push!(gated, j.pass)
            report(io, kind, N, a, truth, st, j)
            flush(io)
            println("$(kind) N=$N: $(j.pass ? "PASS" : "FAIL"), summed-L module intervals cover: $(j.mod_ok)")
        end
        println(io, "## Gate (N = 836): **$(all(gated) ? "PASS" : "FAIL")**")
    end
    println("GATE ", all(gated) ? "PASS" : "FAIL", " -> ", out)
end

# Seeds 20261200 + r for the sparse pilot and 20261400 + r for the diffuse one; the
# gate's seeds (20261130–20261133) are never used here.
function pilot(resdir, R, kind)
    st = setup(resdir)
    five = sparse_idx(st)
    M = length(MODULES)
    est, ses, passes, top3 = zeros(R, 5), zeros(R, 5), falses(R), zeros(R)
    cs, ks, ties, exact, within = zeros(R), zeros(Int, R), falses(R), falses(R), falses(R)
    zel = zeros(Int, R)
    mS, mSse, mL, mLse = zeros(R, M), zeros(R, M), zeros(R, M), zeros(R, M)
    mtruth = zeros(M)
    base = kind == :sparse ? 20261200 : 20261400
    for r in 1:R
        U, T, v, truth, st2 = make_with_stage2(kind, 836, Xoshiro(base + r), st; boot = 200)
        a = analyse(U, T, v, st.groups; boot = 200, perms = 200)
        j = judge(kind, a, truth, st, st2)
        passes[r] = j.pass; cs[r] = a.c; ks[r] = length(j.blk.block)
        ties[r] = j.blk.tie.tested && j.blk.tie.tied
        for (m, x) in enumerate(a.mods)
            mS[r, m], mSse[r, m], mL[r, m], mLse[r, m] = x.S, x.S_se, x.L, x.L_se
            mtruth[m] = sum(truth[findall(==(x.name), st.groups)])
        end
        if kind == :sparse
            est[r, :] .= a.S[five]; ses[r, :] .= a.se[five]
            top3[r] = sum(a.S[five[1:K_SPARSE]])
            exact[r] = j.detail.inside && j.detail.exact; within[r] = all(j.detail.within)
            println("pilot $r: pass $(j.pass), block $(st.ids[j.blk.block]), tie $(ties[r]), S $(round.(a.S[five]; digits = 4)), SE $(round.(a.se[five]; digits = 4)), c $(round(a.c; digits = 4))")
        else
            zel[r] = j.detail.zero_elig
            println("pilot $r: pass $(j.pass), eligible $(length(j.blk.eligible)), zero-truth eligible $(zel[r]), block size $(ks[r]), sum $(round(j.blk.sum; digits = 4)), c $(round(a.c; digits = 4))")
        end
        flush(stdout)
    end
    out = joinpath(resdir, "synthetic_pilot_$(kind)_$(get(ENV, "SLURM_JOB_ID", "local")).md")   # one file per job
    open(out, "w") do io
        println(io, "# KIM-186 synthetic pilot: the $kind case at N = 836, $R realisations (seeds $base + r; B = 200, 200 permutations)\n")
        if kind == :sparse
            println(io, "True S: $(SPARSE_S); expected block: the top $K_SPARSE.\n")
            println(io, "| true S | mean estimate | SD over realisations | mean bootstrap SE | share within 2 SE | share within 2.576 SE |\n|---|---|---|---|---|---|")
            for k in 1:5
                @printf(io, "| %.2f | %.4f | %.4f | %.4f | %.2f | %.2f |\n", SPARSE_S[k], mean(est[:, k]), std(est[:, k]), mean(ses[:, k]),
                        mean(abs.(est[:, k] .- SPARSE_S[k]) .<= 2 .* ses[:, k]), mean(abs.(est[:, k] .- SPARSE_S[k]) .<= Z_FW .* ses[:, k]))
            end
            tk, tk1 = sum(SPARSE_S[1:K_SPARSE]), sum(SPARSE_S[1:(K_SPARSE - 1)])
            @printf(io, "\n- top-%d sum: mean %.4f, SD %.4f (truth %.2f; distance from %.2f in SDs: %.1f; the top %d's truth %.2f is %.1f SDs below)\n",
                    K_SPARSE, mean(top3), std(top3), tk, TARGET, (tk - TARGET) / std(top3), K_SPARSE - 1, tk1, (TARGET - tk1) / std(top3))
            @printf(io, "- block exactly the top %d: %d of %d; all 5 within 2.576 SE: %d of %d\n", K_SPARSE, count(exact), R, count(within), R)
        else
            @printf(io, "- zero-truth constants eligible: %s (counts of 0:10)\n", string([count(==(k), zel) for k in 0:10]))
        end
        @printf(io, "- threshold c: mean %.4f\n", mean(cs))
        @printf(io, "- block size: %s (counts of 1:30)\n- tie at the edge in %d of %d\n", string([count(==(k), ks) for k in 1:30]), count(ties), R)
        @printf(io, "- %s criterion passed in %d of %d\n\n", kind, count(passes), R)
        println(io, "Module shares, 90% normal intervals (point ± 1.645 SE):\n")
        println(io, "| module | truth | sum S: mean | SD | mean SE | 90% covers | sum L: mean | SD | mean SE | 90% covers |\n|---|---|---|---|---|---|---|---|---|---|")
        cov(x, se, t) = mean(abs.(x .- t) .<= Z90 .* se)
        for m in 1:M
            @printf(io, "| %s | %.3f | %.4f | %.4f | %.4f | %.2f | %.4f | %.4f | %.4f | %.2f |\n", MODULES[m], mtruth[m],
                    mean(mS[:, m]), std(mS[:, m]), mean(mSse[:, m]), cov(mS[:, m], mSse[:, m], mtruth[m]),
                    mean(mL[:, m]), std(mL[:, m]), mean(mLse[:, m]), cov(mL[:, m], mLse[:, m], mtruth[m]))
        end
        allcov = [all(abs.(mL[r, :] .- mtruth) .<= Z90 .* mLse[r, :]) for r in 1:R]
        jcov = [all(abs.(mL[r, :] .- mtruth) .<= Z_JOINT .* mLse[r, :]) for r in 1:R]
        @printf(io, "\n- all 6 summed-L intervals cover in %d of %d at 90%% each, and in %d of %d at 90%% joint (the judged ones)\n", count(allcov), R, count(jcov), R)
    end
    println("-> ", out)
end

function main()
    resdir = ARGS[1]
    length(ARGS) >= 3 && ARGS[2] == "pilot" ?
        pilot(resdir, parse(Int, ARGS[3]), Symbol(get(ARGS, 4, "sparse"))) : gate(resdir)
end

main()

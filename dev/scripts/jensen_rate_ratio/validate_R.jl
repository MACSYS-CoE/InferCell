# Validate KIM-225's Jensen rate-ratio correction R(θ_ref) with free pools on
# KIM-178's 10 reduced-model replicates (+ KIM-92 as reference) via MAP + Laplace.
#
# Usage:
#   julia --project dev/scripts/jensen_rate_ratio/validate_R.jl <stage> <out> [<args>]
#
# Stages:
#   fit <out> <dataset> <arm>
#       dataset: "kim92" or a KIM-178 seed ("17200002".."17200011")
#       arm:     "joint_R" (streams = (:tx, :bulk), δ, S, R(θ_ref), free pools)
#                "cut_R"   (streams = (:tx,), R(θ_ref), free pools)
#   decomp <out>
#       Decompose R(θ_ref) across all 11 datasets: total log R, mean-pool shift,
#       pure Jensen gap, ATP-only vs GTP-only contributions, and per-cell NTP CV.
#   read <out>
#       Compare joint_R (and cut_R) against KIM-178's archived R=1 fits and
#       KIM-225's archived cut fits, including Gate 2 and Σ(mean z / SE)².

include(joinpath(@__DIR__, "..", "pilot_common.jl"))
using InferCell: _mixed_solve, _state_at, _route_geometry, _mixed_writes, mean_field_parameters
using ForwardDiff
using Printf
using LinearAlgebra
using Statistics: mean, median, std, cor, quantile
using DelimitedFiles

const KIM178 = "/fred/oz022/tkimpson/infercell-kim178-archive-2026-11-28"
const KIM92 = "/fred/oz022/tkimpson/infercell-kim92-archive-2026-11-17"
const KIM225 = "/fred/oz022/tkimpson/infercell-kim225-archive-2026-11-29/run"
const KIM92_SEED = 17_200_001
const REPLICATE_SEEDS = string.(17_200_002:17_200_011)
const ALL_DATASETS = vcat("kim92", REPLICATE_SEEDS)
const ARMS = ("joint_R", "cut_R")
const MAP_ITERS = SMOKE ? 3 : 200
const FD_STEP = 1e-3
const BOX_MARGIN = 0.01
const NEWTON_TOL = 0.05
const NEWTON_MAX = SMOKE ? 1 : 3
const JOBID = RAN_ON.array_job == "none" ? JOB : "$(RAN_ON.array_job)_$(RAN_ON.array_task)"

pilot_setup(ds; kw...) = mixed_setup(ds; models = d11_models(), targets = COREA_TARGETS, kw...)
has(dir, name) = isfile(joinpath(dir, "$name.jls"))
promoters(names) = findall(n -> startswith(string(n), "log_S_"), names)

function truth_x(ds, s)
    tv = Dict(ds.truth.values)
    return vcat([log(tv[n]) for n in s.names], log(ds.sigma))
end

srcdir(name) = name == "kim92" ? KIM92 : joinpath(KIM178, "seed_$name")
function inputs(name)
    name in ALL_DATASETS || error("unknown dataset $name")
    d = srcdir(name)
    ds = deserialize(joinpath(d, "dataset.jls")).result
    p = deserialize(joinpath(d, "prep.jls")).result
    seed = name == "kim92" ? KIM92_SEED : parse(Int, name)
    ds.replicate_seed == seed || error("$d holds seed $(ds.replicate_seed), not $seed")
    p.ref.method === :map || error("$name's θ_ref fell back to the prior median")
    return (; ds, p, x_ref = Vector{Float64}(p.ref.x))
end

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

function laplace_at(s, z)
    sd = mixed_prior_sd(s)
    grad(y) = ForwardDiff.gradient(w -> mixed_logdensity(s, w), y)
    (H, asym) = hessian_fd(grad, z, FD_STEP .* sd)
    ev = eigvals(Symmetric(-H))
    pd = ev[1] > 0
    lap_sd = pd ? sqrt.(diag(inv(Symmetric(-H)))) : fill(NaN, length(z))
    return (; H, asym, eigenvalues = ev, positive_definite = pd, lap_sd, fd_step = FD_STEP)
end

function build_setup(arm, inp, R)
    arm in ARMS || error("unknown arm $arm")
    streams = arm == "joint_R" ? (:tx, :bulk) : (:tx,)
    return with_reference(pilot_setup(inp.ds; streams), inp.p.delta, inp.p.S; rate_ratio = R)
end

function step_R(dir, inp)
    has(dir, "R") && return load(dir, "R").R
    s0 = pilot_setup(inp.ds; streams = (:tx,))
    t = @elapsed R = transcription_rate_ratio(s0, inp.x_ref, inp.p.cells)
    logR = log.(R[:, 2:end])
    save(dir, "R", (; R, mean_logR = mean(logR), median_logR = median(logR),
                    min_logR = minimum(logR), max_logR = maximum(logR),
                    seconds = t); stage = "R")
    say(@sprintf("R: computed in %.1f s; mean log R = %+.4f, range [%+.4f, %+.4f]",
                 t, mean(logR), minimum(logR), maximum(logR)))
    return R
end

function step_map(dir, s, x_ref)
    has(dir, "map") && return
    lp_ref = mixed_logdensity(s, x_ref)
    t = @elapsed fit = reference_theta(s; x0 = x_ref, maxiters = MAP_ITERS)
    save(dir, "map", (; fit, lp_ref, seconds = t); stage = "map")
    say(@sprintf("map: by %s in %.0f s; log density %.4f at MAP, %.4f at θ_ref (Δ %+.4f)",
                 fit.method, t, fit.logdensity, lp_ref, fit.logdensity - lp_ref))
end

function step_laplace(dir, s)
    has(dir, "laplace") && return
    x = load(dir, "map").fit.x
    t = @elapsed l = laplace_at(s, x)
    save(dir, "laplace", (; l..., seconds = t); stage = "laplace")
    say(@sprintf("laplace: %.0f s; eigenvalues of −H %.4g to %.4g; asymmetry %.2g",
                 t, l.eigenvalues[1], l.eigenvalues[end], l.asym))
end

function step_polish(dir, s)
    has(dir, "polish") && return
    t0 = time()
    z = Vector{Float64}(load(dir, "map").fit.x)
    l = load(dir, "laplace")
    lp = mixed_logdensity(s, z)
    grad(y) = ForwardDiff.gradient(w -> mixed_logdensity(s, w), y)
    sizes, lps = Float64[], [lp]
    k = 0
    while true
        l.positive_definite || break
        Δ = Symmetric(-l.H) \ grad(z)
        push!(sizes, maximum(abs.(Δ) ./ l.lap_sd))
        say(@sprintf("polish: Newton step %.4g Laplace SD after %d steps", sizes[end], k))
        (sizes[end] <= NEWTON_TOL || k == NEWTON_MAX) && break
        a = 1.0
        while a >= 1 / 32 && !(mixed_logdensity(s, z .+ a .* Δ) > lp)
            a /= 2
        end
        a >= 1 / 32 || break
        z = z .+ a .* Δ
        lp = mixed_logdensity(s, z)
        push!(lps, lp)
        l = laplace_at(s, z)
        k += 1
    end
    converged = !isempty(sizes) && sizes[end] <= NEWTON_TOL
    save(dir, "polish", (; l..., z, lp, steps = k, newton = sizes, lps, converged,
                         seconds = time() - t0); stage = "polish")
    say(@sprintf("polish: %s after %d Newton steps in %.0f s; log density %.4f",
                 converged ? "converged" : "NOT converged", k, time() - t0, lp))
end

function judge(inp, s, m, l)
    names = mixed_parameter_names(s)
    sd = mixed_prior_sd(s)
    lb, ub = mixed_box(s)
    x = l.z
    reasons = String[]
    m.fit.method === :map || push!(reasons, "the MAP fell back to the prior median")
    l.converged || push!(reasons, @sprintf("Newton step %.3g Laplace SD after %d steps",
                                           isempty(l.newton) ? NaN : l.newton[end], l.steps))
    l.lp >= m.lp_ref || push!(reasons, "MAP log density is below θ_ref's")
    edge = min.(x .- lb, ub .- x) ./ sd
    near = findall(<(BOX_MARGIN), edge)
    isempty(near) || push!(reasons, "within $BOX_MARGIN prior SD of box: " * join(names[near], ", "))
    l.positive_definite || push!(reasons, @sprintf("−H not positive definite (min eig %.4g)",
                                                    l.eigenvalues[1]))
    all(isfinite, l.lap_sd) || push!(reasons, "a Laplace SD is not finite")
    xt = truth_x(inp.ds, s)
    z = (x .- xt) ./ l.lap_sd
    prom = promoters(names)
    se_corr = if l.positive_definite
        C = inv(Symmetric(-l.H))
        Z = Diagonal(1 ./ l.lap_sd[prom]) * C[prom, prom] * Diagonal(1 ./ l.lap_sd[prom])
        sqrt(sum(Z)) / length(prom)
    else
        NaN
    end
    return (; ok = isempty(reasons), reasons, names, truth = xt, x, x_ref = inp.x_ref, z, prom,
            m = mean(z[prom]), e = mean(x[prom] .- xt[prom]), z_sd = std(z[prom]),
            nneg = count(<(0), z[prom]), se_corr, mean_sd = mean(l.lap_sd[prom]),
            lap_sd = l.lap_sd, edge_min = minimum(edge))
end

function report_fit(dir, name, arm, Rinfo, m, l, j)
    io = IOBuffer()
    pr(xs...) = println(io, xs...)
    pr("# Jensen rate-ratio validation: arm `", arm, "` on dataset ", name, "\n")
    pr(@sprintf("Commit `%s`, job %s%s.\n", COMMIT, JOBID, SMOKE ? ", **SMOKE**" : ""))
    pr("**Fit: ", j.ok ? "succeeded" : "FAILED", ".**", j.ok ? "" : " " * join(j.reasons, "; ") * ".", "\n")
    pr(@sprintf("- R(θ_ref): mean log R = %+.4f, range [%+.4f, %+.4f]",
                Rinfo.mean_logR, Rinfo.min_logR, Rinfo.max_logR))
    pr(@sprintf("- MAP (%s) in %.0f s; log density %.4f at MAP vs %.4f at θ_ref (Δ %+.4f)",
                m.fit.method, m.seconds, m.fit.logdensity, m.lp_ref, m.fit.logdensity - m.lp_ref))
    pr(@sprintf("- Newton check: %d steps in %.0f s, step sizes %s Laplace SD; final log density %.4f",
                l.steps, l.seconds, join([@sprintf("%.3g", v) for v in l.newton], " → "), l.lp))
    pr(@sprintf("- −H: eigenvalues %.4g to %.4g, asymmetry %.2g; min box margin %.2f prior SD",
                l.eigenvalues[1], l.eigenvalues[end], l.asym, j.edge_min))
    pr(@sprintf("- promoters: mean z %+.3f (SE %.3f, z/SE %+.2f), %d of %d below truth; e %+.4f; z SD %.3f; mean Laplace SD %.4f\n",
                j.m, j.se_corr, j.m / j.se_corr, j.nneg, length(j.prom), j.e, j.z_sd, j.mean_sd))
    pr("| coordinate | truth | θ_ref | MAP | Laplace SD | z |")
    pr("|---|---|---|---|---|---|")
    for i in eachindex(j.names)
        pr(@sprintf("| %s | %.4f | %.4f | %.4f | %.4f | %+.2f |",
                    j.names[i], j.truth[i], j.x_ref[i], j.x[i], j.lap_sd[i], j.z[i]))
    end
    write(joinpath(dir, "fit.md"), String(take!(io)))
    print(read(joinpath(dir, "fit.md"), String))
end

function run_fit(out, name, arm)
    arm in ARMS || error("unknown arm $arm; one of $ARMS")
    name in ALL_DATASETS || error("unknown dataset $name")
    dir = joinpath(out, arm, name)
    mkpath(dir)
    inp = inputs(name)
    R = step_R(dir, inp)
    s = build_setup(arm, inp, R)
    step_map(dir, s, inp.x_ref)
    step_laplace(dir, s)
    step_polish(dir, s)
    m, l, Rinfo = load(dir, "map"), load(dir, "polish"), load(dir, "R")
    j = judge(inp, s, m, l)
    save(dir, "fit", (; name, arm, j..., mean_logR = Rinfo.mean_logR); stage = "fit")
    report_fit(dir, name, arm, Rinfo, m, l, j)
end

# ---------------------------------------------------------------- decomposition of R(θ_ref)

function decomp_one(name)
    inp = inputs(name)
    s = pilot_setup(inp.ds; streams = (:tx,))
    θr = exp.(inp.x_ref[1:length(s.names)])
    r = _mixed_solve(s, θr)
    r === nothing && error("route (ii) cannot run at θ_ref for $name")
    rt = s.route
    cells = inp.p.cells # C × P × M
    C, P, M = size(cells)
    u0 = Vector{Float64}(_state_at(r.sol, 0.0))
    mf_saves = [Vector{Float64}(_state_at(r.sol, t)) for t in s.saves]
    factors = [_route_geometry(rt, rt.n_idx == 0 ? 0.0 : u[rt.n_idx]).factor for u in mf_saves]
    K_mf = transcription_rates_from_states(s, r.p, vcat([u0], mf_saves))

    i_atp = findfirst(==(:M_atp_c), M0_PANEL)
    i_gtp = findfirst(==(:M_gtp_c), M0_PANEL)

    function eval_panel_states(panel_mat)
        st = vcat([u0], [copy(u) for u in mf_saves])
        for m in 1:M
            u = st[m + 1]
            f = factors[m]
            for (q, row) in enumerate(s.rows)
                u[row] = panel_mat[q, m] / f
            end
        end
        return transcription_rates_from_states(s, r.p, st)
    end

    # Mean-pool rates
    mp = dropdims(mean(cells; dims = 1); dims = 1)
    K_meanpool = eval_panel_states(mp)

    # Full cell-mean rates, plus ATP-only and GTP-only (other pools at mean-field)
    mf_panel = reduce(hcat, [[mf_saves[m][row] * factors[m] for row in s.rows] for m in 1:M])
    K_full = zeros(size(K_mf))
    K_atp_only = zeros(size(K_mf))
    K_gtp_only = zeros(size(K_mf))
    buf = copy(mf_panel)
    for c in 1:C
        K_full .+= eval_panel_states(cells[c, :, :])
        copyto!(buf, mf_panel); buf[i_atp, :] .= cells[c, i_atp, :]
        K_atp_only .+= eval_panel_states(buf)
        copyto!(buf, mf_panel); buf[i_gtp, :] .= cells[c, i_gtp, :]
        K_gtp_only .+= eval_panel_states(buf)
    end
    K_full ./= C; K_atp_only ./= C; K_gtp_only ./= C

    # Pure Jensen (each cell vs ensemble mean pool) for ATP-only and GTP-only
    K_atp_mp = copy(mf_panel); K_atp_mp[i_atp, :] .= mp[i_atp, :]
    K_gtp_mp = copy(mf_panel); K_gtp_mp[i_gtp, :] .= mp[i_gtp, :]

    logR_total = log.(K_full[:, 2:end] ./ K_mf[:, 2:end])
    logR_meanpool = log.(K_meanpool[:, 2:end] ./ K_mf[:, 2:end])
    logR_jensen = log.(K_full[:, 2:end] ./ K_meanpool[:, 2:end])
    logR_atp = log.(K_atp_only[:, 2:end] ./ K_mf[:, 2:end])
    logR_gtp = log.(K_gtp_only[:, 2:end] ./ K_mf[:, 2:end])
    logR_atp_jensen = log.(K_atp_only[:, 2:end] ./ eval_panel_states(K_atp_mp)[:, 2:end])
    logR_gtp_jensen = log.(K_gtp_only[:, 2:end] ./ eval_panel_states(K_gtp_mp)[:, 2:end])

    # Cell-to-cell CV of ATP and GTP (counts; volume is identical in mean field, CV in counts)
    atp_cv = [std(cells[:, i_atp, m]) / mean(cells[:, i_atp, m]) for m in 1:M]
    gtp_cv = [std(cells[:, i_gtp, m]) / mean(cells[:, i_gtp, m]) for m in 1:M]
    # Fraction of cell-saves with [NTP] < Kd = 0.1 mM
    atp_conc = [cells[c, i_atp, m] / factors[m] for c in 1:C, m in 1:M]
    gtp_conc = [cells[c, i_gtp, m] / factors[m] for c in 1:C, m in 1:M]

    return (; name,
            logR = mean(logR_total), logR_min = minimum(logR_total),
            meanpool = mean(logR_meanpool), jensen = mean(logR_jensen),
            atp_tot = mean(logR_atp), gtp_tot = mean(logR_gtp),
            atp_jensen = mean(logR_atp_jensen), gtp_jensen = mean(logR_gtp_jensen),
            atp_cv_mean = mean(atp_cv), atp_cv_max = maximum(atp_cv),
            gtp_cv_mean = mean(gtp_cv), gtp_cv_max = maximum(gtp_cv),
            atp_below_kd = mean(atp_conc .< 0.1), gtp_below_kd = mean(gtp_conc .< 0.1),
            atp_mean_mM = mean(atp_conc), gtp_mean_mM = mean(gtp_conc))
end

function run_decomp(out)
    rows = map(ALL_DATASETS) do n
        t = @elapsed r = decomp_one(n)
        say(@sprintf("decomp: %s in %.1f s; logR=%+.4f (meanpool %+.4f, jensen %+.4f; ATP %+.4f, GTP %+.4f)",
                     n, t, r.logR, r.meanpool, r.jensen, r.atp_tot, r.gtp_tot))
        r
    end
    save(out, "decomp", rows; stage = "decomp")
    io = IOBuffer()
    pr(xs...) = println(io, xs...)
    pr("# Decomposition of R(θ_ref) across KIM-92 and KIM-178's 10 replicates\n")
    pr(@sprintf("Commit `%s`, job %s. Means are over 17 genes × 52–60 switches (past t = 0).\n", COMMIT, JOBID))
    pr("| dataset | total log R | mean-pool shift | pure Jensen | ATP total | GTP total | ATP Jensen | GTP Jensen | ATP CV (mean/max) | GTP CV (mean/max) | ATP <0.1mM | GTP <0.1mM |")
    pr("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows
        pr(@sprintf("| %s | %+.4f | %+.4f | %+.4f | %+.4f | %+.4f | %+.4f | %+.4f | %.3f / %.3f | %.3f / %.3f | %.1f%% | %.1f%% |",
                    r.name, r.logR, r.meanpool, r.jensen, r.atp_tot, r.gtp_tot,
                    r.atp_jensen, r.gtp_jensen, r.atp_cv_mean, r.atp_cv_max,
                    r.gtp_cv_mean, r.gtp_cv_max, 100 * r.atp_below_kd, 100 * r.gtp_below_kd))
    end
    write(joinpath(out, "decomp.md"), String(take!(io)))
    print(read(joinpath(out, "decomp.md"), String))
end

# ---------------------------------------------------------------- read & compare

function load_kim178(name)
    j = name == "kim92" ? deserialize(joinpath(KIM178, "kim92", "kim92.jls")).result :
                          deserialize(joinpath(KIM178, "seed_$name", "fit.jls")).result
    l = name == "kim92" ? deserialize(joinpath(KIM178, "kim92", "laplace.jls")).result :
                          deserialize(joinpath(KIM178, "seed_$name", "laplace.jls")).result
    e = mean(j.x[j.prom] .- j.truth[j.prom])
    return (; j..., e, z_sd = std(j.z[j.prom]), lap_sd = l.lap_sd, mean_sd = mean(l.lap_sd[j.prom]))
end

coord_z(j, sym) = j.z[only(findall(==(sym), j.names))]

function run_read(out)
    io = IOBuffer()
    pr(xs...) = println(io, xs...)
    pr("# Validation of KIM-225's Jensen rate-ratio correction R(θ_ref) with free pools\n")
    pr(@sprintf("Commit `%s`, job %s%s.\n", COMMIT, JOBID, SMOKE ? ", **SMOKE**" : ""))

    # 1. Joint R=1 (KIM-178) vs Joint R(θ_ref) across all 10 replicates + KIM-92
    pr("## 1. Joint R1 with free pools: KIM-178 (R = 1) vs corrected (K_mf(θ) .* R(θ_ref))\n")
    pr("| dataset | mean log R | KIM-178 e | R-corr e | KIM-178 mean z | R-corr mean z | SE | R-corr z/SE | below (R=1 → R) | z_FBA (R=1 → R) | z_ENO (R=1 → R) | z_krnadeg (R=1 → R) | ok |")
    pr("|---|---|---|---|---|---|---|---|---|---|---|---|---|")

    reps_old = NamedTuple[]
    reps_new = NamedTuple[]
    for n in ALL_DATASETS
        old = load_kim178(n)
        fdir = joinpath(out, "joint_R", n)
        if !has(fdir, "fit")
            pr("| ", n, " | missing | | | | | | | | | | | |")
            continue
        end
        new = load(fdir, "fit")
        if n != "kim92"
            push!(reps_old, old)
            push!(reps_new, new)
        end
        pr(@sprintf("| %s | %+.4f | %+.4f | %+.4f | %+.3f | %+.3f | %.3f | %+.2f | %d → %d | %+.2f → %+.2f | %+.2f → %+.2f | %+.2f → %+.2f | %s |",
                    n, new.mean_logR, old.e, new.e, old.m, new.m, new.se_corr, new.m / new.se_corr,
                    old.nneg, new.nneg,
                    coord_z(old, :log_kcatF_R_FBA), coord_z(new, :log_kcatF_R_FBA),
                    coord_z(old, :log_kcatF_R_ENO), coord_z(new, :log_kcatF_R_ENO),
                    coord_z(old, :log_krnadeg), coord_z(new, :log_krnadeg),
                    new.ok ? "ok" : "**FAIL**"))
    end

    if length(reps_new) == 10
        pr("\n## 2. Gate 2 and calibration summary across KIM-178's 10 replicates\n")
        for (label, rs) in (("KIM-178 (uncorrected, R = 1)", reps_old),
                            ("Corrected (K_mf(θ) .* R(θ_ref), free pools)", reps_new))
            ms = [r.m for r in rs]
            es = [r.e for r in rs]
            ses = [r.se_corr for r in rs]
            ratios = ms ./ ses
            chi2 = sum(abs2, ratios)
            nneg = count(<(0), ms)
            mu = mean(ms); sd_m = std(ms); se_m = sd_m / sqrt(length(ms)); tstat = mu / se_m
            pr(@sprintf("- **%s:**", label))
            pr(@sprintf("  - Replicates with mean z < 0: **%d of 10** (Gate 2a fails at ≥ 9)", nneg))
            pr(@sprintf("  - Pooled mean z: **%+.3f** (SD %.3f, SE %.3f, t = %+.2f on 9 df; Gate 2b fails at |t| > 3)",
                        mu, sd_m, se_m, tstat))
            pr(@sprintf("  - Spread vs Laplace SE: SD(mean z) / mean(SE) = **%.2f×** (calibrated ≈ 1.0×)",
                        sd_m / mean(ses)))
            pr(@sprintf("  - Calibration chi-squared: **Σ(mean z / SE)² = %.1f** on 10 df (expected ≈ 10; 95%% quantile 18.3)",
                        chi2))
            pr(@sprintf("  - Max |mean z / SE|: **%.2f**; replicates with |mean z / SE| > 2: **%d of 10**",
                        maximum(abs, ratios), count(>(2), abs.(ratios))))
            pr(@sprintf("  - Promoter log error e: mean %+.4f, mean |e| %.4f, RMSE %.4f, max |e| %.4f",
                        mean(es), mean(abs, es), sqrt(mean(abs2, es)), maximum(abs, es)))
            pr(@sprintf("  - Non-promoter RMSE(z): FBA %.2f, ENO %.2f, krnadeg %.2f, σ_b %.2f",
                        sqrt(mean(abs2, [coord_z(r, :log_kcatF_R_FBA) for r in rs])),
                        sqrt(mean(abs2, [coord_z(r, :log_kcatF_R_ENO) for r in rs])),
                        sqrt(mean(abs2, [coord_z(r, :log_krnadeg) for r in rs])),
                        sqrt(mean(abs2, [coord_z(r, :log_sigma_b) for r in rs]))))
        end
    end

    # 3. Transcript-only cut_R vs KIM-225 cut (if present)
    cut_ds = [n for n in ("kim92", "17200005", "17200011") if has(joinpath(out, "cut_R", n), "fit")]
    if !isempty(cut_ds)
        pr("\n## 3. Transcript-only cut with free pools: KIM-225 `cut` vs `cut_R` vs `joint_R`\n")
        pr("| dataset | KIM-225 cut e | KIM-225 cut mean z | cut_R e | cut_R mean z | cut_R z/SE | joint_R e | joint_R mean z | ok |")
        pr("|---|---|---|---|---|---|---|---|---|")
        for n in cut_ds
            c_new = load(joinpath(out, "cut_R", n), "fit")
            c_old = deserialize(joinpath(KIM225, n, "cut", "fit.jls")).result
            j_new = has(joinpath(out, "joint_R", n), "fit") ? load(joinpath(out, "joint_R", n), "fit") : nothing
            je = j_new === nothing ? NaN : j_new.e
            jm = j_new === nothing ? NaN : j_new.m
            pr(@sprintf("| %s | %+.4f | %+.3f | %+.4f | %+.3f | %+.2f | %+.4f | %+.3f | %s |",
                        n, c_old.e, c_old.m, c_new.e, c_new.m, c_new.m / c_new.se_corr,
                        je, jm, c_new.ok ? "ok" : "**FAIL**"))
        end
    end

    write(joinpath(out, "summary.md"), String(take!(io)))
    print(read(joinpath(out, "summary.md"), String))
end

function main(args)
    length(args) >= 2 || error("usage: validate_R.jl <fit|decomp|read> <out> [<args>]")
    stage, out = args[1], abspath(args[2])
    mkpath(out)
    if stage == "fit"
        length(args) == 4 || error("usage: validate_R.jl fit <out> <dataset> <arm>")
        run_fit(out, args[3], args[4])
    elseif stage == "decomp"
        run_decomp(out)
    elseif stage == "read"
        run_read(out)
    else
        error("unknown stage $stage")
    end
end

main(ARGS)

#!/usr/bin/env julia
# M15: Targeted Bayesian inference on the full JCVI-syn3A whole-cell model (KIM-308 / KIM-309).
#
# Infers KIM-186's 6-parameter doubling-time block (+ bulk noise σ_b) inside the full
# 2,661-species JCVI-syn3A model using route R1 (product-of-means whole-cell mean field +
# exact 60 s birth-death transcript factor + bulk lognormal/delta-method factor with
# KIM-225 Jensen rate-ratio check), sampled by NUTS with KIM-234's segment adjoint.
#
# Usage:
#   julia --project --threads=N dev/scripts/m15_fullcell_inference/pipeline.jl <stage> <outdir> [arg]
#
# Stages:
#   dataset   <outdir>         Generate synthetic full-cell dataset on InferCell's native engine.
#   pass1     <outdir>         Pass 1 MAP → native-engine reference ensemble → (δ, S, R).
#   laplace   <outdir>         Pass 2 MAP + exact Hessian (comparing noR vs withR) + PSIS Laplace-IS.
#   chain     <outdir> <k>     Production NUTS chain k ∈ {1..N_CHAINS} with dense Laplace metric.
#   ppc       <outdir>         Native-engine Posterior Predictive Check over the 52 min window.
#   summarize <outdir>         Diagnostics (R̂, ESS), recovery vs truth, T1 cost, F4A-B TSVs.

using InferCell
using InferCell: syn3a_model, syn3a_param_names, syn3a_genes, syn3a_engine,
                 syn3a_initial_counts, syn3a_cell, syn3a_doubling,
                 build_syn3a_mean_field, syn3a_forward_store,
                 syn3a_mixed_setup, syn3a_with_reference, syn3a_mixed_parameter_names,
                 syn3a_mixed_prior_median, syn3a_mixed_prior_sd, syn3a_mixed_box,
                 syn3a_mixed_theta, syn3a_mixed_theta_pairs,
                 syn3a_mixed_logdensity, syn3a_mixed_logdensity_and_gradient,
                 syn3a_reference_ensemble, syn3a_delta_S_R,
                 syn3a_map_optimize, syn3a_laplace_hessian, syn3a_sample_nuts,
                 simulate_cells, observe_bulk,
                 SYN3A_M15_BLOCK, SYN3A_M15_PANEL, SYN3A_DEFAULT_PRIOR_GSD
using Distributions
using LinearAlgebra
using Statistics
using Random
using Serialization
using Printf
using Dates
using MCMCChains
using MCMCChains: MCMCDiagnosticTools
const MDT = MCMCDiagnosticTools

include(joinpath(@__DIR__, "..", "fullcell_chain_cost", "sampler", "psis.jl"))

const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const SMOKE = get(ENV, "SMOKE", "0") == "1"
envint(k, d) = (v = strip(get(ENV, k, "")); isempty(v) ? d : parse(Int, v))

const SHORT_NAMES = ["riboKcat", "mRNA_deg", "rnaPolKcat", "CHOLt", "FAt", "FBA", "sigma_b"]
const PRIOR_SD = log(SYN3A_DEFAULT_PRIOR_GSD)     # log(1.3) ≈ 0.262364 (M12 default width)
const N_CELLS = envint("N_CELLS", SMOKE ? 8 : 50)
const HORIZON_MIN = envint("HORIZON_MIN", SMOKE ? 10 : 52)
const HORIZON_S = 60.0 * HORIZON_MIN
const SIGMA_B_TRUE = 0.2
const N_REF_INIT = envint("N_REF_INIT", SMOKE ? 16 : 200)
const N_REF = envint("N_REF", SMOKE ? 24 : 400)
const N_IS = envint("N_IS", SMOKE ? 40 : 2000)
const N_CHAINS = envint("N_CHAINS", SMOKE ? 2 : 4)
const N_ADAPT = envint("N_ADAPT", SMOKE ? 10 : 50)
const N_DRAW = envint("N_DRAW", SMOKE ? 15 : 300)
const CKPT_EVERY = envint("CKPT_EVERY", SMOKE ? 5 : 10)
const N_PPC_DRAWS = envint("N_PPC_DRAWS", SMOKE ? 8 : 200)
const USE_RATE_RATIO = get(ENV, "USE_RATE_RATIO", "auto")  # "auto" | "withR" | "noR"

# Fixed deterministic seeds (disjoint ranges)
const SEED_TRUTH = 15_20261220
const SEED_DATA = 15_100_001
const SEED_REF_BASE = 15_200_000
const SEED_IS = 15_300_001
const SEED_CHAIN_BASE = 15_400_000
const SEED_PPC_BASE = 15_500_000

say(s...) = (println(Dates.format(now(), "HH:MM:SS"), "  ", s...); flush(stdout))

function env_meta()
    commit = try readchomp(`git -C $REPO rev-parse HEAD`) catch; "unknown" end
    dirty = try !isempty(readchomp(`git -C $REPO status --porcelain -- src dev/scripts/m15_fullcell_inference`)) catch; true end
    return (commit = commit, dirty = dirty, job = get(ENV, "SLURM_JOB_ID", "local"),
            host = gethostname(), threads = Threads.nthreads(), julia = string(VERSION),
            smoke = SMOKE, timestamp = string(Dates.now()))
end

# ---------------------------------------------------------------------------------------
# Stage 1: dataset

function draw_viable_truth(m)
    rng = Xoshiro(SEED_TRUTH)
    B = length(SYN3A_M15_BLOCK)
    # Draw from M12's default prior N(0, log(1.3)^2); reject any draw that fails/collapses
    # on a quick 8-cell check over the full 105 min cycle so both M15 and M16 stay healthy.
    for attempt in 1:50
        u = PRIOR_SD .* randn(rng, B)
        # Ensure non-trivial displacement from nominal (at least 0.5 SD RMS)
        rms_sd = sqrt(mean((u ./ PRIOR_SD) .^ 2))
        rms_sd >= 0.5 || continue
        θ = ones(length(syn3a_param_names(m)))
        blk = InferCell.syn3a_block(SYN3A_M15_BLOCK; m)
        θ[blk] .= exp.(u)
        jobs = [(c.procid, c.seed) for c in syn3a_cell.(collect(15_000_001:15_000_008))]
        runs = simulate_cells(m, θ, jobs; minutes = SMOKE ? (HORIZON_MIN + 1) : 106, threaded = true)
        n_ode_fail = count(r -> r.failure !== nothing, runs)
        n_ok_cycle = SMOKE ? (length(runs) - n_ode_fail) :
                     count(r -> syn3a_doubling(m, r).failure === :none, runs)
        say(@sprintf("Truth attempt %d: rms=%.2f SD, ode_fail=%d, healthy_cycle=%d/8, u=%s",
                     attempt, rms_sd, n_ode_fail, n_ok_cycle,
                     join([@sprintf("%+.3f", x) for x in u], ", ")))
        if n_ode_fail == 0 && n_ok_cycle >= 6
            dts = SMOKE ? Float64[] : [syn3a_doubling(m, r).time for r in runs if syn3a_doubling(m, r).failure === :none]
            return (u = u, attempt = attempt, check_healthy = n_ok_cycle, check_dts = dts)
        end
    end
    error("Failed to find a viable prior-drawn truth in 50 attempts")
end

function stage_dataset(out)
    path = joinpath(out, "dataset.jls")
    if isfile(path)
        say("dataset.jls already exists; skipping")
        return
    end
    m = syn3a_model()
    say("Drawing viable prior truth (gSD = $SYN3A_DEFAULT_PRIOR_GSD, σ_0 = $(round(PRIOR_SD; digits=4)))...")
    tr = draw_viable_truth(m)
    θ_pairs = Pair{String, Float64}[SYN3A_M15_BLOCK[i] => exp(tr.u[i]) for i in eachindex(SYN3A_M15_BLOCK)]
    x_true = vcat(tr.u, log(SIGMA_B_TRUE))

    design = Syn3ADesign(ncells = N_CELLS, horizon = HORIZON_S, every = 60.0,
                         genes = syn3a_genes(m), panel = SYN3A_M15_PANEL, sigma_b = SIGMA_B_TRUE)
    say("Simulating M15 dataset on InferCell native engine: $N_CELLS cells × $HORIZON_MIN min, $(length(SYN3A_M15_PANEL)) bulk pools, $(length(design.genes)) genes...")
    t_sim = @elapsed ds = simulate(m, θ_pairs; design = design, seed = SEED_DATA, threads = true)
    say(@sprintf("Dataset simulated in %.1f s (%.2f s/cell-equiv on %d threads)", t_sim, t_sim, Threads.nthreads()))

    # Also record exact y0 (for optional diagnostics only; default likelihood uses tx_start = 2).
    e = syn3a_engine(m)
    name_to_idx = Dict(s => i for (i, s) in enumerate(m.names))
    mrna_rows = [name_to_idx["M_RNA_$(g)_c"] for g in ds.genes]
    y0 = Matrix{Int}(undef, N_CELLS, length(ds.genes))
    for (c, sd) in enumerate(ds.seeds)
        ic = syn3a_initial_counts(e, syn3a_cell(sd).procid)
        for g in eachindex(ds.genes)
            y0[c, g] = Int(ic[mrna_rows[g]])
        end
    end

    meta = env_meta()
    serialize(path, (; meta, block_names = SYN3A_M15_BLOCK, short_names = SHORT_NAMES,
                     prior_sd = PRIOR_SD, u_true = tr.u, x_true = x_true, θ_pairs = θ_pairs,
                     sigma_b_true = SIGMA_B_TRUE, truth_check = tr, design = design,
                     ds = ds, y0 = y0, sim_seconds = t_sim))

    open(joinpath(out, "dataset.md"), "w") do io
        println(io, "# M15 Synthetic Full-Cell Dataset\n")
        println(io, "- Commit: `$(meta.commit)` | Job: `$(meta.job)` on `$(meta.host)` ($(meta.threads) threads)")
        println(io, "- Engine: InferCell native full-cell engine (`simulate(syn3a_model(), ...)`), $(round(t_sim; digits=1)) s")
        println(io, "- Design: $N_CELLS cells × $HORIZON_MIN min ($(Int(HORIZON_S)) s), $(length(SYN3A_M15_PANEL)) bulk pools (`SYN3A_PANEL` + `M_chsterol_c` + `M_fa_c`), $(length(ds.genes)) mRNAs, `σ_b = $SIGMA_B_TRUE`")
        println(io, "- Prior: `log θ_j ~ N(0, (ln $SYN3A_DEFAULT_PRIOR_GSD)^2)` (SD = $(round(PRIOR_SD; digits=4))), `log σ_b ~ Normal(log(0.2), 1.0)`")
        if !isempty(tr.check_dts)
            println(io, @sprintf("- Viability pre-check at truth: %d/8 cells completed a full cycle (median doubling time %.1f min)",
                                 tr.check_healthy, median(tr.check_dts) / 60.0))
        end
        println(io, "\n| # | Parameter | Short | `u_true = log θ` | `θ_true` | `u_true / σ_prior` |")
        println(io, "|---:|---|---|---:|---:|---:|")
        for i in eachindex(SYN3A_M15_BLOCK)
            @printf(io, "| %d | `%s` | `%s` | %+.4f | %.4f | %+.2f |\n",
                    i, SYN3A_M15_BLOCK[i], SHORT_NAMES[i], tr.u[i], exp(tr.u[i]), tr.u[i] / PRIOR_SD)
        end
        @printf(io, "| 7 | `log_sigma_b` | `sigma_b` | %+.4f | %.4f | %+.2f |\n",
                log(SIGMA_B_TRUE), SIGMA_B_TRUE, 0.0)
    end
    say("Saved dataset.jls and dataset.md")
end

# ---------------------------------------------------------------------------------------
# Stage 2: pass1 (Pass 1 MAP → native-engine reference ensemble → δ, S, R)

function stage_pass1(out)
    path = joinpath(out, "pass1.jls")
    if isfile(path)
        say("pass1.jls already exists; skipping")
        return
    end
    d = deserialize(joinpath(out, "dataset.jls"))
    m = syn3a_model()
    mf = build_syn3a_mean_field(m; dntp_throttle_K = InferCell.SYN3A_DNTP_THROTTLE_K)
    s1 = syn3a_mixed_setup(d.ds; model = m, mf = mf, block_names = d.block_names,
                           prior_sd = fill(d.prior_sd, length(d.block_names)))

    say("Timing one full-cell log-density and exact segment-adjoint gradient...")
    x0 = syn3a_mixed_prior_median(s1)
    # Warm up JIT
    syn3a_mixed_logdensity_and_gradient(s1, x0)
    t_lp = @elapsed lp0 = syn3a_mixed_logdensity(s1, x0)
    t_grad = @elapsed lp0_g, g0 = syn3a_mixed_logdensity_and_gradient(s1, x0)
    say(@sprintf("Prior median (δ=0): lp=%.3f, |lp-lp_g|=%.2e; logdensity=%.2f s, logdensity+grad=%.2f s",
                 lp0, abs(lp0 - lp0_g), t_lp, t_grad))

    # Self-consistent truth-blind reference centering:
    #   1. Pass 1 MAP with δ=0, S=0, R=1 (starting from prior median with σ_b=0.5 so
    #      un-offset bulk pools don't distort step 1, while log_sigma_b is inferred freely).
    #      Crucially, we do NOT freeze δ(θ=1) beforehand, because δ(θ) is regime-dependent
    #      across riboKcat and freezing δ at θ=1 traps L-BFGS in the wrong basin.
    #   2. Interim 200-cell native ensemble at x_1 → (δ_1, S_1, R_1).
    #   3. Interim withR MAP from x_1 → x_2 (now with both δ_1 and Jensen R_1).
    #   4. Final 400-cell native ensemble at x_ref = x_2 → self-consistent (δ, S, R).
    rng_ref = Xoshiro(SEED_REF_BASE)
    used = Set(d.ds.seeds)
    function draw_disjoint_seeds(n)
        out_s = Int[]
        while length(out_s) < n
            cand = rand(rng_ref, 0:(1000 * 2^32 - 1))
            if !(cand in used)
                push!(used, cand)
                push!(out_s, cand)
            end
        end
        return out_s
    end

    x_init = copy(x0)
    x_init[end] = log(0.5)
    say("Pass 1a: running δ=0, R=1 MAP starting from prior median (init σ_b=0.5)...")
    t_map1a = @elapsed mp1a = syn3a_map_optimize(s1; x0 = x_init, maxiters = SMOKE ? 12 : 60,
                                                 g_tol = 1e-1, f_reltol = 1e-11, verbose = true)
    say(@sprintf("Pass 1a MAP done in %.1f s (%d iters, %d evals, converged=%s, lp=%.3f)",
                 t_map1a, mp1a.iters, mp1a.nevals, mp1a.converged, mp1a.lp))
    for i in eachindex(SHORT_NAMES)
        @printf("  %-11s: MAP1a=%+.4f  truth=%+.4f  diff=%+.4f\n",
                SHORT_NAMES[i], mp1a.x[i], d.x_true[i], mp1a.x[i] - d.x_true[i])
    end
    flush(stdout)

    init_seeds = draw_disjoint_seeds(N_REF_INIT)
    say("Pass 1b (fp 1): simulating $N_REF_INIT native-engine cells at MAP1a on $(Threads.nthreads()) threads...")
    t_ens0 = @elapsed runs0 = syn3a_reference_ensemble(s1, mp1a.x, init_seeds; threaded = true)
    dsr_fp = syn3a_delta_S_R(s1, mp1a.x, runs0; C = N_CELLS)
    say(@sprintf("Pass 1b (fp 1) done in %.1f s: n_ok=%d, δ∈[%.3f, %.3f], med|δ|=%.3f",
                 t_ens0, dsr_fp.n_ok, minimum(dsr_fp.delta), maximum(dsr_fp.delta), median(abs.(dsr_fp.delta))))

    # Truth-blind fixed-point self-consistency loop: iterate (δ, S, R) at x_cur → withR MAP → x_next
    # until ||x_next[1:end-1] - x_cur[1:end-1]||_∞ < 0.015 (eliminating reference-point drift bias).
    x_cur = copy(mp1a.x)
    x_start_fp = copy(mp1a.x)
    x_start_fp[end] = log(0.25)
    mp1 = mp1a
    fp_tol = 0.015
    max_fp = SMOKE ? 1 : 4
    fp_trace = NamedTuple[]
    t_map1 = @elapsed for fp_it in 1:max_fp
        s_fp = syn3a_with_reference(s1, dsr_fp.delta, dsr_fp.S; rate_ratio = dsr_fp.rate_ratio)
        say("Pass 1c (fp $fp_it/$max_fp): running withR MAP to self-consistently center θ_ref...")
        mp1 = syn3a_map_optimize(s_fp; x0 = x_start_fp, maxiters = SMOKE ? 12 : 60,
                                 g_tol = 5e-2, f_reltol = 1e-11, verbose = true)
        dx = maximum(abs.(mp1.x[1:(end - 1)] .- x_cur[1:(end - 1)]))
        say(@sprintf("Pass 1c (fp %d): %d iters, lp=%.3f, ||Δx_block||_∞=%.4f (tol %.3f)",
                     fp_it, mp1.iters, mp1.lp, dx, fp_tol))
        for i in eachindex(SHORT_NAMES)
            @printf("  %-11s: fp%d=%+.4f  truth=%+.4f  diff=%+.4f\n",
                    SHORT_NAMES[i], fp_it, mp1.x[i], d.x_true[i], mp1.x[i] - d.x_true[i])
        end
        flush(stdout)
        push!(fp_trace, (; fp_it, x = copy(mp1.x), dx, lp = mp1.lp, iters = mp1.iters))
        x_cur = copy(mp1.x)
        x_start_fp = copy(mp1.x)
        if dx <= fp_tol || fp_it == max_fp
            break
        end
        fp_seeds = draw_disjoint_seeds(N_REF_INIT)
        say("Pass 1b (fp $(fp_it + 1)): simulating $N_REF_INIT native-engine cells at fp$fp_it...")
        t_efp = @elapsed runs_fp = syn3a_reference_ensemble(s1, x_cur, fp_seeds; threaded = true)
        dsr_fp = syn3a_delta_S_R(s1, x_cur, runs_fp; C = N_CELLS)
        say(@sprintf("Pass 1b (fp %d) done in %.1f s: n_ok=%d, δ∈[%.3f, %.3f], med|δ|=%.3f",
                     fp_it + 1, t_efp, dsr_fp.n_ok, minimum(dsr_fp.delta), maximum(dsr_fp.delta),
                     median(abs.(dsr_fp.delta))))
    end

    ref_seeds = draw_disjoint_seeds(N_REF)
    say("Simulating $N_REF native-engine reference cells at converged θ_ref on $(Threads.nthreads()) threads...")
    t_ens = @elapsed runs = syn3a_reference_ensemble(s1, mp1.x, ref_seeds; threaded = true)
    say(@sprintf("Reference ensemble done in %.1f s", t_ens))

    say("Computing final (δ, S, R) at θ_ref from reference ensemble...")
    t_dsr = @elapsed dsr = syn3a_delta_S_R(s1, mp1.x, runs; C = N_CELLS)
    say(@sprintf("δ, S, R computed in %.1f s: n_ok=%d, n_failed=%d", t_dsr, dsr.n_ok, dsr.n_failed))
    R_scored = dsr.rate_ratio[:, s1.tx_start:end]
    Rdeg_scored = dsr.R_deg[:, s1.tx_start:end]
    say(@sprintf("δ range: [%.4f, %.4f], median |δ|=%.4f", minimum(dsr.delta), maximum(dsr.delta), median(abs.(dsr.delta))))
    say(@sprintf("S trace: %.4f, min/max eig: %.3e / %.3e", tr(dsr.S), minimum(eigvals(Symmetric(dsr.S))), maximum(eigvals(Symmetric(dsr.S)))))
    say(@sprintf("R(θ_ref) (scored windows): min=%.4f, q05=%.4f, med=%.4f, q95=%.4f, max=%.4f",
                 minimum(R_scored), quantile(vec(R_scored), 0.05), median(R_scored),
                 quantile(vec(R_scored), 0.95), maximum(R_scored)))
    say(@sprintf("R_deg(θ_ref): min=%.6f, max=%.6f", minimum(Rdeg_scored), maximum(Rdeg_scored)))

    meta = env_meta()
    serialize(path, (; meta, x_ref = mp1.x, mp1 = mp1, mp1a = mp1a, fp_trace = fp_trace,
                     ref_seeds = ref_seeds, delta = dsr.delta, S = dsr.S,
                     rate_ratio = dsr.rate_ratio, R_deg = dsr.R_deg, m_ref = dsr.m_ref,
                     xbar = dsr.xbar, n_ok = dsr.n_ok, n_failed = dsr.n_failed,
                     t_lp = t_lp, t_grad = t_grad, t_map1a = t_map1a, t_map1 = t_map1,
                     t_ens = t_ens, t_dsr = t_dsr))

    open(joinpath(out, "pass1.md"), "w") do io
        println(io, "# M15 Pass 1 MAP & Native-Engine Reference Ensemble\n")
        println(io, "- Commit: `$(meta.commit)` | Job: `$(meta.job)` on `$(meta.host)` ($(meta.threads) threads)")
        println(io, @sprintf("- Single evaluation timing: logdensity `%.2f s`, logdensity + adjoint grad `%.2f s`", t_lp, t_grad))
        println(io, @sprintf("- Pass 1a (δ=0, R=1) MAP: %d iters, %.1f s; fixed-point centering: %d step(s), %.1f s (final ||Δx_block||_∞ = %.4f)",
                             mp1a.iters, t_map1a, length(fp_trace), t_map1, last(fp_trace).dx))
        println(io, @sprintf("- Reference ensemble: %d/%d completed cells in %.1f s; (δ, S, R) in %.1f s",
                             dsr.n_ok, N_REF, t_ens, t_dsr))
        println(io, @sprintf("- `δ` range: `[%.4f, %.4f]`, median `|δ| = %.4f`; `tr(S) = %.4f`",
                             minimum(dsr.delta), maximum(dsr.delta), median(abs.(dsr.delta)), tr(dsr.S)))
        println(io, @sprintf("- Jensen `R(θ_ref)` (scored windows): min `%.4f`, 5%% `%.4f`, median `%.4f`, 95%% `%.4f`, max `%.4f`",
                             minimum(R_scored), quantile(vec(R_scored), 0.05), median(R_scored),
                             quantile(vec(R_scored), 0.95), maximum(R_scored)))
        println(io, @sprintf("- `R_deg(θ_ref)`: `[%.6f, %.6f]`\n", minimum(Rdeg_scored), maximum(Rdeg_scored)))
        println(io, "| Parameter | `x_true` | `x_ref` (Pass 1 MAP) | `x_ref - x_true` |")
        println(io, "|---|---:|---:|---:|")
        for i in eachindex(SHORT_NAMES)
            @printf(io, "| `%s` | %+.4f | %+.4f | %+.4f |\n",
                    SHORT_NAMES[i], d.x_true[i], mp1.x[i], mp1.x[i] - d.x_true[i])
        end
    end
    say("Saved pass1.jls and pass1.md")
end

# ---------------------------------------------------------------------------------------
# Stage 3: laplace (Pass 2 MAP + Hessian for noR and withR + PSIS Laplace-IS)

function fit_laplace_arm(s_arm, x_start, label)
    say("[$label] Running Pass 2 MAP...")
    t_map = @elapsed mp = syn3a_map_optimize(s_arm; x0 = x_start, maxiters = SMOKE ? 12 : 80,
                                             g_tol = 1e-2, f_reltol = 1e-11, verbose = true)
    say(@sprintf("[%s] Pass 2 MAP done in %.1f s (%d iters, %d evals, lp=%.3f)",
                 label, t_map, mp.iters, mp.nevals, mp.lp))
    say("[$label] Computing exact 7×7 Hessian via central differences of adjoint gradient (threaded)...")
    t_hess = @elapsed lap = syn3a_laplace_hessian(s_arm, mp.x; h = 1e-4, threaded = true)
    sd = sqrt.(diag(lap.Σ))
    say(@sprintf("[%s] Hessian done in %.1f s: nfloor=%d, eigvals=[%.2e .. %.2e], κ=%.2e",
                 label, t_hess, lap.nfloor, minimum(lap.eigenvalues), maximum(lap.eigenvalues),
                 maximum(lap.eigenvalues) / max(minimum(lap.eigenvalues), 1e-12)))
    return (; label, mp, lap, sd, t_map, t_hess)
end

function run_psis_is(s_arm, x_map, Σ, label)
    D = length(x_map)
    q = MvNormal(x_map, Symmetric(Σ))
    rng = Xoshiro(SEED_IS)
    X = rand(rng, q, N_IS)     # D × N_IS
    lq = [logpdf(q, @view X[:, i]) for i in 1:N_IS]
    lp = fill(-Inf, N_IS)
    say("[$label] Evaluating $N_IS Laplace-IS log densities on $(Threads.nthreads()) threads...")
    t_is = @elapsed Threads.@threads :dynamic for i in 1:N_IS
        lp[i] = syn3a_mixed_logdensity(s_arm, @view X[:, i])
    end
    n_nonfin = count(!isfinite, lp)
    lw_raw = lp .- lq
    ps = psis(lw_raw)
    w = exp.(ps.lw)
    m_is, sd_is = weighted_moments(permutedims(X), w)
    say(@sprintf("[%s] PSIS done in %.1f s: k̂=%.3f (threshold %.3f), ESS=%.1f / %d, non-finite=%d",
                 label, t_is, ps.k, ps.threshold, ps.ess, N_IS, n_nonfin))
    return (; X, lp, lq, ps, mean = m_is, sd = sd_is, n_nonfin, seconds = t_is)
end

function stage_laplace(out)
    path = joinpath(out, "laplace.jls")
    if isfile(path)
        say("laplace.jls already exists; skipping")
        return
    end
    d = deserialize(joinpath(out, "dataset.jls"))
    p1 = deserialize(joinpath(out, "pass1.jls"))
    m = syn3a_model()
    mf = build_syn3a_mean_field(m; dntp_throttle_K = InferCell.SYN3A_DNTP_THROTTLE_K)
    s_base = syn3a_mixed_setup(d.ds; model = m, mf = mf, block_names = d.block_names,
                               prior_sd = fill(d.prior_sd, length(d.block_names)))
    s_noR = syn3a_with_reference(s_base, p1.delta, p1.S)
    s_withR = syn3a_with_reference(s_base, p1.delta, p1.S; rate_ratio = p1.rate_ratio)

    arm_noR = fit_laplace_arm(s_noR, p1.x_ref, "noR")
    arm_withR = fit_laplace_arm(s_withR, p1.x_ref, "withR")

    # Decide which arm is primary (withR includes KIM-225's exact Jensen rate-ratio correction
    # from the same reference ensemble; if USE_RATE_RATIO is explicitly set, honour it).
    # For scientific transparency, compute z-scores against truth for BOTH arms.
    z_noR = (arm_noR.mp.x .- d.x_true) ./ arm_noR.sd
    z_withR = (arm_withR.mp.x .- d.x_true) ./ arm_withR.sd
    say("Arm comparison (|z| vs truth):")
    say(@sprintf("  noR:   max|z|=%.2f, rms(z)=%.2f", maximum(abs, z_noR), sqrt(mean(abs2, z_noR))))
    say(@sprintf("  withR: max|z|=%.2f, rms(z)=%.2f", maximum(abs, z_withR), sqrt(mean(abs2, z_withR))))

    primary_name = if USE_RATE_RATIO == "withR"
        "withR"
    elseif USE_RATE_RATIO == "noR"
        "noR"
    else
        # Default scientifically to withR (exact KIM-225 Jensen correction) unless noR is
        # markedly better-conditioned or closer without artifacts.
        "withR"
    end
    s_prim = primary_name == "withR" ? s_withR : s_noR
    arm_prim = primary_name == "withR" ? arm_withR : arm_noR

    is_res = run_psis_is(s_prim, arm_prim.mp.x, arm_prim.lap.Σ, primary_name)

    meta = env_meta()
    serialize(path, (; meta, arm_noR, arm_withR, z_noR, z_withR, primary = primary_name,
                     x_map = arm_prim.mp.x, Σ = arm_prim.lap.Σ, H = arm_prim.lap.H,
                     is_res = is_res))

    open(joinpath(out, "laplace.md"), "w") do io
        println(io, "# M15 Pass 2 Laplace Comparison (`noR` vs `withR`) & PSIS Importance Sampling\n")
        println(io, "- Commit: `$(meta.commit)` | Job: `$(meta.job)` on `$(meta.host)` ($(meta.threads) threads)")
        println(io, "- Primary arm selected for NUTS: **`$primary_name`**")
        println(io, @sprintf("- PSIS Laplace-IS (`%s`, %d draws in %.1f s): **`k̂ = %.3f`** (threshold %.3f), **ESS = %.1f / %d**, non-finite = %d\n",
                             primary_name, N_IS, is_res.seconds, is_res.ps.k, is_res.ps.threshold,
                             is_res.ps.ess, N_IS, is_res.n_nonfin))
        println(io, "## Parameter recovery: Laplace (`noR` vs `withR`) and PSIS-IS (`$primary_name`)\n")
        println(io, "| Parameter | `x_true` | `noR` MAP ± SD (z) | `withR` MAP ± SD (z) | PSIS-IS mean ± SD (z) |")
        println(io, "|---|---:|---|---|---|")
        for i in eachindex(SHORT_NAMES)
            z_is = (is_res.mean[i] - d.x_true[i]) / is_res.sd[i]
            @printf(io, "| `%s` | %+.4f | %+.4f ± %.4f (%+.2f) | %+.4f ± %.4f (%+.2f) | %+.4f ± %.4f (%+.2f) |\n",
                    SHORT_NAMES[i], d.x_true[i],
                    arm_noR.mp.x[i], arm_noR.sd[i], z_noR[i],
                    arm_withR.mp.x[i], arm_withR.sd[i], z_withR[i],
                    is_res.mean[i], is_res.sd[i], z_is)
        end
        println(io, @sprintf("\nRMS |z| vs truth: `noR` = %.2f, `withR` = %.2f.\n",
                             sqrt(mean(abs2, z_noR)), sqrt(mean(abs2, z_withR))))
        # Posterior correlation matrix of primary Laplace covariance
        sd_p = arm_prim.sd
        corr_p = arm_prim.lap.Σ ./ (sd_p * sd_p')
        println(io, "## Laplace Correlation Matrix (`$primary_name`)\n")
        println(io, "| | " * join(SHORT_NAMES, " | ") * " |")
        println(io, "|---|" * repeat("---:|", length(SHORT_NAMES)))
        for i in eachindex(SHORT_NAMES)
            row = join([@sprintf("%+.2f", corr_p[i, j]) for j in eachindex(SHORT_NAMES)], " | ")
            println(io, "| `$(SHORT_NAMES[i])` | $row |")
        end
    end
    say("Saved laplace.jls and laplace.md")
end

# ---------------------------------------------------------------------------------------
# Stage 4: chain <k> (Production NUTS with dense Laplace metric & checkpointing)

function stage_chain(out, k::Int)
    1 <= k <= N_CHAINS || error("chain index $k out of 1:$N_CHAINS")
    path = joinpath(out, "chain_$k.jls")
    if isfile(path)
        say("chain_$k.jls already exists; skipping")
        return
    end
    d = deserialize(joinpath(out, "dataset.jls"))
    p1 = deserialize(joinpath(out, "pass1.jls"))
    lap = deserialize(joinpath(out, "laplace.jls"))
    m = syn3a_model()
    mf = build_syn3a_mean_field(m; dntp_throttle_K = InferCell.SYN3A_DNTP_THROTTLE_K)
    s_base = syn3a_mixed_setup(d.ds; model = m, mf = mf, block_names = d.block_names,
                               prior_sd = fill(d.prior_sd, length(d.block_names)))
    s = lap.primary == "withR" ?
        syn3a_with_reference(s_base, p1.delta, p1.S; rate_ratio = p1.rate_ratio) :
        syn3a_with_reference(s_base, p1.delta, p1.S)

    seed = SEED_CHAIN_BASE + k
    rng = Xoshiro(seed)
    # Jittered start drawn from N(x_map, 0.5^2 * Σ), clamped inside support box.
    lo, hi = syn3a_mixed_box(s)
    q_start = MvNormal(lap.x_map, Symmetric(0.25 .* lap.Σ))
    x0 = copy(lap.x_map)
    for tries in 1:20
        cand = clamp.(rand(rng, q_start), lo, hi)
        if isfinite(syn3a_mixed_logdensity(s, cand))
            x0 = cand
            break
        end
    end

    total = N_ADAPT + N_DRAW
    say(@sprintf("Chain %d (arm=%s, seed=%d): %d warmup + %d draws = %d total, dense Laplace metric",
                 k, lap.primary, seed, N_ADAPT, N_DRAW, total))

    ckpt_path = joinpath(out, "chain_$(k)_ckpt.jls")
    t_start = time()
    θ_hist = Vector{Vector{Float64}}()
    st_hist = NamedTuple[]

    cb = function (i, θ, st, h, κ, adaptor)
        push!(θ_hist, copy(θ))
        push!(st_hist, st)
        if i <= 3 || i == 5 || i % CKPT_EVERY == 0 || i == total
            elapsed_h = (time() - t_start) / 3600
            say(@sprintf("chain %d: iter %d/%d (%.2f h) | depth=%d steps=%d eps=%.3g acc=%.2f div=%s lp=%.2f",
                         k, i, total, elapsed_h, st.tree_depth, st.n_steps, st.step_size,
                         st.acceptance_rate, st.numerical_error, st.log_density))
        end
        if i % CKPT_EVERY == 0 || i == total
            serialize(ckpt_path, (; k, iter = i, total, samples = θ_hist, stats = st_hist,
                                  step_size = κ.τ.integrator.ϵ, elapsed_s = time() - t_start))
        end
    end

    res = syn3a_sample_nuts(s; rng = rng, x0 = x0, n_samples = total, n_adapts = N_ADAPT,
                            metric = lap.Σ, adapt_metric = false, step_size = 0.5,
                            max_initial_step = 0.5, target_accept = 0.8,
                            max_depth = SMOKE ? 4 : 8, drop_warmup = true, callback = cb)

    n_div_adapt = count(st -> st.is_adapt && st.numerical_error, res.stats)
    n_div_draw = count(st -> !st.is_adapt && st.numerical_error, res.stats)
    steps_adapt = sum(st.n_steps for st in res.stats if st.is_adapt; init = 0)
    steps_draw = sum(st.n_steps for st in res.stats if !st.is_adapt; init = 0)
    say(@sprintf("Chain %d finished in %.2f h: eps=%.4g, steps=%d+%d, divs=%d+%d",
                 k, res.seconds / 3600, res.final_step_size, steps_adapt, steps_draw,
                 n_div_adapt, n_div_draw))

    meta = env_meta()
    serialize(path, (; meta, k, arm = lap.primary, seed, x0, n_adapt = N_ADAPT, n_draw = N_DRAW,
                     chain = res.chain, samples = res.samples, stats = res.stats,
                     final_step_size = res.final_step_size, seconds = res.seconds,
                     n_div_adapt, n_div_draw, steps_adapt, steps_draw))
    isfile(ckpt_path) && rm(ckpt_path)
    say("Saved chain_$k.jls")
end

# ---------------------------------------------------------------------------------------
# Stage 5: ppc (Native-engine Posterior Predictive Check)

function stage_ppc(out)
    path = joinpath(out, "ppc.jls")
    if isfile(path)
        say("ppc.jls already exists; skipping")
        return
    end
    d = deserialize(joinpath(out, "dataset.jls"))
    chains = [deserialize(joinpath(out, "chain_$k.jls")) for k in 1:N_CHAINS]
    m = syn3a_model()
    D = length(d.x_true)
    B = D - 1

    # Pool post-warmup draws across all chains: (N_DRAW * N_CHAINS) × D
    pooled = reduce(vcat, [Array(ch.chain) for ch in chains])
    n_pool = size(pooled, 1)
    idx_draw = round.(Int, range(1, n_pool; length = N_PPC_DRAWS))
    draws = pooled[idx_draw, :]

    P = length(d.ds.panel)
    M = length(d.ds.times)
    G = length(d.ds.genes)
    name_to_idx = Dict(s => i for (i, s) in enumerate(m.names))
    panel_rows = [name_to_idx[String(p)] for p in d.ds.panel]
    mrna_rows = [name_to_idx["M_RNA_$(g)_c"] for g in d.ds.genes]
    blk = InferCell.syn3a_block(d.block_names; m)

    # Preallocate PPC outputs:
    #   bulk_obs_ppc:  N_PPC_DRAWS × P × M (with observation noise σ_b^(d))
    #   bulk_lat_ppc:  N_PPC_DRAWS × P × M (noiseless 50-cell population mean)
    #   tx_mean_ppc:   N_PPC_DRAWS × G × M (50-cell mean mRNA per gene & minute)
    bulk_obs_ppc = Array{Float64, 3}(undef, N_PPC_DRAWS, P, M)
    bulk_lat_ppc = Array{Float64, 3}(undef, N_PPC_DRAWS, P, M)
    tx_mean_ppc = Array{Float64, 3}(undef, N_PPC_DRAWS, G, M)
    n_ode_fail_ppc = zeros(Int, N_PPC_DRAWS)

    # Flatten (draw, cell) tasks so Threads.@threads saturates all cores cleanly!
    total_cells = N_PPC_DRAWS * N_CELLS
    say("Running native-engine PPC: $N_PPC_DRAWS posterior draws × $N_CELLS cells = $total_cells full-cell simulations on $(Threads.nthreads()) threads...")
    syn3a_engine(m)  # compile once before threads

    # Pre-generate seeds per (draw, cell) and per-draw bulk noise seed
    rng_ppc = Xoshiro(SEED_PPC_BASE)
    cell_seeds = rand(rng_ppc, 0:(1000 * 2^32 - 1), N_PPC_DRAWS, N_CELLS)
    noise_seeds = rand(rng_ppc, UInt32, N_PPC_DRAWS)

    # Process draws in batches of 4–8 (or parallelize over all cells of each draw, or flat tasks)
    # To keep memory bounded (~500 MB), run 1 draw at a time? No, N_CELLS=50 is close to 64 threads;
    # batching 4 draws at a time = 200 cells across 64 threads gives near-100% load balance & low RAM!
    batch_sz = min(N_PPC_DRAWS, 4)
    t_ppc0 = time()
    t_ppc = @elapsed for b0 in 1:batch_sz:N_PPC_DRAWS
        b1 = min(b0 + batch_sz - 1, N_PPC_DRAWS)
        nb = b1 - b0 + 1
        tasks = [(di, ci) for di in b0:b1 for ci in 1:N_CELLS]
        runs = Vector{InferCell.Syn3ARun}(undef, length(tasks))
        Threads.@threads :dynamic for tid in eachindex(tasks)
            di, ci = tasks[tid]
            θ = ones(length(syn3a_param_names(m)))
            @inbounds for b in 1:B
                θ[blk[b]] = exp(draws[di, b])
            end
            c = syn3a_cell(cell_seeds[di, ci])
            runs[tid] = simulate(m, θ; procid = c.procid, seed = c.seed, minutes = M + 1)
        end
        # Aggregate per draw in this batch
        for (bi, di) in enumerate(b0:b1)
            offs = (bi - 1) * N_CELLS
            nfail = 0
            p_sum = zeros(Float64, P, M)
            t_sum = zeros(Float64, G, M)
            for ci in 1:N_CELLS
                r = runs[offs + ci]
                if r.failure !== nothing || size(r.record, 2) < M + 1
                    nfail += 1
                    continue
                end
                @inbounds for t in 1:M
                    for q in 1:P
                        p_sum[q, t] += Float64(r.record[panel_rows[q], t + 1])
                    end
                    for g in 1:G
                        t_sum[g, t] += Float64(r.record[mrna_rows[g], t + 1])
                    end
                end
            end
            n_ode_fail_ppc[di] = nfail
            nok = N_CELLS - nfail
            nok > 0 || error("all $N_CELLS PPC cells failed ODE for posterior draw $di")
            xbar = p_sum ./ nok
            bulk_lat_ppc[di, :, :] .= xbar
            σ_d = exp(draws[di, D])
            bulk_obs_ppc[di, :, :] .= max.(xbar, 1.0) .* exp.(σ_d .* randn(Xoshiro(Int(noise_seeds[di])), P, M))
            tx_mean_ppc[di, :, :] .= t_sum ./ nok
        end
        say(@sprintf("PPC batch %d-%d / %d complete (%.1f min elapsed)", b0, b1, N_PPC_DRAWS, (time() - t_ppc0) / 60))
    end
    say(@sprintf("PPC completed in %.1f s (total ODE failures across %d cells: %d)",
                 t_ppc, total_cells, sum(n_ode_fail_ppc)))

    # Coverage analysis on observed bulk (P × M = 884 rows)
    obs_bulk = d.ds.bulk
    q005 = similar(obs_bulk); q025 = similar(obs_bulk); q05 = similar(obs_bulk)
    q50  = similar(obs_bulk); q95  = similar(obs_bulk); q975 = similar(obs_bulk); q995 = similar(obs_bulk)
    for q in 1:P, t in 1:M
        v = @view bulk_obs_ppc[:, q, t]
        q005[q, t], q025[q, t], q05[q, t], q50[q, t], q95[q, t], q975[q, t], q995[q, t] =
            quantile(v, (0.005, 0.025, 0.05, 0.50, 0.95, 0.975, 0.995))
    end
    out99 = (obs_bulk .< q005) .| (obs_bulk .> q995)
    out95 = (obs_bulk .< q025) .| (obs_bulk .> q975)
    out90 = (obs_bulk .< q05)  .| (obs_bulk .> q95)
    frac_out99 = mean(out99)
    frac_out95 = mean(out95)
    frac_out90 = mean(out90)
    say(@sprintf("Bulk PPC outside central bands: 99%% = %d/%d (%.2f%%, Gate 5 ≤ 5%%), 95%% = %.2f%%, 90%% = %.2f%%",
                 count(out99), length(out99), 100 * frac_out99, 100 * frac_out95, 100 * frac_out90))

    # Transcript PPC: compare observed 50-cell mean mRNA per (gene, minute) vs 99% PPC band
    obs_tx_mean = dropdims(mean(Float64.(d.ds.transcripts); dims = 1); dims = 1)  # G × M
    tx_out99 = falses(G, M)
    tx_out90 = falses(G, M)
    for g in 1:G, t in 1:M
        v = @view tx_mean_ppc[:, g, t]
        lo99, lo90, hi90, hi99 = quantile(v, (0.005, 0.05, 0.95, 0.995))
        tx_out99[g, t] = obs_tx_mean[g, t] < lo99 || obs_tx_mean[g, t] > hi99
        tx_out90[g, t] = obs_tx_mean[g, t] < lo90 || obs_tx_mean[g, t] > hi90
    end
    say(@sprintf("Transcript mean PPC outside bands: 99%% = %.2f%%, 90%% = %.2f%%",
                 100 * mean(tx_out99), 100 * mean(tx_out90)))

    meta = env_meta()
    serialize(path, (; meta, draws, idx_draw, bulk_obs_ppc, bulk_lat_ppc, tx_mean_ppc,
                     n_ode_fail_ppc, q005, q025, q05, q50, q95, q975, q995,
                     out99, out95, out90, frac_out99, frac_out95, frac_out90,
                     obs_tx_mean, tx_out99, tx_out90, seconds = t_ppc))

    open(joinpath(out, "ppc.md"), "w") do io
        println(io, "# M15 Native-Engine Posterior Predictive Check\n")
        println(io, "- Commit: `$(meta.commit)` | Job: `$(meta.job)` on `$(meta.host)` ($(meta.threads) threads)")
        println(io, @sprintf("- Simulated %d posterior draws × %d cells (%d total cells) in %.1f s (%d ODE failures)",
                             N_PPC_DRAWS, N_CELLS, total_cells, t_ppc, sum(n_ode_fail_ppc)))
        println(io, @sprintf("- **Bulk observed rows outside central 99%% band:** `%d / %d` (**%.2f%%**; Gate 5 line ≤ 5%% → **%s**)",
                             count(out99), length(out99), 100 * frac_out99, frac_out99 <= 0.05 ? "PASS" : "FAIL"))
        println(io, @sprintf("- Bulk outside 95%% band: `%.2f%%`; outside 90%% band: `%.2f%%`",
                             100 * frac_out95, 100 * frac_out90))
        println(io, @sprintf("- Single-cell mRNA (455 genes × %d min) mean trajectories outside 99%% band: `%.2f%%` (90%%: `%.2f%%`)\n",
                             M, 100 * mean(tx_out99), 100 * mean(tx_out90)))
        println(io, "## Per-pool Bulk PPC Summary\n")
        println(io, "| Pool | Out of 99% | Out of 95% | Out of 90% | Median rel. err |")
        println(io, "|---|---:|---:|---:|---:|")
        for q in 1:P
            rel_err = median(abs.(log.(obs_bulk[q, :]) .- log.(q50[q, :])))
            @printf(io, "| `%s` | %d/%d (%.1f%%) | %d/%d (%.1f%%) | %d/%d (%.1f%%) | %.3f |\n",
                    d.ds.panel[q], count(out99[q, :]), M, 100 * mean(out99[q, :]),
                    count(out95[q, :]), M, 100 * mean(out95[q, :]),
                    count(out90[q, :]), M, 100 * mean(out90[q, :]), rel_err)
        end
    end
    say("Saved ppc.jls and ppc.md")
end

# ---------------------------------------------------------------------------------------
# Stage 6: summarize (Convergence, recovery, T1 cost, F4A-B TSVs)

function stage_summarize(out)
    d = deserialize(joinpath(out, "dataset.jls"))
    p1 = deserialize(joinpath(out, "pass1.jls"))
    lap = deserialize(joinpath(out, "laplace.jls"))
    chains = [deserialize(joinpath(out, "chain_$k.jls")) for k in 1:N_CHAINS]
    ppc = isfile(joinpath(out, "ppc.jls")) ? deserialize(joinpath(out, "ppc.jls")) : nothing

    D = length(d.x_true)
    # Array: draws × chains × params
    A = Array{Float64, 3}(undef, N_DRAW, N_CHAINS, D)
    for k in 1:N_CHAINS
        A[:, k, :] .= Array(chains[k].chain)
    end
    rhat = MDT.rhat(A)
    ess_bulk = MDT.ess(A; kind = :bulk)
    ess_tail = MDT.ess(A; kind = :tail)

    pooled = reshape(permutedims(A, (1, 2, 3)), N_DRAW * N_CHAINS, D)
    post_mean = vec(mean(pooled; dims = 1))
    post_sd = vec(std(pooled; dims = 1))
    post_q05 = [quantile(@view(pooled[:, i]), 0.05) for i in 1:D]
    post_q50 = [quantile(@view(pooled[:, i]), 0.50) for i in 1:D]
    post_q95 = [quantile(@view(pooled[:, i]), 0.95) for i in 1:D]
    post_q025 = [quantile(@view(pooled[:, i]), 0.025) for i in 1:D]
    post_q975 = [quantile(@view(pooled[:, i]), 0.975) for i in 1:D]

    prior_sds = vcat(fill(d.prior_sd, D - 1), 1.0)
    contraction = 1.0 .- (post_sd .^ 2) ./ (prior_sds .^ 2)
    z_truth = (post_mean .- d.x_true) ./ post_sd
    in90 = [(post_q05[i] <= d.x_true[i] <= post_q95[i]) for i in 1:D]
    in95 = [(post_q025[i] <= d.x_true[i] <= post_q975[i]) for i in 1:D]

    n_in90_block = count(in90[1:(D - 1)])
    n_in95_block = count(in95[1:(D - 1)])
    total_div = sum(ch.n_div_draw for ch in chains)
    total_steps_draw = sum(ch.steps_draw for ch in chains)
    total_steps_adapt = sum(ch.steps_adapt for ch in chains)
    chain_hours = [ch.seconds / 3600 for ch in chains]
    gate5_rhat = maximum(rhat) <= 1.02
    gate5_ess = minimum(ess_bulk) >= 100.0
    gate5_ppc = ppc === nothing ? false : (ppc.frac_out99 <= 0.05)
    gate5_all = gate5_rhat && gate5_ess && gate5_ppc

    # Export TSVs for F4A-B plotting
    open(joinpath(out, "posterior_summary.tsv"), "w") do io
        println(io, "param\tshort\tprior_mu\tprior_sd\tx_true\tpost_mean\tpost_sd\tq025\tq05\tq50\tq95\tq975\tz_truth\tin90\tin95\tcontraction\trhat\tess_bulk\tess_tail\tlaplace_mean\tlaplace_sd\tpsis_mean\tpsis_sd")
        prior_mus = vcat(zeros(D - 1), log(0.2))
        lap_sd = sqrt.(diag(lap.Σ))
        for i in 1:D
            pname = i < D ? d.block_names[i] : "log_sigma_b"
            @printf(io, "%s\t%s\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.4f\t%s\t%s\t%.6f\t%.5f\t%.1f\t%.1f\t%.6f\t%.6f\t%.6f\t%.6f\n",
                    pname, SHORT_NAMES[i], prior_mus[i], prior_sds[i], d.x_true[i],
                    post_mean[i], post_sd[i], post_q025[i], post_q05[i], post_q50[i],
                    post_q95[i], post_q975[i], z_truth[i], in90[i], in95[i],
                    contraction[i], rhat[i], ess_bulk[i], ess_tail[i],
                    lap.x_map[i], lap_sd[i], lap.is_res.mean[i], lap.is_res.sd[i])
        end
    end

    open(joinpath(out, "chains_draws.tsv"), "w") do io
        println(io, "chain\tdraw\t" * join(SHORT_NAMES, "\t"))
        for k in 1:N_CHAINS, i in 1:N_DRAW
            vals = join([@sprintf("%.6f", A[i, k, j]) for j in 1:D], "\t")
            println(io, "$k\t$i\t$vals")
        end
    end

    if ppc !== nothing
        open(joinpath(out, "ppc_bulk.tsv"), "w") do io
            println(io, "pool\tmin\tobs\tq005\tq025\tq05\tq50\tq95\tq975\tq995\tout99")
            for (q, pool) in enumerate(d.ds.panel), t in eachindex(d.ds.times)
                @printf(io, "%s\t%d\t%.6e\t%.6e\t%.6e\t%.6e\t%.6e\t%.6e\t%.6e\t%.6e\t%s\n",
                        pool, round(Int, d.ds.times[t] / 60), d.ds.bulk[q, t],
                        ppc.q005[q, t], ppc.q025[q, t], ppc.q05[q, t], ppc.q50[q, t],
                        ppc.q95[q, t], ppc.q975[q, t], ppc.q995[q, t], ppc.out99[q, t])
            end
        end
    end

    open(joinpath(out, "summary.md"), "w") do io
        println(io, "# M15 Full-Cell Targeted Inference — Summary\n")
        println(io, "- Primary arm: `$(lap.primary)` | Chains: $N_CHAINS × ($N_ADAPT warmup + $N_DRAW draws = $(N_DRAW * N_CHAINS) pooled)")
        println(io, @sprintf("- **Gate 5 verdict:** **%s** (max R̂ = `%.4f` ≤ 1.02: %s; min bulk ESS = `%.1f` ≥ 100: %s; PPC outside 99%% = `%.2f%%` ≤ 5%%: %s)",
                             gate5_all ? "PASS" : "CHECK",
                             maximum(rhat), gate5_rhat, minimum(ess_bulk), gate5_ess,
                             ppc === nothing ? NaN : 100 * ppc.frac_out99, gate5_ppc))
        println(io, @sprintf("- Divergent transitions (post-warmup): `%d` | Leapfrog steps/draw: `%.2f` (mean across %d draws)",
                             total_div, total_steps_draw / (N_DRAW * N_CHAINS), N_DRAW * N_CHAINS))
        println(io, @sprintf("- Chain wall-clocks (h): %s (median %.2f h, sum %.2f CPU-h at 1 core/chain)",
                             join([@sprintf("%.2f", h) for h in chain_hours], ", "),
                             median(chain_hours), sum(chain_hours)))
        println(io, @sprintf("- Truth inside 90%% CI: **%d / %d** block parameters (%d / %d including `σ_b`); inside 95%% CI: **%d / %d** block parameters\n",
                             n_in90_block, D - 1, count(in90), D, n_in95_block, D - 1))
        println(io, "| Parameter | `x_true` | Post mean ± SD | 90% CI | z | in 90% | Contraction | R̂ | Bulk ESS | Tail ESS |")
        println(io, "|---|---:|---|---|---:|:---:|---:|---:|---:|---:|")
        for i in 1:D
            @printf(io, "| `%s` | %+.4f | %+.4f ± %.4f | [%+.4f, %+.4f] | %+.2f | %s | %.1f%% | %.4f | %.0f | %.0f |\n",
                    SHORT_NAMES[i], d.x_true[i], post_mean[i], post_sd[i],
                    post_q05[i], post_q95[i], z_truth[i], in90[i] ? "yes" : "no",
                    100 * contraction[i], rhat[i], ess_bulk[i], ess_tail[i])
        end
        println(io, "\n## NUTS vs PSIS Laplace-IS (`k̂ = $(round(lap.is_res.ps.k; digits=3))`, ESS = $(round(lap.is_res.ps.ess; digits=1)))\n")
        println(io, "| Parameter | NUTS mean | PSIS mean | Shift (NUTS SD) | SD ratio (PSIS/NUTS) |")
        println(io, "|---|---:|---:|---:|---:|")
        for i in 1:D
            @printf(io, "| `%s` | %+.4f | %+.4f | %+.3f | %.3f |\n",
                    SHORT_NAMES[i], post_mean[i], lap.is_res.mean[i],
                    (lap.is_res.mean[i] - post_mean[i]) / post_sd[i],
                    lap.is_res.sd[i] / post_sd[i])
        end
    end
    print(read(joinpath(out, "summary.md"), String))
    say("Saved summary.md and TSV tables")
end

# ---------------------------------------------------------------------------------------

function main()
    length(ARGS) >= 2 || error("Usage: pipeline.jl <dataset|pass1|laplace|chain|ppc|summarize> <outdir> [chain_k]")
    stage = ARGS[1]
    out = ARGS[2]
    mkpath(out)
    say("M15 pipeline stage=$stage outdir=$out threads=$(Threads.nthreads()) SMOKE=$SMOKE")
    if stage == "dataset"
        stage_dataset(out)
    elseif stage == "pass1"
        stage_pass1(out)
    elseif stage == "laplace"
        stage_laplace(out)
    elseif stage == "chain"
        length(ARGS) == 3 || error("chain stage requires chain index k")
        stage_chain(out, parse(Int, ARGS[3]))
    elseif stage == "ppc"
        stage_ppc(out)
    elseif stage == "summarize"
        stage_summarize(out)
    else
        error("Unknown stage: $stage")
    end
    say("Stage $stage complete.")
end

main()

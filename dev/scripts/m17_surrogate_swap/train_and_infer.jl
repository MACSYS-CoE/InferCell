#!/usr/bin/env julia
# M17 (KIM-190): Full-cell differentiable surrogate module swap (stages 1 & 2).
#
# Usage:
#   julia --project --threads=N dev/scripts/m17_surrogate_swap/train_and_infer.jl <stage> <outdir>
#
# Stages:
#   train_data  <outdir>   Generate truth-blind global Syn3AMeanField training + held-out
#                          validation trajectories over the 6-D M15 block (~2.5 min on 32 cores).
#   fit_infer   <outdir>   Fit surrogates (kernel_global, mlp_global, kernel_refined,
#                          misspec_narrow, misspec_sparse), verify gradients, run 4 NUTS chains
#                          per arm, benchmark speedups, and compare against archived M15 NUTS.

using InferCell
using InferCell: syn3a_model, build_syn3a_mean_field,
                 syn3a_mixed_setup, syn3a_with_reference, syn3a_mixed_parameter_names,
                 syn3a_mixed_prior_median, syn3a_mixed_prior_sd, syn3a_mixed_box,
                 syn3a_mixed_logdensity, syn3a_mixed_logdensity_and_gradient,
                 syn3a_map_optimize, syn3a_laplace_hessian, syn3a_sample_nuts,
                 syn3a_surrogate_extract, fit_syn3a_surrogate,
                 syn3a_surrogate_eval, syn3a_surrogate_diagnostics,
                 route_declarations, SYN3A_M15_BLOCK, SYN3A_M15_PANEL,
                 SYN3A_DEFAULT_PRIOR_GSD, SYN3A_DNTP_THROTTLE_K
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

const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const M15_ARCHIVE = "/fred/oz022/tkimpson/infercell-m15-archive-2026-12-20"
const SHORT_NAMES = ["riboKcat", "mRNA_deg", "rnaPolKcat", "CHOLt", "FAt", "FBA", "sigma_b"]
const PRIOR_SD = log(SYN3A_DEFAULT_PRIOR_GSD)

const SMOKE = get(ENV, "SMOKE", "0") == "1"
envint(k, d) = (v = strip(get(ENV, k, "")); isempty(v) ? d : parse(Int, v))

const N_LHS = envint("N_LHS", SMOKE ? 24 : 250)
const N_GAUSS = envint("N_GAUSS", SMOKE ? 24 : 350)
const N_VAL = envint("N_VAL", SMOKE ? 12 : 100)
const N_LOC = envint("N_LOC", SMOKE ? 16 : 80)
const N_CHAINS = envint("N_CHAINS", SMOKE ? 2 : 4)
const N_ADAPT = envint("N_ADAPT", SMOKE ? 20 : 50)
const N_DRAW = envint("N_DRAW", SMOKE ? 40 : 300)

const SEED_DESIGN = 17_100_001
const SEED_LOC = 17_200_001
const SEED_MLP = 17_300_001
const SEED_CHAIN_BASE = 17_400_000
const SEED_MISSPEC = 17_500_001

say(s...) = (println(Dates.format(now(), "HH:MM:SS"), "  ", s...); flush(stdout))

function env_meta()
    commit = try readchomp(`git -C $REPO rev-parse HEAD`) catch; "unknown" end
    return (; commit, job = get(ENV, "SLURM_JOB_ID", "local"),
            host = gethostname(), threads = Threads.nthreads(),
            julia = string(VERSION), smoke = SMOKE,
            timestamp = string(Dates.now()))
end

function latin_hypercube(rng::AbstractRNG, B::Int, N::Int, lo::Float64, hi::Float64)
    U = Matrix{Float64}(undef, B, N)
    for b in 1:B
        perm = randperm(rng, N)
        for n in 1:N
            u01 = (perm[n] - 1 + rand(rng)) / N
            U[b, n] = lo + (hi - lo) * u01
        end
    end
    return U
end

function extract_batch(s_mech, U::Matrix{Float64})
    B, N = size(U)
    P_dim = length(s_mech.panel_rows) * s_mech.M
    G_dim = length(s_mech.genes) * s_mech.M
    Yb = Matrix{Float64}(undef, P_dim, N)
    Yt = Matrix{Float64}(undef, G_dim, N)
    Yd = Matrix{Float64}(undef, G_dim, N)
    ok = falses(N)
    elapsed = zeros(Float64, N)

    t_wall = @elapsed Threads.@threads :dynamic for n in 1:N
        ex = syn3a_surrogate_extract(s_mech, view(U, :, n))
        elapsed[n] = ex.elapsed_s
        if ex.ok
            ok[n] = true
            Yb[:, n] .= ex.log_bulk
            Yt[:, n] .= ex.log_tx_birth
            Yd[:, n] .= ex.log_deg
        end
    end
    keep = findall(ok)
    return (U = U[:, keep], Y_bulk = Yb[:, keep], Y_tx = Yt[:, keep], Y_deg = Yd[:, keep],
            ok_mask = collect(ok), n_req = N, n_ok = length(keep), n_fail = N - length(keep),
            elapsed = elapsed, wall_s = t_wall, cpu_s = sum(elapsed))
end

# ---------------------------------------------------------------------------------------
# Stage 1: train_data

function stage_train_data(out)
    path = joinpath(out, "train_data.jls")
    if isfile(path)
        say("train_data.jls already exists; skipping")
        return
    end
    d = deserialize(joinpath(M15_ARCHIVE, "dataset.jls"))
    m = syn3a_model()
    mf = build_syn3a_mean_field(m; dntp_throttle_K = SYN3A_DNTP_THROTTLE_K)
    s_mech = syn3a_mixed_setup(d.ds; model = m, mf = mf, block_names = d.block_names,
                               prior_sd = fill(d.prior_sd, length(d.block_names)))
    B = length(d.block_names)
    rng = Xoshiro(SEED_DESIGN)

    # Truth-blind global design:
    #   1. Nominal point u = 0
    #   2. Space-filling LHS over [-3.2 σ_0, +3.2 σ_0]^6
    #   3. Prior-weighted Gaussian draws N(0, (1.6 σ_0)^2) clipped to [-3.4 σ_0, +3.4 σ_0]^6
    #   4. Independent held-out validation draws from N(0, (1.3 σ_0)^2) clipped to [-3.2 σ_0, +3.2 σ_0]^6
    U_nom = zeros(Float64, B, 1)
    U_lhs = latin_hypercube(rng, B, N_LHS, -3.2 * PRIOR_SD, 3.2 * PRIOR_SD)
    U_gauss = clamp.((1.6 * PRIOR_SD) .* randn(rng, B, N_GAUSS), -3.4 * PRIOR_SD, 3.4 * PRIOR_SD)
    U_train_cand = hcat(U_nom, U_lhs, U_gauss)
    train_kind = vcat([:nominal], fill(:lhs, N_LHS), fill(:gauss, N_GAUSS))

    U_val_cand = clamp.((1.3 * PRIOR_SD) .* randn(rng, B, N_VAL), -3.2 * PRIOR_SD, 3.2 * PRIOR_SD)

    # Warm up JIT on nominal point once before timing batch
    say("Warming up JIT on nominal Syn3AMeanField solve...")
    syn3a_surrogate_extract(s_mech, zeros(B))

    say("Extracting $(size(U_train_cand, 2)) training trajectories on $(Threads.nthreads()) threads...")
    tr = extract_batch(s_mech, U_train_cand)
    say(@sprintf("Training batch done in %.1f s wall (%.1f CPU-s, median %.2f s/solve): %d/%d converged (%d failed)",
                 tr.wall_s, tr.cpu_s, median(tr.elapsed), tr.n_ok, tr.n_req, tr.n_fail))

    say("Extracting $(size(U_val_cand, 2)) held-out validation trajectories on $(Threads.nthreads()) threads...")
    va = extract_batch(s_mech, U_val_cand)
    say(@sprintf("Validation batch done in %.1f s wall (%.1f CPU-s): %d/%d converged (%d failed)",
                 va.wall_s, va.cpu_s, va.n_ok, va.n_req, va.n_fail))

    meta = env_meta()
    serialize(path, (; meta, block_names = d.block_names, prior_sd = d.prior_sd,
                     train = tr, train_kind = train_kind[tr.ok_mask],
                     val = va))
    say("Saved train_data.jls")
end

# ---------------------------------------------------------------------------------------
# Stage 2: fit_infer

function load_m15_reference()
    d = deserialize(joinpath(M15_ARCHIVE, "dataset.jls"))
    p1 = deserialize(joinpath(M15_ARCHIVE, "pass1.jls"))
    lap = deserialize(joinpath(M15_ARCHIVE, "laplace.jls"))
    chains = [deserialize(joinpath(M15_ARCHIVE, "chain_$k.jls")).chain for k in 1:4]
    pnames = vcat(Symbol.(d.block_names), :log_sigma_b)
    draws = reduce(vcat, [Float64.(Array(ch[pnames])) for ch in chains])
    m15_mean = vec(mean(draws; dims = 1))
    m15_sd = vec(std(draws; dims = 1))
    m15_cov = cov(draws)
    return (; d, p1, lap, chains, draws, m15_mean, m15_sd, m15_cov)
end

function run_surrogate_arm(name::String, surr, s_mech_ref, ref, seed_offset::Int;
                           train_cpu_s::Float64, fit_wall_s::Float64)
    say("=== Running arm [$name] (kind=:$(surr.kind), n_train=$(surr.n_train)) ===")
    d = ref.d
    p1 = ref.p1
    s_base = syn3a_mixed_setup(d.ds; model = s_mech_ref.model, mf = surr,
                               block_names = d.block_names,
                               prior_sd = fill(d.prior_sd, length(d.block_names)))
    s_arm = syn3a_with_reference(s_base, p1.delta, p1.S; rate_ratio = p1.rate_ratio)

    # Check exact gradient vs central FD at M15 MAP
    x_chk = copy(ref.lap.x_map)
    # Warm up JIT
    syn3a_mixed_logdensity_and_gradient(s_arm, x_chk)
    t_lp = @elapsed lp_chk = syn3a_mixed_logdensity(s_arm, x_chk)
    n_bench = 20
    t_grad_tot = @elapsed begin
        lp_g, g_ana = syn3a_mixed_logdensity_and_gradient(s_arm, x_chk)
        for _ in 2:n_bench
            lp_g, g_ana = syn3a_mixed_logdensity_and_gradient(s_arm, x_chk)
        end
    end
    t_grad = t_grad_tot / n_bench
    h_fd = 1e-6
    g_fd = zeros(Float64, length(x_chk))
    for j in eachindex(x_chk)
        xp = copy(x_chk); xp[j] += h_fd
        xm = copy(x_chk); xm[j] -= h_fd
        g_fd[j] = (syn3a_mixed_logdensity(s_arm, xp) - syn3a_mixed_logdensity(s_arm, xm)) / (2 * h_fd)
    end
    grad_rel_err = maximum(abs.(g_ana .- g_fd)) / max(maximum(abs, g_fd), 1.0)
    say(@sprintf("[%s] Timing: logdensity=%.2f ms, logdensity+grad=%.2f ms (grad vs FD rel=%.2e)",
                 name, 1e3 * t_lp, 1e3 * t_grad, grad_rel_err))

    # Truth-blind MAP from prior median (matching M15's initialization)
    x0 = syn3a_mixed_prior_median(s_arm)
    t_map = @elapsed mp = syn3a_map_optimize(s_arm; x0 = x0, maxiters = 120,
                                             g_tol = 1e-3, f_reltol = 1e-12,
                                             threaded_ls = false, verbose = false)
    t_hess = @elapsed lap = syn3a_laplace_hessian(s_arm, mp.x; h = 1e-4, threaded = false)
    diag_map = syn3a_surrogate_diagnostics(surr, mp.x[1:(end - 1)])
    say(@sprintf("[%s] MAP done in %.2f s (%d iters, lp=%.2f), Hessian in %.2f s; OOD: in_box=%s, overshoot=%.3f, ep_var=%.4f",
                 name, t_map, mp.iters, mp.lp, t_hess,
                 diag_map.in_train_box, diag_map.box_overshoot, diag_map.epistemic_var))

    # 4 independent NUTS chains (exact same settings as M15: 50 adapt + 300 draw, dense metric)
    L_cov = cholesky(Symmetric(lap.Σ)).L
    chains = Vector{Any}(undef, N_CHAINS)
    chain_secs = zeros(Float64, N_CHAINS)
    chain_divs = zeros(Int, N_CHAINS)
    chain_steps = zeros(Float64, N_CHAINS)
    t_nuts_wall = @elapsed Threads.@threads for k in 1:N_CHAINS
        rng_k = Xoshiro(SEED_CHAIN_BASE + seed_offset + k)
        x_start = mp.x .+ 0.5 .* (L_cov * randn(rng_k, length(mp.x)))
        lo, hi = syn3a_mixed_box(s_arm)
        x_start = clamp.(x_start, lo .+ 1e-4, hi .- 1e-4)
        res = syn3a_sample_nuts(s_arm; rng = rng_k, x0 = x_start,
                                n_samples = N_ADAPT + N_DRAW, n_adapts = N_ADAPT,
                                metric = lap.Σ, adapt_metric = false,
                                max_initial_step = 0.5, target_accept = 0.8,
                                max_depth = 10, drop_warmup = true)
        chains[k] = res
        chain_secs[k] = res.seconds
        post_stats = res.stats[(N_ADAPT + 1):end]
        chain_divs[k] = count(st -> st.numerical_error, post_stats)
        chain_steps[k] = mean(st -> st.n_steps, post_stats)
    end

    ch_cat = chainscat([c.chain for c in chains]...)
    pnames = syn3a_mixed_parameter_names(s_arm)
    D = length(pnames)
    # Shape: (N_DRAW, N_CHAINS) per param for rhat / ess
    rhats = zeros(Float64, D)
    ess_b = zeros(Float64, D)
    ess_t = zeros(Float64, D)
    for (j, pn) in enumerate(pnames)
        mat = Float64.(Array(ch_cat[pn]))
        rhats[j] = MDT.rhat(mat)
        ess_b[j] = MDT.ess(mat; kind = :bulk)
        ess_t[j] = MDT.ess(mat; kind = :tail)
    end
    draws = reduce(vcat, [Float64.(Array(c.chain[pnames])) for c in chains])
    post_mean = vec(mean(draws; dims = 1))
    post_sd = vec(std(draws; dims = 1))
    post_cov = cov(draws)

    # Agreement against M15 NUTS posterior
    shift_sd = (post_mean .- ref.m15_mean) ./ ref.m15_sd
    sd_ratio = post_sd ./ ref.m15_sd
    z_truth = (post_mean .- d.x_true) ./ post_sd
    # Squared Mahalanobis shift between posterior means in M15 posterior metric
    d_mean = post_mean .- ref.m15_mean
    maha_mean = sqrt(dot(d_mean, ref.m15_cov \ d_mean))
    # 1D Wasserstein-1 distance normalized by M15 SD (mean |sorted_surr - sorted_m15| / m15_sd)
    w1_sd = zeros(Float64, D)
    for j in 1:D
        a = sort(draws[:, j])
        b = sort(ref.draws[:, j])
        if length(a) == length(b)
            w1_sd[j] = mean(abs.(a .- b)) / ref.m15_sd[j]
        else
            qs = range(0.005, 0.995; length = 200)
            w1_sd[j] = mean(abs.(quantile(a, qs) .- quantile(b, qs))) / ref.m15_sd[j]
        end
    end

    nuts_cpu_s = sum(chain_secs)
    infer_cpu_s = t_map + t_hess + nuts_cpu_s
    total_amort_cpu_s = train_cpu_s + fit_wall_s + infer_cpu_s

    say(@sprintf("[%s] NUTS done in %.1f s wall (%.1f CPU-s): max R̂=%.4f, min ESS=%.0f, divs=%d, max|Δμ/SD|=%.3f, SD_ratio∈[%.3f, %.3f], W1/SD max=%.3f",
                 name, t_nuts_wall, nuts_cpu_s, maximum(rhats), minimum(ess_b), sum(chain_divs),
                 maximum(abs, shift_sd), minimum(sd_ratio), maximum(sd_ratio), maximum(w1_sd)))
    for j in 1:D
        @printf("  %-11s: surr=%+.4f±%.4f  m15=%+.4f±%.4f  Δ/SD=%+.3f  SD_rat=%.3f  W1/SD=%.3f  z_true=%+.2f\n",
                SHORT_NAMES[j], post_mean[j], post_sd[j], ref.m15_mean[j], ref.m15_sd[j],
                shift_sd[j], sd_ratio[j], w1_sd[j], z_truth[j])
    end
    flush(stdout)

    return (;
        name, kind = surr.kind, label = surr.label, n_train = surr.n_train,
        val_metrics = surr.val_metrics,
        declarations = route_declarations(s_arm),
        t_lp, t_grad, grad_rel_err, t_map, t_hess, t_nuts_wall,
        chain_secs, chain_divs, chain_steps,
        train_cpu_s, fit_wall_s, nuts_cpu_s, infer_cpu_s, total_amort_cpu_s,
        mp, lap, diag_map,
        chains = [c.chain for c in chains],
        draws, post_mean, post_sd, post_cov,
        rhats, ess_b, ess_t,
        shift_sd, sd_ratio, w1_sd, z_truth, maha_mean,
    )
end

function stage_fit_infer(out)
    td = deserialize(joinpath(out, "train_data.jls"))
    ref = load_m15_reference()
    d = ref.d
    p1 = ref.p1
    m = syn3a_model()
    mf = build_syn3a_mean_field(m; dntp_throttle_K = SYN3A_DNTP_THROTTLE_K)
    s_mech = syn3a_mixed_setup(d.ds; model = m, mf = mf, block_names = d.block_names,
                               prior_sd = fill(d.prior_sd, length(d.block_names)))
    s_mech_ref = syn3a_with_reference(s_mech, p1.delta, p1.S; rate_ratio = p1.rate_ratio)

    # Measure mechanistic single-gradient timing once on this node for an apples-to-apples ratio
    say("Timing one mechanistic Syn3AMeanField logdensity + adjoint gradient on this node...")
    x_chk = copy(ref.lap.x_map)
    syn3a_mixed_logdensity_and_gradient(s_mech_ref, x_chk) # warmup
    t_mech_lp = @elapsed lp_mech = syn3a_mixed_logdensity(s_mech_ref, x_chk)
    t_mech_grad = @elapsed lp_mech_g, _ = syn3a_mixed_logdensity_and_gradient(s_mech_ref, x_chk)
    say(@sprintf("Mechanistic timing: logdensity=%.2f s, logdensity+grad=%.2f s (lp=%.3f)",
                 t_mech_lp, t_mech_grad, lp_mech_g))

    tr = td.train
    va = td.val
    val_data = (U = va.U, Y_bulk = va.Y_bulk, Y_tx = va.Y_tx, Y_deg = va.Y_deg)

    arms = Dict{String, Any}()
    surrogates = Dict{String, Any}()

    # --- Arm 1: Global Kernel/GP surrogate (truth-blind, amortized) ---
    say("Fitting Arm 1: kernel_global (N=$(tr.n_ok))...")
    t_fit_kg = @elapsed surr_kg = fit_syn3a_surrogate(
        s_mech, tr.U, tr.Y_bulk, tr.Y_tx, tr.Y_deg;
        kind = :kernel, label = "global_gp_n$(tr.n_ok)",
        max_ranks = (32, 32, 8), energy_tol = 1.0 - 1e-8, rmse_tol = 1e-6,
        val_data = val_data, tune_ard = true)
    say(@sprintf("kernel_global fit in %.2f s: ranks=(%d,%d,%d), val RMSE bulk=%.5f tx=%.5f deg=%.6f, ell=%s",
                 t_fit_kg, surr_kg.bulk_block.k, surr_kg.tx_block.k, surr_kg.deg_block.k,
                 surr_kg.val_metrics.bulk_rmse, surr_kg.val_metrics.tx_rmse, surr_kg.val_metrics.deg_rmse,
                 join([@sprintf("%.2f", e) for e in surr_kg.regressor.ell], ",")))
    surrogates["kernel_global"] = surr_kg
    arms["kernel_global"] = run_surrogate_arm("kernel_global", surr_kg, s_mech_ref, ref, 100;
                                              train_cpu_s = tr.cpu_s, fit_wall_s = t_fit_kg)

    # --- Arm 2: Global Neural MLP surrogate (same training set, architecture comparison) ---
    say("Fitting Arm 2: mlp_global (N=$(tr.n_ok), hidden=(64,64))...")
    t_fit_mlp = @elapsed surr_mlp = fit_syn3a_surrogate(
        s_mech, tr.U, tr.Y_bulk, tr.Y_tx, tr.Y_deg;
        kind = :mlp, label = "global_mlp_n$(tr.n_ok)",
        max_ranks = (32, 32, 8), energy_tol = 1.0 - 1e-8, rmse_tol = 1e-6,
        val_data = val_data, mlp_hidden = (64, 64), mlp_l2 = 1e-7,
        mlp_maxiters = SMOKE ? 150 : 600, rng = Xoshiro(SEED_MLP))
    say(@sprintf("mlp_global fit in %.2f s: val RMSE bulk=%.5f tx=%.5f deg=%.6f",
                 t_fit_mlp, surr_mlp.val_metrics.bulk_rmse, surr_mlp.val_metrics.tx_rmse,
                 surr_mlp.val_metrics.deg_rmse))
    surrogates["mlp_global"] = surr_mlp
    arms["mlp_global"] = run_surrogate_arm("mlp_global", surr_mlp, s_mech_ref, ref, 200;
                                           train_cpu_s = tr.cpu_s, fit_wall_s = t_fit_mlp)

    # --- Arm 3: 1-round truth-blind active refinement around kernel_global's own posterior ---
    # Places N_LOC mechanistic solves around kernel_global's MAP + Laplace covariance (never
    # peeking at truth!), resolving the 0.17%-SD transcription ridge to high precision.
    arm_kg = arms["kernel_global"]
    rng_loc = Xoshiro(SEED_LOC)
    B = length(d.block_names)
    μ_loc = arm_kg.mp.x[1:B]
    Σ_loc = Symmetric(arm_kg.lap.Σ[1:B, 1:B])
    L_loc = cholesky(Σ_loc).L
    n_loc1 = div(N_LOC, 2)
    n_loc2 = N_LOC - n_loc1
    # Mix of tight (2.0 SD) and wider (5.0 SD) local draws + the MAP point itself
    U_loc1 = μ_loc .+ 2.0 .* (L_loc * randn(rng_loc, B, max(n_loc1 - 1, 1)))
    U_loc2 = μ_loc .+ 5.0 .* (L_loc * randn(rng_loc, B, n_loc2))
    lo_b, hi_b = syn3a_mixed_box(s_mech)
    U_loc_cand = clamp.(hcat(reshape(μ_loc, B, 1), U_loc1, U_loc2), lo_b[1:B] .+ 1e-3, hi_b[1:B] .- 1e-3)
    say("Extracting $(size(U_loc_cand, 2)) truth-blind local refinement trajectories around kernel_global MAP...")
    loc_batch = extract_batch(s_mech, U_loc_cand)
    say(@sprintf("Local refinement batch done in %.1f s wall (%.1f CPU-s): %d/%d converged",
                 loc_batch.wall_s, loc_batch.cpu_s, loc_batch.n_ok, loc_batch.n_req))

    U_ref_tr = hcat(tr.U, loc_batch.U)
    Yb_ref_tr = hcat(tr.Y_bulk, loc_batch.Y_bulk)
    Yt_ref_tr = hcat(tr.Y_tx, loc_batch.Y_tx)
    Yd_ref_tr = hcat(tr.Y_deg, loc_batch.Y_deg)

    say("Fitting Arm 3: kernel_refined (N=$(size(U_ref_tr, 2)))...")
    t_fit_kr = @elapsed surr_kr = fit_syn3a_surrogate(
        s_mech, U_ref_tr, Yb_ref_tr, Yt_ref_tr, Yd_ref_tr;
        kind = :kernel, label = "refined_gp_n$(size(U_ref_tr, 2))",
        max_ranks = (32, 32, 8), energy_tol = 1.0 - 1e-8, rmse_tol = 1e-6,
        val_data = val_data, tune_ard = true)
    say(@sprintf("kernel_refined fit in %.2f s: val RMSE bulk=%.5f tx=%.5f deg=%.6f",
                 t_fit_kr, surr_kr.val_metrics.bulk_rmse, surr_kr.val_metrics.tx_rmse,
                 surr_kr.val_metrics.deg_rmse))
    surrogates["kernel_refined"] = surr_kr
    arms["kernel_refined"] = run_surrogate_arm("kernel_refined", surr_kr, s_mech_ref, ref, 300;
                                               train_cpu_s = tr.cpu_s + loc_batch.cpu_s,
                                               fit_wall_s = t_fit_kr)

    # --- Arm 4a: Misspecification Audit — Narrow-box OOD surrogate (|u_j| ≤ 1.2 σ_0) ---
    narrow_idx = [n for n in 1:tr.n_ok if maximum(abs, view(tr.U, :, n)) <= 1.2 * PRIOR_SD]
    if length(narrow_idx) < 20
        # Fallback: take closest 60 points to origin
        norms = [maximum(abs, view(tr.U, :, n)) for n in 1:tr.n_ok]
        narrow_idx = sortperm(norms)[1:min(60, tr.n_ok)]
    end
    say("Fitting Arm 4a: misspec_narrow (N=$(length(narrow_idx)), max|u|=$(round(maximum(abs, tr.U[:, narrow_idx]) / PRIOR_SD; digits=2)) SD)...")
    t_fit_mn = @elapsed surr_mn = fit_syn3a_surrogate(
        s_mech, tr.U[:, narrow_idx], tr.Y_bulk[:, narrow_idx],
        tr.Y_tx[:, narrow_idx], tr.Y_deg[:, narrow_idx];
        kind = :kernel, label = "misspec_narrow_n$(length(narrow_idx))",
        max_ranks = (16, 16, 4), energy_tol = 1.0 - 1e-7, rmse_tol = 1e-6,
        val_data = val_data, tune_ard = true)
    surrogates["misspec_narrow"] = surr_mn
    arms["misspec_narrow"] = run_surrogate_arm("misspec_narrow", surr_mn, s_mech_ref, ref, 400;
                                               train_cpu_s = sum(tr.elapsed[tr.ok_mask][narrow_idx]),
                                               fit_wall_s = t_fit_mn)

    # --- Arm 4b: Misspecification Audit — Low-budget sparse surrogate (N = 35) ---
    rng_sp = Xoshiro(SEED_MISSPEC)
    n_sp = min(35, tr.n_ok)
    sp_idx = sort(randperm(rng_sp, tr.n_ok)[1:n_sp])
    say("Fitting Arm 4b: misspec_sparse (N=$n_sp)...")
    t_fit_ms = @elapsed surr_ms = fit_syn3a_surrogate(
        s_mech, tr.U[:, sp_idx], tr.Y_bulk[:, sp_idx],
        tr.Y_tx[:, sp_idx], tr.Y_deg[:, sp_idx];
        kind = :kernel, label = "misspec_sparse_n$n_sp",
        max_ranks = (12, 12, 4), energy_tol = 1.0 - 1e-6, rmse_tol = 1e-5,
        val_data = val_data, tune_ard = true)
    surrogates["misspec_sparse"] = surr_ms
    arms["misspec_sparse"] = run_surrogate_arm("misspec_sparse", surr_ms, s_mech_ref, ref, 500;
                                               train_cpu_s = sum(tr.elapsed[tr.ok_mask][sp_idx]),
                                               fit_wall_s = t_fit_ms)

    # Save everything + markdown summary
    meta = env_meta()
    serialize(joinpath(out, "surrogates.jls"), (; meta, surrogates, loc_batch))
    serialize(joinpath(out, "inference_arms.jls"), (; meta, t_mech_lp, t_mech_grad,
                                                    m15_mean = ref.m15_mean, m15_sd = ref.m15_sd,
                                                    x_true = d.x_true, arms))

    # Write TSV & markdown comparison
    arm_order = ["kernel_global", "mlp_global", "kernel_refined", "misspec_narrow", "misspec_sparse"]
    open(joinpath(out, "arms_summary.tsv"), "w") do io
        println(io, "arm\tkind\tn_train\tval_bulk_rmse\tval_tx_rmse\tval_deg_rmse\t" *
                    "t_grad_ms\tspeedup_grad\tnuts_cpu_s\ttotal_amort_cpu_h\tmax_rhat\tmin_ess\tdivs\t" *
                    "max_abs_shift_sd\tmin_sd_ratio\tmax_sd_ratio\tmax_w1_sd\tmaha_mean\t" *
                    "in_train_box\tbox_overshoot\tepistemic_var")
        for nm in arm_order
            a = arms[nm]
            vm = a.val_metrics
            @printf(io, "%s\t%s\t%d\t%.6f\t%.6f\t%.6f\t%.3f\t%.1f\t%.2f\t%.4f\t%.4f\t%.1f\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%s\t%.4f\t%.5f\n",
                    nm, a.kind, a.n_train, vm.bulk_rmse, vm.tx_rmse, vm.deg_rmse,
                    1e3 * a.t_grad, t_mech_grad / a.t_grad, a.nuts_cpu_s, a.total_amort_cpu_s / 3600.0,
                    maximum(a.rhats), minimum(a.ess_b), sum(a.chain_divs),
                    maximum(abs, a.shift_sd), minimum(a.sd_ratio), maximum(a.sd_ratio),
                    maximum(a.w1_sd), a.maha_mean,
                    a.diag_map.in_train_box, a.diag_map.box_overshoot, a.diag_map.epistemic_var)
        end
    end

    open(joinpath(out, "param_comparison.tsv"), "w") do io
        println(io, "arm\tparam\tshort\tx_true\tm15_mean\tm15_sd\tsurr_mean\tsurr_sd\tshift_sd\tsd_ratio\tw1_sd\tz_true\trhat\tess_bulk")
        for nm in arm_order
            a = arms[nm]
            for j in eachindex(SHORT_NAMES)
                pname = j <= length(d.block_names) ? d.block_names[j] : "log_sigma_b"
                @printf(io, "%s\t%s\t%s\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.1f\n",
                        nm, pname, SHORT_NAMES[j], d.x_true[j], ref.m15_mean[j], ref.m15_sd[j],
                        a.post_mean[j], a.post_sd[j], a.shift_sd[j], a.sd_ratio[j],
                        a.w1_sd[j], a.z_truth[j], a.rhats[j], a.ess_b[j])
            end
        end
    end

    open(joinpath(out, "fit_infer.md"), "w") do io
        println(io, "# M17 Stage 2: Surrogate Training, Inference & Misspecification Audit\n")
        println(io, @sprintf("- Mechanistic `Syn3AMeanField` timing on `%s`: forward `%.2f s`, logdensity + adjoint grad `%.2f s`",
                             meta.host, t_mech_lp, t_mech_grad))
        println(io, "- M15 mechanistic NUTS reference compute: `81.64` active CPU-h (`4` chains × `50+300` draws).\n")
        println(io, "| Arm | Kind | `N_train` | Val RMSE (bulk / tx / deg) | `t_grad` | Speedup (grad) | Amort CPU-h | max `|Δμ/SD|` | `SD` ratio | max `W1/SD` | OOD (`in_box` / `ep_var`) |")
        println(io, "|---|---|---:|---|---:|---:|---:|---:|---|---:|---|")
        for nm in arm_order
            a = arms[nm]
            vm = a.val_metrics
            @printf(io, "| `%s` | `%s` | %d | `%.4f / %.4f / %.5f` | `%.1f ms` | **`%.0f×`** | `%.3f` | **`%.3f`** | `[%.2f, %.2f]` | `%.3f` | `%s / %.3f` |\n",
                    nm, a.kind, a.n_train, vm.bulk_rmse, vm.tx_rmse, vm.deg_rmse,
                    1e3 * a.t_grad, t_mech_grad / a.t_grad, a.total_amort_cpu_s / 3600.0,
                    maximum(abs, a.shift_sd), minimum(a.sd_ratio), maximum(a.sd_ratio),
                    maximum(a.w1_sd), a.diag_map.in_train_box, a.diag_map.epistemic_var)
        end
    end
    say("Saved surrogates.jls, inference_arms.jls, arms_summary.tsv, param_comparison.tsv, fit_infer.md")
end

function main()
    length(ARGS) >= 2 || error("Usage: train_and_infer.jl <train_data|fit_infer> <outdir>")
    stage, out = ARGS[1], ARGS[2]
    mkpath(out)
    if stage == "train_data"
        stage_train_data(out)
    elseif stage == "fit_infer"
        stage_fit_infer(out)
    else
        error("Unknown stage: $stage")
    end
end

main()

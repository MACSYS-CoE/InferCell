#!/usr/bin/env julia
# M17 (KIM-190): Full-cell differentiable surrogate module swap (stages 1 & 2).
#
# Usage:
#   julia --project --threads=N dev/scripts/m17_surrogate_swap/train_and_infer.jl <stage> <outdir>
#
# Stages:
#   train_data  <outdir>   Generate truth-blind global Syn3AMeanField training + held-out
#                          validation trajectories over the 6-D M15 block (~5 min on 32 cores).
#   fit_infer   <outdir>   Fit & compare surrogate arms through the exact same Syn3AMixedSetup
#                          interface:
#                            1. viable_global   — amortized GP on viable manifold (min log_bulk > 0.5)
#                            2. mlp_viable      — neural MLP (64,64) on same viable global set
#                            3. active_gp       — 2-round truth-blind trust-region active GP (primary)
#                            4. active_mlp      — neural MLP (64,64) on same trust-region set
#                            5. misspec_cliff   — naive unfiltered GP across the collapse cliff
#                            6. misspec_narrow  — OOD narrow-box GP (|u_j| <= 1.2 σ_0)

using InferCell
using InferCell: syn3a_model, build_syn3a_mean_field,
                 syn3a_mixed_setup, syn3a_with_reference, syn3a_mixed_parameter_names,
                 syn3a_mixed_prior_median, syn3a_mixed_prior_sd, syn3a_mixed_box,
                 syn3a_mixed_logdensity, syn3a_mixed_logdensity_and_gradient,
                 syn3a_map_optimize, syn3a_laplace_hessian, syn3a_sample_nuts,
                 syn3a_surrogate_extract, syn3a_surrogate_viable_mask, fit_syn3a_surrogate,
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
const N_LOC1 = envint("N_LOC1", SMOKE ? 24 : 100)
const N_LOC2 = envint("N_LOC2", SMOKE ? 24 : 120)
const N_LOC_VAL = envint("N_LOC_VAL", SMOKE ? 8 : 30)
const N_CHAINS = envint("N_CHAINS", SMOKE ? 2 : 4)
const N_ADAPT = envint("N_ADAPT", SMOKE ? 20 : 50)
const N_DRAW = envint("N_DRAW", SMOKE ? 40 : 300)

const SEED_DESIGN = 17_100_001
const SEED_LOC1 = 17_200_001
const SEED_LOC2 = 17_200_501
const SEED_MLP = 17_300_001
const SEED_CHAIN_BASE = 17_400_000

say(s...) = (println(Dates.format(now(), "HH:MM:SS"), "  ", s...); flush(stdout))

function env_meta()
    commit = try readchomp(`git -C $REPO rev-parse HEAD`) catch; "unknown" end
    return (; commit, job = get(ENV, "SLURM_JOB_ID", "local"),
            host = gethostname(), threads = Threads.nthreads(),
            julia = string(VERSION), smoke = SMOKE,
            timestamp = string(Dates.now()))
end

function latin_hypercube(rng::AbstractRNG, B::Int, N::Int, lo::AbstractVector{Float64}, hi::AbstractVector{Float64})
    U = Matrix{Float64}(undef, B, N)
    for b in 1:B
        perm = randperm(rng, N)
        for n in 1:N
            u01 = (perm[n] - 1 + rand(rng)) / N
            U[b, n] = lo[b] + (hi[b] - lo[b]) * u01
        end
    end
    return U
end

latin_hypercube(rng::AbstractRNG, B::Int, N::Int, lo::Float64, hi::Float64) =
    latin_hypercube(rng, B, N, fill(lo, B), fill(hi, B))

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

    U_nom = zeros(Float64, B, 1)
    U_lhs = latin_hypercube(rng, B, N_LHS, -3.2 * PRIOR_SD, 3.2 * PRIOR_SD)
    U_gauss = clamp.((1.6 * PRIOR_SD) .* randn(rng, B, N_GAUSS), -3.4 * PRIOR_SD, 3.4 * PRIOR_SD)
    U_train_cand = hcat(U_nom, U_lhs, U_gauss)
    train_kind = vcat([:nominal], fill(:lhs, N_LHS), fill(:gauss, N_GAUSS))
    U_val_cand = clamp.((1.3 * PRIOR_SD) .* randn(rng, B, N_VAL), -3.2 * PRIOR_SD, 3.2 * PRIOR_SD)

    say("Warming up JIT on nominal Syn3AMeanField solve...")
    syn3a_surrogate_extract(s_mech, zeros(B))

    say("Extracting $(size(U_train_cand, 2)) training trajectories on $(Threads.nthreads()) threads...")
    tr = extract_batch(s_mech, U_train_cand)
    say(@sprintf("Training batch done in %.1f s wall (%.1f CPU-s): %d/%d converged",
                 tr.wall_s, tr.cpu_s, tr.n_ok, tr.n_req))

    say("Extracting $(size(U_val_cand, 2)) held-out validation trajectories on $(Threads.nthreads()) threads...")
    va = extract_batch(s_mech, U_val_cand)
    say(@sprintf("Validation batch done in %.1f s wall (%.1f CPU-s): %d/%d converged",
                 va.wall_s, va.cpu_s, va.n_ok, va.n_req))

    meta = env_meta()
    serialize(path, (; meta, block_names = d.block_names, prior_sd = d.prior_sd,
                     train = tr, train_kind = train_kind[tr.ok_mask], val = va))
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
                           train_cpu_s::Float64, fit_wall_s::Float64,
                           x0_init::Union{Nothing, Vector{Float64}} = nothing,
                           run_nuts::Bool = true)
    say("=== Running arm [$name] (kind=:$(surr.kind), n_train=$(surr.n_train)) ===")
    d = ref.d
    p1 = ref.p1
    s_base = syn3a_mixed_setup(d.ds; model = s_mech_ref.model, mf = surr,
                               block_names = d.block_names,
                               prior_sd = fill(d.prior_sd, length(d.block_names)))
    s_arm = syn3a_with_reference(s_base, p1.delta, p1.S; rate_ratio = p1.rate_ratio)

    x_chk = copy(ref.lap.x_map)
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

    x0 = x0_init === nothing ? syn3a_mixed_prior_median(s_arm) : copy(x0_init)
    t_map = @elapsed mp = syn3a_map_optimize(s_arm; x0 = x0, maxiters = 150,
                                             g_tol = 1e-3, f_reltol = 1e-12,
                                             threaded_ls = false, verbose = false)
    t_hess = @elapsed lap = syn3a_laplace_hessian(s_arm, mp.x; h = 1e-4, threaded = false)
    diag_map = syn3a_surrogate_diagnostics(surr, mp.x[1:(end - 1)])
    say(@sprintf("[%s] MAP done in %.2f s (%d iters, lp=%.2f), Hessian in %.2f s; OOD: in_box=%s, overshoot=%.3f, ep_var=%.4f",
                 name, t_map, mp.iters, mp.lp, t_hess,
                 diag_map.in_train_box, diag_map.box_overshoot, diag_map.epistemic_var))

    if !run_nuts
        return (; name, mp, lap, diag_map, t_lp, t_grad, grad_rel_err, t_map, t_hess)
    end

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
                                max_depth = 7, drop_warmup = true)
        chains[k] = res
        chain_secs[k] = res.seconds
        post_stats = res.stats[(N_ADAPT + 1):end]
        chain_divs[k] = count(st -> st.numerical_error, post_stats)
        chain_steps[k] = mean(st -> st.n_steps, post_stats)
    end

    ch_cat = chainscat([c.chain for c in chains]...)
    pnames = syn3a_mixed_parameter_names(s_arm)
    D = length(pnames)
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

    shift_sd = (post_mean .- ref.m15_mean) ./ ref.m15_sd
    sd_ratio = post_sd ./ ref.m15_sd
    z_truth = (post_mean .- d.x_true) ./ post_sd
    d_mean = post_mean .- ref.m15_mean
    maha_mean = sqrt(dot(d_mean, ref.m15_cov \ d_mean))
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
    B = length(d.block_names)

    say("Timing one mechanistic Syn3AMeanField logdensity + adjoint gradient on this node...")
    x_chk = copy(ref.lap.x_map)
    syn3a_mixed_logdensity_and_gradient(s_mech_ref, x_chk)
    t_mech_lp = @elapsed lp_mech = syn3a_mixed_logdensity(s_mech_ref, x_chk)
    t_mech_grad = @elapsed lp_mech_g, _ = syn3a_mixed_logdensity_and_gradient(s_mech_ref, x_chk)
    say(@sprintf("Mechanistic timing: logdensity=%.2f s, logdensity+grad=%.2f s (lp=%.3f)",
                 t_mech_lp, t_mech_grad, lp_mech_g))

    tr = td.train
    va = td.val
    tr_ok_elapsed = tr.elapsed[tr.ok_mask]

    # Viability conditioning (truth-blind physical filter: exclude metabolic collapse cliff)
    vtr = findall(syn3a_surrogate_viable_mask(tr.Y_bulk; min_log_pool = 0.5))
    vva = findall(syn3a_surrogate_viable_mask(va.Y_bulk; min_log_pool = 0.5))
    say("Global viability filter (min log_bulk > 0.5): train $(length(vtr))/$(tr.n_ok), val $(length(vva))/$(va.n_ok)")

    U_vtr = tr.U[:, vtr]; Yb_vtr = tr.Y_bulk[:, vtr]; Yt_vtr = tr.Y_tx[:, vtr]; Yd_vtr = tr.Y_deg[:, vtr]
    val_viable = (U = va.U[:, vva], Y_bulk = va.Y_bulk[:, vva], Y_tx = va.Y_tx[:, vva], Y_deg = va.Y_deg[:, vva])
    val_all = (U = va.U, Y_bulk = va.Y_bulk, Y_tx = va.Y_tx, Y_deg = va.Y_deg)

    arms = Dict{String, Any}()
    surrogates = Dict{String, Any}()

    # --- Arm 1: Amortized Viable Global GP ---
    arm_ckpt(nm) = joinpath(out, "arm_$(nm).jls")
    if isfile(arm_ckpt("viable_global"))
        ck = deserialize(arm_ckpt("viable_global"))
        surrogates["viable_global"] = ck.surr; arms["viable_global"] = ck.arm
        say("Loaded cached arm viable_global")
    else
        say("Fitting Arm 1: viable_global (N=$(length(vtr)))...")
        t_fit_vg = @elapsed surr_vg = fit_syn3a_surrogate(
            s_mech, U_vtr, Yb_vtr, Yt_vtr, Yd_vtr;
            kind = :kernel, label = "viable_global_gp_n$(length(vtr))",
            max_ranks = (32, 32, 8), standardize_bulk = true,
            val_data = val_viable, tune_ard = true)
        say(@sprintf("viable_global fit in %.2f s: val RMSE bulk=%.5f tx=%.5f deg=%.6f",
                     t_fit_vg, surr_vg.val_metrics.bulk_rmse, surr_vg.val_metrics.tx_rmse, surr_vg.val_metrics.deg_rmse))
        surrogates["viable_global"] = surr_vg
        arms["viable_global"] = run_surrogate_arm("viable_global", surr_vg, s_mech_ref, ref, 100;
                                                  train_cpu_s = tr.cpu_s, fit_wall_s = t_fit_vg)
        serialize(arm_ckpt("viable_global"), (; surr = surr_vg, arm = arms["viable_global"]))
    end

    # --- Arm 2: Amortized Viable Global Neural MLP ---
    if isfile(arm_ckpt("mlp_viable"))
        ck = deserialize(arm_ckpt("mlp_viable"))
        surrogates["mlp_viable"] = ck.surr; arms["mlp_viable"] = ck.arm
        say("Loaded cached arm mlp_viable")
    else
        say("Fitting Arm 2: mlp_viable (N=$(length(vtr)), hidden=(64,64))...")
        t_fit_mv = @elapsed surr_mv = fit_syn3a_surrogate(
            s_mech, U_vtr, Yb_vtr, Yt_vtr, Yd_vtr;
            kind = :mlp, label = "viable_global_mlp_n$(length(vtr))",
            max_ranks = (32, 32, 8), standardize_bulk = true,
            val_data = val_viable, mlp_hidden = (64, 64), mlp_l2 = 1e-7,
            mlp_maxiters = SMOKE ? 150 : 600, rng = Xoshiro(SEED_MLP))
        say(@sprintf("mlp_viable fit in %.2f s: val RMSE bulk=%.5f tx=%.5f deg=%.6f",
                     t_fit_mv, surr_mv.val_metrics.bulk_rmse, surr_mv.val_metrics.tx_rmse, surr_mv.val_metrics.deg_rmse))
        surrogates["mlp_viable"] = surr_mv
        arms["mlp_viable"] = run_surrogate_arm("mlp_viable", surr_mv, s_mech_ref, ref, 200;
                                               train_cpu_s = tr.cpu_s, fit_wall_s = t_fit_mv)
        serialize(arm_ckpt("mlp_viable"), (; surr = surr_mv, arm = arms["mlp_viable"]))
    end

    # --- Active Trust-Region Extraction (cached to active_data.jls) ---
    act_path = joinpath(out, "active_data.jls")
    if isfile(act_path)
        ad = deserialize(act_path)
        b_r1, b_r2, b_r2v, r1_fit, U_act, Yb_act, Yt_act, Yd_act, val_loc, act_cpu_s =
            ad.b_r1, ad.b_r2, ad.b_r2v, ad.r1_fit, ad.U_act, ad.Yb_act, ad.Yt_act, ad.Yd_act, ad.val_loc, ad.act_cpu_s
        say("Loaded cached active_data.jls (N=$(size(U_act, 2)))")
    else
        lo_b, hi_b = syn3a_mixed_box(s_mech)
        μ0 = arms["viable_global"].mp.x[1:B]
        sd0 = max.(sqrt.(diag(arms["viable_global"].lap.Σ[1:B, 1:B])), 0.08)
        rad1 = max.(4.0 .* sd0, 0.30)
        rng1 = Xoshiro(SEED_LOC1)
        U_r1_lhs = latin_hypercube(rng1, B, N_LOC1 - 1, clamp.(μ0 .- rad1, lo_b[1:B] .+ 1e-3, hi_b[1:B] .- 1e-3),
                                   clamp.(μ0 .+ rad1, lo_b[1:B] .+ 1e-3, hi_b[1:B] .- 1e-3))
        U_r1_cand = hcat(reshape(μ0, B, 1), U_r1_lhs)
        say("Active Round 1: extracting $(size(U_r1_cand, 2)) mechanistic trajectories around viable_global MAP (rad1=$(round.(rad1; digits=2)))...")
        b_r1 = extract_batch(s_mech, U_r1_cand)
        vr1 = findall(syn3a_surrogate_viable_mask(b_r1.Y_bulk; min_log_pool = 0.5))
        say(@sprintf("Active Round 1 done in %.1f s wall (%.1f CPU-s): %d/%d converged, %d viable",
                     b_r1.wall_s, b_r1.cpu_s, b_r1.n_ok, b_r1.n_req, length(vr1)))

        near_g1 = [i for i in 1:size(U_vtr, 2) if all(d -> abs(U_vtr[d, i] - μ0[d]) <= 1.5 * rad1[d], 1:B)]
        U_l1 = hcat(b_r1.U[:, vr1], U_vtr[:, near_g1])
        Yb_l1 = hcat(b_r1.Y_bulk[:, vr1], Yb_vtr[:, near_g1])
        Yt_l1 = hcat(b_r1.Y_tx[:, vr1], Yt_vtr[:, near_g1])
        Yd_l1 = hcat(b_r1.Y_deg[:, vr1], Yd_vtr[:, near_g1])
        surr_r1 = fit_syn3a_surrogate(
            s_mech, U_l1, Yb_l1, Yt_l1, Yd_l1;
            kind = :kernel, label = "active_r1_n$(size(U_l1, 2))",
            max_ranks = (32, 32, 8), standardize_bulk = true, tune_ard = true)
        r1_fit = run_surrogate_arm("active_r1_probe", surr_r1, s_mech_ref, ref, 250;
                                   train_cpu_s = tr.cpu_s + b_r1.cpu_s, fit_wall_s = 0.0,
                                   x0_init = arms["viable_global"].mp.x, run_nuts = false)

        μ1 = r1_fit.mp.x[1:B]
        Σ1 = Symmetric(r1_fit.lap.Σ[1:B, 1:B])
        L1 = cholesky(Σ1).L
        sd1 = sqrt.(diag(Σ1))
        rad2 = max.(7.0 .* sd1, 0.04)
        rng2 = Xoshiro(SEED_LOC2)
        n_lhs2 = div(N_LOC2, 2)
        n_mvn2 = N_LOC2 - n_lhs2 - 1
        U_r2_lhs = latin_hypercube(rng2, B, n_lhs2, clamp.(μ1 .- rad2, lo_b[1:B] .+ 1e-3, hi_b[1:B] .- 1e-3),
                                   clamp.(μ1 .+ rad2, lo_b[1:B] .+ 1e-3, hi_b[1:B] .- 1e-3))
        U_r2_mvn = clamp.(μ1 .+ 3.0 .* (L1 * randn(rng2, B, n_mvn2)), lo_b[1:B] .+ 1e-3, hi_b[1:B] .- 1e-3)
        U_r2_val = clamp.(μ1 .+ 2.5 .* (L1 * randn(rng2, B, N_LOC_VAL)), lo_b[1:B] .+ 1e-3, hi_b[1:B] .- 1e-3)
        U_r2_cand = hcat(reshape(μ1, B, 1), U_r2_lhs, U_r2_mvn)
        say("Active Round 2: extracting $(size(U_r2_cand, 2)) training + $N_LOC_VAL held-out local trajectories (rad2=$(round.(rad2; digits=3)))...")
        b_r2 = extract_batch(s_mech, U_r2_cand)
        b_r2v = extract_batch(s_mech, U_r2_val)
        vr2 = findall(syn3a_surrogate_viable_mask(b_r2.Y_bulk; min_log_pool = 0.5))
        vr2v = findall(syn3a_surrogate_viable_mask(b_r2v.Y_bulk; min_log_pool = 0.5))
        say(@sprintf("Active Round 2 done in %.1f s wall (%.1f CPU-s): train %d/%d viable, local val %d/%d viable",
                     b_r2.wall_s + b_r2v.wall_s, b_r2.cpu_s + b_r2v.cpu_s,
                     length(vr2), b_r2.n_req, length(vr2v), b_r2v.n_req))

        near_r1 = [i for i in vr1 if all(d -> abs(b_r1.U[d, i] - μ1[d]) <= max(2.5 * rad2[d], 0.25), 1:B)]
        U_act = hcat(b_r2.U[:, vr2], b_r1.U[:, near_r1])
        Yb_act = hcat(b_r2.Y_bulk[:, vr2], b_r1.Y_bulk[:, near_r1])
        Yt_act = hcat(b_r2.Y_tx[:, vr2], b_r1.Y_tx[:, near_r1])
        Yd_act = hcat(b_r2.Y_deg[:, vr2], b_r1.Y_deg[:, near_r1])
        val_loc = (U = b_r2v.U[:, vr2v], Y_bulk = b_r2v.Y_bulk[:, vr2v],
                   Y_tx = b_r2v.Y_tx[:, vr2v], Y_deg = b_r2v.Y_deg[:, vr2v])
        act_cpu_s = tr.cpu_s + b_r1.cpu_s + b_r2.cpu_s
        serialize(act_path, (; b_r1, b_r2, b_r2v, r1_fit, U_act, Yb_act, Yt_act, Yd_act, val_loc, act_cpu_s))
    end

    # --- Arm 3: 2-Round Truth-Blind Trust-Region Active GP (Primary F6 Candidate) ---
    if isfile(arm_ckpt("active_gp"))
        ck = deserialize(arm_ckpt("active_gp"))
        surrogates["active_gp"] = ck.surr; arms["active_gp"] = ck.arm
        say("Loaded cached arm active_gp")
    else
        say("Fitting Arm 3: active_gp (N=$(size(U_act, 2)), local held-out val N=$(size(val_loc.U, 2)))...")
        t_fit_ag = @elapsed surr_ag = fit_syn3a_surrogate(
            s_mech, U_act, Yb_act, Yt_act, Yd_act;
            kind = :kernel, label = "active_trust_gp_n$(size(U_act, 2))",
            max_ranks = (32, 32, 8), energy_tol = 1.0 - 1e-10, rmse_tol = 1e-7,
            standardize_bulk = true, val_data = val_loc, tune_ard = true)
        say(@sprintf("active_gp fit in %.2f s: local val RMSE bulk=%.6f tx=%.6f deg=%.6f (max bulk=%.5f tx=%.5f)",
                     t_fit_ag, surr_ag.val_metrics.bulk_rmse, surr_ag.val_metrics.tx_rmse,
                     surr_ag.val_metrics.deg_rmse, surr_ag.val_metrics.bulk_max, surr_ag.val_metrics.tx_max))
        surrogates["active_gp"] = surr_ag
        arms["active_gp"] = run_surrogate_arm("active_gp", surr_ag, s_mech_ref, ref, 300;
                                              train_cpu_s = act_cpu_s, fit_wall_s = t_fit_ag,
                                              x0_init = r1_fit.mp.x)
        serialize(arm_ckpt("active_gp"), (; surr = surr_ag, arm = arms["active_gp"]))
    end

    # --- Arm 4: Neural MLP on the exact same active trust-region training set ---
    if isfile(arm_ckpt("active_mlp"))
        ck = deserialize(arm_ckpt("active_mlp"))
        surrogates["active_mlp"] = ck.surr; arms["active_mlp"] = ck.arm
        say("Loaded cached arm active_mlp")
    else
        say("Fitting Arm 4: active_mlp (N=$(size(U_act, 2)), hidden=(64,64))...")
        t_fit_am = @elapsed surr_am = fit_syn3a_surrogate(
            s_mech, U_act, Yb_act, Yt_act, Yd_act;
            kind = :mlp, label = "active_trust_mlp_n$(size(U_act, 2))",
            max_ranks = (32, 32, 8), energy_tol = 1.0 - 1e-10, rmse_tol = 1e-7,
            standardize_bulk = true, val_data = val_loc,
            mlp_hidden = (64, 64), mlp_l2 = 1e-6,
            mlp_maxiters = SMOKE ? 150 : 800, rng = Xoshiro(SEED_MLP + 1))
        say(@sprintf("active_mlp fit in %.2f s: local val RMSE bulk=%.6f tx=%.6f deg=%.6f",
                     t_fit_am, surr_am.val_metrics.bulk_rmse, surr_am.val_metrics.tx_rmse, surr_am.val_metrics.deg_rmse))
        surrogates["active_mlp"] = surr_am
        arms["active_mlp"] = run_surrogate_arm("active_mlp", surr_am, s_mech_ref, ref, 400;
                                               train_cpu_s = act_cpu_s, fit_wall_s = t_fit_am,
                                               x0_init = r1_fit.mp.x)
        serialize(arm_ckpt("active_mlp"), (; surr = surr_am, arm = arms["active_mlp"]))
    end

    # --- Arm 5: Misspecification Audit A — Naive unfiltered GP across collapse cliff ---
    if isfile(arm_ckpt("misspec_cliff"))
        ck = deserialize(arm_ckpt("misspec_cliff"))
        surrogates["misspec_cliff"] = ck.surr; arms["misspec_cliff"] = ck.arm
        say("Loaded cached arm misspec_cliff")
    else
        say("Fitting Arm 5: misspec_cliff (N=$(tr.n_ok), unfiltered across metabolic collapse cliff)...")
        t_fit_mc = @elapsed surr_mc = fit_syn3a_surrogate(
            s_mech, tr.U, tr.Y_bulk, tr.Y_tx, tr.Y_deg;
            kind = :kernel, label = "misspec_cliff_unfiltered_n$(tr.n_ok)",
            max_ranks = (32, 32, 8), standardize_bulk = false,
            val_data = val_all, tune_ard = true)
        surrogates["misspec_cliff"] = surr_mc
        arms["misspec_cliff"] = run_surrogate_arm("misspec_cliff", surr_mc, s_mech_ref, ref, 500;
                                                  train_cpu_s = tr.cpu_s, fit_wall_s = t_fit_mc)
        serialize(arm_ckpt("misspec_cliff"), (; surr = surr_mc, arm = arms["misspec_cliff"]))
    end

    # --- Arm 6: Misspecification Audit B — Narrow-box OOD viable GP (|u_j| <= 1.2 σ_0) ---
    if isfile(arm_ckpt("misspec_narrow"))
        ck = deserialize(arm_ckpt("misspec_narrow"))
        surrogates["misspec_narrow"] = ck.surr; arms["misspec_narrow"] = ck.arm
        say("Loaded cached arm misspec_narrow")
    else
        narrow_v = [i for i in 1:size(U_vtr, 2) if maximum(abs, view(U_vtr, :, i)) <= 1.2 * PRIOR_SD]
        if length(narrow_v) < 25
            norms = [maximum(abs, view(U_vtr, :, i)) for i in 1:size(U_vtr, 2)]
            narrow_v = sortperm(norms)[1:min(60, size(U_vtr, 2))]
        end
        say("Fitting Arm 6: misspec_narrow (N=$(length(narrow_v)), viable points with |u|<=1.2 σ_0)...")
        t_fit_mn = @elapsed surr_mn = fit_syn3a_surrogate(
            s_mech, U_vtr[:, narrow_v], Yb_vtr[:, narrow_v], Yt_vtr[:, narrow_v], Yd_vtr[:, narrow_v];
            kind = :kernel, label = "misspec_narrow_ood_n$(length(narrow_v))",
            max_ranks = (20, 20, 4), standardize_bulk = true,
            val_data = val_viable, tune_ard = true)
        surrogates["misspec_narrow"] = surr_mn
        arms["misspec_narrow"] = run_surrogate_arm("misspec_narrow", surr_mn, s_mech_ref, ref, 600;
                                                   train_cpu_s = sum(tr_ok_elapsed[vtr[narrow_v]]),
                                                   fit_wall_s = t_fit_mn)
        serialize(arm_ckpt("misspec_narrow"), (; surr = surr_mn, arm = arms["misspec_narrow"]))
    end

    meta = env_meta()
    serialize(joinpath(out, "surrogates.jls"), (; meta, surrogates, b_r1, b_r2, b_r2v, r1_fit))
    serialize(joinpath(out, "inference_arms.jls"), (; meta, t_mech_lp, t_mech_grad,
                                                    m15_mean = ref.m15_mean, m15_sd = ref.m15_sd,
                                                    x_true = d.x_true, arms))

    arm_order = ["active_gp", "active_mlp", "viable_global", "mlp_viable", "misspec_narrow", "misspec_cliff"]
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
            @printf(io, "| `%s` | `%s` | %d | `%.5f / %.5f / %.5f` | `%.1f ms` | **`%.0f×`** | `%.3f` | **`%.3f`** | `[%.2f, %.2f]` | `%.3f` | `%s / %.3f` |\n",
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

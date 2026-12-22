using Test
using InferCell
using InferCell: syn3a_model, syn3a_genes, build_syn3a_mean_field,
                 syn3a_mixed_setup, syn3a_with_reference, syn3a_with_streams,
                 syn3a_mixed_parameter_names, syn3a_mixed_logdensity,
                 syn3a_mixed_logdensity_and_gradient, syn3a_reference_ensemble,
                 syn3a_delta_S_R, syn3a_map_optimize, syn3a_laplace_hessian,
                 syn3a_sample_nuts, SYN3A_M15_BLOCK, SYN3A_M15_PANEL,
                 AbstractSyn3AMeanField, Syn3AMeanField, Syn3AMeanFieldSurrogate,
                 KernelRegressor, MLPRegressor,
                 syn3a_surrogate_extract, fit_syn3a_surrogate,
                 syn3a_surrogate_eval, syn3a_surrogate_eval_and_jac,
                 syn3a_surrogate_diagnostics, syn3a_surrogate_viable_mask,
                 validate_surrogate_contract,
                 _fit_kernel_regressor, _fit_mlp_regressor,
                 _regressor_eval, _regressor_eval_and_jac,
                 route_declarations, REDUCTION_CATEGORIES
using LinearAlgebra
using Random

@testset "M17 full-cell surrogate module swap (KIM-190)" begin
    @test :surrogate in REDUCTION_CATEGORIES
    @test Syn3AMeanField <: AbstractSyn3AMeanField
    @test Syn3AMeanFieldSurrogate <: AbstractSyn3AMeanField
    @test syn3a_surrogate_viable_mask([1.0 0.0 2.0; 2.0 3.0 NaN]; min_log_pool = 0.5) == BitVector([true, false, false])

    @testset "Regressor analytic Jacobians match central FD (Kernel & MLP)" begin
        rng = Xoshiro(17_101)
        B, N, K = 6, 40, 5
        Z = randn(rng, B, N)
        # Smooth nonlinear test target
        C = zeros(Float64, K, N)
        for n in 1:N
            z = view(Z, :, n)
            C[1, n] = sin(z[1]) + 0.3 * z[2] * z[3] - 0.1 * z[4]^2
            C[2, n] = cos(z[2] - 0.5 * z[5]) + 0.2 * exp(-0.2 * z[6]^2)
            C[3, n] = 0.4 * z[1]^2 - 0.3 * z[3] * z[6] + tanh(z[4])
            C[4, n] = sin(0.7 * z[5] + z[6]) * cos(0.5 * z[1])
            C[5, n] = 0.25 * (z[2]^2 + z[3]^2) - 0.4 * z[1] * z[4]
        end

        kreg = _fit_kernel_regressor(Z, C; tune_ard = false)
        mreg = _fit_mlp_regressor(Z, C; hidden = (16, 16), maxiters = 150, rng = Xoshiro(17_102))

        h = 1e-6
        # Check at both an arbitrary point and an exact training point (tests r = 0 C² smoothness!)
        test_pts = [randn(rng, B), copy(Z[:, 1])]
        for reg in (kreg, mreg)
            for z0 in test_pts
                y0, J0 = _regressor_eval_and_jac(reg, z0)
                @test y0 ≈ _regressor_eval(reg, z0) atol = 1e-13
                J_fd = zeros(Float64, K, B)
                for d in 1:B
                    zp = copy(z0); zp[d] += h
                    zm = copy(z0); zm[d] -= h
                    J_fd[:, d] .= (_regressor_eval(reg, zp) .- _regressor_eval(reg, zm)) ./ (2h)
                end
                @test maximum(abs.(J0 .- J_fd)) <= 1e-6 * max(1.0, maximum(abs, J_fd))
            end
        end
    end

    @testset "Contract enforcement, declared reductions, gradients, and swap on 2-min full cell" begin
        m = syn3a_model()
        mf = build_syn3a_mean_field(m; dntp_throttle_K = InferCell.SYN3A_DNTP_THROTTLE_K)
        design = Syn3ADesign(ncells = 2, horizon = 120.0, panel = SYN3A_M15_PANEL, sigma_b = 0.2)
        ds = simulate(m, Dict("FBA.kcatF" => 1.08, "CHOLt.Const1" => 0.92);
                      design = design, seed = 17_201, threads = true)
        s_mech = syn3a_mixed_setup(ds; model = m, mf = mf, abstol = 1e-6, reltol = 1e-8)

        # Small 20-point bounded training set + 2 interior held-out validation points (fast ~5 s)
        rng = Xoshiro(17_202)
        B = length(SYN3A_M15_BLOCK)
        N_tr = 20
        N_va = 2
        U_tr_pts = 0.24 .* (rand(rng, B, N_tr) .- 0.5)
        U_tr_pts[:, 1] .= 0.0
        U_va_pts = 0.14 .* (rand(rng, B, N_va) .- 0.5)
        U_all = hcat(U_tr_pts, U_va_pts)
        P_dim = length(s_mech.panel_rows) * s_mech.M
        G_dim = length(s_mech.genes) * s_mech.M
        Yb_all = Matrix{Float64}(undef, P_dim, N_tr + N_va)
        Yt_all = Matrix{Float64}(undef, G_dim, N_tr + N_va)
        Yd_all = Matrix{Float64}(undef, G_dim, N_tr + N_va)
        Threads.@threads for n in 1:(N_tr + N_va)
            ex = syn3a_surrogate_extract(s_mech, view(U_all, :, n))
            @assert ex.ok
            Yb_all[:, n] .= ex.log_bulk
            Yt_all[:, n] .= ex.log_tx_birth
            Yd_all[:, n] .= ex.log_deg
        end

        U_tr = U_all[:, 1:N_tr]
        val_data = (U = U_all[:, (N_tr + 1):end],
                    Y_bulk = Yb_all[:, (N_tr + 1):end],
                    Y_tx = Yt_all[:, (N_tr + 1):end],
                    Y_deg = Yd_all[:, (N_tr + 1):end])

        surr_k = fit_syn3a_surrogate(s_mech, U_tr, Yb_all[:, 1:N_tr], Yt_all[:, 1:N_tr], Yd_all[:, 1:N_tr];
                                     kind = :kernel, label = "test_kernel", tune_ard = false,
                                     val_data = val_data)
        surr_m = fit_syn3a_surrogate(s_mech, U_tr, Yb_all[:, 1:N_tr], Yt_all[:, 1:N_tr], Yd_all[:, 1:N_tr];
                                     kind = :mlp, label = "test_mlp", mlp_hidden = (16, 16),
                                     mlp_maxiters = 120, val_data = val_data, rng = Xoshiro(17_203))

        # Declared reduction manifest: explicit :surrogate + all inherited mechanistic declarations
        decls_mech = route_declarations(mf)
        decls_surr = route_declarations(surr_k)
        @test decls_surr[1].category === :surrogate
        @test decls_surr[1].subject === :syn3a_mean_field_surrogate
        @test decls_surr[2:end] == decls_mech
        @test all(l -> l.category in REDUCTION_CATEGORIES, decls_surr)
        @test surr_k.val_metrics.is_heldout == true
        @test surr_k.val_metrics.bulk_rmse < 0.10
        @test surr_k.val_metrics.tx_rmse < 0.05
        @test surr_k.val_metrics.deg_rmse < 1e-3

        # Interface contract enforcement
        @test_throws ArgumentError syn3a_mixed_setup(ds; model = m, mf = surr_k,
                                                     block_names = reverse(SYN3A_M15_BLOCK))
        @test_throws ArgumentError syn3a_mixed_setup(ds; model = m, mf = surr_k, floor = 2.0)
        @test_throws ArgumentError validate_surrogate_contract(
            surr_k, SYN3A_M15_BLOCK, SYN3A_M15_PANEL[1:end-1], ds.genes, s_mech.M, s_mech.horizon, 1.0)
        @test_throws ArgumentError validate_surrogate_contract(
            surr_k, SYN3A_M15_BLOCK, SYN3A_M15_PANEL, ds.genes, s_mech.M + 1, s_mech.horizon + 60.0, 1.0)

        # OOD diagnostics
        d_in = syn3a_surrogate_diagnostics(surr_k, zeros(B))
        d_out = syn3a_surrogate_diagnostics(surr_k, fill(2.0, B))
        @test d_in.in_train_box == true
        @test d_in.box_overshoot == 0.0
        @test d_out.in_train_box == false
        @test d_out.box_overshoot > 0.0
        @test d_out.epistemic_var > d_in.epistemic_var

        # Reference (δ, S, R) + exact logdensity & gradient vs central FD for BOTH heads
        x_test = [0.04, -0.03, 0.02, -0.05, 0.03, -0.02, log(0.22)]
        runs = syn3a_reference_ensemble(s_mech, x_test, [170_001, 170_002]; threaded = true)
        for surr in (surr_k, surr_m)
            s_surr = syn3a_mixed_setup(ds; model = m, mf = surr)
            @test route_declarations(s_surr) == route_declarations(surr)
            @test s_surr.adj_setup === nothing
            dsr = syn3a_delta_S_R(s_surr, x_test, runs; C = design.ncells)
            @test dsr.n_ok == 2 && all(isfinite, dsr.delta) && all(>(0), dsr.rate_ratio)
            s_ref = syn3a_with_reference(s_surr, dsr.delta, dsr.S; rate_ratio = dsr.rate_ratio)

            h = 1e-6
            for streams in ((:bulk,), (:tx,), (:tx, :bulk))
                s_st = syn3a_with_streams(s_ref, streams)
                lp_only = syn3a_mixed_logdensity(s_st, x_test)
                lp_g, g_ana = syn3a_mixed_logdensity_and_gradient(s_st, x_test)
                @test isapprox(lp_only, lp_g; rtol = 1e-13)
                g_fd = zeros(Float64, 7)
                for j in 1:7
                    xp = copy(x_test); xp[j] += h
                    xm = copy(x_test); xm[j] -= h
                    g_fd[j] = (syn3a_mixed_logdensity(s_st, xp) - syn3a_mixed_logdensity(s_st, xm)) / (2h)
                end
                rel = maximum(abs.(g_ana .- g_fd)) / max(maximum(abs, g_fd), 1.0)
                @test rel <= 1e-6
            end
        end

        # End-to-end MAP + Hessian + NUTS smoke on the swapped surrogate setup
        s_surr = syn3a_mixed_setup(ds; model = m, mf = surr_k)
        dsr = syn3a_delta_S_R(s_surr, x_test, runs; C = design.ncells)
        s_p2 = syn3a_with_reference(s_surr, dsr.delta, dsr.S; rate_ratio = dsr.rate_ratio)
        mp = syn3a_map_optimize(s_p2; x0 = zeros(7), maxiters = 8, threaded_ls = false)
        @test isfinite(mp.lp)
        lap = syn3a_laplace_hessian(s_p2, mp.x; h = 1e-4)
        @test minimum(eigvals(Symmetric(lap.Σ))) > 0
        nuts = syn3a_sample_nuts(s_p2; rng = Xoshiro(17_204), x0 = mp.x,
                                 n_samples = 10, n_adapts = 5,
                                 metric = lap.Σ, adapt_metric = false,
                                 max_depth = 3, drop_warmup = true)
        @test size(nuts.chain, 1) == 5
        @test Symbol.(names(nuts.chain, :parameters)) == syn3a_mixed_parameter_names(s_p2)
        @test all(isfinite, Array(nuts.chain))
    end
end

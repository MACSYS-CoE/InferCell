using Test
using InferCell
using InferCell: syn3a_model, syn3a_param_names, syn3a_genes, syn3a_engine,
                 syn3a_initial_counts, syn3a_cell, build_syn3a_mean_field,
                 syn3a_mixed_setup, syn3a_with_reference, syn3a_with_streams,
                 syn3a_mixed_parameter_names, syn3a_mixed_prior_median,
                 syn3a_mixed_prior_sd, syn3a_mixed_box, syn3a_mixed_theta,
                 syn3a_mixed_log_prior, syn3a_mixed_loglik, syn3a_mixed_logdensity,
                 syn3a_mixed_logdensity_and_gradient, syn3a_reference_ensemble,
                 syn3a_delta_S_R, syn3a_map_optimize, syn3a_laplace_hessian,
                 syn3a_sample_nuts, SYN3A_M15_BLOCK, SYN3A_M15_PANEL,
                 _syn3a_logfact_table, _syn3a_bd_logp, _syn3a_bd_pairs_val_grad
using LinearAlgebra
using Random

@testset "M15 full-cell mixed likelihood and gradient (KIM-307)" begin
    @testset "Closed-form 60 s birth-death factor matches TranscriptFactor and FD" begin
        logfact = _syn3a_logfact_table(64)
        for (a, y) in ((0, 0), (0, 3), (2, 0), (2, 2), (5, 8), (12, 7))
            for (b, μ) in ((0.0, 2e-3), (1e-4, 1e-3), (0.04, 3e-3), (0.25, 1.5e-2), (0.05, 1e-6))
                lp_cf = _syn3a_bd_logp(a, y, b, μ, 60.0, logfact)
                tf = TranscriptFactor([a], reshape([y], 1, 1); kmax = max(b, 0.05), μmin = μ)
                lp_tf = transcript_loglik(tf, [b b], [μ])
                if isfinite(lp_cf)
                    @test abs(lp_cf - lp_tf) <= 1e-10 * max(1.0, abs(lp_tf))
                else
                    @test !isfinite(lp_tf)
                end
            end
        end

        pairs = [(0, 1, 5), (2, 4, 3), (5, 3, 2), (1, 0, 7)]
        b0, μ0 = 0.035, 0.004
        v, db, dμ = _syn3a_bd_pairs_val_grad(pairs, b0, μ0, 60.0, logfact)
        h = 1e-6
        vp_b, _, _ = _syn3a_bd_pairs_val_grad(pairs, b0 + h, μ0, 60.0, logfact)
        vm_b, _, _ = _syn3a_bd_pairs_val_grad(pairs, b0 - h, μ0, 60.0, logfact)
        vp_μ, _, _ = _syn3a_bd_pairs_val_grad(pairs, b0, μ0 + h, 60.0, logfact)
        vm_μ, _, _ = _syn3a_bd_pairs_val_grad(pairs, b0, μ0 - h, 60.0, logfact)
        @test isfinite(v)
        @test abs(db - (vp_b - vm_b) / (2h)) <= 1e-7 * abs(db)
        @test abs(dμ - (vp_μ - vm_μ) / (2h)) <= 1e-7 * abs(dμ)
    end

    # Short 2-minute synthetic full-cell dataset (3 cells, 17-pool panel, 455 genes)
    m = syn3a_model()
    mf_plain = build_syn3a_mean_field(m)
    @test !any(d -> d.subject === :live_dntp_saturation, InferCell.route_declarations(mf_plain))
    mf = build_syn3a_mean_field(m; dntp_throttle_K = InferCell.SYN3A_DNTP_THROTTLE_K)
    @test any(d -> d.subject === :live_dntp_saturation, InferCell.route_declarations(mf))
    design = Syn3ADesign(ncells = 3, horizon = 120.0, panel = SYN3A_M15_PANEL, sigma_b = 0.2)
    ds = simulate(m, Dict("FBA.kcatF" => 1.1, "CHOLt.Const1" => 0.9);
                  design = design, seed = 15_001, threads = true)

    e = syn3a_engine(m)
    name_to_idx = Dict(s => i for (i, s) in enumerate(m.names))
    mrna_rows = [name_to_idx["M_RNA_$(g)_c"] for g in ds.genes]
    y0_mat = Matrix{Int}(undef, design.ncells, length(ds.genes))
    for (c, sd) in enumerate(ds.seeds)
        ic = syn3a_initial_counts(e, syn3a_cell(sd).procid)
        for g in eachindex(ds.genes)
            y0_mat[c, g] = Int(ic[mrna_rows[g]])
        end
    end

    s_base = syn3a_mixed_setup(ds; model = m, mf = mf, abstol = 1e-12, reltol = 1e-10)
    @test length(syn3a_mixed_parameter_names(s_base)) == 7
    @test s_base.tx_start == 2
    @test s_base.M == 2

    rng_ref = Xoshiro(42)
    n_bulk = length(SYN3A_M15_PANEL) * s_base.M
    δ_test = 0.05 .* randn(rng_ref, n_bulk)
    A_test = 0.02 .* randn(rng_ref, n_bulk, 5)
    S_test = A_test * transpose(A_test)
    R_test = 0.9 .+ 0.2 .* rand(rng_ref, length(ds.genes), s_base.M)
    s_ref = syn3a_with_reference(s_base, δ_test, S_test; rate_ratio = R_test)
    s_y0 = syn3a_with_reference(
        syn3a_mixed_setup(ds; model = m, mf = mf, y0 = y0_mat, abstol = 1e-12, reltol = 1e-10),
        δ_test, S_test; rate_ratio = R_test)
    @test s_y0.tx_start == 1

    x_test = [0.06, -0.05, 0.04, -0.07, 0.05, -0.04, log(0.22)]

    @testset "Adjoint gradient matches central FD on bulk, tx, composite, and y0" begin
        h = 1e-5
        cases = [
            (:bulk, syn3a_with_streams(s_ref, (:bulk,))),
            (:tx, syn3a_with_streams(s_ref, (:tx,))),
            (:both, s_ref),
            (:both_y0, s_y0),
        ]
        # Evaluate the 14 perturbed forward solves once per case? Even faster: share the
        # forward solves across bulk/tx/both via syn3a_mixed_logdensity (each 120 s solve is ~0.3 s).
        for (lbl, s_case) in cases
            lp_only = syn3a_mixed_logdensity(s_case, x_test)
            lp_adj, g_adj = syn3a_mixed_logdensity_and_gradient(s_case, x_test)
            @test isapprox(lp_only, lp_adj; rtol = 1e-14)
            g_fd = zeros(Float64, 7)
            Threads.@threads for j in 1:7
                xp = copy(x_test); xp[j] += h
                xm = copy(x_test); xm[j] -= h
                g_fd[j] = (syn3a_mixed_logdensity(s_case, xp) - syn3a_mixed_logdensity(s_case, xm)) / (2h)
            end
            rel = maximum(abs.(g_adj .- g_fd)) / max(maximum(abs, g_fd), 1.0)
            @info "KIM-307 gradient check" case = lbl rel lp = lp_adj max_g = maximum(abs, g_adj)
            @test rel <= 1e-5
        end
    end

    @testset "Support box, reference ensemble (δ, S, R), MAP, Hessian, and NUTS smoke" begin
        lo, hi = syn3a_mixed_box(s_base)
        x_out = copy(x_test); x_out[1] = hi[1] + 1.0
        lp_out, g_out = syn3a_mixed_logdensity_and_gradient(s_base, x_out)
        @test lp_out == -Inf
        @test all(==(0.0), g_out)
        @test syn3a_mixed_logdensity(s_base, x_out) == -Inf

        s_work = syn3a_mixed_setup(ds; model = m, mf = mf, abstol = 1e-6, reltol = 1e-8)
        ref_seeds = [100_001, 100_002, 100_003]
        runs = syn3a_reference_ensemble(s_work, x_test, ref_seeds; threaded = true)
        @test length(runs) == 3
        dsr = syn3a_delta_S_R(s_work, x_test, runs; C = design.ncells)
        @test dsr.n_ok == 3 && dsr.n_failed == 0
        @test length(dsr.delta) == n_bulk
        @test size(dsr.S) == (n_bulk, n_bulk)
        @test size(dsr.rate_ratio) == (length(ds.genes), s_work.M)
        @test all(r -> isfinite(r) && r > 0, dsr.rate_ratio)
        @test minimum(eigvals(Symmetric(dsr.S))) >= -1e-10

        s_p2 = syn3a_with_reference(s_work, dsr.delta, dsr.S; rate_ratio = dsr.rate_ratio)
        mp = syn3a_map_optimize(s_p2; x0 = zeros(7), maxiters = 3)
        @test isfinite(mp.lp)
        @test mp.lp >= syn3a_mixed_logdensity(s_p2, zeros(7))

        lap = syn3a_laplace_hessian(s_p2, mp.x; h = 1e-3, threaded = true)
        @test size(lap.Σ) == (7, 7)
        @test minimum(eigvals(Symmetric(lap.Σ))) > 0

        nuts = syn3a_sample_nuts(s_p2; rng = Xoshiro(99), x0 = mp.x,
                                 n_samples = 4, n_adapts = 2,
                                 metric = lap.Σ, adapt_metric = false,
                                 max_depth = 2, drop_warmup = true)
        @test size(nuts.chain, 1) == 2
        @test Symbol.(names(nuts.chain, :parameters)) == syn3a_mixed_parameter_names(s_p2)
        @test all(isfinite, Array(nuts.chain))
    end
end

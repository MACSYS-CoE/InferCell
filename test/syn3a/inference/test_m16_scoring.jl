using Test
using InferCell
using Distributions: Normal, cdf, pdf
using MCMCChains: Chains
using Random: Xoshiro
using Serialization: serialize
using Statistics: mean, std, var, quantile

function _crps_fair_pairwise(x, y)
    xf = Float64[Float64(v) for v in x if isfinite(v)]
    M = length(xf)
    M == 0 && return NaN
    term1 = sum(abs(v - y) for v in xf) / M
    M == 1 && return term1
    term2 = sum(abs(xf[i] - xf[j]) for i in 1:M, j in 1:M if i != j) / (2 * M * (M - 1))
    return term1 - term2
end

function _crps_normal(μ::Real, σ::Real, y::Real)
    z = (y - μ) / σ
    return σ * (z * (2 * cdf(Normal(), z) - 1) + 2 * pdf(Normal(), z) - 1 / sqrt(pi))
end

@testset "M16 scoring, variance decomposition, and posterior/prior draws" begin
    @testset "crps_fair" begin
        rng = Xoshiro(1601)
        for M in (2, 3, 5, 17, 37)
            x = 100.0 .+ 15.0 .* randn(rng, M)
            for y in (75.0, 100.0, 123.4)
                got = InferCell.crps_fair(x, y)
                ref = _crps_fair_pairwise(x, y)
                @test abs(got - ref) < 1e-12
            end
        end

        # Unsorted with ties and negative values
        x_ties = [5.0, -2.0, 5.0, 0.5, -2.0, 10.0]
        @test abs(InferCell.crps_fair(x_ties, 1.25) - _crps_fair_pairwise(x_ties, 1.25)) < 1e-12

        # Extreme mean-to-spread offsets: avoid Float64 cancellation in sorted sum
        z_off = randn(Xoshiro(16012), 25)
        for offset in (1e12, 1e15, -1e15)
            x_off = offset .+ z_off
            y_off = offset + 0.5
            got_off = InferCell.crps_fair(x_off, y_off)
            ref_off = _crps_fair_pairwise(x_off, y_off)
            @test got_off >= 0.0
            @test abs(got_off - ref_off) < 1e-12
        end

        # Closed-form Gaussian CRPS agreement for large M
        for (μ, σ, ys) in ((0.0, 1.0, (-2.5, 0.0, 0.7)), (100.0, 12.0, (82.0, 100.0, 118.0)))
            x_large = μ .+ σ .* randn(rng, 100_000)
            for y in ys
                @test abs(InferCell.crps_fair(x_large, y) - _crps_normal(μ, σ, y)) < 0.01 * σ
            end
        end

        # Finite-sample unbiasedness: M = 5 vs M = 200 on N(0, 1) at y = 0.7
        y_ub = 0.7
        R5, R200 = 4000, 400
        c5 = [InferCell.crps_fair(randn(rng, 5), y_ub) for _ in 1:R5]
        c200 = [InferCell.crps_fair(randn(rng, 200), y_ub) for _ in 1:R200]
        truth_crps = _crps_normal(0.0, 1.0, y_ub)
        se5 = std(c5) / sqrt(R5)
        se200 = std(c200) / sqrt(R200)
        @test abs(mean(c5) - truth_crps) <= 3.5 * se5
        @test abs(mean(c200) - truth_crps) <= 3.5 * se200
        @test abs(mean(c5) - mean(c200)) <= 3.5 * hypot(se5, se200)

        # Edge cases: M = 1, repeated points, NaN/Inf filtering, non-finite y, all-NaN
        @test InferCell.crps_fair([3.5], 1.2) == abs(3.5 - 1.2)
        @test InferCell.crps_fair(fill(3.5, 6), 1.2) ≈ abs(3.5 - 1.2) atol = 1e-14
        @test InferCell.crps_fair([1.0, NaN, 4.0, Inf, -Inf], 2.0) ==
              InferCell.crps_fair([1.0, 4.0], 2.0)
        @test isnan(InferCell.crps_fair(Float64[], 1.0))
        @test isnan(InferCell.crps_fair([NaN, Inf, -Inf], 1.0))
        @test isnan(InferCell.crps_fair([1.0, 2.0, 3.0], NaN))
        @test isnan(InferCell.crps_fair([1.0, 2.0, 3.0], Inf))
        @test isnan(InferCell.crps_fair([1.0, 2.0, 3.0], -Inf))
    end

    @testset "crps_skill" begin
        @test InferCell.crps_skill(1.5, 4.0) ≈ (4.0 - 1.5) / 4.0
        @test InferCell.crps_skill(1.5, 4.0, 0.0) ≈ (4.0 - 1.5) / 4.0
        @test InferCell.crps_skill(2.0, 5.0, 1.0) ≈ (5.0 - 2.0) / (5.0 - 1.0)
        @test InferCell.crps_skill(1.0, 5.0, 1.0) == 1.0
        @test InferCell.crps_skill(5.0, 5.0, 1.0) == 0.0
        @test InferCell.crps_skill(6.0, 5.0, 1.0) ≈ -0.25

        # Edge cases: non-finite args or crps_prior <= crps_oracle
        @test isnan(InferCell.crps_skill(NaN, 4.0, 0.0))
        @test isnan(InferCell.crps_skill(1.0, NaN, 0.0))
        @test isnan(InferCell.crps_skill(1.0, 4.0, NaN))
        @test isnan(InferCell.crps_skill(Inf, 4.0, 0.0))
        @test isnan(InferCell.crps_skill(1.0, Inf, 0.0))
        @test isnan(InferCell.crps_skill(1.0, 4.0, Inf))
        @test isnan(InferCell.crps_skill(1.0, 2.0, 2.0))
        @test isnan(InferCell.crps_skill(1.0, 1.5, 2.0))
    end

    @testset "interval_coverage" begin
        x = collect(0.0:10.0)
        levels = (0.50, 0.90, 0.95)
        expected_lo = [quantile(x, (1 - α) / 2) for α in levels]   # [2.5, 0.5, 0.25]
        expected_hi = [quantile(x, (1 + α) / 2) for α in levels]   # [7.5, 9.5, 9.75]

        # Interior hit across all levels
        res_in = InferCell.interval_coverage(x, 5.0)
        @test res_in.levels == collect(Float64, levels)
        @test res_in.lowers ≈ expected_lo
        @test res_in.uppers ≈ expected_hi
        @test res_in.widths ≈ expected_hi .- expected_lo
        @test res_in.hits == BitVector([true, true, true])
        @test res_in.z ≈ (mean(x) - 5.0) / std(x)
        @test res_in.pit ≈ mean(<=(5.0), x)
        @test 0.0 <= res_in.pit <= 1.0
        @test res_in.n_finite == length(x)

        # Inclusive boundaries: exactly at 90% lower and upper bounds
        res_lo = InferCell.interval_coverage(x, expected_lo[2])
        @test res_lo.hits == BitVector([false, true, true])
        res_hi = InferCell.interval_coverage(x, expected_hi[2])
        @test res_hi.hits == BitVector([false, true, true])

        # Miss all levels, both low and high
        res_low = InferCell.interval_coverage(x, -1.0)
        @test res_low.hits == BitVector([false, false, false])
        @test res_low.pit == 0.0
        res_high = InferCell.interval_coverage(x, 12.0)
        @test res_high.hits == BitVector([false, false, false])
        @test res_high.pit == 1.0

        # Custom levels and NaN/Inf filtering
        x_dirty = vcat(NaN, reverse(x), Inf, -Inf)
        res_dirty = InferCell.interval_coverage(x_dirty, 3.0; levels = (0.20, 0.80))
        @test res_dirty.levels == [0.20, 0.80]
        @test res_dirty.n_finite == length(x)
        @test res_dirty.lowers ≈ [quantile(x, 0.40), quantile(x, 0.10)]
        @test res_dirty.uppers ≈ [quantile(x, 0.60), quantile(x, 0.90)]
        @test res_dirty.hits == BitVector([false, true])
        @test res_dirty.z ≈ (mean(x) - 3.0) / std(x)
        @test res_dirty.pit ≈ mean(<=(3.0), x)

        # Degenerate finite vectors (M = 1 or zero variance)
        res_one = InferCell.interval_coverage([4.0, NaN], 4.0)
        @test res_one.n_finite == 1
        @test all(res_one.hits)
        @test all(==(0.0), res_one.widths)
        @test isnan(res_one.z)
        @test res_one.pit == 1.0

        res_const = InferCell.interval_coverage(fill(4.0, 5), 3.0)
        @test res_const.n_finite == 5
        @test !any(res_const.hits)
        @test isnan(res_const.z)
        @test res_const.pit == 0.0

        # Empty, all-NaN, and non-finite y
        for (bad_x, bad_y) in ((Float64[], 1.0), ([NaN, Inf, -Inf], 1.0), (x, NaN), (x, Inf))
            r = InferCell.interval_coverage(bad_x, bad_y)
            @test r.levels == [0.50, 0.90, 0.95]
            @test r.hits == BitVector([false, false, false])
            @test all(isnan, r.lowers)
            @test all(isnan, r.uppers)
            @test all(isnan, r.widths)
            @test isnan(r.z)
            @test isnan(r.pit)
            @test r.n_finite == 0
        end
    end

    @testset "doubling_variance_decomposition and variance_reduction_factor" begin
        rng = Xoshiro(1604)

        # Hierarchical truth: μ_d ~ N(100, V_θ), q_{d,c} ~ N(μ_d, σ²_int)
        V_theta_true = 25.0
        sigma2_int_true = 16.0
        D, nc, R = 60, 10, 300
        est = map(1:R) do _
            mus = 100.0 .+ sqrt(V_theta_true) .* randn(rng, D)
            cells = [mus[d] .+ sqrt(sigma2_int_true) .* randn(rng, nc) for d in 1:D]
            InferCell.doubling_variance_decomposition(cells)
        end

        mc_true = sigma2_int_true / nc
        v_total_true = V_theta_true + sigma2_int_true
        mc_share_true = mc_true / (V_theta_true + mc_true)

        for (getter, truth) in ((d -> d.v_theta, V_theta_true),
                                (d -> d.sigma2_int, sigma2_int_true),
                                (d -> d.mc, mc_true),
                                (d -> d.v_total, v_total_true))
            vals = getter.(est)
            @test abs(mean(vals) - truth) <= 4.0 * std(vals) / sqrt(R)
        end
        @test abs(mean(d -> d.mc_share, est) - mc_share_true) < 0.015
        @test all(d -> d.n_total == D && d.n_kept == D && d.n_dropped == 0, est)
        @test count(d -> d.flagged, est) == 0

        # Jackknife SEs match empirical SD across replicates reasonably closely
        @test isapprox(mean(d -> d.se_v_theta, est), std(getfield.(est, :v_theta)); rtol = 0.25)
        @test isapprox(mean(d -> d.se_sigma2_int, est), std(getfield.(est, :sigma2_int)); rtol = 0.25)
        @test isapprox(mean(d -> d.se_v_total, est), std(getfield.(est, :v_total)); rtol = 0.25)

        # Filtering draws with n_d < 2 without poisoning to NaN
        valid_draws = [[95.0, 105.0, NaN, 100.0], [110.0, 114.0], [88.0, 92.0, 96.0, Inf]]
        mixed_draws = [Float64[], [102.0], valid_draws[1], [NaN, 99.0, Inf], valid_draws[2], valid_draws[3]]
        d_mixed = InferCell.doubling_variance_decomposition(mixed_draws)
        d_valid = InferCell.doubling_variance_decomposition(valid_draws)
        @test d_mixed.n_total == 6
        @test d_mixed.n_kept == 3
        @test d_mixed.n_dropped == 3
        @test d_mixed.sigma2_int ≈ d_valid.sigma2_int
        @test d_mixed.mc ≈ d_valid.mc
        @test d_mixed.v_theta ≈ d_valid.v_theta
        @test d_mixed.v_total ≈ d_valid.v_total
        @test all(isfinite, (d_mixed.v_theta, d_mixed.sigma2_int, d_mixed.v_total,
                             d_mixed.se_v_theta, d_mixed.se_sigma2_int, d_mixed.se_v_total))

        # n_kept == 2: point estimates finite, jackknife SEs NaN
        d_two = InferCell.doubling_variance_decomposition([valid_draws[1], [100.0], valid_draws[2]])
        @test d_two.n_kept == 2 && d_two.n_dropped == 1
        @test isfinite(d_two.v_theta) && isfinite(d_two.sigma2_int) && isfinite(d_two.v_total)
        @test isnan(d_two.se_v_theta) && isnan(d_two.se_sigma2_int) && isnan(d_two.se_v_total)

        # n_kept < 2 throws ArgumentError
        @test_throws ArgumentError InferCell.doubling_variance_decomposition([Float64[], [100.0], [NaN, 50.0]])
        @test_throws ArgumentError InferCell.doubling_variance_decomposition([valid_draws[1], [100.0]])

        # Negative var_mu - mc => v_theta == 0.0 and flagged == true
        neg_draws = [[90.0, 110.0], [90.2, 110.2], [89.8, 109.8], [90.0, 110.0]]
        d_neg = InferCell.doubling_variance_decomposition(neg_draws)
        @test d_neg.v_theta_raw < 0.0
        @test d_neg.v_theta == 0.0
        @test d_neg.flagged == true
        @test d_neg.v_total ≈ d_neg.sigma2_int
        @test d_neg.mc_share > 1.0

        d_zero_var_mu = InferCell.doubling_variance_decomposition([[90.0, 110.0], [90.0, 110.0]])
        @test d_zero_var_mu.v_theta == 0.0 && d_zero_var_mu.flagged && isnan(d_zero_var_mu.mc_share)

        # Prediction adapter delegates across p.cells[d, :] filtering finite q
        mkrun(q) = InferCell.CellRun(1, q, isfinite(q) ? :none : :not_doubled, "", 0,
                                     NamedTuple[], Dict{Symbol, Float64}(), nothing)
        cells_mat = Matrix{Vector{InferCell.CellRun}}(undef, 4, 2)
        cells_mat[1, 1] = [mkrun(90.0), mkrun(NaN)];     cells_mat[1, 2] = [mkrun(96.0)]
        cells_mat[2, 1] = [mkrun(105.0)];                 cells_mat[2, 2] = [mkrun(NaN)]   # only 1 finite -> dropped
        cells_mat[3, 1] = [mkrun(100.0), mkrun(104.0)];   cells_mat[3, 2] = [mkrun(108.0)]
        cells_mat[4, 1] = [mkrun(110.0), mkrun(114.0)];   cells_mat[4, 2] = [mkrun(118.0)]
        fake_pred = InferCell.Prediction(
            :native, :none, :population_mean, :doubling_time, 10800.0,
            collect(1:4), fill(Pair{Symbol, Float64}[], 4), nothing,
            Symbol[], Vector{Pair{Symbol, Float64}}[], zeros(Int, 1, 2, 4),
            cells_mat, zeros(4, 2), zeros(4, 2), ones(Int, 4, 2),
            nothing, fill(InferCell.CellRun[], 4, 2), fill(NaN, 4, 2), fill(NaN, 4, 2),
            nothing, trues(4, 2), fill((; viable = true), 4, 2),
            zeros(Int, 0, 2, 4), fill(InferCell.CellRun[], 4, 2),
            (; uniform = fill(1 / 8, 4, 2)), (; uniform = (; acceptance = 1.0, ess = 8.0)),
            nothing, (; uniform = (; mean = 0.0)), nothing,
            Dict(:clean => 1), Dict(:clean => 0), (; fork_seed = UInt64(1)),
        )
        d_pred = InferCell.doubling_variance_decomposition(fake_pred)
        d_pred_ref = InferCell.doubling_variance_decomposition([
            [90.0, 96.0], [105.0], [100.0, 104.0, 108.0], [110.0, 114.0, 118.0]
        ])
        @test d_pred.n_total == 4 && d_pred.n_kept == 3 && d_pred.n_dropped == 1
        @test d_pred.v_theta ≈ d_pred_ref.v_theta
        @test d_pred.sigma2_int ≈ d_pred_ref.sigma2_int
        @test d_pred.v_total ≈ d_pred_ref.v_total

        # variance_reduction_factor
        prior_d = (; v_theta = 40.0, sigma2_int = 10.0, v_total = 50.0)
        post_d = (; v_theta = 4.0, sigma2_int = 11.0, v_total = 15.0)
        vrf = InferCell.variance_reduction_factor(prior_d, post_d)
        @test vrf.vrf_theta ≈ 1.0 - 4.0 / 40.0
        @test vrf.vrf_total ≈ 1.0 - 15.0 / 50.0
        @test vrf.ratio_v ≈ 40.0 / 4.0

        vrf_zero_post = InferCell.variance_reduction_factor(prior_d, (; v_theta = 0.0, v_total = 10.0))
        @test vrf_zero_post.vrf_theta == 1.0
        @test vrf_zero_post.ratio_v == Inf

        vrf_zero_prior = InferCell.variance_reduction_factor((; v_theta = 0.0, v_total = 0.0),
                                                             (; v_theta = 0.0, v_total = 5.0))
        @test isnan(vrf_zero_prior.vrf_theta)
        @test isnan(vrf_zero_prior.vrf_total)
        @test isnan(vrf_zero_prior.ratio_v)
    end

    @testset "syn3a_m15_posterior_draws and syn3a_prior_draws" begin
        rng = Xoshiro(1605)
        dir = mktempdir()

        # Synthetic M15-schema .jls files: 2 chains × 10 draws on log scale without `log_` prefix
        param_cols = vcat(Symbol.(InferCell.SYN3A_M15_BLOCK), :log_sigma_b)
        all_cols = vcat(param_cols, [:lp])
        X1 = 0.2 .* randn(rng, 10, 7)
        X1[:, 7] .+= log(0.2)
        X2 = 0.2 .* randn(rng, 10, 7)
        X2[:, 7] .+= log(0.2)
        ch1 = Chains(reshape(hcat(X1, randn(rng, 10)), 10, 8, 1), all_cols, (internals = [:lp],))
        ch2 = Chains(reshape(hcat(X2, randn(rng, 10)), 10, 8, 1), all_cols, (internals = [:lp],))

        p1 = joinpath(dir, "chain_1.jls")
        p2 = joinpath(dir, "chain_2.jls")
        serialize(p1, (; k = 1, seed = 101, chain = ch1))
        serialize(p2, (; k = 2, seed = 102, chain = ch2))

        truth_in = Dict(Symbol(nm) => 1.0 + 0.02 * i for (i, nm) in enumerate(InferCell.SYN3A_M15_BLOCK))
        truth_in[:sigma_b] = 0.2
        pd = InferCell.syn3a_m15_posterior_draws([p1, p2]; truth = truth_in)
        @test pd isa PosteriorDraws
        @test length(pd) == 20
        @test pd.names == Symbol.(InferCell.SYN3A_M15_BLOCK)
        @test pd.values == exp.(vcat(X1[:, 1:6], X2[:, 1:6]))
        @test pd.sigma_b == exp.(vcat(X1[:, 7], X2[:, 7]))
        @test pd.chain == vcat(fill(1, 10), fill(2, 10))
        @test pd.iteration == vcat(1:10, 1:10)
        @test pd.weights === nothing
        @test pd.truth == truth_in
        @test pd.source.kind === :m15_nuts
        @test pd.source.paths == [p1, p2]

        @test InferCell.syn3a_m15_posterior_draws([p1]).truth === nothing

        # Schema mismatch & invalid input rejections
        @test_throws ArgumentError InferCell.syn3a_m15_posterior_draws(String[])

        p_no_chain = joinpath(dir, "no_chain.jls")
        serialize(p_no_chain, (; k = 1, samples = X1))
        @test_throws ArgumentError InferCell.syn3a_m15_posterior_draws([p_no_chain])

        bad_cols = vcat(Symbol.("log_" .* InferCell.SYN3A_M15_BLOCK), :log_sigma_b)
        ch_bad1 = Chains(reshape(X1, 10, 7, 1), bad_cols)
        p_bad1 = joinpath(dir, "bad_cols1.jls")
        serialize(p_bad1, (; k = 1, chain = ch_bad1))
        @test_throws ArgumentError InferCell.syn3a_m15_posterior_draws([p_bad1])

        swapped_cols = vcat(reverse(Symbol.(InferCell.SYN3A_M15_BLOCK)), :log_sigma_b)
        ch_bad2 = Chains(reshape(X1, 10, 7, 1), swapped_cols)
        p_bad2 = joinpath(dir, "bad_cols2.jls")
        serialize(p_bad2, (; k = 1, chain = ch_bad2))
        @test_throws ArgumentError InferCell.syn3a_m15_posterior_draws([p_bad2])

        # syn3a_prior_draws: :block (6D) and :full838 (838D)
        sd_default = log(InferCell.SYN3A_DEFAULT_PRIOR_GSD)
        pd_blk = InferCell.syn3a_prior_draws(Xoshiro(77), 2000; scope = :block)
        pd_blk2 = InferCell.syn3a_prior_draws(Xoshiro(77), 2000; scope = :block)
        @test pd_blk isa PosteriorDraws
        @test pd_blk.values == pd_blk2.values
        @test pd_blk.sigma_b == pd_blk2.sigma_b
        @test length(pd_blk) == 2000
        @test pd_blk.names == Symbol.(InferCell.SYN3A_M15_BLOCK)
        @test size(pd_blk.values) == (2000, 6)
        @test all(>(0.0), pd_blk.values)
        @test pd_blk.sigma_b !== nothing && length(pd_blk.sigma_b) == 2000 && all(>(0.0), pd_blk.sigma_b)
        @test pd_blk.chain == ones(Int, 2000)
        @test pd_blk.iteration == collect(1:2000)
        @test pd_blk.weights === nothing
        @test pd_blk.truth === nothing
        @test pd_blk.source.kind === :prior
        @test pd_blk.source.scope === :block
        @test pd_blk.source.prior_sd ≈ sd_default
        log_blk = log.(vec(pd_blk.values))
        @test abs(mean(log_blk)) < 4.0 * sd_default / sqrt(length(log_blk))
        @test abs(std(log_blk) - sd_default) < 0.02

        pd_full = InferCell.syn3a_prior_draws(Xoshiro(88), 100; scope = :full838)
        @test length(pd_full) == 100
        @test pd_full.names == Symbol.(InferCell.syn3a_param_names())
        @test size(pd_full.values) == (100, 838)
        @test all(>(0.0), pd_full.values)
        @test pd_full.sigma_b !== nothing && length(pd_full.sigma_b) == 100 && all(>(0.0), pd_full.sigma_b)
        @test pd_full.source.kind === :prior
        @test pd_full.source.scope === :full838
        log_full = log.(vec(pd_full.values))
        @test abs(mean(log_full)) < 4.0 * sd_default / sqrt(length(log_full))
        @test abs(std(log_full) - sd_default) < 0.01

        # Invalid arguments
        @test_throws ArgumentError InferCell.syn3a_prior_draws(Xoshiro(1), 0)
        @test_throws ArgumentError InferCell.syn3a_prior_draws(Xoshiro(1), -5)
        @test_throws ArgumentError InferCell.syn3a_prior_draws(Xoshiro(1), 10; scope = :other)
        @test_throws ArgumentError InferCell.syn3a_prior_draws(Xoshiro(1), 10; prior_sd = -0.1)
        @test_throws ArgumentError InferCell.syn3a_prior_draws(Xoshiro(1), 10; prior_sd = NaN)
        @test_throws ArgumentError InferCell.syn3a_prior_draws(Xoshiro(1), 10; prior_sd = Inf)
    end
end

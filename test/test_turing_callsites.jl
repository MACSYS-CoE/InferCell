# KIM-236: a smoke test of every place src/ calls Turing's `sample` or
# `maximum_a_posteriori`, at the smallest sizes that still reach them. Until
# KIM-236 only the parked integration tests reached these calls, and Turing 0.41,
# 0.43 and 0.45 document breaks on their call forms (KIM-235's note, §3):
#   - `_infer_nuts`'s `sample` and the MCMCChains API on its result (`_rename_chain`);
#   - the mixed route's `sample` with a vector `initial_params`, then `replacenames`,
#     `setinfo` and `chain.info`;
#   - `reference_theta`'s `maximum_a_posteriori` with vector bounds and Optim's
#     keywords. Its `catch` turns any failure into a warning and the prior median,
#     so the test asserts that no warning is logged.
# It checks the call forms and the shape of what comes back, not the posteriors.

using Test
using InferCell
using InferCell: AbstractSubModel
using MCMCChains: Chains
using OrdinaryDiffEq: Tsit5, solve
using Random

@testset "KIM-236: Turing's call sites, at smoke size" begin
    @testset "_infer_nuts: sample, then the chain renamed" begin
        Random.seed!(236)
        txl = TranscriptionTranslation()
        prob = build_problem(txl; tspan = (0.0, 20.0))
        data = observe(solve(prob, Tsit5()), 0.0:5.0:20.0, txl; sigma = 0.3)
        ch = infer(txl, data; sampler = NUTS(5, 0.65), n_samples = 5)
        @test ch isa Chains
        @test Symbol.(ch.name_map.parameters) ==
              [:k_tx, :k_tl, :gamma_mRNA, :gamma_protein, :sigma_obs]
        @test size(ch, 1) == 5
        @test all(isfinite, Array(ch[:, :k_tx, :]))
    end

    H = 120.0
    ds = m0_dataset(16085; ncells = 3, horizon = H)
    ms = collect(AbstractSubModel, m0_models())

    @testset "reference_theta: the MAP runs without falling back" begin
        s0 = mixed_setup(ds)
        # Any exception inside the MAP is logged as a warning before the fallback. One
        # iteration is enough to reach the call; convergence is not the point.
        ref = @test_logs min_level = Base.CoreLogging.Warn reference_theta(s0; maxiters = 1)
        @test ref.method in (:map, :prior_median)
        @test length(ref.x) == length(mixed_parameter_names(s0))
        @test all(isfinite, ref.x) && isfinite(ref.logdensity)
    end

    @testset "the mixed route: sample from θ_ref, renamed, with its info" begin
        kw = (n_ref = 8, n_adapt = 1, n_draws = 2, max_depth = 2, map_maxiters = 1)
        # No log assertion here: NUTS may warn about a rejected proposal at this size.
        # The MAP's fallback is checked above.
        ch = infer(ms, ds; route = :mixed, rng = Xoshiro(7), kw...)
        names = [:log_S_JCVISYN3A_0607, :log_S_JCVISYN3A_0779, :log_krnadeg,
                 :log_kcatF_R_ENO, :log_kcatF_R_FBA, :log_sigma_b]
        @test ch isa Chains
        @test Symbol.(ch.name_map.parameters) == names
        # The chain also holds the sampler's own columns (lp, n_steps, …).
        @test size(ch, 1) == kw.n_draws && size(ch, 3) == 1
        @test ch.info.route === :mixed
        @test ch.info.theta_ref.method in (:map, :prior_median)
        @test haskey(ch.info, :delta) && haskey(ch.info, :S)
        @test all(isfinite, Array(ch[:, names, :]))
    end
end

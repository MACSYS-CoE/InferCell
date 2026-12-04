# KIM-236: a smoke test of every place src/ calls Turing's `sample` or
# `maximum_a_posteriori`, at the smallest sizes that still reach them. Until
# KIM-236 only the parked integration tests reached these calls, and Turing 0.41,
# 0.43 and 0.45 document breaks on their call forms (KIM-235's note, §3):
#   - `_infer_nuts`'s `sample` with `chain_type = Chains`, and the MCMCChains API on
#     its result (`_rename_chain`);
#   - the mixed route's `sample` from `InitFromParams((; x))`, then `replacenames`,
#     `setinfo` and `chain.info`;
#   - `reference_theta`'s `maximum_a_posteriori` with NamedTuple bounds `(; x = lb)`
#     and Optim's keywords, and the read of its result, `res.params[@varname(x)]`.
#     Its `catch` turns any failure of the call into a warning and the prior median,
#     so the mixed route's testset asserts that no such warning is logged. Its
#     one-iteration MAP stops short of convergence and so falls back without reading
#     the result; a box-bounded MAP on a two-dimensional model, with the same call
#     form and keywords, reads it instead.
# It checks the call forms and the shape of what comes back, not the posteriors.

using Test
using InferCell
using InferCell: AbstractSubModel
using MCMCChains: Chains
using OrdinaryDiffEq: Tsit5, solve
using SciMLBase: successful_retcode
using Turing: @model, @varname, maximum_a_posteriori, InitFromParams
using Distributions: MvNormal
using LinearAlgebra: I
using Random

@model function _box_map_model()
    x ~ MvNormal([0.3, -0.2], I)
end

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

    @testset "maximum_a_posteriori as reference_theta calls it, its result read" begin
        # reference_theta's call form and keywords (src/mixed_likelihood.jl), on a
        # model whose MAP is the mean, inside the box.
        res = maximum_a_posteriori(_box_map_model();
                                   initial_params = InitFromParams((; x = [0.9, 0.9])),
                                   lb = (; x = [-1.0, -1.0]), ub = (; x = [1.0, 1.0]),
                                   maxiters = 200, reltol = 1e-10, outer_f_reltol = 1e-10,
                                   x_abstol = 1e-6, outer_x_abstol = 1e-6)
        @test successful_retcode(res.optim_result) && isfinite(res.lp)
        x = collect(Float64, res.params[@varname(x)])
        @test length(x) == 2
        @test x ≈ [0.3, -0.2] atol = 1e-4
    end

    @testset "the mixed route: the MAP without fallback, then sample from θ_ref" begin
        ds = m0_dataset(16085; ncells = 3, horizon = 120.0)
        ms = collect(AbstractSubModel, m0_models())
        kw = (n_ref = 8, n_adapt = 1, n_draws = 2, max_depth = 2, map_maxiters = 1)
        # NUTS may warn about a rejected proposal at this size, so only the MAP's
        # fallback warning is asserted absent.
        logs, ch = Test.collect_test_logs(min_level = Base.CoreLogging.Warn) do
            infer(ms, ds; route = :mixed, rng = Xoshiro(7), kw...)
        end
        @test !any(l -> occursin("reference_theta", string(l.message)), logs)
        names = [:log_S_JCVISYN3A_0607, :log_S_JCVISYN3A_0779, :log_krnadeg,
                 :log_kcatF_R_ENO, :log_kcatF_R_FBA, :log_sigma_b]
        @test ch isa Chains
        @test Symbol.(ch.name_map.parameters) == names
        # The chain also holds the sampler's own columns (lp, n_steps, …).
        @test size(ch, 1) == kw.n_draws && size(ch, 3) == 1
        @test ch.info.route === :mixed
        ref = ch.info.theta_ref
        @test ref.method in (:map, :prior_median)
        @test length(ref.x) == length(names) && all(isfinite, ref.x) &&
              isfinite(ref.logdensity)
        @test haskey(ch.info, :delta) && haskey(ch.info, :S)
        @test all(isfinite, Array(ch[:, names, :]))
    end
end

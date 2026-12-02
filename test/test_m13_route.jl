# KIM-243: route R1 on the M13 model (Linear Spec D14; KIM-195's route table, rows
# 1a, 3 and 5). The DnaA × site reactions closed conservation-aware (CA) or as the
# product of means (PM), charging by product of means with its pending debits read
# as zero, and the transcript factor on each piece's mean gene dosage. The checks are
# the issue's, as reworded on 2026-12-02 (Decision log, "KIM-243: the checks
# reworded to fit the M13 model as merged").
#
# The 10⁴-cell SSA check of item 1 is dev/scripts/m13_route/walk_ssa.jl, with its
# job id on the issue. AV3 on M13 runs here only with INFERCELL_SLOW_TESTS=true.

using Test
using InferCell
using InferCell: _mixed_solve, _route_rebuild!, _tx_factor, AbstractSubModel
using ForwardDiff
using OrdinaryDiffEq: Tsit5, solve
using StaticArrays: SA, setindex

include(joinpath(@__DIR__, "..", "dev", "scripts", "m13_route", "walk_chain.jl"))

# The walk with DnaA production off, or with the fork steps off so that no gene is
# copied: the positional constructor, which the keyword one's positivity check would
# refuse.
m13_walk_no_production(w = DnaAOriginWalk()) =
    DnaAOriginWalk(w.sites, 0.0, w.k_u, w.k_f1, w.k_f2, w.params)
m13_walk_no_forks(w = DnaAOriginWalk()) =
    DnaAOriginWalk(w.sites, w.k_D, w.k_u, 0.0, 0.0, w.params)
m13_with_walk(w; kw...) = AbstractSubModel[m isa DnaAOriginWalk ? w : m for m in m13_models(; kw...)]

@testset "M13 route R1 (KIM-243)" begin
    w = m13_walk_no_production()
    n = w.sites
    sites = [m13_origin_state(i) for i in 0:(n - 1)]
    ca = MeanField(AbstractSubModel[w]; edges = :none, roles = mean_field_roles(w; closure = :ca))
    pm = MeanField(AbstractSubModel[w]; edges = :none, roles = mean_field_roles(w; closure = :pm))

    @testset "the site-binding role: which reactions, which closure" begin
        # Without the role, binding is refused, as before.
        @test_throws ArgumentError MeanField(AbstractSubModel[w]; edges = :none)
        # The 25 bindings and the initiation take the role under CA; none under PM.
        @test count(k -> k.closure isa InferCell._SiteCA, ca.kernel) == n
        @test all(k -> k.closure === nothing, pm.kernel)
        # A role naming a state the group does not own is refused.
        @test_throws ArgumentError MeanField(AbstractSubModel[w]; edges = :none,
                                             roles = [SiteBinding(:nope, sites)])
        # A total the reactions do not conserve is refused: without the forks and the
        # second gene, initiation removes n DnaA from it.
        @test_throws ArgumentError MeanField(AbstractSubModel[w]; edges = :none,
                                             roles = [SiteBinding(M13_DNAA, sites)])
        # CA's propensity at a mean state, against the issue's formula: binding from
        # site i at k_b · (E[D_tot] − i) · E[oriC_i], E[D_tot] = E[D] + Σⱼ j·E[oriC_j] +
        # n·(E[F₁] + E[F₂] + E[G_0607] − 1); PM's at k_b · E[D] · E[oriC_i].
        names = states(ca)
        u = SA[(0.37 .+ 0.011 .* (1:length(names)))...]
        u = setindex(u, 120.0, findfirst(==(M13_DNAA), names))
        p = SA[M13_WALK.k_b]
        at(s) = u[findfirst(==(s), names)]
        Dtot = at(M13_DNAA) + sum(i * at(sites[i + 1]) for i in 0:(n - 1)) +
               n * (at(:fork_1) + at(:fork_2) + at(gene_state(:JCVISYN3A_0607)) - 1)
        @test site_binding_total(only(mean_field_roles(w)), names, u) ≈ Dtot rtol = 1e-14
        dca, dpm = InferCell.dynamics(u, p, 0.0, ca), InferCell.dynamics(u, p, 0.0, pm)
        iD = findfirst(==(M13_DNAA), names)
        # dD/dt = Σ unbinding − Σ binding (no production).
        unb = sum(w.k_u * at(sites[i + 1]) for i in 1:(n - 1))
        @test dca[iD] ≈ unb - sum(M13_WALK.k_b * (Dtot - i) * at(sites[i + 1]) for i in 0:(n - 1)) rtol = 1e-12
        @test dpm[iD] ≈ unb - sum(M13_WALK.k_b * at(M13_DNAA) * at(sites[i + 1]) for i in 0:(n - 1)) rtol = 1e-12
        # The notes name the closure.
        notes = reduction_notes(ca)
        @test any(x -> occursin("conservation-aware", string(last(x))), notes)
        @test any(x -> occursin("product of means", string(last(x))), reduction_notes(pm))
        # Only a group with no closure calls its means exact without qualification.
        firstorder(ms) = any(x -> occursin("first order, so", string(last(x))), ms)
        @test !firstorder(notes) && !firstorder(reduction_notes(pm))
        @test firstorder(reduction_notes(gene_expression_mean_field(; edges = :none)))
    end

    @testset "item 1(a): with production off, CA is the exact chain's means" begin
        saves = 60.0:60.0:600.0
        ex = walk_exact(w, M13_WALK.D0, saves; k_b = M13_WALK.k_b)
        names = states(ca)
        ix(s) = findfirst(==(s), names)
        gap = Dict{Symbol, Float64}()
        for (label, mf) in (("CA", ca), ("PM", pm))
            prob = build_problem(AbstractSubModel[mf]; tspan = (0.0, 600.0))
            sol = solve(prob, Tsit5(); saveat = saves, abstol = 1e-13, reltol = 1e-12)
            worst = 0.0
            for (e, u) in zip(ex, sol.u)
                worst = max(worst, abs(u[ix(M13_DNAA)] - e.D) / M13_WALK.D0,
                            maximum(abs.(u[[ix(s) for s in sites]] .- e.sites)),
                            abs(u[ix(:fork_1)] - e.F1), abs(u[ix(:fork_2)] - e.F2),
                            abs(u[ix(gene_state(:JCVISYN3A_0779))] - e.G0779),
                            abs(u[ix(gene_state(:JCVISYN3A_0607))] - e.G0607))
            end
            gap[Symbol(label)] = worst
        end
        @info "item 1(a): largest gap to the exact chain (D relative to D₀, the rest absolute)" gap
        @test gap[:CA] <= 1e-8
        # PM drops the covariance of D and the site, so it is not exact.
        @test gap[:PM] > 1e-4
    end

    # One short M13 record: the shape the setups below need. Its truth is not used.
    ds = m13_dataset(24_300_001; ncells = 2, horizon = 180.0)
    s_ca = mixed_setup(ds; models = m13_models(), targets = M13_TARGETS)
    s_pm = mixed_setup(ds; models = m13_models(), targets = M13_TARGETS, closure = :pm)
    x0 = mixed_prior_median(s_ca)
    θ0 = exp.(x0[1:length(s_ca.names)])

    @testset "item 2: charging's flux in the route is M0's at the same pools, at every t" begin
        rt = s_ca.route
        groups = [m for m in rt.models if m isa MeanField]
        @test module_id.(groups) == [:MeanField, :MeanField_live]
        @test only(groups[2].members) isa TrnaChargingJump
        @test any(m -> m isa DnaAOriginWalk, groups[1].members)
        # Charging's pools are read live, so only transcription's rebuild switches.
        @test rt.rebuild_times == [59.0, 119.0, 179.0]
        nm = rt.state_names
        ix(s) = findfirst(==(s), nm)
        p = mean_field_parameters(rt, InferCell._mixed_writes(s_ca, θ0))
        _route_rebuild!(p, rt.prob.u0, 0.0, rt)
        k = p[findfirst(==(:k_chg), rt.param_names)]
        m0 = TrnaCharging(; k_chg = k * CHARGING_COUNT_FACTOR)
        # At states the rebuild never read, between switches, with the counters far
        # from zero: the route reads them as paid, not pending.
        for (t, a, b, c) in ((5.3, 0.7, 1.3, 5e3), (37.9, 1.4, 0.6, 2e4))
            u = copy(rt.prob.u0)
            u[ix(:M_trna_c)] *= a
            u[ix(:M_atp_c)] *= b
            u[ix(:tRNA_chg)] = c
            u[ix(:ATP_chg)] = 1.5c
            du = similar(u)
            rt.prob.f.f(du, u, p, t)
            flux = charging_flux(SA[u[ix(:M_trna_c)], u[ix(:M_trna_chg_c)]], Float64[], t, m0,
                                 SA[u[ix(:M_atp_c)]])
            @test du[ix(:tRNA_chg)] ≈ CHARGING_COUNT_FACTOR * flux rtol = 1e-12
            @test du[ix(:ATP_chg)] == du[ix(:tRNA_chg)]
        end
    end

    # Decision log 2026-12-02, "R1 reads the charging pools live": at a 1 s rebuild
    # with no pending debits, a 600 s M13 solve overdrew M_trna_c within its first
    # second from k_chg ≈ 1.8× nominal (job 22151137). Read live, it runs clean.
    @testset "charging read live: no overdraw at 2× and 4× k_chg" begin
        rt = build_mean_field_problem(m13_models(); tspan = (0.0, 600.0), complete = true)
        k0 = rt.prob.p[findfirst(==(:k_chg), rt.param_names)]
        for f in (2.0, 4.0)
            sol = solve_mean_field(rt; p = mean_field_parameters(rt, [:k_chg => f * k0]),
                                   saveat = 0.0:60.0:600.0)
            @test InferCell.successful_retcode(sol)
            @test sol.t[end] == 600.0
            @test all(u -> u[findfirst(==(:M_trna_c), rt.state_names)] > 0, sol.u)
        end
    end

    @testset "item 3: with copy number held at 1, the factor is M0's" begin
        s1 = mixed_setup(ds; models = m13_with_walk(m13_walk_no_forks()), targets = M13_TARGETS)
        r = _mixed_solve(s1, θ0)
        @test r !== nothing
        k = route_transcription_rates(s1, r.sol, r.p)
        μ = θ0[findfirst(==(:krnadeg), s1.names)] ./ s1.lengths
        d = route_dosage(s1, r.sol)
        @test size(d[1]) == size(d[2]) == (2, 3)
        @test all(x -> abs(x - 1) <= 1e-12, d[1]) && all(x -> abs(x - 1) <= 1e-12, d[2])
        m0 = transcript_loglik(s1.factors, k, μ)
        σ = exp(x0[end])
        @test _tx_factor(s1, k, θ0, σ, d) ≈ m0 rtol = 1e-12
        # The two-piece form is the one-matrix form, bitwise, at k's own pieces.
        @test transcript_loglik(s1.factors, k[:, 1:(end - 1)], k[:, 2:end], μ) == m0
        @test transcript_loglik(s1.factors[1], k[:, 1:(end - 1)], k[:, 2:end], μ) ==
              transcript_loglik(s1.factors[1], k, μ)
        # And it is what the mixed likelihood scores.
        tx1 = mixed_setup(ds; models = m13_with_walk(m13_walk_no_forks()),
                          targets = M13_TARGETS, streams = (:tx,))
        @test mixed_loglik(tx1, x0) ≈ m0 rtol = 1e-12
    end

    @testset "item 4: mixed_setup on M13, both arms" begin
        for s in (s_ca, s_pm)
            @test mixed_parameter_names(s) == vcat([Symbol(:log_, t) for t in M13_TARGETS],
                                                   :log_sigma_b)
            @test s.saves == [60.0, 120.0, 180.0] && s.switches == [0.0, 59.0, 119.0, 179.0]
            # kmax doubles under copy number: one origin at most doubles a gene.
            @test all(f -> f.kmax ≈ 2 .* InferCell.TURNOVER_CEILING ./ (s.lengths .- 1), s.factors)
            @test InferCell._dosage_rows(s) !== nothing
            @test isfinite(mixed_logdensity(s, x0))
        end
        # The arms differ only in the site closure.
        @test mixed_logdensity(s_ca, x0) != mixed_logdensity(s_pm, x0)
        r = _mixed_solve(s_ca, θ0)
        d = route_dosage(s_ca, r.sol)
        @test all(x -> 1 <= x <= 2, d[1]) && all(x -> 1 <= x <= 2, d[2])
        # The plug-in reads no copy number, so it refuses this setup.
        @test_throws ArgumentError plugin_loglik(s_ca, [r.sol.u[1]], x0)
        # M0 keeps one group, its switches and its kmax.
        d0 = m0_dataset(16_200_001; ncells = 1, horizon = 120.0)
        s0 = mixed_setup(d0)
        @test [module_id(m) for m in s0.route.models if m isa MeanField] == [:MeanField]
        @test s0.switches == [0.0, 59.0, 119.0] && s0.route.rebuild_times == [59.0, 119.0]
        @test InferCell._dosage_rows(s0) === nothing
        @test all(f -> f.kmax ≈ InferCell.TURNOVER_CEILING ./ (s0.lengths .- 1), s0.factors)
    end

    if get(ENV, "INFERCELL_SLOW_TESTS", "false") == "true"
        # AV3 on M13: ForwardDiff's gradient against central differences, at tight
        # tolerances, at two x, under each arm. A faster walk (k_u quartered) starts
        # the fork inside the 180 s horizon, so the dosage moves.
        @testset "item 4(a): AV3 on M13, both arms" begin
            fast = (; k_u = M13_WALK.k_u / 4)
            for closure in (:ca, :pm)
                t = mixed_setup(ds; models = m13_models(; walk = fast), targets = M13_TARGETS,
                                closure, abstol = 1e-14, reltol = 1e-12)
                xs = [mixed_prior_median(t), mixed_prior_median(t) .+ 0.1 .* mixed_prior_sd(t) .*
                                             [1, -1, 1, -1, 1, -1, 1, -1]]
                for x in xs
                    ℓ(z) = mixed_logdensity(t, z)
                    r = _mixed_solve(t, exp.(x[1:length(t.names)]))
                    dose = route_dosage(t, r.sol)
                    @test maximum(dose[2]) > 1.05     # a gene is copied inside the horizon
                    g = ForwardDiff.gradient(ℓ, x)
                    @test all(isfinite, g) && all(!iszero, g)
                    for j in eachindex(x)
                        e = zeros(length(x))
                        e[j] = 1e-4
                        @test g[j] ≈ (ℓ(x + e) - ℓ(x - e)) / 2e-4 rtol = 1e-6
                    end
                end
            end
        end
    else
        @info "test_m13_route.jl: AV3 on M13 skipped; set INFERCELL_SLOW_TESTS=true"
    end
end

using Test
using InferCell
using InferCell: syn3a_model, syn3a_genes, syn3a_engine, syn3a_initial_counts, syn3a_cell,
                 build_syn3a_mean_field, syn3a_forward_store,
                 syn3a_mixed_setup, syn3a_with_reference, syn3a_with_streams,
                 syn3a_mixed_parameter_names, syn3a_mixed_prior_sd, syn3a_mixed_box,
                 syn3a_mixed_theta, syn3a_mixed_logdensity, syn3a_mixed_log_prior,
                 _syn3a_mean_field_log_bulk, _syn3a_bulk_loglik,
                 syn3a_mixed_logdensity_and_gradient, syn3a_reference_ensemble,
                 syn3a_delta_S_R, syn3a_map_optimize, syn3a_laplace_hessian,
                 syn3a_sample_nuts, SYN3A_M15_PANEL, SYN3A_MINUTE_S,
                 _syn3a_logfact_table, _syn3a_phi1, _syn3a_phi1_deriv,
                 _syn3a_bd_logp, _syn3a_bp_logp,
                 _syn3a_marg_pairs_val, _syn3a_marg_pairs_val_grad,
                 _syn3a_tx_eval_marginal,
                 syn3a_procid_y0_weights, syn3a_thin_transcripts,
                 syn3a_ladder_rung_config, syn3a_degradation_setup,
                 syn3a_laplace_draws, wasserstein_1d, gaussian_kl,
                 syn3a_compare_posteriors,
                 SYN3A_M10_SPARSE_MINUTES, SYN3A_M10_PCAP, SYN3A_M10_SUBSET_PANEL,
                 TranscriptChain, transition_matrix, PosteriorDraws
using Distributions: Binomial, Chisq, Poisson, cdf, logpdf
using ForwardDiff
using LinearAlgebra
using Random
using Statistics: cov, mean, std, var, quantile

function _m10_logdensity_from_fwd(s, fwd, x::AbstractVector{Float64})
    ll = 0.0
    if :bulk in s.streams
        m_vec = _syn3a_mean_field_log_bulk(s, fwd.saves)
        ll += _syn3a_bulk_loglik(s, m_vec, exp(x[end]))
    end
    if :tx in s.streams
        tx = s.tx_mode === :marginal ? _syn3a_tx_eval_marginal(s, fwd; grad = false) :
                                       InferCell._syn3a_tx_eval(s, fwd; grad = false)
        ll += tx.value
    end
    return syn3a_mixed_log_prior(s, x) + ll
end

function _m10_ssa_segments(rng::AbstractRNG, a::Int, bs::AbstractVector{Float64},
                           μs::AbstractVector{Float64}, τ::Float64)
    c = a
    for s in eachindex(bs)
        b = bs[s]
        μ = μs[s]
        t = 0.0
        while true
            total = b + μ * c
            total <= 0.0 && break
            tnext = t + randexp(rng) / total
            tnext >= τ && break
            c += rand(rng) * total < b ? 1 : -1
            t = tnext
        end
    end
    return c
end

function _m10_sample_discrete(rng::AbstractRNG, weights::Vector{Tuple{Int, Float64}})
    u = rand(rng)
    acc = 0.0
    for (a, w) in weights
        acc += w
        u <= acc && return a
    end
    return last(weights)[1]
end

function _m10_chisq_p(observed::Vector{Int}, p::Vector{Float64})
    n = sum(observed)
    obs, ex = Int[], Float64[]
    o, e = 0, 0.0
    for j in eachindex(p)
        o += observed[j]
        e += n * p[j]
        if e >= 5.0
            push!(obs, o)
            push!(ex, e)
            o, e = 0, 0.0
        end
    end
    if !isempty(ex)
        obs[end] += o
        ex[end] += e
    end
    length(obs) >= 2 || return 1.0
    return 1.0 - cdf(Chisq(length(obs) - 1), sum((obs .- ex) .^ 2 ./ ex))
end

function _m10_multi_seg_marg_loglik(bs::AbstractVector{Float64}, μs::AbstractVector{Float64},
                                    obs_minutes::AbstractVector{Int},
                                    y_obs::AbstractVector{Vector{Tuple{Int, Int}}},
                                    y0_w::Vector{Tuple{Int, Float64}},
                                    p_cap::Float64, logfact::Vector{Float64})
    τ = SYN3A_MINUTE_S
    Q = 1.0
    Λ = 0.0
    ll = 0.0
    obs_set = Set(obs_minutes)
    max_m = isempty(obs_minutes) ? 0 : maximum(obs_minutes)
    for s in 1:max_m
        z = μs[s] * τ
        q = exp(-z)
        λ = bs[s] * τ * _syn3a_phi1(z)
        Q = q * Q
        Λ = q * Λ + λ
        if s in obs_set
            ll += _syn3a_marg_pairs_val(y_obs[s], y0_w, Q, Λ, p_cap, logfact)
        end
    end
    return ll
end

function _m10_multi_seg_marg_grad(bs::AbstractVector{Float64}, μs::AbstractVector{Float64},
                                  obs_minutes::AbstractVector{Int},
                                  y_obs::AbstractVector{Vector{Tuple{Int, Int}}},
                                  y0_w::Vector{Tuple{Int, Float64}},
                                  p_cap::Float64, logfact::Vector{Float64})
    τ = SYN3A_MINUTE_S
    max_m = isempty(obs_minutes) ? 0 : maximum(obs_minutes)
    M = length(bs)
    db = zeros(Float64, M)
    dμ = zeros(Float64, M)
    max_m == 0 && return (val = 0.0, db = db, dμ = dμ)

    obs_set = Set(obs_minutes)
    zs = Vector{Float64}(undef, max_m)
    qs = Vector{Float64}(undef, max_m)
    φ1s = Vector{Float64}(undef, max_m)
    Qprev = Vector{Float64}(undef, max_m)
    Λprev = Vector{Float64}(undef, max_m)
    dQs = zeros(Float64, max_m)
    dΛs = zeros(Float64, max_m)

    Q_prev = 1.0
    Λ_prev = 0.0
    val = 0.0
    for s in 1:max_m
        z = μs[s] * τ
        q = exp(-z)
        φ1 = _syn3a_phi1(z)
        λ = bs[s] * τ * φ1
        Q = q * Q_prev
        Λ = q * Λ_prev + λ
        zs[s] = z
        qs[s] = q
        φ1s[s] = φ1
        Qprev[s] = Q_prev
        Λprev[s] = Λ_prev
        if s in obs_set
            v, gQ, gΛ = _syn3a_marg_pairs_val_grad(y_obs[s], y0_w, Q, Λ, p_cap, logfact)
            val += v
            dQs[s] = gQ
            dΛs[s] = gΛ
        end
        Q_prev = Q
        Λ_prev = Λ
    end

    Q_bar = 0.0
    Λ_bar = 0.0
    for s in max_m:-1:1
        if s in obs_set
            Q_bar += dQs[s]
            Λ_bar += dΛs[s]
        end
        q = qs[s]
        q_bar = Q_bar * Qprev[s] + Λ_bar * Λprev[s]
        λ_bar = Λ_bar
        db[s] = λ_bar * τ * φ1s[s]
        dμ[s] = q_bar * (-τ * q) + λ_bar * (bs[s] * τ * τ * _syn3a_phi1_deriv(zs[s]))
        Q_bar *= q
        Λ_bar *= q
    end
    return (val = val, db = db, dμ = dμ)
end

@testset "M10 degradation ladder and marginal snapshot factor (KIM-97)" begin
    @testset "Exact Binomial-Poisson boundary cases vs _syn3a_bd_logp and Dual safety" begin
        logfact = _syn3a_logfact_table(64)
        τ = SYN3A_MINUTE_S

        # General & boundary cases against _syn3a_bd_logp (where μ > 0 so q ∈ (0, 1))
        for (a, y) in ((0, 0), (0, 4), (3, 0), (3, 3), (3, 7), (7, 2), (10, 10))
            for (b, μ) in ((0.0, 2e-3), (0.0, 1.5e-2), (1e-4, 1e-3), (0.04, 3e-3), (0.20, 1.2e-2), (0.05, 1e-7))
                q = exp(-μ * τ)
                λ = b * τ * _syn3a_phi1(μ * τ)
                lp_bp = _syn3a_bp_logp(a, y, q, λ, logfact)
                lp_bd = _syn3a_bd_logp(a, y, b, μ, τ, logfact)
                if isfinite(lp_bd)
                    @test abs(lp_bp - lp_bd) <= 1e-12 * max(1.0, abs(lp_bd))
                else
                    @test lp_bp == -Inf
                end
            end
        end

        # Exact q = 0 (Poisson(λ)) and q = 1 (a + Poisson(λ)) and λ = 0 (Binomial(a, q))
        for a in (0, 3, 6), y in (0, 2, 3, 6, 9)
            # q = 0, λ > 0
            @test isapprox(_syn3a_bp_logp(a, y, 0.0, 1.8, logfact),
                           logpdf(Poisson(1.8), y); atol = 1e-12)
            # q = 1, λ > 0
            if y < a
                @test _syn3a_bp_logp(a, y, 1.0, 1.8, logfact) == -Inf
            else
                @test isapprox(_syn3a_bp_logp(a, y, 1.0, 1.8, logfact),
                               logpdf(Poisson(1.8), y - a); atol = 1e-12)
            end
            # λ = 0, q ∈ (0, 1)
            if y > a
                @test _syn3a_bp_logp(a, y, 0.4, 0.0, logfact) == -Inf
            else
                @test isapprox(_syn3a_bp_logp(a, y, 0.4, 0.0, logfact),
                               logpdf(Binomial(a, 0.4), y); atol = 1e-12)
            end
            # λ = 0, q = 0
            @test _syn3a_bp_logp(a, y, 0.0, 0.0, logfact) == (y == 0 ? 0.0 : -Inf)
            # λ = 0, q = 1
            @test _syn3a_bp_logp(a, y, 1.0, 0.0, logfact) == (y == a ? 0.0 : -Inf)
        end

        # Invalid arguments return -Inf without throwing or NaNs
        @test _syn3a_bp_logp(-1, 0, 0.5, 1.0, logfact) == -Inf
        @test _syn3a_bp_logp(0, -1, 0.5, 1.0, logfact) == -Inf
        @test _syn3a_bp_logp(2, 1, -0.1, 1.0, logfact) == -Inf
        @test _syn3a_bp_logp(2, 1, 1.1, 1.0, logfact) == -Inf
        @test _syn3a_bp_logp(2, 1, 0.5, -0.1, logfact) == -Inf

        # ForwardDiff.Dual safety (no NaNs across all boundary and interior branches)
        D = ForwardDiff.Dual{Nothing, Float64, 2}
        for (a, y) in ((0, 0), (0, 3), (3, 0), (3, 3), (3, 6)),
            (q0, λ0) in ((0.0, 0.0), (1.0, 0.0), (0.5, 0.0),
                         (0.0, 1.4), (1.0, 1.4), (0.45, 1.4))
            qd = D(q0, ForwardDiff.Partials((1.0, 0.0)))
            λd = D(λ0, ForwardDiff.Partials((0.0, 1.0)))
            lp = _syn3a_bp_logp(a, y, qd, λd, logfact)
            @test !isnan(ForwardDiff.value(lp))
            @test !any(isnan, ForwardDiff.partials(lp))
        end

        # Mixture log-sum-exp when all mixture terms are -Inf (y > max_a at λ = 0)
        v_inf, dq_inf, dλ_inf = _syn3a_marg_pairs_val_grad(
            [(5, 2)], [(0, 0.4), (2, 0.6)], 0.5, 0.0, 1.0, logfact)
        @test v_inf == -Inf && dq_inf == 0.0 && dλ_inf == 0.0
        @test _syn3a_marg_pairs_val([(5, 2)], [(0, 0.4), (2, 0.6)], 0.5, 0.0, 1.0, logfact) == -Inf

        # Subnormal / 0 * Inf NaN edge-case regression tests
        @test isfinite(_syn3a_bp_logp(9, 15, 0.0, 1e-320, logfact))
        @test isfinite(_syn3a_bp_logp(0, 0, 0.4, 1e-320, logfact))
        @test isfinite(_syn3a_bp_logp(5, 5, 1e-320, 0.0, logfact))
        for (Q0, L0, pc, yc, y0w) in (
            (1e-320, 2.0, 0.15, [(1, 1), (3, 1)], [(0, 0.5), (5, 0.5)]),
            (0.0, 1e-200, 1.0, [(1, 1)], [(0, 0.5), (5, 0.5)]),
            (1e-200, 0.0, 1.0, [(5, 1)], [(0, 0.5), (5, 0.5)]),
        )
            v, gQ, gL = _syn3a_marg_pairs_val_grad(yc, y0w, Q0, L0, pc, logfact)
            @test isfinite(v) && !isnan(gQ) && !isnan(gL)
        end
    end

    @testset "Multi-segment marginal (Q_m, Λ_m) matches dense matrix product" begin
        logfact = _syn3a_logfact_table(80)
        τ = SYN3A_MINUTE_S
        bs = [0.02, 0.08, 0.005, 0.05]
        μs_const = fill(0.01, 4)
        μs_var = [0.012, 0.008, 0.015, 0.01]
        cap = 65

        for (lbl, μs) in ((:const_mu, μs_const), (:varying_mu, μs_var))
            P_prod = Matrix{Float64}(I, cap + 1, cap + 1)
            Q_m, Λ_m = 1.0, 0.0
            for s in 1:4
                P_s = transition_matrix(TranscriptChain(bs[s], μs[s], cap), τ)
                P_prod = P_prod * P_s
                z = μs[s] * τ
                q = exp(-z)
                λ = bs[s] * τ * _syn3a_phi1(z)
                Q_m = q * Q_m
                Λ_m = q * Λ_m + λ
            end
            for y0 in (0, 2, 5, 10)
                e_y0 = zeros(Float64, cap + 1)
                e_y0[y0 + 1] = 1.0
                p_mat = vec(e_y0' * P_prod)
                max_err = 0.0
                for y in 0:30
                    p_bp = exp(_syn3a_bp_logp(y0, y, Q_m, Λ_m, logfact))
                    max_err = max(max_err, abs(p_bp - p_mat[y + 1]))
                    if p_mat[y + 1] > 1e-12
                        @test abs(_syn3a_bp_logp(y0, y, Q_m, Λ_m, logfact) - log(p_mat[y + 1])) <= 1e-12
                    end
                end
                @test max_err <= 1e-12
            end
        end
    end

    @testset "Capture thinning closure: p_cap=1.0 bitwise & p_cap=0.2 vs 100k Gillespie SSA" begin
        logfact = _syn3a_logfact_table(80)
        τ = SYN3A_MINUTE_S
        y0_w = [(0, 0.30), (2, 0.50), (5, 0.20)]
        y_counts = [(0, 3), (1, 5), (2, 4), (4, 2)]
        Q_4, Λ_4 = 1.0, 0.0
        bs = [0.02, 0.08, 0.01, 0.05]
        μs = [0.012, 0.008, 0.014, 0.01]
        for s in 1:4
            z = μs[s] * τ
            q = exp(-z)
            λ = bs[s] * τ * _syn3a_phi1(z)
            Q_4 = q * Q_4
            Λ_4 = q * Λ_4 + λ
        end

        # Bitwise equality at p_cap = 1.0 vs explicit unthinned (p_cap = 1.0)
        v_1 = _syn3a_marg_pairs_val(y_counts, y0_w, Q_4, Λ_4, 1.0, logfact)
        vg_1 = _syn3a_marg_pairs_val_grad(y_counts, y0_w, Q_4, Λ_4, 1.0, logfact)
        @test vg_1[1] == v_1
        @test _syn3a_marg_pairs_val([(3, 1)], [(2, 1.0)], Q_4, Λ_4, 1.0, logfact) ==
              _syn3a_bp_logp(2, 3, Q_4, Λ_4, logfact)

        tr_ex = reshape([0, 1, 3, 5, 2, 4], 2, 3, 1)
        tr_thin1 = syn3a_thin_transcripts(Xoshiro(10), tr_ex, 1.0)
        @test tr_thin1 == tr_ex
        @test tr_thin1 !== tr_ex

        # 100,000 thinned (p_cap = 0.2) multi-segment Gillespie trajectories with mixture y0_w
        p_cap = 0.2
        y_grid = 0:30
        p_exact = [exp(_syn3a_marg_pairs_val([(y, 1)], y0_w, Q_4, Λ_4, p_cap, logfact)) for y in y_grid]
        @test sum(p_exact) ≈ 1.0 atol = 1e-12

        rng = Xoshiro(10_9701)
        n_traj = 100_000
        obs_counts = zeros(Int, length(y_grid))
        b_thin = Binomial(1, p_cap)
        for _ in 1:n_traj
            a = _m10_sample_discrete(rng, y0_w)
            y_full = _m10_ssa_segments(rng, a, bs, μs, τ)
            y_obs = y_full == 0 ? 0 : rand(rng, Binomial(y_full, p_cap))
            @assert y_obs <= last(y_grid)
            obs_counts[y_obs + 1] += 1
        end
        pval = _m10_chisq_p(obs_counts, p_exact)
        @test pval > 0.001
    end

    @testset "Exact (dQ, dΛ) and reverse segment pullback (db, dμ) vs central FD" begin
        logfact = _syn3a_logfact_table(80)
        y0_w = [(0, 0.25), (1, 0.45), (4, 0.30)]
        y_counts = [(0, 4), (1, 7), (2, 3), (5, 2)]

        # 1. Exact (dQ, dΛ) against central FD (p_cap = 1.0 and p_cap = 0.2)
        h_q = 1e-7
        for p_cap in (1.0, 0.2)
            Q0, Λ0 = 0.55, 2.3
            v, dQ, dΛ = _syn3a_marg_pairs_val_grad(y_counts, y0_w, Q0, Λ0, p_cap, logfact)
            @test v == _syn3a_marg_pairs_val(y_counts, y0_w, Q0, Λ0, p_cap, logfact)
            dQ_fd = (_syn3a_marg_pairs_val(y_counts, y0_w, Q0 + h_q, Λ0, p_cap, logfact) -
                     _syn3a_marg_pairs_val(y_counts, y0_w, Q0 - h_q, Λ0, p_cap, logfact)) / (2h_q)
            dΛ_fd = (_syn3a_marg_pairs_val(y_counts, y0_w, Q0, Λ0 + h_q, p_cap, logfact) -
                     _syn3a_marg_pairs_val(y_counts, y0_w, Q0, Λ0 - h_q, p_cap, logfact)) / (2h_q)
            @test abs(dQ - dQ_fd) <= 1e-7 * max(abs(dQ_fd), 1.0)
            @test abs(dΛ - dΛ_fd) <= 1e-7 * max(abs(dΛ_fd), 1.0)
        end

        # 2. Multi-segment reverse pullback across sparse obs_minutes = [2, 4]
        bs = [0.025, 0.06, 0.015, 0.045]
        μs = [0.011, 0.009, 0.013, 0.010]
        obs_mins = [2, 4]
        y_obs = [
            Tuple{Int, Int}[],
            [(0, 5), (1, 6), (3, 2)],
            Tuple{Int, Int}[],
            [(0, 3), (1, 4), (2, 4), (4, 1)],
        ]
        res = _m10_multi_seg_marg_grad(bs, μs, obs_mins, y_obs, y0_w, 0.15, logfact)
        @test res.val ≈ _m10_multi_seg_marg_loglik(bs, μs, obs_mins, y_obs, y0_w, 0.15, logfact)
        # Segment 1 & 3 are unobserved directly yet must receive non-zero pullback from segments 2 & 4
        @test all(!=(0.0), res.db)
        @test all(!=(0.0), res.dμ)
        for s in 1:4
            hb = 1e-7 * bs[s]
            bp = copy(bs); bp[s] += hb
            bm = copy(bs); bm[s] -= hb
            db_fd = (_m10_multi_seg_marg_loglik(bp, μs, obs_mins, y_obs, y0_w, 0.15, logfact) -
                     _m10_multi_seg_marg_loglik(bm, μs, obs_mins, y_obs, y0_w, 0.15, logfact)) / (2hb)
            @test abs(res.db[s] - db_fd) <= 1e-7 * max(abs(db_fd), 1.0)

            hμ = 1e-7 * μs[s]
            μp = copy(μs); μp[s] += hμ
            μm = copy(μs); μm[s] -= hμ
            dμ_fd = (_m10_multi_seg_marg_loglik(bs, μp, obs_mins, y_obs, y0_w, 0.15, logfact) -
                     _m10_multi_seg_marg_loglik(bs, μm, obs_mins, y_obs, y0_w, 0.15, logfact)) / (2hμ)
            @test abs(res.dμ[s] - dμ_fd) <= 1e-7 * max(abs(dμ_fd), 1.0)
        end

        # Verify _syn3a_phi1_deriv around Taylor threshold 1e-4 against FD
        for z in (1e-6, 5e-5, 1.5e-4, 0.5)
            hz = max(1e-8, 1e-6 * z)
            dp_fd = (_syn3a_phi1(z + hz) - _syn3a_phi1(z - hz)) / (2hz)
            @test abs(_syn3a_phi1_deriv(z) - dp_fd) <= 1e-7
        end
    end

    @testset "Full-cell Rung 1-5 consistency, segment-adjoint gradients, and M10 helpers" begin
        m = syn3a_model()
        mf = build_syn3a_mean_field(m; dntp_throttle_K = InferCell.SYN3A_DNTP_THROTTLE_K)
        design = Syn3ADesign(ncells = 3, horizon = 120.0, panel = SYN3A_M15_PANEL, sigma_b = 0.2)
        ds = simulate(m, Dict("FBA.kcatF" => 1.1, "CHOLt.Const1" => 0.9);
                      design = design, seed = 10_001, threads = true)
        x_test = [0.06, -0.05, 0.04, -0.07, 0.05, -0.04, log(0.22)]

        # procid y0 weights sanity
        w_proc = syn3a_procid_y0_weights(m, ds.genes)
        @test length(w_proc) == length(ds.genes)
        @test all(wg -> !isempty(wg) && isapprox(sum(last, wg), 1.0; atol = 1e-12), w_proc)
        @test any(wg -> length(wg) > 1, w_proc)

        # Rung 1..5 config checks
        cfgs = [syn3a_ladder_rung_config(r) for r in 1:5]
        @test cfgs[1].tx_mode === :transition && cfgs[1].p_cap == 1.0 && cfgs[1].tx_obs_minutes === nothing
        @test cfgs[2].tx_mode === :marginal && cfgs[2].p_cap == 1.0 && cfgs[2].tx_obs_minutes == collect(1:52)
        @test cfgs[3].tx_mode === :marginal && cfgs[3].p_cap == SYN3A_M10_PCAP
        @test cfgs[4].tx_obs_minutes == SYN3A_M10_SPARSE_MINUTES && cfgs[4].bulk_obs_minutes == SYN3A_M10_SPARSE_MINUTES
        @test cfgs[5].streams == (:bulk,) && cfgs[5].panel == SYN3A_M10_SUBSET_PANEL

        # Rung 1 bitwise preservation vs M15 syn3a_mixed_setup
        s_m15 = syn3a_mixed_setup(ds; model = m, mf = mf)
        s_r1 = syn3a_degradation_setup(ds, 1; model = m, mf = mf)
        @test s_r1.tx_mode === :transition && s_r1.p_cap == 1.0 && s_r1.tx_start == 2
        lps_r1 = Vector{Float64}(undef, 2)
        Threads.@threads for idx in 1:2
            lps_r1[idx] = idx == 1 ? syn3a_mixed_logdensity(s_r1, x_test) :
                                     syn3a_mixed_logdensity(s_m15, x_test)
        end
        @test lps_r1[1] == lps_r1[2]
        lp_m15, g_m15 = syn3a_mixed_logdensity_and_gradient(s_m15, x_test)
        lp_r1, g_r1 = syn3a_mixed_logdensity_and_gradient(s_r1, x_test)
        @test lp_r1 == lp_m15 && g_r1 == g_m15

        # M = 1 deterministic y0 (Vector and Matrix) :marginal at p_cap = 1.0 vs :transition
        e = syn3a_engine(m)
        name_to_idx = Dict(s => i for (i, s) in enumerate(m.names))
        mrna_rows = [name_to_idx["M_RNA_$(g)_c"] for g in ds.genes]
        ic1 = syn3a_initial_counts(e, syn3a_cell(ds.seeds[1]).procid)
        y0_vec = Int[Int(ic1[mrna_rows[g]]) for g in eachindex(ds.genes)]
        y0_same = repeat(permutedims(y0_vec), design.ncells, 1)
        ds1 = (; times = ds.times[1:1], panel = ds.panel, bulk = ds.bulk[:, 1:1],
                 genes = ds.genes, transcripts = ds.transcripts[:, :, 1:1])
        s1_trans = syn3a_mixed_setup(ds1; model = m, mf = mf, y0 = y0_same,
                                     tx_mode = :transition)
        s1_marg_vec = syn3a_mixed_setup(ds1; model = m, mf = mf, y0 = y0_vec,
                                        tx_mode = :marginal, p_cap = 1.0)
        s1_marg_mat = syn3a_mixed_setup(ds1; model = m, mf = mf, y0 = y0_same,
                                        tx_mode = :marginal, p_cap = 1.0)
        fwd_1 = syn3a_forward_store(mf, syn3a_mixed_theta(s1_trans, x_test); tend = s1_trans.horizon)
        tx_1t = InferCell._syn3a_tx_eval(s1_trans, fwd_1; grad = true)
        tx_1m = _syn3a_tx_eval_marginal(s1_marg_vec, fwd_1; grad = true)
        @test abs(tx_1m.value - tx_1t.value) <= 1e-10 * max(1.0, abs(tx_1t.value))
        @test maximum(abs.(tx_1m.db .- tx_1t.db)) <= 1e-10
        @test maximum(abs.(tx_1m.dμ .- tx_1t.dμ)) <= 1e-10
        lp_1t, g_1t = syn3a_mixed_logdensity_and_gradient(s1_trans, x_test)
        lp_1mv, g_1mv = syn3a_mixed_logdensity_and_gradient(s1_marg_vec, x_test)
        lp_1mm, g_1mm = syn3a_mixed_logdensity_and_gradient(s1_marg_mat, x_test)
        @test abs(lp_1mv - lp_1t) <= 1e-10 * max(1.0, abs(lp_1t))
        @test maximum(abs.(g_1mv .- g_1t)) <= 1e-6 * max(1.0, maximum(abs, g_1t))
        @test lp_1mm == lp_1mv && g_1mm == g_1mv

        # p_cap = 1.0 Rung 2 matches explicit p_cap = 1.0 unthinned setup bitwise
        s_r2_fast = syn3a_degradation_setup(ds, 2; model = m, mf = mf)
        s_unthin = syn3a_mixed_setup(ds; model = m, mf = mf, tx_mode = :marginal, p_cap = 1.0)
        lps_r2 = Vector{Float64}(undef, 2)
        Threads.@threads for idx in 1:2
            lps_r2[idx] = idx == 1 ? syn3a_mixed_logdensity(s_r2_fast, x_test) :
                                     syn3a_mixed_logdensity(s_unthin, x_test)
        end
        @test lps_r2[1] - lps_r2[2] == 0.0
        lp_r2, g_r2 = syn3a_mixed_logdensity_and_gradient(s_r2_fast, x_test)
        lp_un, g_un = syn3a_mixed_logdensity_and_gradient(s_unthin, x_test)
        @test lp_r2 - lp_un == 0.0
        @test maximum(abs.(g_r2 .- g_un)) == 0.0

        # Non-trivial (δ, S, R) and central-FD gradient checks across new modes
        rng_ref = Xoshiro(10_42)
        n_bulk_full = length(SYN3A_M15_PANEL) * 2
        δ_full = 0.04 .* randn(rng_ref, n_bulk_full)
        A_full = 0.02 .* randn(rng_ref, n_bulk_full, 4)
        S_full = A_full * transpose(A_full)
        R_full = 0.9 .+ 0.2 .* rand(rng_ref, length(ds.genes), 2)

        tr_thin = syn3a_thin_transcripts(Xoshiro(10_20261222), ds.transcripts, SYN3A_M10_PCAP)
        s_r2 = syn3a_degradation_setup(ds, 2; model = m, mf = mf, abstol = 1e-8, reltol = 1e-9)
        s_r3 = syn3a_degradation_setup(ds, 3; model = m, mf = mf, thinned_transcripts = tr_thin,
                                       abstol = 1e-8, reltol = 1e-9)
        s_r4_sp = syn3a_degradation_setup(ds, 4; model = m, mf = mf, thinned_transcripts = tr_thin,
                                          obs_minutes = [2], abstol = 1e-8, reltol = 1e-9)
        s_r5_sp = syn3a_degradation_setup(ds, 5; model = m, mf = mf, thinned_transcripts = tr_thin,
                                          obs_minutes = [2], abstol = 1e-8, reltol = 1e-9)

        n_bulk_r4 = length(SYN3A_M15_PANEL) * 1
        δ_r4 = 0.04 .* randn(rng_ref, n_bulk_r4)
        A_r4 = 0.02 .* randn(rng_ref, n_bulk_r4, 4)
        S_r4 = A_r4 * transpose(A_r4)

        n_bulk_r5 = length(SYN3A_M10_SUBSET_PANEL) * 1
        δ_r5 = 0.04 .* randn(rng_ref, n_bulk_r5)
        A_r5 = 0.02 .* randn(rng_ref, n_bulk_r5, 4)
        S_r5 = A_r5 * transpose(A_r5)

        grad_cases = [
            (:marginal_p1, syn3a_with_reference(s_r2, δ_full, S_full; rate_ratio = R_full)),
            (:marginal_thin, syn3a_with_reference(s_r3, δ_full, S_full; rate_ratio = R_full)),
            (:marginal_thin_sparse2, syn3a_with_reference(s_r4_sp, δ_r4, S_r4; rate_ratio = R_full)),
            (:bulk_only_sparse2_subset, syn3a_with_reference(s_r5_sp, δ_r5, S_r5; rate_ratio = R_full)),
        ]

        # Precompute the 12 perturbed forward ODE solves once in parallel across j = 1:6
        h = 1e-5
        fwd0 = syn3a_forward_store(mf, syn3a_mixed_theta(s_r2, x_test);
                                   tend = s_r2.horizon, abstol = 1e-8, reltol = 1e-9)
        tx_sp = _syn3a_tx_eval_marginal(grad_cases[3][2], fwd0; grad = true)
        @test any(!=(0.0), tx_sp.db[:, 1])
        @test any(!=(0.0), tx_sp.dμ[:, 1])

        fd_jobs = [(j, sg) for j in 1:6 for sg in (1, -1)]
        fd_fwds = Vector{Any}(undef, length(fd_jobs))
        Threads.@threads :dynamic for idx in eachindex(fd_jobs)
            j, sg = fd_jobs[idx]
            xj = copy(x_test); xj[j] += sg * h
            fd_fwds[idx] = syn3a_forward_store(mf, syn3a_mixed_theta(s_r2, xj);
                                               tend = s_r2.horizon, abstol = 1e-8, reltol = 1e-9)
        end

        lps_only = Vector{Float64}(undef, length(grad_cases))
        Threads.@threads :dynamic for idx in eachindex(grad_cases)
            lps_only[idx] = syn3a_mixed_logdensity(grad_cases[idx][2], x_test)
        end

        for (idx, (lbl, s_case)) in enumerate(grad_cases)
            lp_only = lps_only[idx]
            @test isapprox(lp_only, _m10_logdensity_from_fwd(s_case, fwd0, x_test); rtol = 1e-13)
            lp_adj, g_adj = syn3a_mixed_logdensity_and_gradient(s_case, x_test)
            @test isapprox(lp_only, lp_adj; rtol = 1e-13)
            g_fd = zeros(Float64, 7)
            for j in 1:6
                xp = copy(x_test); xp[j] += h
                xm = copy(x_test); xm[j] -= h
                fp = _m10_logdensity_from_fwd(s_case, fd_fwds[2j - 1], xp)
                fm = _m10_logdensity_from_fwd(s_case, fd_fwds[2j], xm)
                g_fd[j] = (fp - fm) / (2h)
            end
            xp7 = copy(x_test); xp7[7] += h
            xm7 = copy(x_test); xm7[7] -= h
            g_fd[7] = (_m10_logdensity_from_fwd(s_case, fwd0, xp7) -
                       _m10_logdensity_from_fwd(s_case, fwd0, xm7)) / (2h)
            rel = maximum(abs.(g_adj .- g_fd)) / max(maximum(abs, g_fd), 1.0)
            @info "M10 gradient check" case = lbl rel lp = lp_adj
            @test rel <= 1e-5
        end

        # syn3a_delta_S_R on sparse obs_minutes and subsetted panel
        s_sp5_work = syn3a_degradation_setup(ds, 5; model = m, mf = mf, obs_minutes = [2],
                                             abstol = 1e-6, reltol = 1e-8)
        ref_seeds = [10_100_001, 10_100_002, 10_100_003]
        runs = syn3a_reference_ensemble(s_sp5_work, x_test, ref_seeds; threaded = true)
        dsr = syn3a_delta_S_R(s_sp5_work, x_test, runs; C = design.ncells)
        @test dsr.n_ok == 3 && dsr.n_failed == 0
        @test length(dsr.delta) == length(SYN3A_M10_SUBSET_PANEL)
        @test size(dsr.S) == (length(SYN3A_M10_SUBSET_PANEL), length(SYN3A_M10_SUBSET_PANEL))
        @test minimum(eigvals(Symmetric(dsr.S))) >= -1e-10
        @test size(dsr.rate_ratio) == (length(ds.genes), s_sp5_work.M)
        @test all(r -> isfinite(r) && r > 0, dsr.rate_ratio)

        # syn3a_laplace_draws & syn3a_sample_nuts(..., adapt_metric = true) with n_adapts = 24 (< 150)
        s_p2 = syn3a_with_reference(s_sp5_work, dsr.delta, dsr.S; rate_ratio = dsr.rate_ratio)
        x_map_ex = zeros(7)

        ld_tight = syn3a_laplace_draws(Xoshiro(11), x_map_ex, 1e-4 * Matrix{Float64}(I, 7, 7), 40; s = s_p2)
        @test size(ld_tight.samples) == (40, 7)
        @test ld_tight.pd isa PosteriorDraws
        @test ld_tight.pd.names == Symbol.(s_p2.block_names)
        @test ld_tight.pd.values == exp.(ld_tight.samples[:, 1:6])
        @test ld_tight.pd.sigma_b == exp.(ld_tight.samples[:, 7])
        @test ld_tight.n_clamped == 0

        lo, hi = syn3a_mixed_box(s_p2)
        ld_wide = syn3a_laplace_draws(Xoshiro(12), x_map_ex, 100.0 * Matrix{Float64}(I, 7, 7), 80; s = s_p2)
        @test ld_wide.n_clamped > 0
        @test all(i -> all(d -> lo[d] <= ld_wide.samples[i, d] <= hi[d], 1:7), 1:80)

        ld_nos = syn3a_laplace_draws(Xoshiro(13), x_map_ex, 1e-3 * Matrix{Float64}(I, 7, 7), 10)
        @test ld_nos.n_clamped == 0 && ld_nos.pd.names == [Symbol("x_$d") for d in 1:6]

        s_nuts = syn3a_degradation_setup(ds1, 5; model = m, mf = mf, obs_minutes = [1],
                                         abstol = 1e-4, reltol = 1e-6)
        init_metric = Matrix{Float64}(0.05 * I, 7, 7)
        nuts = syn3a_sample_nuts(s_nuts; rng = Xoshiro(99), x0 = x_map_ex,
                                 n_samples = 25, n_adapts = 24,
                                 metric = copy(init_metric), adapt_metric = true,
                                 step_size = 0.05, max_depth = 1, drop_warmup = true)
        @test size(nuts.chain, 1) == 1
        @test nuts.final_metric != init_metric

        # wasserstein_1d, gaussian_kl, and syn3a_compare_posteriors
        u_eq = [0.0, 2.0, -1.0, 4.0]
        v_eq = [1.0, 1.5, 0.0, 3.0]
        @test wasserstein_1d(u_eq, v_eq) ≈ mean(abs.(sort(u_eq) .- sort(v_eq))) atol = 1e-12
        @test wasserstein_1d(u_eq, u_eq) == 0.0
        @test wasserstein_1d([0.0, 2.0], [1.0, 1.0, 1.0]) ≈ 1.0 atol = 1e-12
        # Unequal sizes: [0, 1] vs [0, 0.5, 1, 1.5]: exact ∫|F_n - G_m| dx = 0.25
        @test wasserstein_1d([0.0, 1.0], [0.0, 0.5, 1.0, 1.5]) ≈ 0.25 atol = 1e-12
        @test wasserstein_1d(u_eq, [0.5, 1.5, 2.5]) ≈ wasserstein_1d([0.5, 1.5, 2.5], u_eq) atol = 1e-12
        @test wasserstein_1d(u_eq .+ 3.0, u_eq) ≈ 3.0 atol = 1e-12

        μ1 = [0.1, -0.2]
        Σ1 = [1.2 0.3; 0.3 0.8]
        μ2 = [-0.3, 0.4]
        Σ2 = [0.9 -0.2; -0.2 1.5]
        @test gaussian_kl(μ1, Σ1, μ1, Σ1) == 0.0
        kl_ref = 0.5 * (tr(Σ2 \ Σ1) + dot(μ2 - μ1, Σ2 \ (μ2 - μ1)) - 2 + logdet(Σ2) - logdet(Σ1))
        @test gaussian_kl(μ1, Σ1, μ2, Σ2) ≈ kl_ref atol = 1e-12

        rng_cmp = Xoshiro(10_777)
        N_cmp = 50_000
        X_lap = randn(rng_cmp, N_cmp, 3) .* [0.1 0.2 0.15] .+ [0.05 -0.1 0.0]
        X_nuts = randn(rng_cmp, N_cmp, 3) .* [0.12 0.22 0.18] .+ [0.08 -0.05 0.02]
        x_tr = [0.06, -0.08, 0.01]
        psd = [0.3, 0.3, 0.4]
        cmp = syn3a_compare_posteriors(X_lap, X_nuts, x_tr; prior_sd = psd)
        @test all(abs.(cmp.kurt_nuts) .< 0.1)   # excess kurtosis ≈ 0 for Normal (not 3!)
        @test all(abs.(cmp.skew_nuts) .< 0.05)
        @test cmp.kl_lap_nuts ≈ gaussian_kl(cmp.mean_lap, cov(X_lap), cmp.mean_nuts, cov(X_nuts)) rtol = 1e-12
        @test cmp.kl_nuts_lap ≈ gaussian_kl(cmp.mean_nuts, cov(X_nuts), cmp.mean_lap, cov(X_lap)) rtol = 1e-12
        @test cmp.shift_sd ≈ (cmp.mean_lap .- cmp.mean_nuts) ./ cmp.sd_nuts
        @test cmp.sd_ratio ≈ cmp.sd_lap ./ cmp.sd_nuts
        @test cmp.w1 ≈ [wasserstein_1d(X_lap[:, j], X_nuts[:, j]) for j in 1:3]
        @test cmp.cov50 == [true, true, true]
        @test cmp.cov90 == [true, true, true]
        @test cmp.cov95 == [true, true, true]
        @test cmp.contraction_nuts ≈ 1.0 .- (cmp.sd_nuts .^ 2) ./ (psd .^ 2)
        @test isfinite(cmp.d2_lap) && cmp.d2_lap >= 0.0
        @test isfinite(cmp.d2_nuts) && cmp.d2_nuts >= 0.0

        # Error-path checks
        @test_throws ArgumentError syn3a_thin_transcripts(Xoshiro(1), ds.transcripts, 0.0)
        @test_throws ArgumentError syn3a_thin_transcripts(Xoshiro(1), ds.transcripts, 1.1)
        @test_throws ArgumentError syn3a_thin_transcripts(Xoshiro(1), fill(-1, 1, 1, 1), 0.5)
        @test_throws ArgumentError syn3a_ladder_rung_config(0)
        @test_throws ArgumentError syn3a_ladder_rung_config(6)
        @test_throws ArgumentError syn3a_degradation_setup(ds, 0; model = m, mf = mf)
        @test_throws DimensionMismatch syn3a_degradation_setup(
            ds, 3; model = m, mf = mf, thinned_transcripts = zeros(Int, 1, 1, 1))
        @test_throws ArgumentError syn3a_mixed_setup(ds; model = m, mf = mf, tx_mode = :bad)
        @test_throws ArgumentError syn3a_mixed_setup(ds; model = m, mf = mf, p_cap = 0.0)
        @test_throws ArgumentError syn3a_mixed_setup(ds; model = m, mf = mf, p_cap = 1.5)
        @test_throws ArgumentError syn3a_mixed_setup(ds; model = m, mf = mf, tx_mode = :transition, p_cap = 0.5)
        @test_throws ArgumentError syn3a_mixed_setup(ds; model = m, mf = mf, tx_mode = :transition, y0 = y0_same, tx_obs_minutes = [2])
        @test_throws ArgumentError syn3a_mixed_setup(ds; model = m, mf = mf, tx_mode = :marginal, obs_minutes = Int[])
        @test_throws ArgumentError syn3a_mixed_setup(ds; model = m, mf = mf, tx_mode = :marginal, obs_minutes = [0])
        @test_throws ArgumentError syn3a_mixed_setup(ds; model = m, mf = mf, tx_mode = :marginal, obs_minutes = [3])
        @test_throws ArgumentError syn3a_mixed_setup(ds; model = m, mf = mf, tx_mode = :marginal, obs_minutes = [2, 1])
        @test_throws ArgumentError syn3a_mixed_setup(ds; model = m, mf = mf, panel = [:M_unknown_pool_c])
        @test_throws ArgumentError syn3a_mixed_setup(ds; model = m, mf = mf, panel = Symbol[])
        @test_throws DimensionMismatch syn3a_mixed_setup(ds; model = m, mf = mf, panel = SYN3A_M10_SUBSET_PANEL,
                                                       delta = zeros(length(SYN3A_M15_PANEL) * 2))
        @test_throws ArgumentError syn3a_laplace_draws(Xoshiro(1), x_map_ex, init_metric, 0)
        @test_throws ArgumentError syn3a_laplace_draws(Xoshiro(1), [0.0], fill(1.0, 1, 1), 5)
        @test_throws DimensionMismatch syn3a_laplace_draws(Xoshiro(1), x_map_ex, fill(1.0, 2, 2), 5)
        @test_throws DimensionMismatch syn3a_laplace_draws(Xoshiro(1), zeros(3), Matrix{Float64}(I, 3, 3), 5; s = s_p2)
        @test_throws ArgumentError wasserstein_1d(Float64[], [1.0])
        @test_throws ArgumentError wasserstein_1d([NaN], [1.0])
        @test_throws DimensionMismatch gaussian_kl([0.0], fill(1.0, 1, 1), [0.0, 0.0], Matrix{Float64}(I, 2, 2))
        @test_throws DimensionMismatch syn3a_compare_posteriors(X_lap[:, 1:2], X_nuts, x_tr; prior_sd = psd)
        @test_throws ArgumentError syn3a_compare_posteriors(X_lap[1:1, :], X_nuts, x_tr; prior_sd = psd)
        @test_throws ArgumentError syn3a_compare_posteriors(X_lap, X_nuts, x_tr; prior_sd = [0.1, -0.1, 0.1])
    end
end

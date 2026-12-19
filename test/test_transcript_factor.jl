# spec/phases/approximate-method.md task B1: the exact transcript factor, AV1 to
# AV3.

using Random
using Statistics: mean, std
using Test
using InferCell
using ForwardDiff
using Distributions: Chisq, cdf

# One gene's count after `τ`, by Gillespie, with births at `k0` until
# `τ − switch` and at `k1` after, and deaths at `μ` per transcript. No cap: the
# truncation the factor makes is what this checks.
function _ssa_switch(rng, a, k0, k1, μ, τ, switch)
    c, t = a, 0.0
    tsw = τ - switch
    while true
        k = t < tsw ? k0 : k1
        total = k + μ * c
        tnext = t + randexp(rng) / total
        # A rate change is a boundary: restart the clock there, by memorylessness.
        if t < tsw && tnext >= tsw
            t = tsw
            continue
        end
        tnext >= τ && return c
        c += rand(rng) * total < k ? 1 : -1
        t = tnext
    end
end

# Pearson χ² p-value, pooling bins until each expects at least 5, as in
# test_transcript_bridge.jl.
function _chisq_p_tf(observed::Vector{Int}, p::Vector{Float64})
    n = sum(observed)
    obs, ex = Int[], Float64[]
    o, e = 0, 0.0
    for j in eachindex(p)
        o += observed[j]
        e += n * p[j]
        if e >= 5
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
    return 1 - cdf(Chisq(length(obs) - 1), sum((obs .- ex) .^ 2 ./ ex))
end

@testset "B1: the transcript factor" begin
    # Typical Core A′ rates (k ~ 0.02 /s, krnadeg/n ~ 0.009 /s, as in
    # test_transcript_bridge.jl) and an amplified case with many events.
    y0 = [2, 5]
    y = [3 1 2 4; 7 9 6 8]
    μ = [0.009, 0.05]
    f = TranscriptFactor(y0, y; kmax = [0.1, 2.0], μmin = [0.005, 0.03])
    G, M = size(y)

    @testset "the cap holds the truncation mass under 1e-12 at the prior's corner" begin
        for (g, (kx, μn)) in enumerate(zip([0.1, 2.0], [0.005, 0.03]))
            top = max(y0[g], maximum(y[g, :]))
            @test f.caps[g] >= bridge_cap(top)
            @test truncation_mass(TranscriptChain(kx, μn, f.caps[g]), 60.0, top) < 1e-12
        end
    end

    @testset "AV1: constant constants give the 60 s transition probability" begin
        k = repeat([0.02, 1.0], 1, M + 1)
        expected = sum(log(transition_probability(TranscriptChain(k[g, 1], μ[g], f.caps[g]), 60.0,
                                                  m == 1 ? y0[g] : y[g, m - 1], y[g, m]))
                       for g in 1:G, m in 1:M)
        @test transcript_loglik(f, k, μ) ≈ expected atol = 1e-10
    end

    @testset "AV1: a switch at 59 s gives P(59) · P(1) from dense matrices" begin
        # Rates differing by at least 2× across every rebuild.
        k = [0.02 0.06 0.01 0.03 0.08; 1.0 0.3 1.5 0.5 1.2]
        expected = 0.0
        for g in 1:G, m in 1:M
            a = m == 1 ? y0[g] : y[g, m - 1]
            P59 = transition_matrix(TranscriptChain(k[g, m], μ[g], f.caps[g]), 59.0)
            P1 = transition_matrix(TranscriptChain(k[g, m + 1], μ[g], f.caps[g]), 1.0)
            expected += log((P59 * P1)[a + 1, y[g, m] + 1])
        end
        @test transcript_loglik(f, k, μ) ≈ expected atol = 1e-10
        # Reading the next window's constants for the whole window is caught.
        k_late = hcat(k[:, 2:end], k[:, end])
        @test abs(transcript_loglik(f, k_late, μ) - expected) > 1e-3
    end

    @testset "AV1: the cSMC's window weight averages to the factor" begin
        # D16.3's weight, P_{R_{m−1}}(y_m | y_{m−1}; 60) · P_{R_m}(y_m | c; 1) /
        # P_{R_{m−1}}(y_m | c; 1), with c the 60 s bridge's count at 59 s, has
        # expectation Σ_c P_{R_{m−1}}(59)[a, c] · P_{R_m}(1)[c, b].
        rng = Xoshiro(8901)
        a, b, k0, k1, μ1 = 5, 9, 1.0, 0.3, 0.05
        ff = TranscriptFactor([a], fill(b, 1, 1); kmax = 1.0, μmin = μ1)
        cap = ff.caps[1]
        c0, c1 = TranscriptChain(k0, μ1, cap), TranscriptChain(k1, μ1, cap)
        lp60 = log(transition_probability(c0, 60.0, a, b))
        n = 20_000
        w = map(1:n) do _
            times, deltas = sample_bridge(rng, c0, 60.0, a, b)
            c = a + sum(d for (t, d) in zip(times, deltas) if t < 59.0; init = 0)
            exp(window_log_weight(lp60, log(transition_probability(c1, 1.0, c, b)),
                                  log(transition_probability(c0, 1.0, c, b)), 0.0))
        end
        target = exp(transcript_loglik(ff, [k0 k1], [μ1]))
        se = std(w) / sqrt(n)
        @test abs(mean(w) - target) < 3se
    end

    @testset "AV2: SSA frequencies with the rate switching at 59 s" begin
        # Two cases at 10⁵ replicates each, each χ² at p > 0.001.
        rng = Xoshiro(8902)
        for (a, k0, k1, μg) in [(2, 0.02, 0.06, 0.009), (5, 1.0, 0.3, 0.05)]
            ff = TranscriptFactor([a], fill(a, 1, 1); kmax = max(k0, k1), μmin = μg)
            p = InferCell._window_distribution(ff, 1, a, k0, k1, μg)
            @test sum(p) ≈ 1 atol = 1e-10
            counts = zeros(Int, length(p))
            for _ in 1:100_000
                c = _ssa_switch(rng, a, k0, k1, μg, 60.0, 1.0)
                c < length(p) || error("an SSA count passed the cap")
                counts[c + 1] += 1
            end
            @test _chisq_p_tf(counts, p) > 0.001
        end
    end

    @testset "AV3: ForwardDiff matches central differences" begin
        k = [0.02 0.06 0.01 0.03 0.08; 1.0 0.3 1.5 0.5 1.2]
        u0 = vcat(vec(log.(k)), log.(μ))
        nk = length(k)
        ℓ(u) = transcript_loglik(f, reshape(exp.(u[1:nk]), size(k)), exp.(u[(nk + 1):end]))
        grad = ForwardDiff.gradient(ℓ, u0)
        h = 1e-5
        fd = map(eachindex(u0)) do i
            e = zeros(length(u0))
            e[i] = h
            (ℓ(u0 + e) - ℓ(u0 - e)) / 2h
        end
        @test all(isfinite, grad)
        @test grad ≈ fd rtol = 1e-6
    end

    @testset "cells sum, and bad input is refused" begin
        k = repeat([0.02, 1.0], 1, M + 1)
        f2 = TranscriptFactor([1, 4], [2 2 1 3; 6 5 7 7]; kmax = [0.1, 2.0], μmin = [0.005, 0.03])
        @test transcript_loglik([f, f2], k, μ) ≈ transcript_loglik(f, k, μ) + transcript_loglik(f2, k, μ)
        # KIM-99: two copies of one cell share every window, so the second reads the
        # cache the first filled, and the sum of two equal terms is exact.
        @test transcript_loglik([f, f], k, μ) == 2 * transcript_loglik(f, k, μ)
        @test_throws DimensionMismatch transcript_loglik(f, k[:, 1:M], μ)
        @test_throws DimensionMismatch transcript_loglik(f, k, μ[1:1])
        # Rates outside the corner the caps were sized for.
        @test_throws ArgumentError transcript_loglik(f, k .* [1.0, 2.5], μ)
        @test_throws ArgumentError transcript_loglik(f, k, μ .* [0.5, 1.0])
        @test_throws DimensionMismatch TranscriptFactor([1], y; kmax = 1.0, μmin = 0.01)
        @test_throws ArgumentError TranscriptFactor(y0, -y; kmax = 1.0, μmin = 0.01)
        @test_throws ArgumentError TranscriptFactor(y0, y; kmax = 1.0, μmin = 0.01, switch = 60.0)
    end

    @testset "in-place uniformisation: edge cases, buffer reuse, and zero inner-loop allocations" begin
        # Edge cases: zero birth rate, cap == 0, cap == 1, and small/large Λt.
        for (cap, a, k0, k1, μg) in [(0, 0, 0.0, 0.0, 0.0), (0, 0, 0.05, 0.02, 0.01),
                                     (1, 0, 0.0, 0.02, 0.01), (1, 1, 0.05, 0.0, 0.03),
                                     (15, 3, 0.0, 0.0, 0.02)]
            v = zeros(Float64, cap + 1)
            v[a + 1] = 1.0
            p0 = InferCell._propagate(v, k0, μg, cap, 59.0)
            p1 = InferCell._propagate(p0, k1, μg, cap, 1.0)
            if cap == 0 || (k0 == 0 && μg == 0)
                @test p0 ≈ v atol = 1e-12
            else
                P59 = transition_matrix(TranscriptChain(k0, μg, cap), 59.0)
                @test p0 ≈ P59[a + 1, :] atol = 1e-12
            end
            if cap == 0 || (k1 == 0 && μg == 0)
                @test p1 ≈ p0 atol = 1e-12
            else
                P1 = transition_matrix(TranscriptChain(k1, μg, cap), 1.0)
                @test p1 ≈ vec(p0' * P1) atol = 1e-12
            end
        end

        # Buffer-reusing overload matches the allocating overload bitwise across varying caps
        # (both Float64 and Dual{2}).
        D = ForwardDiff.Dual{Nothing, Float64, 2}
        buf1_f, buf2_f = Float64[], Float64[]
        buf1_d, buf2_d = D[], D[]
        k0d = D(0.06, ForwardDiff.Partials((1.0, 0.0)))
        k1d = D(0.03, ForwardDiff.Partials((0.0, 1.0)))
        for g in 1:G
            a = y0[g]
            p_plain = InferCell._window_distribution(f, g, a, 0.06, 0.03, μ[g])
            p_buf = InferCell._window_distribution(f, g, a, 0.06, 0.03, μ[g], buf1_f, buf2_f)
            @test p_buf == p_plain
            d_plain = InferCell._window_distribution(f, g, a, k0d, k1d, μ[g])
            d_buf = InferCell._window_distribution(f, g, a, k0d, k1d, μ[g], buf1_d, buf2_d)
            @test all(i -> ForwardDiff.value(d_buf[i]) == ForwardDiff.value(d_plain[i]) &&
                           ForwardDiff.partials(d_buf[i]) == ForwardDiff.partials(d_plain[i]),
                      eachindex(d_plain))
        end

        # _propagate! must not allocate on the heap once compiled (KIM-194 2.9× GC fix).
        function _measure_propagate_alloc(out_d, cur_d, nxt_d, k0d, μg, cap)
            InferCell._propagate!(out_d, cur_d, nxt_d, k0d, μg, cap, 59.0)
            fill!(cur_d, zero(eltype(cur_d)))
            cur_d[1] = one(eltype(cur_d))
            return @allocated InferCell._propagate!(out_d, cur_d, nxt_d, k0d, μg, cap, 59.0)
        end
        cap = f.caps[2]
        out_d = Vector{D}(undef, cap + 1)
        cur_d = zeros(D, cap + 1)
        nxt_d = Vector{D}(undef, cap + 1)
        cur_d[1] = one(D)
        @test _measure_propagate_alloc(out_d, cur_d, nxt_d, k0d, μ[2], cap) == 0
    end
end

# KIM-234: the factor's gradient in its rates, and the pool layer, on a self-contained toy
# (3 genes, 4 cells, 5 windows; counts drawn here by `_ssa_switch`). This is KIM-228's
# `check_pool_gradient.jl` as a test, without KIM-185's driver.
@testset "KIM-234: transcript_rate_gradient and transcript_pool_gradient" begin
    rng = Xoshiro(23_400_001)
    G, C, M = 3, 4, 5
    # Pools over the switches (4 per switch), and a stand-in rate law: k = S·Π (P_i/(P_i + K_i)).
    base = [1.5e-3, 0.5e-3, 0.4e-3, 0.6e-3]
    P = [base .* (1 .+ 0.2 .* randn(rng, 4)) for _ in 1:(M + 1)]
    Kp = [0.5e-3, 0.3e-3, 0.3e-3, 0.4e-3]
    S = [0.08, 0.15, 0.05]
    rate(g, j, p) = S[g] * prod(p ./ (p .+ Kp)) * (1 + 0.1 * g)
    k = [rate(g, j, P[j]) for g in 1:G, j in 1:(M + 1)]
    μ = [0.01, 0.02, 0.005]
    fs = map(1:C) do _
        y0 = [3, 5, 1]
        y = zeros(Int, G, M)
        for g in 1:G
            n = y0[g]
            for m in 1:M
                n = _ssa_switch(rng, n, k[g, m], k[g, m + 1], μ[g], 60.0, 1.0)
                y[g, m] = n
            end
        end
        TranscriptFactor(y0, y; kmax = 1.0, μmin = 1e-3)
    end
    r = InferCell.transcript_rate_gradient(fs, k, μ)
    v = transcript_loglik(fs, k, μ)
    @test abs(r.value - v) <= 1e-12 * abs(v)
    gk = ForwardDiff.gradient(K -> transcript_loglik(fs, K, μ), k)
    gμ = ForwardDiff.gradient(u -> transcript_loglik(fs, k, u), μ)
    @test maximum(abs.(r.dk .- gk)) <= 1e-8 * maximum(abs, gk)
    @test maximum(abs.(r.dμ .- gμ)) <= 1e-8 * maximum(abs, gμ)
    # Bitwise the same on more than one task.
    r2 = InferCell.transcript_rate_gradient(fs, k, μ; workers = 2)
    r3 = InferCell.transcript_rate_gradient(fs, k, μ; workers = 3)
    @test r2.value == r.value && r2.dk == r.dk && r2.dμ == r.dμ
    @test r3.value == r.value && r3.dk == r.dk && r3.dμ == r.dμ
    # The pool layer against duals through the rate law and the whole factor.
    gP = InferCell.transcript_pool_gradient(r.dk, rate, P)
    flat = reduce(vcat, P)
    ref = ForwardDiff.gradient(z -> (Pz = [z[(4 * (j - 1) + 1):(4 * j)] for j in 1:(M + 1)];
                                     transcript_loglik(fs, [rate(g, j, Pz[j]) for g in 1:G, j in 1:(M + 1)], μ)), flat)
    @test maximum(abs.(vec(gP) .- ref)) <= 1e-8 * maximum(abs, ref)
    @test_throws DimensionMismatch InferCell.transcript_pool_gradient(r.dk, rate, P[1:M])
end

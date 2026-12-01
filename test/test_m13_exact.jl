# KIM-242: the exact sampler on the M13 model. The piecewise transcript bridge,
# block 2's rate constants, the window proposed second by second, and the Geweke
# test's frozen rule with a light run (the heavy run is dev/scripts/m13_exact/geweke.jl).

using Test
using InferCell
using Random
using LinearAlgebra

include(joinpath(@__DIR__, "..", "dev", "scripts", "m13_exact", "geweke_lib.jl"))

# A walk fast enough that a cell initiates and copies both genes inside 120 s.
const M13X_WALK = GEWEKE_WALK

# One M13 cell forward over `T` windows from a fresh build under `seed`: its t = 0
# snapshot, its path by window, and its transcripts at each window's end.
function m13x_cell(seed, T; walk = M13X_WALK)
    Random.seed!(seed)
    d = build_m13(; tspan = (0.0, 60.0 * T), walk)
    base = snapshot(d)
    record_path!(d)
    y = zeros(Int, 2, T)
    tm = transcript_map(base, m13_models(; walk))
    for m in 1:T
        for _ in 1:60
            handshake_step!(d)
        end
        y[:, m] = [d.jump.u[s] for s in tm.states]
    end
    return base, window_events(recorded_path(d), T), y, tm
end

@testset "M13 exact sampler (KIM-242)" begin

@testset "piecewise transcript bridge (item 1)" begin
    pw = InferCell.piecewise_transition_probability
    # A constant rate through the two-piece code is the one-piece bridge, to 1e-12.
    for (k, μ, cap, τ, s, a, b) in ((0.4, 0.03, 40, 60.0, 17.3, 5, 9),
                                    (2.0, 0.2, 45, 60.0, 59.5, 10, 12),
                                    (0.4, 0.03, 30, 1.0, 0.37, 4, 4),
                                    (1.0, 0.1, 30, 1.0, 0.9, 6, 7))
        c = TranscriptChain(k, μ, cap)
        @test isapprox(pw(c, c, s, τ, a, b), transition_probability(c, τ, a, b); rtol = 1e-12)
    end
    # Two pieces, k then 2k, against a dense matrix exponential of the same chain, to 1e-10.
    G = InferCell.generator
    for (k, μ, cap, τ, s, a, b) in ((0.4, 0.03, 40, 60.0, 17.3, 5, 14),
                                    (2.0, 0.2, 50, 60.0, 59.5, 10, 12),
                                    (1.0, 0.1, 30, 1.0, 0.4, 6, 7))
        c1, c2 = TranscriptChain(k, μ, cap), TranscriptChain(2k, μ, cap)
        ref = (exp(G(c1) * s) * exp(G(c2) * (τ - s)))[a + 1, b + 1]
        @test isapprox(pw(c1, c2, s, τ, a, b), ref; rtol = 1e-10)
    end
    @test_throws ArgumentError pw(TranscriptChain(1.0, 0.1, 30), TranscriptChain(1.0, 0.1, 31),
                                  0.5, 1.0, 1, 1)

    # The sampler: draws end where they must, and the count inside the second
    # piece follows its exact law, (T₁·T₂(v − s))[a, y]·T₂(τ − v)[y, b].
    k, μ, cap, τ, s, a, b, v = 0.5, 0.05, 30, 10.0, 4.0, 3, 6, 7.0
    c1, c2 = TranscriptChain(k, μ, cap), TranscriptChain(2k, μ, cap)
    T1, T2a, T2b = transition_matrix(c1, s), transition_matrix(c2, v - s), transition_matrix(c2, τ - v)
    exact = [(T1 * T2a)[a + 1, y + 1] * T2b[y + 1, b + 1] for y in 0:cap]
    exact ./= sum(exact)
    rng = Xoshiro(242_001)
    n = 4000
    hits = zeros(cap + 1)
    for _ in 1:n
        times, deltas = InferCell.sample_piecewise_bridge(rng, c1, c2, s, τ, a, b)
        @test issorted(times) && all(0 .<= times .< τ)
        @test a + sum(deltas) == b
        hits[a + sum(deltas[times .< v]) + 1] += 1
    end
    emp = hits ./ n
    @test all(abs.(emp .- exact) .<= 5 .* sqrt.(exact .* (1 .- exact) ./ n) .+ 1e-3)
end

@testset "block 2's rate constants on M13 (item 2)" begin
    base, path, _, tm = m13x_cell(242_002, 2)
    models = m13_models(; walk = M13X_WALK)
    labels = base.events.labels
    forks = tm.walk[(end - 1):end]
    @test any(w -> any(in(forks), w.reactions), path)   # a gene is copied on this path
    full = join_path(path, labels)
    nominal = InferCell.nominal_parameter_values(models)
    replay_at(name, θ) = (e = restore(base); set_parameters!(e, models, [name => θ]);
                          replay!(e, full, 120; density = true))
    # On a fixed 120 s path, block 2's conditional, n·ln θ − θ·A with A the
    # exposure per unit θ, moves as the path's own log-density does, at 5 values.
    for name in vcat(promoter_param.(M0_GENES), [:krnadeg, :k_b, :k_chg])
        js = InferCell.block2_reactions(models, labels, tm, name)
        θ0 = nominal[name]
        r0 = replay_at(name, θ0)
        nfire = sum(r0.counts[js])
        A = sum(r0.exposure[js]) / θ0
        # A promoter's gene may not fire in 120 s; its exposure, ∫k·G dt per unit
        # strength, is what the check below then reads.
        @test A > 0
        name in (:krnadeg, :k_b, :k_chg) && @test nfire > 0
        L0 = path_logdensity(r0)
        for f in (0.5, 0.8, 1.25, 1.6, 2.0)
            θ = f * θ0
            Δpath = path_logdensity(replay_at(name, θ)) - L0
            Δcond = nfire * log(f) - (θ - θ0) * A
            @test isapprox(Δcond, Δpath; atol = 1e-10, rtol = 1e-10)
        end
    end
    # The full walk's k_b: its 25 bindings and the initiation.
    full_m = m13_models()
    Random.seed!(1)
    d13 = build_m13(; tspan = (0.0, 60.0))
    js = InferCell.block2_reactions(full_m, d13.events.labels, transcript_map(d13, full_m), :k_b)
    @test length(js) == 26
    @test d13.events.labels[js] ==
          vcat([Symbol(:DnaAOriginWalk_, j) for j in 2:26], [:DnaAOriginWalk_52])
    @test InferCell.block2_reactions(full_m, d13.events.labels, transcript_map(d13, full_m),
                                     :k_chg) == [findfirst(==(:TrnaChargingJump_1), d13.events.labels)]
    @test_throws ArgumentError InferCell.block2_reactions(full_m, d13.events.labels,
                                                          transcript_map(d13, full_m), :kcatF_R_ENO)
end

@testset "the M13 window, second by second" begin
    base, path, y, tm = m13x_cell(242_003, 2)
    @test length(tm.walk) == 2 * M13X_WALK.sites + 2
    y0 = [base.jump.u[s] for s in tm.states]
    spec = CSMCSpec(tm, Int[]; sigma = 0.1, cap_floor = bridge_cap(maximum(y)))
    @test InferCell._stepwise(base, spec)
    # A fresh particle's window ends on y, and replaying its events as the
    # reference gives the same driver, bitwise, and the same weight.
    for seed in 1:3
        e = restore(base)
        lw, ev = advance_window!(Xoshiro(seed), e, spec, y0, y[:, 1], nothing)
        isfinite(lw) || continue
        f = restore(base)
        lw2, ev2 = advance_window!(Xoshiro(99), f, spec, y0, y[:, 1], nothing; fixed = ev)
        @test ev2.times == ev.times && ev2.reactions == ev.reactions
        @test lw2 == lw
        @test f.ode.u == e.ode.u && f.jump.u == e.jump.u && f.jump.p == e.jump.p
    end
    # The recorded path as the reference scores finite, through its fork.
    f = restore(base)
    lw, _ = advance_window!(Xoshiro(1), f, spec, y0, y[:, 1], nothing; fixed = path[1])
    @test isfinite(lw)
    # A conditional SMC sweep over both windows, and the paths it refuses.
    data = CellData(y, zeros(0, 2))
    p, changed, _ = csmc_sweep(Xoshiro(5), base, spec, data, path; N = 3, threads = false)
    @test length(p) == 2 && length(changed) == 2
    @test_throws ArgumentError csmc_sweep(Xoshiro(5), base, spec, data, path; N = 3, lag = 1)
    @test_throws ArgumentError csmc_sweep(Xoshiro(5), base, spec, data, path; N = 3,
                                          schedule = geometric_schedule(2))
    @test_throws ArgumentError advance_window!(Xoshiro(1), restore(base), spec, y0, y[:, 1],
                                               nothing; head = (path[1], 10.0))
    # M0 keeps its 59 s proposal.
    Random.seed!(1)
    d0 = build_m0(; tspan = (0.0, 60.0))
    spec0 = CSMCSpec(transcript_map(d0, m0_models()), Int[]; sigma = 0.1, cap_floor = 30)
    @test isempty(spec0.tmap.walk) && !InferCell._stepwise(d0, spec0)
end

@testset "M13 Gibbs setup and targets (item 3)" begin
    g = geweke_setup(; ncells = 1, windows = 1, N = 3)
    @test g.cme[(end - 1):end] == [:k_b, :k_chg]
    @test sort(vcat(g.cme, g.forwards)) == sort(M13_TARGETS)
end

@testset "Geweke rule, frozen (item 4)" begin
    # Frozen before the first Geweke run (KIM-242; Decision log 2026-12-02): each of
    # the first two moments of each of the 8 parameters within |z| ≤ 3, Bonferroni
    # over 16. The statistic is geweke_lib.jl's `geweke_z`.
    @test GEWEKE_ZMAX == 3.0
    @test GEWEKE_NTESTS == 16
    @test geweke_pass(fill(2.99, 8, 2))
    @test !geweke_pass(vcat(fill(0.0, 7, 2), [3.01 0.0]))
    @test !geweke_pass(vcat(fill(0.0, 7, 2), [0.0 -3.01]))
    @test_throws ArgumentError geweke_pass(zeros(7, 2))
    # z by hand: chain means 1 and 3 (SE 1), prior draws ±1 about 0.
    chains = [fill(1.0, 4, 1), fill(3.0, 4, 1)]
    prior = reshape(repeat([-1.0, 1.0], 50_000), :, 1)
    z = geweke_z(chains, prior)
    @test z[1, 1] ≈ 2.0 / sqrt(2.0 / 2 + var(prior[:, 1]) / 100_000) rtol = 1e-12
end

@testset "Geweke, light run (item 4)" begin
    # Two steps of one chain on one cell and one window: the machinery runs and
    # every draw is finite. The heavy run with the rule is geweke.jl's.
    g = geweke_setup(; ncells = 1, windows = 1, N = 3)
    draws, diag = geweke_chain(Xoshiro(242_004), g, 2)
    @test size(draws) == (3, 8)
    @test all(isfinite, draws)
    @test diag.windows == 2
end

end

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
    nchecked = 0
    for seed in 1:3
        e = restore(base)
        lw, ev = advance_window!(Xoshiro(seed), e, spec, y0, y[:, 1], nothing)
        isfinite(lw) || continue
        nchecked += 1
        f = restore(base)
        lw2, ev2 = advance_window!(Xoshiro(99), f, spec, y0, y[:, 1], nothing; fixed = ev)
        @test ev2.times == ev.times && ev2.reactions == ev.reactions
        @test lw2 == lw
        @test f.ode.u == e.ode.u && f.jump.u == e.jump.u && f.jump.p == e.jump.p
    end
    @test nchecked > 0
    # The fork's breakpoint, directly: a walk drawn over 60 s from t = 0 that copies a
    # gene. Each copied gene's birth rate steps at its own fork step's time, from k to
    # 2k (k·G with G from 1 to 2). Given those pieces, the window's log transition
    # probability is the two-piece one, checked against a dense matrix exponential at
    # a large cap.
    forks = tm.walk[(end - 1):end]
    u0 = copy(base.jump.u)
    walk = InferCell._NO_EVENTS
    for seed in 1:200
        walk = propose_events(Xoshiro(seed), base, spec, InferCell._NO_EVENTS, 0.0, 60.0;
                              free = tm.walk)
        any(in(forks), walk.reactions) && break
    end
    @test any(in(forks), walk.reactions)
    pieces = InferCell._birth_pieces(base, tm, u0, walk, 0.0, 60.0)
    # Fork step 1 copies JCVISYN3A_0779 and step 2 JCVISYN3A_0607 (M13_FORK_GENES).
    loci = [h.locus for h in only(m for m in m13_models(; walk = M13X_WALK)
                                  if m isa CoreATranscription).genes]
    copied = 0
    for (g, pc) in enumerate(pieces)
        own = forks[findfirst(==(loci[g]), M13_FORK_GENES)]
        k = findfirst(==(own), walk.reactions)
        # A gene's rate steps if and only if its own fork step fires, at that time.
        @test (pc.s >= 0) == (k !== nothing)
        pc.s < 0 && continue
        copied += 1
        @test pc.s == walk.times[k]
        @test pc.k2 ≈ 2 * pc.k rtol = 1e-14
        k, μ = InferCell._birth_death(base, tm, g, u0)
        @test pc.k == k && pc.μ == μ
    end
    @test copied >= 1
    # The same walk a window later: the breakpoint is measured from the span's start.
    later = InferCell._birth_pieces(base, tm, u0, WindowEvents(walk.times .+ 60.0, walk.reactions),
                                    60.0, 60.0)
    @test [pc.s for pc in later] ≈ [pc.s for pc in pieces] atol = 1e-12
    yend = [y0[g] + 2 for g in eachindex(y0)]
    lt = InferCell._log_transitions(base, spec, u0, y0, yend, 60.0; walk, t0 = 0.0)
    G = InferCell.generator
    ref = sum(eachindex(pieces)) do g
        pc = pieces[g]
        cap = 120
        c1 = TranscriptChain(pc.k, pc.μ, cap)
        P = pc.s < 0 ? exp(G(c1) * 60.0) :
            exp(G(c1) * pc.s) * exp(G(TranscriptChain(pc.k2, pc.μ, cap)) * (60.0 - pc.s))
        log(P[y0[g] + 1, yend[g] + 1])
    end
    @test lt ≈ ref rtol = 1e-9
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

# KIM-306 on M13's own proposal, the second-by-second one: gene 1's transcription
# constant is set to 0 at t = 0 (as when a pool the rebuild read was drained), so it
# is proposed forward over its first 59 s while gene 2 is bridged.
@testset "KIM-306: one gene forward and one bridged, second by second" begin
    Random.seed!(306_300)
    d = build_m13(; tspan = (0.0, 60.0), walk = M13X_WALK)
    tm = transcript_map(d, m13_models(; walk = M13X_WALK))
    # The slot of gene 1's transcription constant: zeroing it zeroes that gene's rate only.
    slot = only(s for rb in d.rebuilds for s in rb.fill_idxs
                if (e = restore(snapshot(d)); e.jump.p[s] = 0.0;
                    k = [InferCell._birth_death(e, tm, g)[1] for g in eachindex(tm.states)];
                    k[1] == 0 && k[2] > 0))
    d.jump.p[slot] = 0.0
    base = snapshot(d)
    y0 = [base.jump.u[s] for s in tm.states]
    spec = CSMCSpec(tm, Int[]; sigma = 0.1, cap_floor = bridge_cap(40))
    @test InferCell._stepwise(base, spec)
    pieces = InferCell._birth_pieces(base, tm, base.jump.u, InferCell._NO_EVENTS, 0.0, 60.0)
    @test InferCell._forward_genes(pieces) == [1]
    # The model's own path from this state is a valid reference, with a finite weight.
    record_path!(d)
    for _ in 1:60
        handshake_step!(d)
    end
    y = [d.jump.u[s] for s in tm.states]
    path = only(window_events(recorded_path(d), 1))
    lw, _ = advance_window!(Xoshiro(1), restore(base), spec, y0, y, nothing; fixed = path)
    @test isfinite(lw)
    # Fresh particles reach y, and replaying one as the reference gives the same
    # driver, bitwise, and the same weight.
    nchecked = 0
    withfwd = nothing
    for seed in 1:4
        e = restore(base)
        lwe, ev = advance_window!(Xoshiro(seed), e, spec, y0, y, nothing)
        @test !isnan(lwe)
        isfinite(lwe) || continue
        nchecked += 1
        f = restore(base)
        lwf, evf = advance_window!(Xoshiro(99), f, spec, y0, y, nothing; fixed = ev)
        @test evf.times == ev.times && evf.reactions == ev.reactions
        @test lwf == lwe
        @test f.jump.u == e.jump.u && f.jump.p == e.jump.p
        # Gene 1 is simulated over the first 59 s, so it can die there.
        any(((t, j),) -> j == tm.deaths[1] && t < 59.0, zip(ev.times, ev.reactions)) &&
            (withfwd = ev)
    end
    @test nchecked > 0
    @test withfwd !== nothing
    # That path's weight, composed gene by gene without the sampler's masks: gene 2's
    # 60 s bridge and its last second at R_0, and both genes' last second at R_1.
    # Gene 1's first 59 s are the target's own law and cancel.
    ev = withfwd
    cap = spec.cap_floor
    walk = InferCell._only(ev, Set(tm.walk))
    p0 = InferCell._birth_pieces(base, tm, base.jump.u, walk, 0.0, 60.0)
    lp60 = log(InferCell._gene_transition(p0[2], 60.0, y0[2], y[2], cap))
    h = restore(base)
    cut = searchsortedfirst(ev.times, 59.0)
    InferCell._replay_events!(h, WindowEvents(ev.times[1:(cut - 1)], ev.reactions[1:(cut - 1)]), 59)
    c = [h.jump.u[s] for s in tm.states]
    lastwalk = InferCell._between(walk, 59.0, 60.0)
    p59 = InferCell._birth_pieces(h, tm, h.jump.u, lastwalk, 59.0, 1.0)
    lp1_prev = log(InferCell._gene_transition(p59[2], 1.0, c[2], y[2], cap))
    lp1_new = Ref(0.0)
    InferCell._last_step!(h, e -> begin
        p1 = InferCell._birth_pieces(e, tm, e.jump.u, lastwalk, 59.0, 1.0)
        lp1_new[] = sum(log(InferCell._gene_transition(p1[g], 1.0, c[g], y[g], cap)) for g in 1:2)
        WindowEvents(ev.times[cut:end], ev.reactions[cut:end])
    end)
    @test isfinite(lp60 + lp1_new[] - lp1_prev)
    lw, _ = advance_window!(Xoshiro(7), restore(base), spec, y0, y, nothing; fixed = ev)
    @test lw ≈ lp60 + lp1_new[] - lp1_prev rtol = 1e-12
end

# The second-by-second proposal's law, against the forward SSA (slow; KIM-242 review).
# With no transcripts bridged, every reaction of a window is free, so a fresh
# particle's window is a forward simulation proposed one handshake at a time:
# exchange, then that second's events at the fresh constants and drained counters.
# Its distribution of firings must be the model's. So the mean counts per window of
# charging (whose propensity reads the drained counters and the 1 s rebuild), of the
# walk and of initiation are compared with `handshake_step!`'s SSA from the same t = 0
# driver: each |z| (Welch) at most 4. ~25 CPU-min on one core.
if get(ENV, "INFERCELL_SLOW_TESTS", "false") == "true"
    @testset "second-by-second proposal against the SSA (slow)" begin
        Random.seed!(242_005)
        base = build_m13(; tspan = (0.0, 60.0), walk = M13X_WALK)
        tm = transcript_map(base, m13_models(; walk = M13X_WALK))
        labels = base.events.labels
        chg = findfirst(==(:TrnaChargingJump_1), labels)
        init = tm.walk[end - 2]
        walkset = Set(tm.walk)
        empty_spec = CSMCSpec(TranscriptMap(Int[], Int[], Int[]), Int[]; sigma = 0.1, cap_floor = 30)
        @test InferCell._stepwise(base, empty_spec)
        tally(rs) = [count(==(chg), rs), count(in(walkset), rs), count(==(init), rs)]
        R = 200
        prop = zeros(R, 3)
        ssa = zeros(R, 3)
        for i in 1:R
            e = restore(base)
            _, ev = advance_window!(Xoshiro(242_100 + i), e, empty_spec, Int[], Int[], nothing)
            prop[i, :] = tally(ev.reactions)
            d = restore(base)
            record_path!(d)
            Random.seed!(242_400 + i)
            for _ in 1:60
                handshake_step!(d)
            end
            ssa[i, :] = tally(recorded_path(d).reactions)
        end
        for j in 1:3
            se = sqrt(var(prop[:, j]) / R + var(ssa[:, j]) / R)
            se == 0 && @test mean(prop[:, j]) == mean(ssa[:, j])
            z = se == 0 ? 0.0 : (mean(prop[:, j]) - mean(ssa[:, j])) / se
            println("law test, count $j: proposal ", mean(prop[:, j]), ", SSA ", mean(ssa[:, j]),
                    ", z = ", round(z; digits = 2))
            @test abs(z) <= 4
        end
        @test mean(prop[:, 1]) > 1000            # charging is exercised at its full rate
    end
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

# KIM-265: the joint move for k_b and k_chg with their paths
# (src/organisms/coreA/noncentred.jl). The heavy Geweke run of the move is
# dev/scripts/m13_exact_mix/geweke_joint.jl's.
include(joinpath(@__DIR__, "..", "dev", "scripts", "m13_exact_mix", "geweke_joint.jl"))

# A scaled-down M13 chain state at a prior draw, with its data and paths drawn
# from p(X, y | θ), as a Geweke step starts.
function m13x_state(seed; ncells = 2, windows = 2)
    g = geweke_setup(; ncells, windows, N = 4)
    rng = Xoshiro(seed)
    cme, u, σ = geweke_prior(rng, g)
    gl, paths, latents, bases = geweke_data(rng, g, cme, u, σ)
    s = GibbsState(copy(cme), copy(u), σ, paths, latents, bases, 0, Xoshiro(seed + 1),
                   NamedTuple[])
    return gl, s
end

# Each transcript's births and deaths per window, which the data pin.
m13x_tx_counts(path, tm) =
    [count(in(js), w.reactions) for w in path, js in vcat([[b] for b in tm.births],
                                                           [[d] for d in tm.deaths])]

@testset "Joint rate–path move (KIM-265)" begin

@testset "the move's channels" begin
    gl, s = m13x_state(265_001)
    moves = joint_moves(gl)
    @test [mv.name for mv in moves] == [:k_chg, :k_b]
    labels = first(s.bases).events.labels
    chg, kb = moves
    # KIM-268: k_chg re-times charging, the translations whose rate constants read
    # charged tRNA, and translocation, which reads ptsG translation's product.
    @test labels[chg.channels] == [:TrnaChargingJump_1, :CoreATranslation_1,
                                   :CoreATranslation_2, :CoreATranslation_3]
    @test issubset(InferCell.block2_reactions(gl.models, labels, gl.tmap, :k_chg), chg.channels)
    @test sort(kb.channels) == sort(gl.tmap.walk)          # the whole walk and its fork
    # A reaction whose firings meet the data is never re-timed.
    @test_throws ArgumentError joint_channels(gl.models, labels, :k_chg;
                                              observed = chg.channels[2:2])
    @test issubset(InferCell.block2_reactions(gl.models, labels, gl.tmap, :k_b), kb.channels)
    # M0 has neither rate, so its chain makes no joint move.
    @test isempty(joint_moves(geweke_setup(; ncells = 1, windows = 1, N = 3, control = true)))
end

@testset "clocks and back at an unchanged θ" begin
    gl, s = m13x_state(265_002)
    labels = first(s.bases).events.labels
    T = size(gl.bulk, 2)
    nS = Dict{Symbol, Int}()
    for mv in joint_moves(gl), c in eachindex(s.paths)
        full = join_path(s.paths[c], labels)
        cl, ft, fk, lp, lat, slp = InferCell._nc_extract(s.bases[c], full, mv.channels, T,
                                                         gl.window, gl.rows, Xoshiro(1))
        nS[mv.name] = get(nS, mv.name, 0) + count(in(mv.channels), full.reactions)
        # Centred and S densities add to the replay's, and the latents are the chain's.
        d = restore(s.bases[c])
        @test lp + slp ≈ path_logdensity(replay!(d, full, T * gl.window; density = true)) rtol = 1e-12
        @test lat ≈ s.latents[c] rtol = 1e-12
        # Re-timed from the clocks at the same θ: the same path, density and latents.
        tt, rr, lp2, lat2 = InferCell._nc_retime(s.bases[c], ft, fk, mv.channels, cl, T,
                                                 gl.window, gl.rows)
        @test rr == full.reactions
        @test maximum(abs, tt .- full.times; init = 0.0) <= 1e-9 * 60T
        @test lp2 ≈ lp rtol = 1e-9
        @test lat2 ≈ lat rtol = 1e-9
    end
    @test nS[:k_chg] > 0 && nS[:k_b] > 0          # both moves have firings to re-time
end

@testset "a proposal keeps the data's transcripts and re-splits its windows" begin
    gl, s = m13x_state(265_003)
    labels = first(s.bases).events.labels
    T = size(gl.bulk, 2)
    for mv in joint_moves(gl), δ in (-0.5, 0.5)
        cme1 = copy(s.cme)
        cme1[mv.k] *= exp(δ)
        bases1 = InferCell._gibbs_bases(gl, cme1, s.u; threads = false)
        for c in eachindex(s.paths)
            full = join_path(s.paths[c], labels)
            cl, ft, fk = InferCell._nc_extract(s.bases[c], full, mv.channels, T, gl.window,
                                               gl.rows, Xoshiro(2))
            tt, rr, lp1, lat1 = InferCell._nc_retime(bases1[c], ft, fk, mv.channels, cl, T,
                                                     gl.window, gl.rows)
            p1 = JumpPath(tt, rr, labels)
            ws = window_events(p1, T; window = gl.window * first(bases1).interval)
            @test join_path(ws, labels).times == p1.times
            @test m13x_tx_counts(ws, gl.tmap) == m13x_tx_counts(s.paths[c], gl.tmap)
            # The centred firings are where they were.
            keep = .!in(mv.channels).(rr)
            @test tt[keep] == full.times[.!in(mv.channels).(full.reactions)]
            @test isfinite(lp1)
            # Round trip at θ′: the proposed path, re-extracted at the proposed θ, gives
            # back its centred density, its latents, its fixed firings and the clock
            # points it was timed from; with the S density it is the full replay's.
            cl2, ft2, fk2, lpb, latb, slpb = InferCell._nc_extract(bases1[c], p1, mv.channels,
                                                                   T, gl.window, gl.rows,
                                                                   Xoshiro(3))
            @test lpb ≈ lp1 rtol = 1e-9
            @test latb ≈ lat1 rtol = 1e-9
            @test ft2 == ft && fk2 == fk
            @test lpb + slpb ≈ path_logdensity(replay!(restore(bases1[c]), p1, T * gl.window;
                                                       density = true)) rtol = 1e-9
            for j in eachindex(mv.channels)
                n = length(cl2.points[j]) - 1           # the last point is a fresh residual
                @test cl2.points[j][1:n] ≈ cl.points[j][1:n] rtol = 1e-9
            end
        end
    end
end

@testset "the move accepts, and is the same threaded, unthreaded and resumed" begin
    # Two cells, so the threaded move really splits its cells across threads; one
    # window keeps this light, since the suite is near its time limit.
    gl, s0 = m13x_state(265_004; ncells = 2, windows = 1)
    accepted = Dict{Symbol, Int}()
    for mv in joint_moves(gl)
        s = deepcopy(s0)
        accepted[mv.name] = joint_rate_move!(s, gl, mv; proposals = 10, threads = false)
        @test all(isfinite, s.cme)
    end
    @test accepted[:k_chg] > 0 && accepted[:k_b] > 0
    # Two sweeps unthreaded, threaded, and resumed from a checkpoint after the first.
    sa, sb, sc = deepcopy(s0), deepcopy(s0), deepcopy(s0)
    for _ in 1:2
        gibbs_sweep!(sa, gl; threads = false, joint_proposals = 2)
        gibbs_sweep!(sb, gl; threads = true, joint_proposals = 2)
    end
    gibbs_sweep!(sc, gl; threads = false, joint_proposals = 2)
    sc = gibbs_resume(gibbs_checkpoint(sc), gl; threads = false)
    gibbs_sweep!(sc, gl; threads = false, joint_proposals = 2)
    for x in (sb, sc)
        @test x.cme == sa.cme && x.u == sa.u && x.σ == sa.σ
        @test all(x.paths[c][m].times == sa.paths[c][m].times
                  for c in eachindex(sa.paths) for m in eachindex(sa.paths[c]))
        @test x.latents == sa.latents
        @test [t.joint for t in x.trace] == [t.joint for t in sa.trace]
    end
    @test haskey(sa.trace[end].seconds, :joint)
    @test keys(sa.trace[end].joint) == (:k_chg, :k_b)
end

@testset "Geweke of the joint move, light run" begin
    # Two steps of one chain on one cell and one window, with the joint move as the
    # only update of k_b and k_chg: the machinery runs and every draw is finite. The
    # heavy run with the frozen rule is geweke_joint.jl's.
    g = geweke_setup(; ncells = 1, windows = 1, N = 3)
    draws, accepted = joint_chain(Xoshiro(265_005), g, 2, "joint_only")
    @test size(draws) == (3, 8)
    @test all(isfinite, draws)
    @test keys(accepted) ⊇ Set([:k_b, :k_chg])
end

end

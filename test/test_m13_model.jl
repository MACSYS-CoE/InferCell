# KIM-241: the M13 exact-check model — M0 with one origin, a DnaA threshold walk,
# gene copy number, and tRNA charging as one second-order jump reaction.

using ForwardDiff
using Random
using Test
using InferCell

@testset "KIM-241: the M13 model" begin
    @testset "with both switches off, M13 is M0 module for module" begin
        off = m13_models(replication = false, charging = :ode)
        m0 = m0_models()
        @test typeof.(off) == typeof.(m0)
        for (a, b) in zip(off, m0)
            @test states(a) == states(b)
            @test [(p.name, p.value, p.fixed) for p in parameters(a)] ==
                  [(p.name, p.value, p.fixed) for p in parameters(b)]
        end
        # Transcription keeps genes fixed by default, and reads nothing.
        tx = only(m for m in m0 if m isa CoreATranscription)
        @test !tx.copy_number && isempty(inputs(tx))
        @test any(s -> occursin("Genes are carried as a fixed quantity", s),
                  filter(x -> x isa String, reduction_notes(tx)))
    end

    @testset "the M13 dataset with the switches off is M0's, bitwise" begin
        # One cell: the 50-cell, 600 s replicate is hashed by
        # dev/scripts/m13_model/m0_fingerprint.jl (job 22123691).
        a = m0_dataset(16081; ncells = 1, horizon = 60.0)
        b = m13_dataset(16081; ncells = 1, horizon = 60.0, replication = false,
                        charging = :ode)
        for f in (:seeds, :noise_seed, :times, :species, :latent, :transcripts,
                  :observed, :sigma, :bulk, :bulk_seed)
            @test getproperty(a, f) == getproperty(b, f)
        end
        @test a.truth.values == b.truth.values
        # One switch alone is refused: its composition lacks one of M13_TARGETS.
        @test_throws ArgumentError m13_dataset(1; ncells = 1, horizon = 60.0,
                                               replication = false, charging = :jump)
        @test_throws ArgumentError m13_dataset(1; ncells = 1, horizon = 60.0,
                                               replication = true, charging = :ode)
    end

    ms = m13_models()
    jn = InferCell._block_names(ms, :jump)
    on = InferCell._block_names(ms, :ode)
    jidx(s) = findfirst(==(s), jn)

    @testset "composition: one transcription reading two gene copy numbers" begin
        @test count(m -> m isa CoreATranscription, ms) == 1
        @test count(m -> m isa CoreATranscriptDecay, ms) == 1
        tx = only(m for m in ms if m isa CoreATranscription)
        @test tx.copy_number
        @test inputs(tx) == [gene_state(g) for g in M0_GENES]
        @test !any(m -> m isa TrnaCharging, ms)
        @test count(m -> m isa TrnaPools, ms) == 1
        @test count(m -> m isa TrnaChargingJump, ms) == 1
        walk = only(m for m in ms if m isa DnaAOriginWalk)
        @test walk.sites == M13_WALK.sites
        @test M13_TARGETS == vcat(M0_TARGETS, [:k_b, :k_chg])
        free = Set(p.name for m in ms for p in parameters(m) if !p.fixed)
        @test all(in(free), M13_TARGETS)
        @test :M_trna_chg_c in on && :M_trna_c in on
        # Charging drains before translation at each handshake (5a51ee5): the hook
        # drains counters in composition order.
        ids = [nameof(typeof(m)) for m in ms]
        @test findfirst(==(:TrnaChargingJump), ids) + 1 == findfirst(==(:CoreATranslation), ids)
    end

    @testset "a composed fork copies both genes, and transcription doubles" begin
        # Fast walk and fork, so both genes are copied inside a few handshakes.
        Random.seed!(2411)
        d = build_m13(tspan = (0.0, 10.0), walk = (k_b = 50.0, k_f1 = 50.0, k_f2 = 50.0))
        tx = findall(l -> startswith(String(l), "CoreATranscription_"), d.events.labels)
        G = [jidx(gene_state(g)) for g in M0_GENES]
        @test d.jump.u[G] == [1, 1]
        before = [d.events.rates[i](d.jump.u, d.jump.p, d.jump.t) for i in tx]
        for _ in 1:5
            handshake_step!(d)
        end
        @test d.jump.u[G] == [2, 2]
        # No 60 s rebuild has run, so k_g is unchanged and only G_g moved.
        @test [d.events.rates[i](d.jump.u, d.jump.p, d.jump.t) for i in tx] == 2 .* before
    end

    @testset "the walk's propensities, at a fixed state, against a hand calculation" begin
        walk = DnaAOriginWalk(sites = 4, D0 = 10, k_D = 0.3, k_b = 0.02, k_u = 0.7,
                              k_f1 = 0.05, k_f2 = 0.04)
        @test states(walk) == [:DnaA, :oriC_000, :oriC_001, :oriC_002, :oriC_003, :fork_1, :fork_2,
                               gene_state(:JCVISYN3A_0779), gene_state(:JCVISYN3A_0607)]
        rx = reactions(walk)
        @test length(rx) == 1 + 3 + 3 + 1 + 2
        p = [0.02]
        u = [10, 0, 0, 1, 0, 0, 0, 1, 1]            # two DnaA bound
        rates = [r.rate(u, p, 0.0, nothing) for r in rx]
        @test rates[1] == 0.3                      # production
        @test rates[2:4] == [0.0, 0.0, 0.02 * 10]  # binding from oriC_2 only
        @test rates[5:7] == [0.0, 0.7, 0.0]        # tip unbinding from oriC_2
        @test rates[8] == 0.0                      # initiation needs oriC_3
        # Bind, then initiate: the token moves on and DnaA is used up.
        rx[4].affect!(u, nothing)
        @test u == [9, 0, 0, 0, 1, 0, 0, 1, 1]
        @test rx[8].rate(u, p, 0.0, nothing) == 0.02 * 9
        rx[8].affect!(u, nothing)
        @test u == [8, 0, 0, 0, 0, 1, 0, 1, 1]
        rx[9].affect!(u, nothing)                  # fork copies ptsG
        rx[10].affect!(u, nothing)                 # then GAPD
        @test u == [8, 0, 0, 0, 0, 0, 0, 2, 2]
        # Unbinding releases one DnaA and steps the token back.
        u = [5, 0, 1, 0, 0, 0, 0, 1, 1]
        rx[5].affect!(u, nothing)
        @test u == [6, 1, 0, 0, 0, 0, 0, 1, 1]
        # Initial conditions are found by name: with 26 sites only the free origin
        # starts at 1 (unpadded, oriC_1's `:oriC_10` would match state oriC_10).
        w26 = DnaAOriginWalk()
        @test states(w26)[2:4] == [:oriC_000, :oriC_001, :oriC_002]
        @test states(w26)[12] == :oriC_010
        @test !any(s -> Symbol(s, "0") in states(w26), states(w26))
        u0 = build_problem(AbstractSubModel[w26]; tspan = (0.0, 1.0)).prob.u0
        @test u0[2] == 1 && all(iszero, u0[3:(w26.sites + 3)])
    end

    @testset "transcription with copy number fires at k_g · G_g" begin
        tx = only(m for m in ms if m isa CoreATranscription)
        tx0 = CoreATranscription(; genes = tx.genes)
        n = length(tx.genes)
        p = collect(Float64, 1:2n)
        for (i, (r, r0)) in enumerate(zip(reactions(tx), reactions(tx0)))
            @test r.rate(nothing, p, 0.0, [2, 1]) == p[n + i] * (i == 1 ? 2 : 1)
            @test r0.rate(nothing, p, 0.0, nothing) == p[n + i]
        end
    end

    @testset "charging's propensity at 3 fixed states, against a hand calculation" begin
        m = TrnaChargingJump()
        r = only(reactions(m))
        k = derive_k_chg_count()
        @test k ≈ derive_k_chg() / corea_particles_per_mM() rtol = 1e-15
        for (nt, na, c1, c2) in ((1009.0, 73717.0, 0, 0), (412.0, 35783.0, 17, 17),
                                 (3.0, 27138.0, 5, 5))
            hand = k * max(nt - c1, 0) * max(na - c2, 0)
            got = r.rate([c1, c2], [k, nt, na], 0.0, nothing)
            @test hand == 0 ? got == 0 : abs(got - hand) / hand <= 1e-12
            @test got == charging_propensity(k, nt, na, c1, c2)
        end
        # The rebuild reads the pools as counts at the registry factor, unrounded.
        f = CHARGING_COUNT_FACTOR
        @test InferCell.rate_constants([k, 0.0, 0.0], 0.0, m, [0.05, 3.6529]) ==
              [0.05 * f, 3.6529 * f]
        # Differentiable in the pools, as route R1 (KIM-243) needs.
        @test ForwardDiff.derivative(
            x -> InferCell.rate_constants([k, 0.0, 0.0], 0.0, m, [x, 3.6529])[1], 0.05) == f
    end

    @testset "a composed M13 cell: charging reads its pools, and no pool goes negative" begin
        Random.seed!(241)
        d = build_m13(tspan = (0.0, 30.0))
        Random.seed!(241)
        ich = findfirst(==(:TrnaChargingJump_1), d.events.labels)
        it, ia = findfirst(==(:M_trna_c), on), findfirst(==(:M_atp_c), on)
        c1, c2 = jidx(:tRNA_chg), jidx(:ATP_chg)
        k = derive_k_chg_count()
        f = CHARGING_COUNT_FACTOR
        lowest = Inf
        for step in 1:30
            handshake_step!(d)
            # After a handshake the pools are what the rebuild read; the counters
            # hold the firings since. The composed propensity is the hand formula.
            nt = d.ode.u[it] * f
            na = d.ode.u[ia] * f
            hand = k * max(nt - d.jump.u[c1], 0) * max(na - d.jump.u[c2], 0)
            got = d.events.rates[ich](d.jump.u, d.jump.p, d.jump.t)
            @test hand == 0 ? got == 0 : abs(got - hand) / hand <= 1e-12
            # Never more firings than the uncharged pool holds, in whole particles
            # at the driver's live factor.
            @test d.jump.u[c1] <= d.ode.u[it] * d.factor + 1e-6
            lowest = min(lowest, d.ode.u[it], d.ode.u[ia])
        end
        @test lowest >= 0
        # The live factor never falls below the registry's, which is what makes a
        # count read at the registry factor no more than the pool holds.
        @test d.factor >= f
    end

    @testset "an M13 replicate reruns identically from its seed" begin
        a = m13_dataset(24101; ncells = 1, horizon = 60.0)
        b = m13_dataset(24101; ncells = 1, horizon = 60.0)
        @test first.(a.truth.values)[1:length(M13_TARGETS)] == M13_TARGETS
        @test a.latent == b.latent && a.bulk == b.bulk && a.transcripts == b.transcripts
        @test size(a.bulk) == (length(M0_PANEL), 1)
        @test :M_trna_chg_c in a.species && :DnaA in a.species
    end
end

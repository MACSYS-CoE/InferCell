# KIM-262 item 1: `simulate(M, θ; design, seed)` on the full cell, a synthetic dataset in
# InferCell's observation types. A 2-cell, 10-minute design, against the engine's own
# record of the same cells. No digest is pinned here: Pkg.test's forced bounds checks
# change the ODE step's roundoff (test_syn3a_engine.jl), so every comparison is between
# runs of one process.

using Test
using InferCell
using InferCell: syn3a_cell, syn3a_multipliers, SYN3A_PANEL
using Random: Xoshiro
using Statistics: mean

@testset "KIM-262: simulate on the full cell" begin
    M = syn3a_model()
    θ = [Symbol("PGI.kcatF") => 1.3, Symbol("translation_rate_restart.py:riboKcat") => 0.8]
    design = Syn3ADesign(; ncells = 2, horizon = 600)
    y = simulate(M, θ; design, seed = 262)

    @testset "the design" begin
        @test length(design.genes) == 455 && allunique(design.genes)
        @test design.panel == SYN3A_PANEL && length(SYN3A_PANEL) == 15
        # The reduced model's panel, less the two pools the full model's ODE does not hold.
        @test setdiff(M0_PANEL, SYN3A_PANEL) == [:M_trna_chg_c, :M_lac__L_e]
        @test all(s -> String(s) in M.ode_ids, SYN3A_PANEL)
        @test_throws ArgumentError Syn3ADesign(; ncells = 0, horizon = 600)
        @test_throws ArgumentError Syn3ADesign(; ncells = 2, horizon = 630)
        @test_throws ArgumentError Syn3ADesign(; ncells = 2, horizon = 600, every = 90)
        @test_throws ArgumentError Syn3ADesign(; ncells = 2, horizon = 600, every = 240)
        @test_throws ArgumentError Syn3ADesign(; ncells = 2, horizon = 600, sigma_b = -0.1)
        @test_throws ArgumentError Syn3ADesign(; ncells = 2, horizon = 600, panel = [:M_trna_chg_c])
        @test_throws ArgumentError Syn3ADesign(; ncells = 2, horizon = 600, genes = [:JCVISYN3A_9999])
    end

    @testset "the observation types" begin
        @test y.times == 60.0:60.0:600.0
        @test y.transcripts isa Array{Int, 3} && size(y.transcripts) == (2, 455, 10)
        @test y.bulk isa Matrix{Float64} && size(y.bulk) == (15, 10)
        @test y.noise isa NoiseModel
        @test [m.kind for m in y.noise.modalities] == [:lognormal, :poisson]
        @test y.sigma == design.sigma_b && length(y.seeds) == 2
        @test y.truth.values == θ
    end

    @testset "one stream alone" begin
        tx = simulate(M, Dict(); design = Syn3ADesign(; ncells = 1, horizon = 60, panel = Symbol[]), seed = 1)
        @test size(tx.bulk) == (0, 1) && only(tx.noise.modalities).kind === :poisson
        bulk = simulate(M, Dict(); design = Syn3ADesign(; ncells = 1, horizon = 60, genes = Symbol[]), seed = 1)
        @test size(bulk.transcripts) == (1, 0, 1) && only(bulk.noise.modalities).kind === :lognormal
        @test_throws ArgumentError Syn3ADesign(; ncells = 1, horizon = 60, genes = Symbol[], panel = Symbol[])
    end

    @testset "the cells are the engine's" begin
        mult = syn3a_multipliers(M; multipliers = θ)
        tx = [findfirst(==("M_RNA_$(g)_c"), M.names) for g in design.genes]
        pools = [findfirst(==(String(s)), M.names) for s in y.species]
        for c in 1:2
            job = syn3a_cell(y.seeds[c])
            r = simulate(M, mult; seed = job.seed, procid = job.procid, minutes = 11)
            @test y.transcripts[c, :, :] == r.record[tx, 2:end]
            @test y.latent[c, :, :] == r.record[pools, 2:end]
        end
        @test y.transcripts[1, :, :] != y.transcripts[2, :, :]
    end

    @testset "seeds" begin
        short = Syn3ADesign(; ncells = 2, horizon = 120, sigma_b = 0)
        a = simulate(M, θ; design = short, seed = 5)
        b = simulate(M, θ; design = short, seed = 5, threads = false)
        @test (a.seeds, a.transcripts, a.latent, a.bulk) == (b.seeds, b.transcripts, b.latent, b.bulk)
        @test simulate(M, θ; design = short, seed = 6).transcripts != a.transcripts
        # Without noise the bulk is the cells' mean, floored at one particle.
        rows = [findfirst(==(s), a.species) for s in short.panel]
        @test a.bulk ≈ max.(dropdims(mean(a.latent[:, rows, :]; dims = 1); dims = 1), 1.0) rtol = 1e-14
        # Given cells are the ones run.
        c = simulate(M, θ; design = short, seed = 9, cells = reverse(a.seeds))
        @test c.transcripts == a.transcripts[[2, 1], :, :]
        @test_throws ArgumentError simulate(M, θ; design = short, seed = 9, cells = a.seeds[1:1])
        @test_throws ArgumentError simulate(M, θ; design = short, seed = 9, cells = a.seeds[[1, 1]])
    end

    @testset "a seed fixes its cell" begin
        @test syn3a_cell(0) == (procid = 1, seed = 0)
        @test syn3a_cell(1_999) == (procid = 1_000, seed = 1)
        # One seed per cell, up to the last procid's last 32-bit seed, and no further.
        last_seed = 1000 * 2^32 - 1
        @test syn3a_cell(last_seed) == (procid = 1_000, seed = Int(typemax(UInt32)))
        @test_throws ArgumentError syn3a_cell(last_seed + 1)
        @test_throws ArgumentError syn3a_cell(-1)
        drawn = InferCell._cell_seeds(Xoshiro(1), 10_000, M)
        @test all(s -> 1000 * syn3a_cell(s).seed + syn3a_cell(s).procid - 1 == s, drawn)
        @test maximum(drawn) > 0.99 * last_seed && length(unique(syn3a_cell(s).procid for s in drawn)) > 990
    end

    @testset "θ by name" begin
        short = Syn3ADesign(; ncells = 1, horizon = 60)
        full = Symbol.(syn3a_param_names(M)) .=> syn3a_multipliers(M; multipliers = θ)
        a, b = simulate(M, θ; design = short, seed = 1), simulate(M, Dict(full); design = short, seed = 1)
        @test a.transcripts == b.transcripts && a.bulk == b.bulk
        @test_throws ArgumentError simulate(M, [:no_such => 1.0]; design = short, seed = 1)
        @test_throws ArgumentError simulate(M, [θ[1], θ[1]]; design = short, seed = 1)
    end
end

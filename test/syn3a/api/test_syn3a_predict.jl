# KIM-262 item 2: the native engine behind `predict`, on the full cell. The Spec's
# correctness check: at a point-mass posterior at the truth, `predict` reproduces a
# direct `simulate` with the same seeds, bit for bit, at baseline and under an
# intervention. The truth is away from the published values, every one of the model's
# 2,661 species is compared at every recorded minute, and the direct runs are called as
# a user would call them. Doubling time cannot be the check: no cell doubles in ten
# minutes, so both sides would be undefined.

using Test
using InferCell
using InferCell: syn3a_cell, syn3a_multipliers, syn3a_doubling, SYN3A_MIN_HEALTHY_HOOKS, Syn3ARun
using Random: Xoshiro
using Statistics: mean, var

const _KIM262_ATP = :M_atp_c
_kim262_atp(run) = run.record[76, end]                    # a Q defined in ten minutes: final ATP

_kim262_points(names, X) = PosteriorDraws(names, X, nothing, fill(1, size(X, 1)), collect(1:size(X, 1)),
                                          nothing, nothing, (kind = :test,))

@testset "KIM-262: predict on the full cell" begin
    M = syn3a_model()
    @test M.names[76] == String(_KIM262_ATP)
    names = [Symbol("PGI.kcatF"), Symbol("translation_rate_restart.py:riboKcat"), Symbol("MinCell_restart.py:rnaPolKcat")]
    truth = names .=> [1.3, 0.8, 1.2]
    point = _kim262_points(names, permutedims(last.(truth)))
    all_species = Symbol.(M.names)

    @testset "a point mass at the truth is a direct simulation, bit for bit" begin
        a = Knockdown(names[2], 0.6)
        p = predict(M, point; horizon = 600, n_cells = 2, quantity = _kim262_atp, intervention = a,
                    trajectory = all_species, rng = Xoshiro(262))
        @test p.forward === :native && p.horizon == 600.0
        @test size(p.seeds) == (2, 1, 1)
        seeds = p.seeds[:, 1, 1]
        design = Syn3ADesign(; ncells = 2, horizon = 600)
        arms = ((p.cells[1, 1], truth),
                (p.cells_intervened[1, 1], [n => (n === a.param ? v * (1 - a.dose) : v) for (n, v) in truth]))
        for (cells, θ) in arms
            y = simulate(M, θ; design, seed = 1, cells = seeds)
            tx = [findfirst(==(Symbol("M_RNA_$(g)_c")), all_species) for g in y.genes]
            pools = [findfirst(==(s), all_species) for s in y.species]
            for c in 1:2
                @test cells[c].failure === :none && cells[c].seed == seeds[c]
                tr = cells[c].trajectory
                @test tr.t == 0.0:60.0:600.0 && tr.species == all_species
                @test permutedims(tr.values)[tx, 2:end] == y.transcripts[c, :, :]
                @test permutedims(tr.values)[pools, 2:end] == y.latent[c, :, :]
                # The whole record, against the engine called on its own.
                job = syn3a_cell(seeds[c])
                r = simulate(M, syn3a_multipliers(M; multipliers = θ); job.seed, job.procid, minutes = 11)
                @test permutedims(tr.values) == r.record
                @test cells[c].q == r.record[76, end]
                # Q is the ATP count, and the cell's doubling is kept beside it.
                @test isequal(cells[c].accounts, syn3a_doubling(M, r))
            end
        end
        @test p.cells[1, 1][1].trajectory.values != p.cells_intervened[1, 1][1].trajectory.values
        @test p.effect[1, 1] == mean(b.q - a.q for (a, b) in zip(p.cells[1, 1], p.cells_intervened[1, 1]))
        @test [l.subject for l in p.provenance.reductions] == [:cme_kernel, :hook_ode_solver, :signed_counts]
        @test [s.name for s in p.provenance.skipped] == names
    end

    @testset "cell noise is not parameter variance" begin
        # Two equal rows have no parameter variance: what is left is the cells' noise.
        two = _kim262_points(names, repeat(permutedims(last.(truth)), 2))
        kw = (; horizon = 120, n_cells = 3, quantity = _kim262_atp, trajectory = [_KIM262_ATP])
        p = predict(M, two; kw..., rng = Xoshiro(3), threads = true)
        s = p.summary.uniform
        @test all(>(0), p.sigma2)
        @test s.mc ≈ mean(p.sigma2) / 3
        @test s.intrinsic_var ≈ mean(p.sigma2)
        @test variance_split(p).mc > 0
        @test all(>(0), trajectory_split(p, _KIM262_ATP).mc)
        @test length(trajectory_bands(p, _KIM262_ATP).t) == 3
        q = predict(M, two; kw..., rng = Xoshiro(3), threads = false)
        @test q.seeds == p.seeds && q.mu == p.mu && q.sigma2 == p.sigma2
    end

    @testset "row blocks combine to one prediction" begin
        X = [1.3 0.8 1.2; 1.1 0.9 1.0]
        post = _kim262_points(names, X)
        kw = (; horizon = 120, n_cells = 2, quantity = _kim262_atp, intervention = Knockdown(names[2], 0.5))
        blocks = [predict(M, post; kw..., draws = [i], rng = Xoshiro(10 + i)) for i in 1:2]
        c = combine_rows(blocks)
        @test c.forward === :native && c.draws == [1, 2]
        @test c.mu == vcat((b.mu for b in blocks)...) && c.effect == vcat((b.effect for b in blocks)...)
        @test c.summary.uniform.mean ≈ mean(c.mu)
        @test c.summary.uniform.mc ≈ mean(c.sigma2) / 2          # the cells' noise, not zero
        # Blocks on one rng share their cells.
        same = [predict(M, post; kw..., draws = [i], rng = Xoshiro(10)) for i in 1:2]
        @test_throws ArgumentError combine_rows(same)
    end

    @testset "interventions" begin
        kw = (; horizon = 60, quantity = _kim262_atp)
        zero_dose = predict(M, point; kw..., intervention = Knockdown(names[2], 0.0), rng = Xoshiro(4))
        @test zero_dose.effect == zeros(1, 1)
        # A constant the posterior does not name is knocked down from its published value.
        other = Symbol("PFK.kcatF")
        @test intervene(Knockdown(other, 0.5), M, truth) == vcat(truth, other => 0.5)
        @test intervene(Knockdown(names[1], 0.5), M, truth)[1] == (names[1] => 0.65)
        # The ptsG promoter, Knockdown's default, is not one of the full model's constants.
        @test_throws ArgumentError predict(M, point; kw..., intervention = Knockdown(; dose = 0.5))
    end

    @testset "doubling time" begin
        sa(v, hooks; stopped = 0, failure = nothing) = begin
            rec = zeros(Int32, M.n, length(v))
            rec[M.i_cellsa, :] = v
            Syn3ARun(1, 1, length(v), rec, Float64[], hooks, 0, UInt64(0), UInt64[], Float64[], stopped, failure)
        end
        ok, low = 60, SYN3A_MIN_HEALTHY_HOOKS - 1
        @test syn3a_doubling(M, sa([100, 150, 199, 200, 210], [ok, ok, ok, ok])) == (time = 180.0, failure = :none)
        @test syn3a_doubling(M, sa([100, 150, 199], [ok, ok])) === (time = NaN, failure = :not_doubled)
        # A collapse at or before the doubling is unhealthy; one after it is not.
        @test syn3a_doubling(M, sa([100, 150, 200, 210], [ok, low, ok])).failure === :collapsed
        @test syn3a_doubling(M, sa([100, 150, 200, 210], [ok, ok, low])) == (time = 120.0, failure = :none)
        @test syn3a_doubling(M, sa([100, 150, 160], [ok, low])).failure === :collapsed
        @test syn3a_doubling(M, sa([100, 150], [ok]; failure = (2, "Unstable"))).failure === :ode_failure
        @test syn3a_doubling(M, sa([100, 200], [ok]; failure = (2, "Unstable"))) == (time = 60.0, failure = :none)

        # A cell that broke off: its doubling or collapse, if it came first, still counts.
        doubling = InferCell._syn3a_doubling
        for broke in (:ode_failure, :engine_error)
            @test doubling([100, 150], [ok], broke).failure === broke
            @test doubling([100, 200], [ok], broke) == (time = 60.0, failure = :none)
            @test doubling([100, 150], [low], broke).failure === :collapsed
            @test doubling([100], Int[], broke).failure === broke
        end

        # The default Q. Nothing doubles in a minute, so every cell fails, and is counted.
        p = predict(M, point; horizon = 60, n_cells = 2, trajectory = [_KIM262_ATP], rng = Xoshiro(5))
        @test p.quantity === :doubling_time
        @test all(c -> c.failure === :not_doubled && isnan(c.q), p.cells[1, 1])
        @test p.n_ok == zeros(Int, 1, 1) && p.statuses[:failed] == 2
        @test all(c -> c.trajectory !== nothing, p.cells[1, 1])       # the run itself finished
    end

    @testset "a cell that breaks is a failed run, and the others are kept" begin
        # At 1e308 the RNA polymerase's rate overflows and the engine throws; PGI's fails
        # the ODE step instead.
        X = [1.3 0.8 1.2; 1.3 0.8 1e308; 1e308 0.8 1.2]
        for quantity in (_kim262_atp, :doubling_time), threads in (false, true)
            p = predict(M, _kim262_points(names, X); horizon = 60, n_cells = 2, quantity, threads,
                        trajectory = [_KIM262_ATP], rng = Xoshiro(6))
            fine = quantity === :doubling_time ? :not_doubled : :none
            @test [[c.failure for c in cs] for cs in p.cells[:, 1]] == [fill(f, 2) for f in (fine, :engine_error, :ode_failure)]
            @test all(c -> isnan(c.q) && c.trajectory === nothing, vcat(p.cells[2:3, 1]...))
            @test all(c -> occursin("the engine threw in minute 1", c.message), p.cells[2, 1])
            @test all(c -> c.trajectory !== nothing, p.cells[1, 1])
            @test [c.accounts.failure for cs in p.cells[:, 1] for c in cs] ==
                  repeat([:not_doubled, :engine_error, :ode_failure]; inner = 2)
            quantity === :doubling_time || @test p.n_ok == [2; 0; 0;;]
            @test trajectory_bands(p, _KIM262_ATP).n_failed == 4
        end
    end

    @testset "refusals" begin
        kw = (; horizon = 60, quantity = _kim262_atp)
        @test_throws ArgumentError predict(M, point; kw..., forward = :hybrid)
        @test_throws ArgumentError predict(M, point; kw..., forward = :mean_field)
        @test_throws ArgumentError predict(M, point; kw..., completion = :prior)
        @test_throws ArgumentError predict(M, point; kw..., delta = :ensemble)
        run = InferCell.CellRun(0, 1.0, :none, "", 0, NamedTuple[], Dict{Symbol, Float64}(), nothing)
        dc = DeltaCorrection(truth, 60.0, :q, _kim262_atp, Symbol[], UInt(0), [0], [run], run, 1.0,
                             0.0, 1, 0.0, nothing, InferCell.CellRun[], nothing, NaN)
        @test_throws "δ corrects the mean field" predict(M, point; kw..., delta = dc)
        V = ViabilityRule(; label = "toy", allow_clipped = true, min_viable_fraction = 0.5)
        @test_throws ArgumentError predict(M, point; kw..., viability = V)
        @test_throws ArgumentError predict(M, point; kw..., viability = V, n_viability_cells = 0,
                                           completion = :viability_conditioned_prior)
        @test_throws ArgumentError predict(M, point; kw..., horizon = 90)
        @test_throws ArgumentError predict(M, point; kw..., every = 60, trajectory = [:no_such])
        @test_throws ArgumentError predict(M, point; kw..., every = 45, trajectory = [_KIM262_ATP])
        @test_throws ArgumentError predict(M, point; horizon = 60, quantity = :lactate_out)
        @test_throws ArgumentError predict(M, _kim262_points([:no_such], ones(1, 1)); kw...)
        @test_throws ArgumentError predict(M, _kim262_points(names, fill(-1.0, 1, 3)); kw...)
        # Two draws' seeds that are one cell are refused before any runs.
        @test_throws ArgumentError InferCell._check_cells(M, reshape([3, 3 + 1000 * 2^32], 1, 1, 2))
        # And the full cell's forward is not the reduced model's.
        m0 = _kim262_points(M0_TARGETS, ones(1, length(M0_TARGETS)))
        @test_throws ArgumentError predict(m0_models(), m0; horizon = 60, forward = :native)
    end
end

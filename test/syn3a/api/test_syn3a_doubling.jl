# KIM-262: doubling time over whole cell cycles, the full cell's default Q. Gated
# (INFERCELL_SYN3A_TESTS=true) and run by doubling.slurm, as whole cycles take minutes.
#
#   - `syn3a_doubling` on procids 1–8, seed 1, to minute 180 gives the t_SA2 and the
#     health KIM-180 read from SpeedyCell's runs of the same cells (ensemble_cells.csv,
#     job 21839731). Procids 2 and 4 collapse and never double; procid 7 collapses at
#     minute 105 and passes twice its area at 163, so it has no doubling time;
#   - `predict` at the published values over 7,200 s gives each of its cells the doubling
#     time a direct run of that cell has, and the mean of those that doubled.

using Test
using InferCell
using InferCell: syn3a_cell, syn3a_doubling, simulate_cells
using Random: Xoshiro
using Statistics: mean

@testset "KIM-262: doubling time over whole cycles (gated)" begin
    M = syn3a_model()
    published = ones(length(syn3a_param_names(M)))
    csv = joinpath(@__DIR__, "..", "..", "..", "dev", "scripts", "fullcell_doubling_kim180", "results",
                   "ensemble", "ensemble_cells.csv")
    lines = split.(readlines(csv), ',')
    col(name) = findfirst(==(name), lines[1])
    rows = [r for r in lines[2:end] if parse(Int, r[col("procid")]) in 1:8 && r[col("seed")] == "1"]
    @test length(rows) == 8
    runs = simulate_cells(M, published, [(parse(Int, r[col("procid")]), 1) for r in rows]; minutes = 181)
    for (r, row) in zip(runs, rows)
        t, short = parse(Int, row[col("t_SA2")]), parse(Int, row[col("t_short")])
        @test Int(r.nevents) == parse(Int, row[col("nevents")])
        healthy = t >= 0 && (short < 0 || short > t)
        want = healthy ? (time = 60.0 * t, failure = :none) : (time = NaN, failure = short >= 0 ? :collapsed : :not_doubled)
        @test isequal(syn3a_doubling(M, r), want)
    end
    @info "KIM-262: doubling times" [syn3a_doubling(M, r) for r in runs]

    names = [Symbol("PGI.kcatF")]
    point = PosteriorDraws(names, ones(1, 1), nothing, [1], [1], nothing, nothing, (kind = :test,))
    p = predict(M, point; horizon = 7200, n_cells = 8, rng = Xoshiro(262))
    direct = simulate_cells(M, published, [(c.procid, c.seed) for c in syn3a_cell.(p.seeds[:, 1, 1])]; minutes = 121)
    want = [syn3a_doubling(M, r) for r in direct]
    @test isequal([(time = c.q, failure = c.failure) for c in p.cells[1, 1]], want)
    # These runs ended once each doubling time was settled. Recording a trajectory runs
    # them to the horizon, and a function Q does too; neither changes the doubling times.
    i_atp = findfirst(==("M_atp_c"), M.names)
    full = predict(M, point; horizon = 7200, n_cells = 8, trajectory = [:M_atp_c], rng = Xoshiro(262))
    @test full.seeds == p.seeds && isequal([c.q for c in full.cells[1, 1]], [c.q for c in p.cells[1, 1]])
    @test [c.failure for c in full.cells[1, 1]] == [c.failure for c in p.cells[1, 1]]
    @test all(c -> length(c.trajectory.t) == 121, full.cells[1, 1])
    @test any(b.minima != a.minima for (a, b) in zip(p.cells[1, 1], full.cells[1, 1]))   # they did end early
    atp = predict(M, point; horizon = 7200, n_cells = 8, quantity = run -> run.record[i_atp, end], rng = Xoshiro(262))
    @test [c.q for c in atp.cells[1, 1]] == [r.record[i_atp, 121] for r in direct]
    @test isequal([c.accounts for c in atp.cells[1, 1]], want)
    doubled = [w.time for w in want if w.failure === :none]
    @test p.n_ok[1, 1] == length(doubled) > 0
    @test p.summary.uniform.mean ≈ mean(doubled)
    @info "KIM-262: predict over a cycle" p.summary.uniform.mean p.statuses [c.failure for c in p.cells[1, 1]]
end

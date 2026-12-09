# KIM-261 items 2 and 3: whole cell cycles on the native engine, against SpeedyCell's
# digests at the pin, and its determinism: equal seeds give equal output, and a cell
# run on 8 threads gives what it gives serially. Gated (INFERCELL_SYN3A_TESTS=true) and
# run by test/run_syn3a_tests.slurm on 8 threads, outside Pkg.test's 3 h wall:
#
#   INFERCELL_SYN3A_TESTS=true julia --project --threads=8 test/syn3a/engine/test_syn3a_cycle.jl
#
# The digests are SpeedyCell's `output_digest` over everything `same_output` compares
# (event count, the counts at every recorded minute, every hook's span, hooks per
# minute, the smallest count, the early end), so an equal digest is the same cell to
# the bit:
#   - the golden digest of SpeedyCell's test/early_stop.jl (procid 2, seed 1, 6 minutes);
#   - KIM-56's results/check.csv: procids 1–6, seed 1, 181 minutes, ode_failure=:record,
#     each SpeedyCell's published-path digest (procids 2 and 4 collapse);
#   - engine_dump.jl's 3-minute runs at the defaults and at θ (fixtures/).

using Test
using InferCell
using InferCell: syn3a_model, syn3a_param_names, simulate, simulate_cells, syn3a_output_digest,
                 syn3a_same_output, syn3a_collapse_stop

const _SYN3A_CYCLE_REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))

@testset "KIM-261: whole cycles on the native engine (gated)" begin
    Threads.nthreads() >= 8 || @warn "serial == threaded wants 8 threads; this run has $(Threads.nthreads())"
    M = syn3a_model()
    ones838 = ones(length(syn3a_param_names(M)))
    dig(r) = string(syn3a_output_digest(r), base = 16, pad = 16)

    golden = simulate(M, ones838; seed = 1, procid = 2, minutes = 6)
    @testset "SpeedyCell's golden digest" begin
        @test golden.nevents == 5_168_483
        @test syn3a_output_digest(golden) == 0x4eec80217dcaa9cb
    end

    @testset "engine_dump.jl's runs, at the defaults and at θ" begin
        for file in ("engine_defaults.txt", "engine_theta.txt")
            lines = readlines(joinpath(@__DIR__, "fixtures", file))
            i = findfirst(==("[theta] 838"), lines)
            θ = parse.(Float64, lines[(i + 1):(i + 838)])
            j = findfirst(==("[run] 3"), lines)
            r = simulate(M, θ; seed = 1, procid = 1, minutes = 3)
            @test Int(r.nevents) == parse(Int, lines[j + 1])
            @test dig(r) == lines[j + 2]
            @test r.min_count == parse(Int, lines[j + 3])
        end
    end

    @testset "equal seeds, equal output" begin
        a = simulate(M, ones838; seed = 7, procid = 3, minutes = 4)
        b = simulate(M, ones838; seed = 7, procid = 3, minutes = 4)
        @test syn3a_same_output(a, b) && syn3a_output_digest(a) == syn3a_output_digest(b)
        c = simulate(M, ones838; seed = 8, procid = 3, minutes = 4)
        @test !syn3a_same_output(a, c)
    end

    @testset "an early stop ends a run on a prefix of the full one" begin
        st = simulate(M, ones838; seed = 1, procid = 2, minutes = 6, stop = (k, X, n) -> k == 3)
        @test st.stopped == 3
        @test st.record == golden.record[:, 1:4]
        @test st.spans == golden.spans[1:sum(st.hooks_per_minute)]
        @test st.hooks_per_minute == golden.hooks_per_minute[1:3]
        @test !syn3a_collapse_stop(3, nothing, 60) && syn3a_collapse_stop(3, nothing, 58)
    end

    # KIM-56's six 181-minute cells, threaded and then serially: each equals SpeedyCell's
    # digest, and the two equal each other.
    rows = [split(l, ',') for l in Iterators.drop(eachline(joinpath(_SYN3A_CYCLE_REPO, "dev", "scripts",
                                                                     "fullcell_params_kim56", "results", "check.csv")), 1)]
    jobs = [(parse(Int, r[1]), parse(Int, r[2])) for r in rows]
    minutes = only(unique(parse.(Int, getindex.(rows, 3))))
    runs = Dict{String, Vector{InferCell.Syn3ARun}}()
    for (label, threaded) in (("threaded", true), ("serial", false))
        t = time()
        runs[label] = simulate_cells(M, ones838, jobs; minutes, threaded, ode_failure = :record)
        @info "KIM-56's cells, $label on $(Threads.nthreads()) threads: $(round(time() - t, digits = 1)) s"
        @testset "KIM-56's cells against SpeedyCell, $label" begin
            for (r, row) in zip(runs[label], rows)
                @test dig(r) == row[4]
                @test Int(r.nevents) == parse(Int, row[9])
                @test any(<(InferCell.SYN3A_MIN_HEALTHY_HOOKS), r.hooks_per_minute) == (row[11] == "true")
            end
        end
    end
    @testset "serial == threaded" begin
        @test all(syn3a_same_output.(runs["serial"], runs["threaded"]))
    end
end

# KIM-236 item 4: the raw values behind each fixture that moves, so the old and new
# stacks can be compared value by value and each move given a measured cause.
# Diagnostic only; it asserts nothing. Each mode writes raw Float64 arrays
# (Int64 ndims, Int64 dims..., Float64 data) to <outdir>/<name>.bin, and
# compare_causes.py diffs two such directories.
#
#   julia --project=<tree> dev/scripts/kim236_stack/causes.jl <mode> <outdir>
#
# Modes:
#   rng      Base Random alone, no InferCell: scalar randexp, rand and randn after
#            Random.seed!(20260904) (the SSA fixture's seed), 10^6 each; randn from
#            MersenneTwister(4) (14.2's replay 3; the band seeds seed + r); and the 17
#            randn(Xoshiro(noise_seed), 50, 11) blocks m0_dataset(16_200_001)'s
#            observe_latent draws (its noise_seed is drawn as m0_dataset draws it).
#   txl      txl_reference's Tsit5 solve, its values and the solver's step counts
#   bursty   the Bursty SSA as test 2.6 runs it: event times, counts, and per
#            event the exponential variate a0(u_before) * Δt the step consumed
#   m0, corea_small, predict
#            the arrays baseline.jl hashes for that mode
using InferCell
using Random
using JumpProcesses: SSAStepper
using OrdinaryDiffEq: Tsit5, solve

function dump_arr(dir, name, a)
    open(joinpath(dir, name * ".bin"), "w") do io
        write(io, Int64(ndims(a)))
        foreach(d -> write(io, Int64(d)), size(a))
        write(io, collect(Float64, a))
    end
end

include_fixture(f) = include(joinpath(pkgdir(InferCell), "test", "fixtures", f))

function mode_rng(dir)
    Random.seed!(20260904)
    dump_arr(dir, "randexp", [randexp() for _ in 1:10^6])
    dump_arr(dir, "rand", [rand() for _ in 1:10^6])
    Random.seed!(20260904)
    dump_arr(dir, "randn", [randn() for _ in 1:10^6])
    mt = MersenneTwister(4)
    dump_arr(dir, "randn_mt4", [randn(mt) for _ in 1:10^6])
    rng = Xoshiro(16_200_001)
    draw_truth(rng, m0_models(); names = M0_TARGETS, purpose = :calibration)
    rand(rng, SIGMA_MET_PRIOR); rand(rng, UInt32, 50)
    noise_seed = Int(rand(rng, UInt32))
    x = Xoshiro(noise_seed)
    dump_arr(dir, "m0_noise_blocks", stack(vec(randn(x, 50, 11)) for _ in 1:17))
    println("m0 noise_seed ", noise_seed)
end

function mode_txl(dir)
    include_fixture("txl_reference.jl")
    prob = build_problem(TranscriptionTranslation(); tspan = (0.0, 50.0))
    sol = solve(prob, Tsit5(); saveat = Base.invokelatest(() -> TXL_REFERENCE_SAVEAT),
                abstol = Base.invokelatest(() -> TXL_REFERENCE_ABSTOL),
                reltol = Base.invokelatest(() -> TXL_REFERENCE_RELTOL))
    dump_arr(dir, "txl_u", reduce(hcat, sol.u))
    println("txl stats naccept ", sol.stats.naccept, " nreject ", sol.stats.nreject,
            " nf ", sol.stats.nf)
end

function mode_bursty(dir)
    include_fixture("ssa_reference.jl")
    seed, tspan, saveat = Base.invokelatest(() -> (SSA_REFERENCE_SEED, SSA_REFERENCE_TSPAN,
                                                   SSA_REFERENCE_SAVEAT))
    m = BurstyGeneExpression()
    prob = build_problem(m; tspan)
    p = collect(Float64, prob.prob.p)               # k_on, k_off, k_tx_burst, k_tl, γm, γp
    a0(u) = p[1] * (1 - u[1]) + p[2] * u[1] + p[3] * u[1] + p[5] * u[2] + p[4] * u[2] +
            p[6] * u[3]
    Random.seed!(seed)
    sol = solve(prob, SSAStepper(); saveat)
    U = reduce(hcat, sol.u)
    dump_arr(dir, "bursty_t", sol.t)
    dump_arr(dir, "bursty_u", U)
    # A jump is a save whose state differs from the save before it; the exponential
    # variate it consumed is a0(state before) times the time since the previous jump.
    E = Float64[]; tj = Float64[]; last = sol.t[1]
    for k in 2:length(sol.t)
        sol.u[k] == sol.u[k - 1] && continue
        push!(E, a0(sol.u[k - 1]) * (sol.t[k] - last)); push!(tj, sol.t[k]); last = sol.t[k]
    end
    dump_arr(dir, "bursty_E", E)
    dump_arr(dir, "bursty_tjump", tj)
    println("bursty saves ", length(sol.t), " jumps ", length(E))
end

function mode_dataset(dir, ds)
    for f in (:latent, :observed, :bulk, :transcripts)
        hasproperty(ds, f) && getproperty(ds, f) !== nothing &&
            dump_arr(dir, String(f), getproperty(ds, f))
    end
    println("species ", join(string.(ds.species), ","))
end

function mode_predict(dir)
    M = LAC_EXPORT_METER
    tx = [transcript_state(:JCVISYN3A_0779), transcript_state(:JCVISYN3A_0607)]
    ms = d11_models()
    nominal = nominal_parameter_values(metered(ms))
    rng = Xoshiro(94)
    θ = [nominal[t] * exp(0.05 * randn(rng)) for t in COREA_TARGETS]
    pd = PosteriorDraws(COREA_TARGETS, permutedims(θ), [0.3], [1], [1], nothing,
                        Dict(vcat(COREA_TARGETS .=> θ, :sigma_b => 0.3)), (kind = :test,))
    S = vcat([M, :M_gtp_c], tx)
    kd = Knockdown(; param = promoter_param(:JCVISYN3A_0779), dose = 0.3)
    full = predict(ms, pd; horizon = 120.0, n_cells = 2, rng = Xoshiro(7), threads = false,
                   trajectory = S, intervention = kd)
    dump_arr(dir, "theta", θ)
    for (i, c) in enumerate(full.cells[1, 1])
        dump_arr(dir, "cell$(i)_q", c.q)
        dump_arr(dir, "cell$(i)_trajectory", c.trajectory.values)
    end
    println("trajectory species ", join(string.(S), ","))
end

function main(mode, dir)
    mkpath(dir)
    println("commit ", readchomp(`git -C $(pkgdir(InferCell)) rev-parse --short HEAD`),
            " julia ", VERSION, " host ", gethostname(), " job ", get(ENV, "SLURM_JOB_ID", "none"))
    mode == "rng" ? mode_rng(dir) :
    mode == "txl" ? mode_txl(dir) :
    mode == "bursty" ? mode_bursty(dir) :
    mode == "m0" ? mode_dataset(dir, m0_dataset(16_200_001)) :
    mode == "corea_small" ? mode_dataset(dir, corea_dataset(17_200_001; ncells = 2,
                                                            horizon = 120.0)) :
    mode == "predict" ? mode_predict(dir) : error("unknown mode $mode")
end

main(ARGS...)

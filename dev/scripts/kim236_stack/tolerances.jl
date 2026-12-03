# KIM-236: the numbers behind the checks the stack change moved, on whichever stack
# runs it: 7.7's ulp ladder, 14.2 check 1b's moiety drift, 14.9 check 6's growth and
# KIM-99's density. Diagnostic only: it asserts nothing, so it prints what the tests
# compare.
#
#   julia --project dev/scripts/kim236_stack/tolerances.jl 77|77steps|142|142seeds <n>|149seeds <n>|149seed <s>|kim99
using Test, InferCell, JumpProcesses, Random, Logging, Printf
using OrdinaryDiffEq: Rodas5P, solve

# The test files lean on the suite's helper files (CoreAStub, LangevinBlock, …):
# include every one runtests.jl includes, in its order.
const TESTDIR = joinpath(pkgdir(InferCell), "test")
for f in unique(m.captures[1] for m in eachmatch(r"include\(\"([a-z_0-9]+\.jl)\"\)",
                                           read(joinpath(TESTDIR, "runtests.jl"), String)))
    startswith(f, "test_") || include(joinpath(TESTDIR, f))
end

function check77()
    # 7.7's own @info, with the vectors unabridged.
    global_logger(ConsoleLogger(stderr, Logging.Info; show_limited = false))
    include(joinpath(TESTDIR, "test_corea_pts_transport.jl"))
end

function check142()
    B_SEED = 1410
    ms = corea_models()
    pn = unique(Symbol[q.name for m in ms if formalism(m) === :ode
                       for q in InferCell.model_free_params(parameters(m))])
    lb = LangevinBlock(ms, pn)
    Random.seed!(B_SEED)
    d = build_corea(tspan = (0.0, 60.0))
    Random.seed!(B_SEED)
    fp = record_frozen_path(lb, ms, d, 60; h = 0.05)
    Ω = fp.Ω[end]
    for (label, kw) in (("partition", (;)), ("mutation min_particles=0", (; min_particles = 0)))
        b = langevin_band(lb, fp, [:M_atp_c, :M_pep_c]; n = 4, seed = 3, kw...)
        names = first(b.stats).moieties
        for (r, st) in enumerate(b.stats)
            excess = (st.drift .- st.booked) .* Ω       # the test asks for <= 1e-3
            k = argmax(excess)
            @printf("%s replay %d: max (drift-booked)*Ω = %.6g at %s (drift*Ω %.6g, booked*Ω %.6g); clamped %d frozen %.4f\n",
                    label, r, excess[k], names[k], st.drift[k] * Ω, st.booked[k] * Ω,
                    st.clamped, st.frozen)
        end
    end
end

# 7.7 at each rung of its ladder: the solver's step counts, and each carrier's
# sum residual in ulps at each of the 11 saves (the test takes the maximum), then at
# the tightest rung over every step the solver took, to see how it accumulates.
function steps77()
    global_logger(ConsoleLogger(stderr, Logging.Warn))     # the testset runs quietly
    try   # on the new stack 7.7 fails, and the file's testset throws at its end
        include(joinpath(TESTDIR, "test_corea_pts_transport.jl"))
    catch err
        e = err isa LoadError ? err.error : err
        e isa Test.TestSetException || rethrow()
    end
    Base.invokelatest(steps77_body)      # the include defined what the body calls
end

function steps77_body()
    models = [Main.HeldMetabolites(), PtsTransport()]
    ladder = [(1e-4, 1e-2), (1e-6, 1e-4), (1e-8, 1e-6), (1e-10, 1e-8), (1e-12, 1e-10),
              (1e-14, 1e-12)]
    ulps(sol, i, j) = (s0 = sol.u[1][i] + sol.u[1][j];
                       [abs((u[i] + u[j]) - s0) / eps(s0) for u in sol.u])
    for (a, r) in ladder
        sol = Main.integrate_pts(models; abstol = a, reltol = r)
        st = sol.stats
        @printf("rung abstol %.0e: naccept %d nreject %d nf %d njacs %d\n",
                a, st.naccept, st.nreject, st.nf, st.njacs)
        for (unphos, phos, _) in Main.PTS_CARRIERS
            i, j = Main._gidx(models, unphos), Main._gidx(models, phos)
            println("  ", unphos, " ulps at saves ", Int.(round.(ulps(sol, i, j))))
        end
    end
    prob = build_problem(models; tspan = (0.0, 600.0))
    sol = solve(prob, Rodas5P(); abstol = 1e-14, reltol = 1e-12)   # every step saved
    println("tightest rung, every step: ", length(sol.t), " saves")
    for (unphos, phos, _) in Main.PTS_CARRIERS
        i, j = Main._gidx(models, unphos), Main._gidx(models, phos)
        u = ulps(sol, i, j)
        k = argmax(u)
        @printf("  %s max %.0f ulps at step %d of %d (t = %.3f s); at the end %.0f\n",
                unphos, u[k], k, length(u), sol.t[k], u[end])
    end
end

# 14.2 check 1b's two arms over many replays, to size the slack on `drift <= booked`:
# per replay and moiety, the drift, what was booked and the excess, in particles,
# and the signed leak at the last handshake, w·(u - u_ref) - booked. Replays are
# MersenneTwister(3 + r), r = 1:n, so the test's four are the first four.
function check142seeds(n)
    B_SEED = 1410
    ms = corea_models()
    pn = unique(Symbol[q.name for m in ms if formalism(m) === :ode
                       for q in InferCell.model_free_params(parameters(m))])
    lb = LangevinBlock(ms, pn)
    Random.seed!(B_SEED)
    d = build_corea(tspan = (0.0, 60.0))
    Random.seed!(B_SEED)
    fp = record_frozen_path(lb, ms, d, 60; h = 0.05)
    Ω = fp.Ω[end]
    W = langevin_moieties(lb)
    println("arm\treplay\tmoiety\tdrift_p\tbooked_p\texcess_p\tleak_end_p\tclamped")
    for (arm, mp) in (("partition", InferCell.CONTINUUM_MEDIAN), ("mutation", 0))
        for r in 1:n
            tr, st = replay(lb, fp, MersenneTwister(3 + r); min_particles = mp)
            for (j, (m, w)) in enumerate(W)
                leak = w' * (tr[end] .- fp.u_ref[end]) - st.booked[j]
                @printf("%s\t%d\t%s\t%.9g\t%.9g\t%.6g\t%.6g\t%d\n", arm, r, m,
                        st.drift[j] * Ω, st.booked[j] * Ω, (st.drift[j] - st.booked[j]) * Ω,
                        leak * Ω, st.clamped)
            end
            flush(stdout)
        end
    end
end

# 14.9 check 6 asserts `growth_report(d).fractional > 1.0` after 60 handshakes of
# `build_corea`. Its jumps draw from the global RNG. Until e2205e4 the test did not seed
# it, so the testset ran on whatever seed the process started with; it now seeds with
# B_SEED (1410). Here: the same body at seeds 1:n (`149seeds n`) or at one seed
# (`149seed s`), and the fractional growth each one ends at.
check149seeds(n) = check149seeds(1:n)
function check149seeds(seeds::AbstractVector)
    println("seed\tfractional\tminus_one")
    for s in seeds
        Random.seed!(s)
        d = build_corea(tspan = (0.0, 60.0))
        for _ in 1:60
            handshake_step!(d)
        end
        g = growth_report(d)
        @printf("%d\t%.12g\t%.6g\n", s, g.fractional, g.fractional - 1)
        flush(stdout)
    end
end

# KIM-99's density test (test/test_corea_mixed.jl) holds the reduced model's route (ii)
# log-density to its fixture. Here: |ℓ(x) − fixture| at the fixture's four x, on
# whichever stack runs it, with the CPU. It measured the gap that set the bound to 1e-8
# on every machine (jobs 22259234, 22259235; Decision log 2026-12-04).
function check_kim99()
    include(joinpath(TESTDIR, "fixtures", "route_ii_density_kim99.jl"))
    Base.invokelatest() do
        ds = corea_dataset(17_200_001; ncells = 2, horizon = 120.0, targets = COREA_TARGETS)
        s = mixed_setup(ds; models = d11_models(), targets = COREA_TARGETS)
        mixed_parameter_names(s) == ROUTE_II_DENSITY_NAMES || error("names differ")
        println("julia ", VERSION, " cpu ", Sys.cpu_info()[1].model)
        println("x\tfixture\tnow\tabs_diff")
        for (i, (x, ℓ)) in enumerate(zip(ROUTE_II_DENSITY_X, ROUTE_II_DENSITY))
            v = mixed_logdensity(s, x)
            @printf("%d\t%s\t%s\t%.3g\n", i, repr(ℓ), repr(v), abs(v - ℓ))
        end
    end
end

const MODES = "77, 77steps, 142, 142seeds <n>, 149seeds <n>, 149seed <s> or kim99"
ARGS[1] == "142seeds" ? check142seeds(parse(Int, ARGS[2])) :
ARGS[1] == "149seeds" ? check149seeds(parse(Int, ARGS[2])) :
ARGS[1] == "149seed" ? check149seeds([parse(Int, ARGS[2])]) :
ARGS[1] == "kim99" ? check_kim99() :
ARGS[1] == "77" ? check77() : ARGS[1] == "77steps" ? steps77() : ARGS[1] == "142" ? check142() :
error("mode: ", MODES)

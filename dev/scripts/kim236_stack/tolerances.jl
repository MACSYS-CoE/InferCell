# KIM-236 item 4: the numbers behind the two tolerance checks KIM-235 saw move,
# 7.7's ulp ladder and 14.2 check 1b's moiety drift, on whichever stack runs it.
# Diagnostic only: it asserts nothing, so it prints what the tests compare.
#
#   julia --project dev/scripts/kim236_stack/tolerances.jl 77|142
using Test, InferCell, JumpProcesses, Random, Logging, Printf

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

ARGS[1] == "77" ? check77() : ARGS[1] == "142" ? check142() : error("77 or 142")

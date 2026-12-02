# KIM-226, read after the merge (job 22008621): R̂ and bulk ESS of the fits the m0_v6
# table rests on (v6, control_v6, frozen_v6, and AV6's archived v6). The merge's own
# convergence line covers the 50 replicates only. Uses esl.jl's helpers unchanged.
#   julia --project dev/scripts/m0_emulated_sl/convergence_v6.jl <outdir> > <outdir>/convergence_v6.md
include(joinpath(@__DIR__, "esl.jl"))

function convergence_v6(out)
    pn = ["S_0607", "S_0779", "krnadeg", "ENO", "FBA", "sigma_b"]
    println("Commit `", COMMIT, "` (job ", slurm_job(), "). R̂ and bulk ESS per parameter, 2 chains × ", NDRAW, " draws.\n")
    println("| fit | ", join(pn, " | "), " | worst R̂ | smallest ESS |")
    println("|---|", repeat("---|", length(pn) + 2))
    fits = [("v6 (R4)", () -> esl_draws(out, "v6")), ("control_v6", () -> esl_draws(out, "control_v6")),
            ("frozen_v6", () -> esl_draws(out, "frozen_v6")), ("AV6 v6 (archive)", () -> av6_draws(:v6))]
    for (name, get) in fits
        rh, es = diagnostics(get())
        cells = [@sprintf("%.3f / %.0f", rh[i], es[i]) for i in eachindex(pn)]
        println("| ", name, " | ", join(cells, " | "), @sprintf(" | %.3f | %.0f |", maximum(rh), minimum(es)))
    end
end

convergence_v6(ARGS[1])

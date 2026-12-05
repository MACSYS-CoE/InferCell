# KIM-245: every stage of check.jl at SMOKE sizes, in one process, on the login node:
#
#   SMOKE=1 julia --project dev/scripts/m13_exact_check/smoke.jl <outdir outside the worktrees>
#
# data (2 SBC, 1 reference), select, two exact chains run 1 sweep then resumed to 2
# (the pilot's first jobs), prep and chains for both arms on all three fits, project,
# sbc and compare (at EXACT_LENGTH="0 2"). SMOKE uses its own seed ranges, outside every
# frozen one, 1 MAP iteration and 2 + 2 NUTS steps at tree depth 2. A plumbing check,
# not a result. A rerun skips the stages whose output is already there.
ENV["SMOKE"] == "1" || error("run with SMOKE=1")
ENV["EXACT_LENGTH"] = "0 2"
include(joinpath(@__DIR__, "check.jl"))
out = ARGS[1]
for r in 1:NSBC
    isfile(data_file(out, "sbc_$r")) || main(["data", "sbc", string(r), out])
end
isfile(data_file(out, "ref_1")) || main(["data", "ref", "1", out])
isfile(selected_file(out)) || main(["select", out])
for c in 1:NCHAIN_EXACT
    main(["exact", "1", string(c), "1", out])
    main(["exact", "1", string(c), "2", out])     # resumes
end
for arm in ("ca", "pm"), fit in vcat(["sbc_$r" for r in 1:NSBC], ["ref_1"])
    isfile(prep_file(out, arm, fit)) || main(["prep", arm, fit, out])
    for c in 1:nchains(fit)
        isfile(chain_file(out, arm, fit, c)) || main(["chain", arm, fit, string(c), out])
    end
end
main(["project", out])
main(["sbc", out])
main(["compare", out])
println("smoke: every stage ran")

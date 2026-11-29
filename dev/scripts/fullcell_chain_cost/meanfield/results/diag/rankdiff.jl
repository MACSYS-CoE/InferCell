# KIM-227 diagnostic: where the recomputed ranking first differs from KIM-195's run2/ranking.jls.
include("/fred/oz022/tkimpson/InferCell/.claude/worktrees/kim-227-run/dev/scripts/fullcell_chain_cost/meanfield/levers.jl")
function rankdiff(m)
    r = rank_blocks(m)
    k = deserialize(joinpath(K195_RUN, "ranking.jls"))
    for (nm, a, b, fl) in (("ge", r.ge, k.ge, r.cme_flux), ("met", r.met, k.met, [r.kflux[i] for i in r.met]))
        d = findfirst(i -> a[i] != b[i], eachindex(a))
        println(nm, ": length ", length(a), " vs ", length(b), "; first difference at rank ", d,
                "; top 40 equal ", a[1:40] == b[1:40], "; same set ", sort(a) == sort(b))
        d === nothing && continue
        nd = count(i -> a[i] != b[i], eachindex(a))
        println("  positions differing: ", nd)
        if nm == "ge"
            for i in max(1, d - 2):min(length(a), d + 3)
                println(@sprintf("  rank %d: now %d (flux %.17g), KIM-195 %d (flux now %.17g)", i, a[i], fl[a[i]], b[i], fl[b[i]]))
            end
        else
            for i in max(1, d - 2):min(length(a), d + 3)
                println(@sprintf("  rank %d: now %d (flux %.17g), KIM-195 %d (flux now %.17g)", i, a[i], r.kflux[a[i]], b[i], r.kflux[b[i]]))
            end
        end
    end
end
const M = load_model(); MODEL_REF[] = M
invokelatest(rankdiff, M)

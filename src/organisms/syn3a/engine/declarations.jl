# What the native engine departs from (KIM-261), for T2 (KIM-240).
#
# route_declarations(e::Syn3AEngine) -> Vector{ReductionLabel}. A comment, not a
# docstring: `route_declarations` is exported, and the docs build (checkdocs = :exports)
# fails on a documented method that no API page includes.
#
# Against SpeedyCell at the pin the engine departs in nothing: on the published path and
# on the parameterised one its output equals SpeedyCell's bit for bit (the golden digest
# and KIM-56's six 181-minute cells, test/syn3a/engine/test_syn3a_cycle.jl), and every
# component check at fixed states passes at 1e-12 (test_syn3a_engine.jl). So the list of
# its departures from SpeedyCell is empty. What it declares instead are the departures
# from the published model (Minimal_Cell at db048ac on Lattice Microbes) it inherits from
# SpeedyCell, as SpeedyCell documents them (syn3a-ensemble spec §3, "Hooks happen only at
# events" and the uint32 divergence, and its checks C2 and C4), each saying it is
# SpeedyCell's, so that T2 sees them on this route.
function route_declarations(e::Syn3AEngine)
    return [
        ReductionLabel(:formalism, :cme_kernel,
            "the CME runs as exact SSA on InferCell.SSA (the direct method with two-level " *
            "selection, one Philox stream per seed and procid), where the published model " *
            "runs Lattice Microbes' GillespieDSolver with an unseeded generator: the same " *
            "process, equal in distribution and not trajectory by trajectory; SpeedyCell's " *
            "choice (its check C4)"),
        ReductionLabel(:formalism, :hook_ode_solver,
            "the hook's 146-species ODE is integrated by FBDF with a sparse KLU " *
            "factorization at rtol $(SYN3A_ODE_RTOL), atol $(SYN3A_ODE_ATOL) mM, where the " *
            "published model calls scipy's lsoda at the same tolerances; SpeedyCell's " *
            "choice (its check C2, docs/ode-solver-choice.md)"),
        ReductionLabel(:rounding_policy, :signed_counts,
            "a count that a writeback or a payment takes below zero stays negative, where " *
            "the published model writes counts through a uint32 view and −1 wraps to " *
            "2³² − 1; SpeedyCell's choice (its documented uint32 divergence; seen only in " *
            "dead cells)"),
    ]
end

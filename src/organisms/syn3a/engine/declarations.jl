# What the native engine departs from (KIM-261), for T2 (KIM-240).
#
# route_declarations(e::Syn3AEngine) -> Vector{ReductionLabel}. A comment, not a
# docstring: `route_declarations` is exported, and the docs build (checkdocs = :exports)
# fails on a documented method that no API page includes.
#
# Against SpeedyCell at the pin the engine departs in nothing that reaches a result: on
# the published path and on the parameterised one its output equals SpeedyCell's bit for
# bit (the golden digest, `test/syn3a/engine/`), and every component check at fixed
# states passes at 1e-12. What it shares with SpeedyCell, and SpeedyCell departs from the
# published model (Minimal_Cell at db048ac on Lattice Microbes) in, is declared here, so
# that T2 lists every departure from the published model the engine's results carry.
# Each label says it is SpeedyCell's too.
function route_declarations(e::Syn3AEngine)
    return [
        ReductionLabel(:formalism, :hook_ode_solver,
            "the hook's 146-species ODE is integrated by FBDF with a sparse KLU " *
            "factorization at rtol $(SYN3A_ODE_RTOL), atol $(SYN3A_ODE_ATOL) mM, where the " *
            "published model calls scipy's lsoda; SpeedyCell's choice, checked against " *
            "the reference's lsoda step (its docs/ode-solver-choice.md, check C2)"),
        ReductionLabel(:rounding_policy, :signed_counts,
            "a count that a writeback or a payment takes below zero stays negative, where " *
            "the published model writes counts through a uint32 view and −1 wraps to " *
            "2³² − 1; SpeedyCell's choice (its CellRun.negatives)"),
    ]
end

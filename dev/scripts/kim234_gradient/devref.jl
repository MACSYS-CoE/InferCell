# KIM-234, check (f): KIM-227's script (dev/scripts/fullcell_chain_cost/meanfield/levers.jl
# with adjoint.jl, on KIM-195's model.jl and route_cost_meanfield.jl), loaded unchanged
# into module `MF` on main's stack, in the same process as src's gradient (Decision log
# (from 2026-12-05), 2026-12-20).
#
# Those files were written for KIM-195's pins (LinearSolve 3, OrdinaryDiffEq 6). A few
# top-level statements reach LinearSolve 3's internals for KIM-184's dual linear solve,
# which the adjoint does not use, and do not load on LinearSolve 5. They are dropped as
# the files are included (`_kim234_drop`); every other statement is evaluated as written.
# The dropped statements are printed when the module loads, so the record shows them.

module MF

const DROPPED = String[]

"Whether a top-level statement is one of the LinearSolve-3-only ones (see header)."
function _kim234_drop(s::AbstractString)
    return occursin("get_extension(LinearSolve", s) ||          # const KLU, const LSFD
           occursin("LSFD.DualAbstractLinearProblem", s) ||     # SciMLBase.init on the dual problem
           occursin("LinearSolve.needs_concrete_A", s)          # a LinearSolve 3 trait
end

function _kim234_map(ex)
    if ex isa Expr && ex.head === :call && ex.args[1] === :include
        return :(Base.include($_kim234_map, $(@__MODULE__), $(ex.args[2])))
    end
    s = string(ex)
    if _kim234_drop(s)
        push!(DROPPED, first(split(s, '\n')))
        return nothing
    end
    return ex
end

Base.include(_kim234_map, @__MODULE__, joinpath(@__DIR__, "..", "fullcell_chain_cost", "meanfield", "levers.jl"))

end

println("devref: KIM-227's script loaded; dropped statements:")
foreach(s -> println("  ", s), MF.DROPPED)

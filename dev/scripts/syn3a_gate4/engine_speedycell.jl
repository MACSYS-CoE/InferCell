# KIM-239: SpeedyCell at the pin behind cells.jl's four functions, through KIM-56's adapter
# (which refuses any other commit, a dirty tree or other parameter names). The published
# constants run on the published path (params = nothing), as the published model does.
include(joinpath(HERE, "..", "fullcell_params_kim56", "adapter.jl"))

struct Engine
    m::CellModel
    names::Vector{String}
end
load_engine() = Engine(CellModel(), param_names())
species_names(g::Engine) = g.m.cme.species
start_counts(g::Engine, procid) = initial_counts(g.m, procid)
params_of(g::Engine, u) = u === nothing ? nothing : params_from_vector(g.m, exp.(u); names = g.names)
run_one(g::Engine, P, procid, seed, minutes, stop) =
    run_cell(g.m, procid; seed, minutes, params = P, ode_failure = :record, stop)
digest(r) = output_digest(r)
engine_meta() = "engine SpeedyCell, syn3a_ensemble_git $(readchomp(`git -C $SYN3A rev-parse HEAD`))"

# KIM-239: InferCell's native engine (KIM-261) behind cells.jl's four functions.
using InferCell
using InferCell: syn3a_model, syn3a_engine, syn3a_param_names, syn3a_initial_counts, syn3a_output_digest

struct Engine
    M::InferCell.Syn3AModel
    e::InferCell.Syn3AEngine
    names::Vector{String}
end
function load_engine()
    M = syn3a_model()
    return Engine(M, syn3a_engine(M), collect(String, syn3a_param_names(M)))
end
species_names(g::Engine) = g.M.names
start_counts(g::Engine, procid) = syn3a_initial_counts(g.e, procid)
params_of(g::Engine, u) = u === nothing ? ones(length(g.names)) : exp.(u)
run_one(g::Engine, θ, procid, seed, minutes, stop) =
    InferCell.simulate(g.M, θ; seed, procid, minutes, stop, ode_failure = :record)
digest(r) = syn3a_output_digest(r)
engine_meta() = "engine InferCell"

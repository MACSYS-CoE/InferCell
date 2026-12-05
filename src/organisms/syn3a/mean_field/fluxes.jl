# The full syn3A model's 175 ODE fluxes (mM/s), generated from the vendored
# `params/ode_reactions.csv` as SpeedyCell's `ODE/params.jl` generates its
# `flux_params!`, and as KIM-195's `model.jl` did (KIM-233). Each named constant is a
# token `K__i`, read from a runtime vector `k`; each `N__<id>` is an enzyme
# concentration `p`; media are literals from `ode/parameters.csv`.
#
# The function is generated here, by top-level code, when InferCell is precompiled, and
# `include_dependency` recompiles InferCell when a table it reads changes. Nothing is
# generated at run time, so the right-hand side calls it directly: no `@eval` and no
# `invokelatest` in the solve.

const _SYN3A_FLUX_FILES = (joinpath(SYN3A_MODEL_DIR, "ode", "species.csv"),
                           joinpath(SYN3A_MODEL_DIR, "ode", "parameters.csv"),
                           joinpath(SYN3A_MODEL_DIR, "params", "ode_reactions.csv"))
foreach(include_dependency, _SYN3A_FLUX_FILES)

# A rate string's expression with its identifiers bound: an ODE species to `y[slot]`, a
# medium to its value, `N__<id>` to `p[k]` (k its rank among the enzyme nodes) and
# `K__<i>` to `k[i]`. An n-ary call is nested left to right, as Python evaluates a*b*c.
function _syn3a_bind_flux(ex, slot, param, enz)
    if ex isa Symbol
        s = String(ex)
        haskey(slot, s) && return :(y[$(slot[s])])
        haskey(param, s) && return param[s]
        m = match(r"^N__(\d+)$", s)
        m === nothing || return :(p[$(enz[parse(Int, m.captures[1])])])
        m = match(r"^K__(\d+)$", s)
        m === nothing || return :(k[$(parse(Int, m.captures[1]))])
        error("unknown identifier $s in a rate")
    elseif ex isa Expr
        ex.head == :call || error("unexpected expression $ex")
        f = ex.args[1]
        f in (:+, :-, :*, :/) || error("unexpected operator $f in a parameterised rate")
        args = map(e -> _syn3a_bind_flux(e, slot, param, enz), ex.args[2:end])
        out = Expr(:call, f, args[1], args[2:min(2, end)]...)
        for x in args[3:end]
            out = Expr(:call, f, out, x)
        end
        return out
    else
        ex isa Real || error("unexpected literal $ex")
        return ex
    end
end

function _syn3a_species_read(ex, acc = Int[])
    if ex isa Expr
        if ex.head == :ref && ex.args[1] === :y
            push!(acc, ex.args[2])
        else
            foreach(a -> _syn3a_species_read(a, acc), ex.args)
        end
    end
    return acc
end

"""
    _syn3a_flux_exprs(path = params/ode_reactions.csv) -> (exprs, ode_ids, enzyme_nodes)

Each ODE reaction's flux expression from the rate column of `path`, with the ODE
species in odecell order and the enzyme nodes in ascending order. The published
`ode/reactions.csv`, whose constants are literals, has the same format.
"""
function _syn3a_flux_exprs(path = _SYN3A_FLUX_FILES[3])
    sp = sort(_syn3a_csvrows(_SYN3A_FLUX_FILES[1]; limit = 5); by = r -> parse(Int, r[1]))
    ids = String[r[2] for r in sp]
    slot = Dict(s => i for (i, s) in enumerate(ids))
    param = Dict(String(r[1]) => parse(Float64, r[2]) for r in _syn3a_csvrows(_SYN3A_FLUX_FILES[2]; limit = 3))
    prx = sort(_syn3a_csvrows(path; limit = 4); by = r -> parse(Int, r[1]))
    enzyme_nodes = sort(unique(parse(Int, m.captures[1]) for r in prx for m in eachmatch(r"N__(\d+)", r[4])))
    enz = Dict(id => k for (k, id) in enumerate(enzyme_nodes))
    exprs = [_syn3a_bind_flux(Meta.parse(r[4]), slot, param, enz) for r in prx]
    return exprs, ids, enzyme_nodes
end

const _SYN3A_FLUX = _syn3a_flux_exprs()
"The ODE species each flux reads (slots into the ODE state), from the rate strings."
const SYN3A_FLUX_READS = [sort(unique(_syn3a_species_read(e))) for e in _SYN3A_FLUX[1]]
const SYN3A_FLUX_ODE_IDS = _SYN3A_FLUX[2]
const SYN3A_FLUX_ENZYME_NODES = _SYN3A_FLUX[3]
const SYN3A_NFLUX = length(_SYN3A_FLUX[1])

@eval function syn3a_flux!(V, y, p, k)
    @inbounds begin
        $([:(V[$j] = $(e)) for (j, e) in enumerate(_SYN3A_FLUX[1])]...)
    end
    return nothing
end

@doc """
    syn3a_flux!(V, y, p, k)

The 175 ODE fluxes (mM/s) at the ODE state `y` (mM), the enzyme concentrations `p` and
the named ODE constants `k`, into `V`. Generic in the number type.
""" syn3a_flux!

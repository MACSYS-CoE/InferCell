# The full syn3A model's definition (KIM-233): its tables, the two expression DAGs,
# the 838 named constants θ, and the rebuild of a minute's rates from the counts. The
# whole-cell mean field (`../mean_field/`) reads it, and so will the native engine
# (KIM-261). Ported from KIM-195's `dev/scripts/fullcell_route_cost/model.jl`, which
# read syn3a-ensemble's checkout; this reads the vendored tables (KIM-232).
#
# Two DAGs, both in `nodes.csv`'s format:
#   - the rate DAG, `params/nodes.csv` with roots `params/rate_rules.csv`: each CME
#     reaction's rate constant, from the counts and the 33 named CME constants (op
#     `param`). With every multiplier at 1 it is the published rule (`cme/rate_rules.csv`
#     into `nodes.csv`), as SpeedyCell's `Params` path is;
#   - the hook DAG, the published `nodes.csv`: the enzyme concentrations p (`N__<id>`
#     in the ODE rates) and the ODE's initial state, which no named constant enters.
#
# θ is a vector of 838 multipliers, one per named constant, in KIM-56's `param_names()`
# order (`prior_table.tsv`'s): the 805 ODE constants (`<reaction>.<key>`), then the 33
# CME constants, sorted by name. Each constant is its published value times its
# multiplier, as `SpeedyCell.Cell.Params(m; multipliers)` makes it. θ = ones(838) is the
# published model.
#
# Nothing here or in `../mean_field/` is exported yet: the docs build requires every
# export on an API page (`checkdocs = :exports`), and the page is a later change. Use
# `InferCell.syn3a_model()`, `InferCell.build_syn3a_mean_field()` and so on.

"""Rows of a CSV with a header and no quoting; `limit` keeps a free-text last column whole."""
function _syn3a_csvrows(path; limit = 0)
    lines = readlines(path)
    ncol = length(split(lines[1], ','))
    return [split(l, ','; limit = limit > 0 ? limit : ncol) for l in lines[2:end] if !isempty(l)]
end

const _SYN3A_DAG_OPS = Set([:const, :count, :param, :add, :sub, :mul, :div, :pow, :neg, :abs,
                            :round, :min, :max, :select_gt])

"""
    Syn3ADAG

An expression DAG in `nodes.csv`'s format, cut to the nodes reachable from its roots.
`ids` are those nodes, ascending, which is a topological order.
"""
struct Syn3ADAG
    op::Vector{Symbol}
    args::Vector{Vector{Int}}
    lit::Vector{Float64}            # :const, the literal
    litf::Vector{Bool}              # :const, whether the literal is a float (else an integer)
    cnt::Vector{Int}                # :count, the CME species index
    par::Vector{Int}                # :param, the named CME constant's index (into cme_names)
    ids::Vector{Int}
end

"""
A `const` literal is a float if it has `.`, `e`, `inf` or `nan`, and an integer otherwise
(`data/model/README.md`). The mean field reads every literal as Float64; the engine
keeps Python's integer arithmetic where the published code has it (KIM-261).
"""
_syn3a_is_float_literal(s) = (t = lowercase(s); any(c -> occursin(c, t), (".", "e", "inf", "nan")))

"""
    _syn3a_load_dag(path, names, roots; cme_names = String[]) -> Syn3ADAG

The DAG of `path` (a `nodes.csv`), for counts indexed like `names`, cut to the nodes
`roots` reach. A `param` node names one of `cme_names`.
"""
function _syn3a_load_dag(path, names, roots; cme_names = String[])
    rows = _syn3a_csvrows(path; limit = 3)
    n = length(rows)
    sidx = Dict(s => i for (i, s) in enumerate(names))
    pidx = Dict(s => i for (i, s) in enumerate(cme_names))
    op = Vector{Symbol}(undef, n)
    args = [Int[] for _ in 1:n]
    lit = zeros(n)
    litf = falses(n)
    cnt = zeros(Int, n)
    par = zeros(Int, n)
    for (i, r) in enumerate(rows)
        parse(Int, r[1]) == i || error("$path is not in id order at node $i")
        o = Symbol(r[2])
        op[i] = o
        if o === :const
            lit[i] = parse(Float64, r[3])
            litf[i] = _syn3a_is_float_literal(r[3])
        elseif o === :count
            cnt[i] = sidx[r[3]]
        elseif o === :param
            par[i] = pidx[r[3]]
        else
            args[i] = parse.(Int, split(r[3], ';'))
        end
    end
    seen = falses(n)
    stack = collect(Int, roots)
    while !isempty(stack)
        i = pop!(stack)
        seen[i] && continue
        seen[i] = true
        append!(stack, args[i])
    end
    ops = Set(op[findall(seen)])
    ops ⊆ _SYN3A_DAG_OPS || error("unhandled node ops in $path: $(setdiff(ops, _SYN3A_DAG_OPS))")
    return Syn3ADAG(op, args, lit, collect(litf), cnt, par, findall(seen))
end

"""
    _syn3a_eval_dag!(v, d, x, cme, smooth) -> v

Evaluate `d`'s needed nodes at counts `x` into `v`, with the named CME constants'
values `cme`. `smooth`: `round` is the identity (a run, so the rounded node carries a
derivative); otherwise Julia's round half to even, as Python's (the check against
SpeedyCell). Every other op is Float64 arithmetic in the number type of `v`.
"""
function _syn3a_eval_dag!(v::AbstractVector{T}, d::Syn3ADAG, x, cme, smooth::Bool) where {T}
    @inbounds for i in d.ids
        o = d.op[i]
        a = d.args[i]
        v[i] = if o === :const
            T(d.lit[i])
        elseif o === :count
            T(x[d.cnt[i]])
        elseif o === :param
            T(cme[d.par[i]])
        elseif o === :add
            v[a[1]] + v[a[2]]
        elseif o === :sub
            v[a[1]] - v[a[2]]
        elseif o === :mul
            v[a[1]] * v[a[2]]
        elseif o === :div
            v[a[1]] / v[a[2]]
        elseif o === :pow
            v[a[1]]^v[a[2]]
        elseif o === :neg
            -v[a[1]]
        elseif o === :abs
            abs(v[a[1]])
        elseif o === :round
            smooth ? v[a[1]] : T(round(ForwardDiff.value(v[a[1]])))
        elseif o === :min
            m = v[a[1]]
            for k in 2:length(a)
                v[a[k]] < m && (m = v[a[k]])
            end
            m
        elseif o === :max
            m = v[a[1]]
            for k in 2:length(a)
                v[a[k]] > m && (m = v[a[k]])
            end
            m
        else # :select_gt
            v[a[1]] > v[a[2]] ? v[a[3]] : v[a[4]]
        end
    end
    return v
end

"""
    Syn3AModel

The full syn3A model's definition, from the vendored tables: the 2,661 CME species and
procid 1's initial counts, the 2,365 CME reactions, the two DAGs, the ODE's species,
enzyme and initial-state nodes and stoichiometry, the 838 named constants, and the
hook's species and payments. Load it with `syn3a_model`.
"""
struct Syn3AModel
    n::Int                                  # CME species
    names::Vector{String}
    x0::Vector{Float64}                     # procid 1's initial counts
    nr::Int                                 # CME reactions
    lm_type::Vector{Int}
    k_rate_col::Vector{Float64}             # reactions.csv `rate` (minute 1, MinCell_CMEODE.py)
    ra::Vector{Int}                         # reactants (rb = 0 for LM type 1)
    rb::Vector{Int}
    ptr::Vector{Int}                        # reaction j's net change is entries ptr[j]:ptr[j+1]-1
    row::Vector{Int}
    coef::Vector{Float64}
    rate_dag::Syn3ADAG                      # params/nodes.csv
    rate_nodes::Vector{Int}                 # reaction j's rate constant is rate_dag node rate_nodes[j]
    hook_dag::Syn3ADAG                      # the published nodes.csv
    # the ODE
    ode_ids::Vector{String}                 # ODE species, in odecell order
    ode_cme::Vector{Int}                    # their CME indices
    enzyme_nodes::Vector{Int}               # p[k] is hook_dag node enzyme_nodes[k]
    init_nodes::Vector{Int}                 # y0[i] is hook_dag node init_nodes[i]
    ode_reaction_ids::Vector{String}
    S::SparseMatrixCSC{Float64, Int}        # ODE species × ODE reactions
    # θ: the named constants
    k_names::Vector{String}                 # ODE, `<reaction>.<key>`, token K__i is row i
    k_default::Vector{Float64}
    cme_names::Vector{String}               # CME, sorted
    cme_default::Vector{Float64}
    # the hook
    i_cellsa::Int
    i_cellsa_lip::Int
    i_cellsa_prot::Int
    i_cellv::Int
    lipids::Vector{Tuple{Int, Float64}}
    memprot::Vector{Int}
    pay::Vector{Tuple{Int, Int, Vector{Tuple{Int, Float64}}}}
end

function _load_syn3a_model(dir = SYN3A_MODEL_DIR)
    sp = _syn3a_csvrows(joinpath(dir, "cme", "species.csv"))
    all(parse(Int, r[1]) == i for (i, r) in enumerate(sp)) || error("cme/species.csv is not in index order")
    names = String[r[2] for r in sp]
    x0 = Float64[parse(Float64, r[3]) for r in sp]
    n = length(names)
    idx = Dict(s => i for (i, s) in enumerate(names))

    rows = _syn3a_csvrows(joinpath(dir, "cme", "reactions.csv"))
    all(parse(Int, r[1]) == j for (j, r) in enumerate(rows)) || error("cme/reactions.csv is not in index order")
    nr = length(rows)
    lm_type = [parse(Int, r[2]) for r in rows]
    all(t -> t in (1, 2), lm_type) || error("a reaction of LM type other than 1 or 2")
    k_rate_col = [parse(Float64, r[3]) for r in rows]
    ra = zeros(Int, nr)
    rb = zeros(Int, nr)
    for (j, r) in enumerate(rows)
        re = parse.(Int, split(r[4], ';'))
        length(re) == lm_type[j] || error("reaction $j: $(length(re)) reactants for type $(lm_type[j])")
        ra[j] = re[1]
        lm_type[j] == 2 && (rb[j] = re[2])
    end
    ptr = [1]
    row = Int[]
    coef = Float64[]
    for r in rows
        for pr in split(r[5], ';')
            s, d = split(pr, ':')
            push!(row, parse(Int, s))
            push!(coef, parse(Float64, d))
        end
        push!(ptr, length(row) + 1)
    end

    # The named constants.
    krows = _syn3a_csvrows(joinpath(dir, "params", "ode_constants.csv"); limit = 5)
    [r[1] for r in krows] == ["K__$i" for i in 1:length(krows)] || error("ode_constants.csv is not K__1, K__2, …")
    k_names = ["$(r[2]).$(r[3])" for r in krows]
    k_default = [parse(Float64, r[4]) for r in krows]
    crows = _syn3a_csvrows(joinpath(dir, "params", "cme_constants.csv"); limit = 3)
    cme_names = String[r[1] for r in crows]
    cme_default = [parse(Float64, r[2]) for r in crows]
    issorted(cme_names) || error("cme_constants.csv is not sorted by name, as param_names() orders it")

    # The rate DAG.
    rr = _syn3a_csvrows(joinpath(dir, "params", "rate_rules.csv"))
    (length(rr) == nr && all(parse(Int, r[1]) == j for (j, r) in enumerate(rr))) ||
        error("params/rate_rules.csv does not list the $nr reactions in order")
    rate_nodes = [parse(Int, r[2]) for r in rr]
    rate_dag = _syn3a_load_dag(joinpath(dir, "params", "nodes.csv"), names, rate_nodes; cme_names)
    used = Set(rate_dag.par[i] for i in rate_dag.ids if rate_dag.op[i] === :param)
    used == Set(1:length(cme_names)) || error("a named CME constant enters no rate")

    # The ODE.
    osp = sort(_syn3a_csvrows(joinpath(dir, "ode", "species.csv"); limit = 5); by = r -> parse(Int, r[1]))
    ode_ids = String[r[2] for r in osp]
    ode_cme = [idx[s] for s in ode_ids]
    ode_cme == [parse(Int, r[3]) for r in osp] || error("ode/species.csv cme_index is not 1-based LM order")
    init_nodes = [parse(Int, r[4]) for r in osp]
    prx = sort(_syn3a_csvrows(joinpath(dir, "params", "ode_reactions.csv"); limit = 4);
               by = r -> parse(Int, r[1]))
    enzyme_nodes = sort(unique(parse(Int, m.captures[1]) for r in prx for m in eachmatch(r"N__(\d+)", r[4])))
    slot = Dict(s => i for (i, s) in enumerate(ode_ids))
    st = _syn3a_csvrows(joinpath(dir, "ode", "stoichiometry.csv"))
    S = sparse([slot[r[1]] for r in st], [parse(Int, r[2]) for r in st],
               [parse(Float64, r[3]) for r in st], length(ode_ids), length(prx))
    hook_dag = _syn3a_load_dag(joinpath(dir, "nodes.csv"), names, vcat(enzyme_nodes, init_nodes))

    return Syn3AModel(n, names, x0, nr, lm_type, k_rate_col, ra, rb, ptr, row, coef,
                      rate_dag, rate_nodes, hook_dag, ode_ids, ode_cme, enzyme_nodes, init_nodes,
                      String[r[2] for r in prx], S, k_names, k_default, cme_names, cme_default,
                      idx["CellSA"], idx["CellSA_Lip"], idx["CellSA_Prot"], idx["CellV"],
                      [(idx[s], a) for (s, a) in SYN3A_SA_DICT],
                      [idx[s] for id in SYN3A_MEM_PROT_IDS for s in _syn3a_mem_prot_species(id)],
                      syn3a_payments(names))
end

const _SYN3A_MODEL = Ref{Union{Nothing, Syn3AModel}}(nothing)
const _SYN3A_MODEL_LOCK = ReentrantLock()

"""
    syn3a_model() -> Syn3AModel

The full syn3A model's definition, read from the vendored tables
(`src/organisms/syn3a/data/model/`) on first use and cached.
"""
syn3a_model() = lock(_SYN3A_MODEL_LOCK) do
    m = _SYN3A_MODEL[]
    m === nothing || return m
    m = _load_syn3a_model()
    _SYN3A_MODEL[] = m
    return m
end

# ---------------------------------------------------------------------------------------
# θ by name

"""
    syn3a_param_names(m = syn3a_model()) -> Vector{String}

The 838 named constants a multiplier can scale, in KIM-56's `param_names()` order,
which is `prior_table.tsv`'s: the 805 ODE constants as `<reaction>.<key>`, then the 33
CME constants by source (`file:variable`, `file:line:col` or `file:line:label`), sorted.
"""
syn3a_param_names(m::Syn3AModel = syn3a_model()) = vcat(m.k_names, m.cme_names)

"""
    syn3a_param_defaults(m = syn3a_model()) -> Vector{Float64}

Each named constant's published value, in `syn3a_param_names` order.
"""
syn3a_param_defaults(m::Syn3AModel = syn3a_model()) = vcat(m.k_default, m.cme_default)

_syn3a_nparams(m::Syn3AModel) = length(m.k_names) + length(m.cme_names)

"""
    syn3a_multipliers(m = syn3a_model(); multipliers = Dict()) -> Vector

θ for the named constants in `multipliers` (`name => multiplier`, names from
`syn3a_param_names`), every other multiplier 1: the convention of
`SpeedyCell.Cell.Params(m; multipliers)`. A multiplier must be finite and ≥ 0, and an
unknown name is an error. The result's element type is the multipliers' (so a dual
number passes through), at least Float64.
"""
function syn3a_multipliers(m::Syn3AModel = syn3a_model(); multipliers = Dict{String, Float64}())
    names = syn3a_param_names(m)
    slot = Dict(s => i for (i, s) in enumerate(names))
    T = promote_type(Float64, (typeof(v) for (_, v) in multipliers)...)
    θ = ones(T, length(names))
    for (name, s) in multipliers
        i = get(slot, String(name), 0)
        i == 0 && throw(ArgumentError("unknown named constant $name (see syn3a_param_names())"))
        v = ForwardDiff.value(s)
        isfinite(v) && v >= 0 || throw(ArgumentError("the multiplier for $name must be finite and ≥ 0, not $s"))
        θ[i] = s
    end
    return θ
end

"The named ODE constants at θ: each published value times its multiplier."
function syn3a_ode_constants(m::Syn3AModel, θ::AbstractVector)
    length(θ) == _syn3a_nparams(m) || throw(DimensionMismatch("θ has $(length(θ)) multipliers, not $(_syn3a_nparams(m))"))
    return [m.k_default[i] * θ[i] for i in eachindex(m.k_default)]
end

"The named CME constants at θ: each published value times its multiplier."
function syn3a_cme_constants(m::Syn3AModel, θ::AbstractVector)
    length(θ) == _syn3a_nparams(m) || throw(DimensionMismatch("θ has $(length(θ)) multipliers, not $(_syn3a_nparams(m))"))
    nk = length(m.k_default)
    return [m.cme_default[i] * θ[nk + i] for i in eachindex(m.cme_default)]
end

# ---------------------------------------------------------------------------------------
# A minute's frozen quantities, rebuilt from the state at its start

"""
    syn3a_cell_volume(sa) -> (V, CellV)

`calcCellVolume` on a surface area `sa` (nm²): the volume in L, capped, and the `CellV`
value it records. Continuous: CellV is V·10¹⁹ unrounded.
"""
function syn3a_cell_volume(sa)
    r = sqrt(sa / 4 / pi) * 1e-9
    V = ((4 / 3) * pi * r^3) * 1000
    return V > SYN3A_V_CAP ? (oftype(V, SYN3A_V_CAP), oftype(V, SYN3A_CELLV_CAP)) : (V, V * 1e19)
end

"""
    syn3a_surface!(x, m) -> x

`calcLipidToSA` on the state `x`, continuous (the hook rounds the lipid term and
truncates the protein term): writes `CellSA_Lip`, `CellSA_Prot` and `CellSA`.
"""
function syn3a_surface!(x, m::Syn3AModel)
    sa = zero(eltype(x))
    for (i, a) in m.lipids
        sa += x[i] * a
    end
    sa_lip = sa * SYN3A_FRAC_OUT_MEM
    np = zero(eltype(x))
    for i in m.memprot
        np += x[i]
    end
    sa_prot = np * SYN3A_AVG_PROT_SA
    x[m.i_cellsa_lip] = sa_lip
    x[m.i_cellsa_prot] = sa_prot
    x[m.i_cellsa] = sa_lip + sa_prot
    return x
end

"""
    Syn3AMinute

One minute's frozen quantities: the CME rate constants `k`, the enzyme concentrations
`p` (mM), the named ODE constants `kode`, the volume `V` (L), and `c = N_A·V/1000`, the
counts per mM.
"""
struct Syn3AMinute{T, K}
    k::Vector{T}
    p::Vector{T}
    kode::Vector{K}
    V::T
    c::T
end

"""
    syn3a_rebuild!(x, m, θ; first = false, smooth = true) -> Syn3AMinute

Rebuild a minute's quantities at the state `x`, as the hook and the minute boundary
do, at the multipliers θ. `x` is modified: `CellV`, and unless `first` the surface
areas, are written as the hook would write them. `first`: the cell's initial state,
whose surface areas are taken as given. `smooth = false` rounds `CellV` and the DAGs'
`round` node, for the check against SpeedyCell; a run keeps both continuous.
"""
function syn3a_rebuild!(x::AbstractVector{T}, m::Syn3AModel, θ::AbstractVector; first = false,
                        smooth = true) where {T}
    promote_type(T, eltype(θ)) == T ||
        throw(ArgumentError("the state's type $T cannot hold θ's $(eltype(θ)); promote the state"))
    first || syn3a_surface!(x, m)
    V, cellv = syn3a_cell_volume(x[m.i_cellsa])
    x[m.i_cellv] = smooth ? cellv : T(round(ForwardDiff.value(cellv)))
    cme = syn3a_cme_constants(m, θ)
    v = Vector{T}(undef, length(m.rate_dag.op))
    _syn3a_eval_dag!(v, m.rate_dag, x, cme, smooth)
    k = T[v[i] for i in m.rate_nodes]
    h = Vector{T}(undef, length(m.hook_dag.op))
    _syn3a_eval_dag!(h, m.hook_dag, x, cme, smooth)
    p = T[h[i] for i in m.enzyme_nodes]
    return Syn3AMinute(k, p, syn3a_ode_constants(m, θ), V, V * SYN3A_NA / 1000)
end

"""
    syn3a_initial_ode_state(x, m; smooth = false) -> Vector

The ODE's initial state at counts `x` (mM), from the hook DAG's `init_nodes`, as
SpeedyCell's `hook_inputs` gives it.
"""
function syn3a_initial_ode_state(x::AbstractVector{T}, m::Syn3AModel; smooth = false) where {T}
    h = Vector{T}(undef, length(m.hook_dag.op))
    _syn3a_eval_dag!(h, m.hook_dag, x, Float64[], smooth)
    return T[h[i] for i in m.init_nodes]
end

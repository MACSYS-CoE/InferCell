# The full cell's interface (KIM-262): one model object, `syn3a_model()`, for the data
# (`simulate` here) and the predictions (`predict`, through the `:native` forward below).
# Both run the native engine (`engine/cell.jl`).
#
# θ here is named multipliers, `name => multiplier` over `syn3a_param_names()`, each on
# its constant's published value, and every unnamed constant at 1. A posterior's draws
# are the same multipliers, so a draw reaches the engine as it is: converting through
# natural values would compute default · (v / default), which is not always v's bits.

# ---------------------------------------------------------------------------------------
# A cell from one seed

const _SYN3A_N_PROCIDS = 1000            # cme/initial_counts.csv holds procids 1 … 1000
const _SYN3A_N_CELLS = _SYN3A_N_PROCIDS * 2^32      # with the engine's 32-bit seeds

"""
    syn3a_cell(seed) -> (; procid, seed)

The engine's cell for one integer `seed` from 0 to 1000 · 2³² − 1, as `predict` and
`simulate` draw them: the procid (1 … 1000, which sets the initial mRNA counts) and the
32-bit seed of the engine's random stream. Each seed is a different cell, and
`simulate(M, θ; seed, procid)` at these reruns it.
"""
function syn3a_cell(seed::Integer)
    0 <= seed < _SYN3A_N_CELLS || throw(ArgumentError("a cell seed must be from 0 to 1000 · 2³² − 1, got $seed"))
    q, r = divrem(seed, _SYN3A_N_PROCIDS)
    return (procid = Int(r) + 1, seed = Int(q))
end

_draw_seeds(rng, n::Integer, ::Syn3AModel) = rand(rng, 0:(_SYN3A_N_CELLS - 1), n)

function _syn3a_theta(M::Syn3AModel, θ)
    allunique(String(first(p)) for p in θ) || throw(ArgumentError("θ names a constant twice"))
    return syn3a_multipliers(M; multipliers = θ)
end

# ---------------------------------------------------------------------------------------
# Synthetic data

"The default bulk panel: [`M0_PANEL`](@ref)'s pools that the full model's ODE holds, 15 of its 17."
const SYN3A_PANEL = [s for s in M0_PANEL if !(s in (:M_trna_chg_c, :M_lac__L_e))]

_syn3a_transcript(locus) = Symbol("M_RNA_", locus, "_c")

"The 455 genes with an mRNA, by locus, in the model's species order."
function syn3a_genes(M::Syn3AModel = syn3a_model())
    return [Symbol(m.captures[1]) for m in (match(r"^M_RNA_(.*)_c$", s) for s in M.names) if m !== nothing]
end

"""
    Syn3ADesign(; ncells, horizon, every = 60, genes, panel, sigma_b = 0.2)

What a synthetic dataset of the full cell observes, for [`simulate`](@ref):

- `ncells` cells, run to `horizon` seconds and saved every `every` seconds. The engine
  records whole minutes, so both must be multiples of 60, and `horizon` one of `every`;
- each of `genes`' transcripts in every cell, exactly (by default all 455 genes);
- each `panel` pool in bulk: the mean over the cells, with lognormal noise `sigma_b`.
  The default is the 15 pools of [`M0_PANEL`](@ref) that the full model's ODE holds.
"""
struct Syn3ADesign
    ncells::Int
    horizon::Float64
    every::Float64
    genes::Vector{Symbol}
    panel::Vector{Symbol}
    sigma_b::Float64
    function Syn3ADesign(; ncells::Integer, horizon::Real, every::Real = 60,
                         genes::AbstractVector{Symbol} = syn3a_genes(),
                         panel::AbstractVector{Symbol} = SYN3A_PANEL, sigma_b::Real = 0.2)
        ncells >= 1 || throw(ArgumentError("ncells must be at least 1, got $ncells"))
        _syn3a_whole_minutes("every", every)
        _syn3a_whole_minutes("horizon", horizon)
        horizon % every == 0 || throw(ArgumentError(
            "horizon = $horizon s is not a whole number of $every s saves"))
        isfinite(sigma_b) && sigma_b >= 0 || throw(ArgumentError("sigma_b must be finite and ≥ 0, got $sigma_b"))
        allunique(genes) && allunique(panel) || throw(ArgumentError("a gene or a pool is listed twice"))
        isempty(genes) && isempty(panel) && throw(ArgumentError("the design observes nothing"))
        bad = setdiff(genes, syn3a_genes())
        isempty(bad) || throw(ArgumentError("$bad have no mRNA in the model"))
        bad = setdiff(panel, Symbol.(syn3a_model().ode_ids))
        isempty(bad) || throw(ArgumentError("$bad are not ODE pools of the model"))
        return new(ncells, horizon, every, genes, panel, sigma_b)
    end
end

# `x` seconds as a positive number of the engine's minutes.
function _syn3a_whole_minutes(what, x::Real)
    n = x / SYN3A_MINUTE_S
    isfinite(x) && n >= 1 && isinteger(n) || throw(ArgumentError(
        "$what = $x s must be a positive whole number of minutes, which is what the engine records"))
    return Int(n)
end

"""
    simulate(M::Syn3AModel, θ; design, seed, cells = nothing, threads) -> NamedTuple

A synthetic dataset of the full cell under `design` (a [`Syn3ADesign`](@ref)), on the
native engine. `θ` is `name => multiplier` pairs (or a `Dict`) over
[`syn3a_param_names`](@ref), each scaling its constant's published value. A constant it
does not name keeps its published value, so `Dict()` is the published model.

Everything is drawn from `seed`: the cells' seeds, then the bulk noise's. `cells` gives
the cell seeds instead, such as a [`Prediction`](@ref)'s, and leaves the bulk noise's
as it was. `syn3a_cell` says which cell a seed is.

Returns `(; truth, seeds, seed, design, times, species, latent, genes, transcripts,
panel, bulk, bulk_seed, sigma, noise, report)`, with [`corea_dataset`](@ref)'s names for
what both hold. The save at t = 0 is dropped.
- `transcripts`: cells × genes × times, exact counts;
- `bulk`: panel × times, in particles per cell ([`observe_bulk`](@ref));
- `latent`: cells × `species` × times, the panel's true counts and the cell's surface
  area and volume (`CellSA`, nm²; `CellV`, 10⁻¹⁹ L);
- `noise`: the [`NoiseModel`](@ref) of the two streams;
- `report`: the engine's declared reductions.

A cell whose ODE step fails is an error that names it: leaving it out would select the
data on the outcome. A cell that collapses without one is kept.
"""
function simulate(M::Syn3AModel, θ::Union{AbstractVector{<:Pair}, AbstractDict}; design::Syn3ADesign,
                  seed::Integer, cells::Union{Nothing, AbstractVector{<:Integer}} = nothing,
                  threads::Bool = Threads.nthreads() > 1)
    mult = _syn3a_theta(M, θ)
    rng = Xoshiro(seed)
    drawn = _cell_seeds(rng, design.ncells, M)
    bulk_seed = Int(rand(rng, UInt32))
    seeds = cells === nothing ? drawn : collect(Int, cells)
    length(seeds) == design.ncells || throw(ArgumentError(
        "`cells` gives $(length(seeds)) seeds for a design of $(design.ncells) cells"))
    allunique(seeds) || throw(ArgumentError("`cells` gives a cell twice"))
    jobs = [(c.procid, c.seed) for c in syn3a_cell.(seeds)]

    n = _syn3a_whole_minutes("horizon", design.horizon)
    step = _syn3a_whole_minutes("every", design.every)
    runs = simulate_cells(M, mult, jobs; minutes = n + 1, threaded = threads)
    for (s, r) in zip(seeds, runs)
        r.failure === nothing || error("cell $s (procid $(r.procid), seed $(r.seed)): its ODE step failed " *
                                       "in minute $(r.failure[1]) ($(r.failure[2]))")
    end

    names = Symbol.(M.names)
    species = vcat(design.panel, :CellSA, :CellV)
    saves = (1 + step):step:(n + 1)                      # record column k + 1 is minute k
    stacked(rows, T) = T[r.record[i, k] for r in runs, i in rows, k in saves]
    latent = stacked(state_rows(species, names), Float64)
    transcripts = stacked(state_rows(_syn3a_transcript.(design.genes), names), Int)
    streams = Modality[]
    isempty(design.panel) || push!(streams, Modality(:metabolite, :lognormal, design.panel; floor = 1.0,
                                                     prior = SIGMA_MET_PRIOR))
    isempty(design.genes) || push!(streams, Modality(:transcript, :poisson, _syn3a_transcript.(design.genes)))
    return (; truth = (; values = collect(θ)), seeds, seed = Int(seed), design,
            times = [(k - 1) * SYN3A_MINUTE_S for k in saves], species, latent, genes = design.genes,
            transcripts, panel = design.panel,
            bulk = observe_bulk(latent, species, design.panel; sigma = design.sigma_b, noise_seed = bulk_seed),
            bulk_seed, sigma = design.sigma_b, noise = NoiseModel(streams),
            report = route_declarations(syn3a_engine(M)))
end

# ---------------------------------------------------------------------------------------
# The `:native` forward for `predict`: the methods it asks of a model object. Comments
# and not docstrings, since each generic's docstring is the composition's.

"""
    syn3a_doubling(M, run) -> (; time, failure)

A run's doubling time in seconds, by `prereg/kim-180` §1: the first recorded minute at
which `CellSA` is at least twice its minute-0 value. `time` is `NaN` and `failure` says
why when the cell has none: `:collapsed` (a minute with fewer than
`SYN3A_MIN_HEALTHY_HOOKS` hooks at or before its doubling, or anywhere if it does not
double), `:ode_failure` or `:not_doubled`. A cell that collapses after doubling has
finished its cycle.
"""
syn3a_doubling(M::Syn3AModel, r::Syn3ARun) =
    _syn3a_doubling(view(r.record, M.i_cellsa, :), r.hooks_per_minute, r.failure === nothing ? :none : :ode_failure)

# The same from a cell's surface area at minutes 0, 1, … and its hooks in minutes 1, 2, …
# `broke` is why its run ended early, or `:none`. It counts only if the cell had neither
# doubled nor collapsed by then.
function _syn3a_doubling(sa, hooks, broke::Symbol)
    i = findfirst(>=(2 * Int(sa[1])), sa)
    short = findfirst(<(SYN3A_MIN_HEALTHY_HOOKS), hooks)
    collapsed = short !== nothing && (i === nothing || short <= i - 1)
    failure = collapsed ? :collapsed : i !== nothing ? :none : broke !== :none ? broke : :not_doubled
    return (time = failure === :none ? (i - 1) * SYN3A_MINUTE_S : NaN, failure = failure)
end

_forwards(::Syn3AModel) = (:native,)
_default_quantity(::Syn3AModel) = :doubling_time
_check_quantity(q, ::Syn3AModel) = q isa Symbol && q !== :doubling_time ? throw(ArgumentError(
    "quantity :$q is not :doubling_time, the full cell's one named Q; pass a function of the run instead")) : q
_check_completion(completion, ::Syn3AModel) = completion === :none || throw(ArgumentError(
    "completion = :$completion is not available on the full cell: a constant the posterior does not " *
    "name keeps its published value"))

# Nothing to meter, no reverse constants to derive (each of the 838 constants has its
# own prior), and no slot a driver writes.
metered(M::Syn3AModel) = M
haldane_values(M::Syn3AModel, values) = (_syn3a_theta(M, values); values)
_predict_driver(M::Syn3AModel) = syn3a_engine(M)

function held_parameters(M::Syn3AModel, pd::PosteriorDraws; driver = nothing)
    names = Symbol.(syn3a_param_names(M))
    inferred = intersect(pd.names, names)
    return (; held = setdiff(names, inferred), skipped = [(name = n, reason = :inferred) for n in inferred])
end

# A knockdown scales the named constant's multiplier, from 1 if `values` leaves it out.
function intervene(a::Knockdown, M::Syn3AModel, values)
    String(a.param) in syn3a_param_names(M) || throw(ArgumentError(
        ":$(a.param) is not one of the full model's named constants (syn3a_param_names()), so it cannot be knocked down"))
    vals = Pair{Symbol, Float64}[n => v for (n, v) in values]
    i = findfirst(p -> first(p) === a.param, vals)
    i === nothing ? push!(vals, a.param => 1 - a.dose) : (vals[i] = a.param => last(vals[i]) * (1 - a.dose))
    return vals
end

function _recording(M::Syn3AModel, forward, trajectory, every, interval)
    if trajectory === nothing
        every == 60 || throw(ArgumentError(
            "`every` is the grid of a recorded trajectory, and no `trajectory` was asked for"))
        return (; trajectory = Symbol[], every = 60.0)
    end
    isempty(trajectory) && throw(ArgumentError("`trajectory` names no species; leave it out to record nothing"))
    bad = setdiff(trajectory, Symbol.(M.names))
    isempty(bad) || throw(ArgumentError("$bad are not species of the model"))
    _syn3a_whole_minutes("every", every)
    return (; trajectory = collect(Symbol, trajectory), every = Float64(every))
end

struct _NativeSetup
    forward::Symbol
    model::Syn3AModel
    horizon::Float64
    minutes::Int                 # the engine's recorded minutes, minute 0 included
    trajectory::Vector{Symbol}
    rows::Vector{Int}            # the trajectory's species
    grid::Vector{Float64}
end

_declarations(::Syn3AModel, e::Syn3AEngine, ::_NativeSetup) = route_declarations(e)

function _forward_setup(M::Syn3AModel, forward::Symbol; horizon::Real, every::Real = 60.0,
                        trajectory::Vector{Symbol} = Symbol[])
    n = _syn3a_whole_minutes("horizon", horizon)
    grid = isempty(trajectory) ? Float64[] : _time_grid(Float64(horizon), every)
    return _NativeSetup(forward, M, horizon, n + 1, trajectory, state_rows(trajectory, Symbol.(M.names)), grid)
end

# One cell, fixed by its seed. A failed ODE step, an error the engine throws (an extreme θ
# can overflow a count), and for the doubling time a cell that does not double in health
# are failed runs, kept with their reason, so no cell stops the others. `sa` and `hooks`
# are kept minute by minute because an error leaves no run to read.
#
# A cell that has doubled or collapsed has its doubling time settled, so when that is Q and
# no trajectory is recorded, the run ends there.
function _run_cell(f::_NativeSetup, values, seed, quantity)
    M = f.model
    θ, job = _syn3a_theta(M, values), syn3a_cell(seed)
    sa, hooks = Int[syn3a_initial_counts(syn3a_engine(M), job.procid)[M.i_cellsa]], Int[]
    settles = quantity === :doubling_time && isempty(f.trajectory)
    function watch(k, X, n)
        push!(sa, X[M.i_cellsa])
        push!(hooks, n)
        return settles && (n < SYN3A_MIN_HEALTHY_HOOKS || sa[end] >= 2 * sa[1])
    end
    r = try
        simulate(M, θ; job.seed, job.procid, minutes = f.minutes, stop = watch)
    catch e
        e isa Union{InterruptException, OutOfMemoryError} && rethrow()
        e
    end
    broke, why = r isa Exception ? (:engine_error, "the engine threw in minute $(length(sa)): $(sprint(showerror, r))") :
                 r.failure === nothing ? (:none, "") :
                 (:ode_failure, "the ODE step failed in minute $(r.failure[1]) ($(r.failure[2]))")
    doubling = _syn3a_doubling(sa, hooks, broke)
    q, failure = quantity === :doubling_time ? doubling :
                 broke === :none ? (Float64(quantity(r)), :none) : (NaN, broke)
    # `why` is kept even when the cell had doubled or collapsed before its run broke off.
    message = failure === :collapsed ? "the cell collapsed before doubling its surface area" :
              failure === :not_doubled ? "the surface area did not double by $(f.horizon) s" : ""
    message = join(filter(!isempty, [message, why]), "; then ")
    minima = r isa Exception ? Dict{Symbol, Float64}() :
             Dict{Symbol, Float64}(Symbol(s) => minimum(view(r.record, i, :)) for (s, i) in zip(M.ode_ids, M.ode_cme))
    trajectory = isempty(f.trajectory) || broke !== :none ? nothing :
                 (; t = copy(f.grid), species = copy(f.trajectory),
                  values = Float64[r.record[i, round(Int, t / SYN3A_MINUTE_S) + 1] for t in f.grid, i in f.rows])
    return CellRun(Int(seed), q, failure, message, 0, NamedTuple[], minima, doubling, trajectory)
end

export syn3a_model, syn3a_param_names, Syn3ADesign, simulate

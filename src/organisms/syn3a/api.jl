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

"""
    syn3a_cell(seed) -> (; procid, seed)

The engine's cell for one non-negative integer `seed`, as `predict` and `simulate` draw
them: the procid (1 … 1000, which sets the initial mRNA counts) and the 32-bit seed of
the engine's random stream. `simulate(M, θ; seed, procid)` at these reruns the cell.
"""
function syn3a_cell(seed::Integer)
    seed >= 0 || throw(ArgumentError("a cell seed must be non-negative, got $seed"))
    q, r = divrem(seed, _SYN3A_N_PROCIDS)
    return (procid = Int(r) + 1, seed = Int(q % UInt32))
end

# The cells of `seeds`, refused if two are one cell.
function syn3a_cells(seeds)
    cells = [syn3a_cell(s) for s in seeds]
    allunique(cells) || throw(ArgumentError("two of the seeds give the same cell; draw again with another rng"))
    return cells
end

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
    drawn = _cell_seeds(rng, design.ncells)
    bulk_seed = Int(rand(rng, UInt32))
    seeds = cells === nothing ? drawn : collect(Int, cells)
    length(seeds) == design.ncells || throw(ArgumentError(
        "`cells` gives $(length(seeds)) seeds for a design of $(design.ncells) cells"))
    jobs = [(c.procid, c.seed) for c in syn3a_cells(seeds)]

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

export syn3a_model, syn3a_param_names, Syn3ADesign, simulate

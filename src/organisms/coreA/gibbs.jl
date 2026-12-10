"""
The phase 16 sampler composed: one Gibbs chain over the three blocks
(spec/phases/16-recovery.md §3, D16.1 to D16.3, task 16a.9a).

One sweep is a systematic scan:
1. **Block 3,** cells in turn. Each cell's path is updated by particle Gibbs
   ([`csmc_sweep`](@ref)) given θ, σ_b and the other cells' current latents,
   which enter through the bulk likelihood of the population mean. The others'
   sum is refreshed after each cell.
2. **Block 1,** the free forward ODE constants and σ_b given every path
   ([`block1_update!`](@ref)), with the reverse constants derived.
3. **Block 2,** each promoter, `krnadeg` and any other free rate constant (M13's
   `k_b` and `k_chg`) given the paths and the pools, from block 1's accepted
   replay: firings and exposures per unit θ ([`rate_update`](@ref)). Given the path the pools do not depend on these, so
   the replay at the old value serves, and its latents are the cells' latents
   at the new θ, which the next sweep's block 3 reads through the bulk term.
4. Every cell's t = 0 driver is rebuilt at the new θ by writing all of θ onto a
   pristine snapshot, so transcription's starting constants are re-derived.
5. **The joint move** (KIM-265), for each of M13's `k_chg` and `k_b` that is free:
   the rate and the paths of the reactions it drives move together
   ([`joint_rate_move!`](@ref), [`joint_channels`](@ref)), so
   the rate is not pinned by counts drawn at its current value. A chain with neither
   (M0, the reduced model) makes no joint move and draws nothing for one.

A chain starts from a path drawn by plain SMC with transcript weights only, at a
starting θ. Any path that meets every observed count has positive density, so
that is a valid start.
"""

"""
    GibbsSetup

What a chain holds fixed: the composition, each cell's pristine t = 0 driver,
the transcript map, the panel's ODE rows, each cell's transcripts (genes ×
windows), the bulk record (panel × windows), the particle count, the free
parameters with their priors, and the data streams the chain sees. Built by
[`gibbs_setup`](@ref).

`cme_reactions[k]` is the composed reactions whose propensities `cme[k]` scales
linearly, whose firings and exposures block 2 reads (KIM-242).

`path_tmap` is the transcript map block 3 bridges to: `tmap`, or an empty map
when transcripts are not observed. Block 2 always reads `tmap`.
"""
struct GibbsSetup
    models::Vector{AbstractSubModel}
    pristine::Vector{HandshakeDriver}
    tmap::TranscriptMap
    panel::Vector{Symbol}
    rows::Vector{Int}
    transcripts::Vector{Matrix{Int}}
    bulk::Matrix{Float64}
    window::Int
    floor::Float64
    cap_floor::Int
    N::Int
    cme::Vector{Symbol}
    cme_priors::Vector{LogNormal{Float64}}
    cme_reactions::Vector{Vector{Int}}
    forwards::Vector{Symbol}
    sigma_prior::LogNormal{Float64}
    streams::Vector{Symbol}
    path_tmap::TranscriptMap
end

"The data streams an M0 chain can see (task 16b.4)."
const GIBBS_STREAMS = (:transcripts, :metabolites)

"""
    gibbs_setup(ds; models = m0_models(), build = build_m0, targets = M0_TARGETS, N = 20,
                horizon, panel = M0_PANEL, forwards = [:kcatF_R_ENO, :kcatF_R_FBA],
                window = 60, floor = 1.0, sigma_prior = SIGMA_MET_PRIOR,
                streams = GIBBS_STREAMS) -> GibbsSetup

A chain's fixed ingredients for a dataset `ds` with a bulk record, as
[`m0_dataset`](@ref) or [`m13_dataset`](@ref) returns. Each cell's driver is built
as the dataset's was, under its seed, at its nominal parameters, by `build`
(`build_m13` for M13, with `models = m13_models()` and `targets = M13_TARGETS`).

Block 2 updates each gene's promoter and `krnadeg`, then, in `targets` order, every
target that is neither of those nor a forward constant (M13's `k_b` and `k_chg`).
Each must be a rate constant some module scales reactions by: see
[`block2_reactions`](@ref).

`streams` names the data the chain conditions on (task 16b.4). Without
`:metabolites` the panel is empty, so no bulk term enters any block, and σ_b is
held at its start. Without `:transcripts` each cell's record has no rows and
block 3 bridges no gene: it simulates transcription forward with every other
reaction and weights by the bulk term alone. Block 2 still reads the
transcription counts from the path.
"""
function gibbs_setup(ds; models = m0_models(), build = build_m0,
                     targets::AbstractVector{Symbol} = M0_TARGETS, N::Integer = 20,
                     horizon::Real = M0_HORIZON_S, panel::AbstractVector{Symbol} = M0_PANEL,
                     forwards::AbstractVector{Symbol} = [:kcatF_R_ENO, :kcatF_R_FBA],
                     window::Integer = 60, floor::Real = 1.0,
                     sigma_prior::LogNormal = SIGMA_MET_PRIOR,
                     streams = GIBBS_STREAMS)
    streams = collect(Symbol, streams)
    isempty(streams) && throw(ArgumentError("a chain needs at least one data stream"))
    all(in(GIBBS_STREAMS), streams) && allunique(streams) ||
        throw(ArgumentError("streams must be drawn from $GIBBS_STREAMS, not $streams"))
    pristine = map(ds.seeds) do seed
        Random.seed!(seed)
        build(; tspan = (0.0, Float64(horizon)))
    end
    tmap = transcript_map(first(pristine), models)
    tx = only(m for m in models if m isa CoreATranscription)
    loci = [g.locus for g in tx.genes]
    gi = [findfirst(==(l), ds.genes) for l in loci]
    any(isnothing, gi) && error("the dataset does not record every transcribed gene")
    transcripts = [Matrix{Int}(ds.transcripts[c, gi, :]) for c in eachindex(ds.seeds)]
    T = size(first(transcripts), 2)
    size(ds.bulk) == (length(panel), T) || throw(DimensionMismatch(
        "the bulk record is $(size(ds.bulk)), not $(length(panel)) pools × $T windows"))
    rows = state_rows(collect(panel), _block_names(models, :ode))
    cme = vcat(promoter_param.(loci), :krnadeg)
    append!(cme, [n for n in targets if !(n in cme) && !(n in forwards)])
    labels = first(pristine).events.labels
    cme_reactions = [block2_reactions(models, labels, tmap, n) for n in cme]
    cme_priors = map(n -> _parameter_by_name(models, n).prior, cme)
    all(p -> p isa LogNormal, cme_priors) || throw(ArgumentError("block 2 needs LogNormal priors"))
    cap_floor = bridge_cap(maximum(maximum, transcripts))
    bulk = Matrix{Float64}(ds.bulk)
    if !(:metabolites in streams)
        panel, rows, bulk = Symbol[], Int[], zeros(0, T)
    end
    path_tmap = tmap
    if !(:transcripts in streams)
        transcripts = [zeros(Int, 0, T) for _ in transcripts]
        path_tmap = TranscriptMap(Int[], Int[], Int[])
    end
    return GibbsSetup(collect(models), pristine, tmap, collect(panel), rows, transcripts,
                      bulk, Int(window), Float64(floor), cap_floor, Int(N),
                      cme, [LogNormal(Float64.(params(p))...) for p in cme_priors], cme_reactions,
                      collect(forwards), LogNormal(Float64.(params(sigma_prior))...),
                      streams, path_tmap)
end

"""
    GibbsState

A chain's state: the stochastic block's free values `cme` (in
[`GibbsSetup`](@ref)'s `cme` order), `u = ln θF`, σ_b, each cell's path by
window and its panel latent at each window's end, each cell's t = 0 driver at
the current θ, the sweep count, the chain's generator, and the trace of past
sweeps.
"""
mutable struct GibbsState
    cme::Vector{Float64}
    u::Vector{Float64}
    σ::Float64
    paths::Vector{Vector{WindowEvents}}
    latents::Vector{Matrix{Float64}}
    bases::Vector{HandshakeDriver}
    sweep::Int
    rng::Xoshiro
    trace::Vector{NamedTuple}
end

"""
    gibbs_writes(g, cme, u) -> Vector{Pair{Symbol, Float64}}

Every parameter write for a θ: the stochastic block's values, and the forward ODE
constants `exp.(u)` with their reverse constants derived.
"""
gibbs_writes(g::GibbsSetup, cme::AbstractVector, u::AbstractVector) =
    vcat([n => Float64(v) for (n, v) in zip(g.cme, cme)],
         derived_ode_values(g.models, [f => exp(x) for (f, x) in zip(g.forwards, u)]))

# Each cell's t = 0 driver at θ: a pristine snapshot with all of θ written.
function _gibbs_bases(g::GibbsSetup, cme, u; threads::Bool)
    writes = gibbs_writes(g, cme, u)
    bases = Vector{HandshakeDriver}(undef, length(g.pristine))
    _each(length(bases), threads) do c
        d = restore(g.pristine[c])
        set_parameters!(d, g.models, writes)
        bases[c] = d
    end
    return bases
end

_gibbs_spec(g::GibbsSetup, σ) =
    CSMCSpec(g.path_tmap, g.rows; sigma = σ, floor = g.floor, window = g.window,
             cap_floor = g.cap_floor)

"""
    gibbs_init(rng, g; cme, u, σ, threads = Threads.nthreads() > 1) -> GibbsState

A chain at `(cme, u, σ)`, each cell's path drawn by plain SMC at that θ with
transcript weights only ([`csmc_sweep`](@ref) with `ref = nothing`). The chain's
generator is seeded from `rng`.
"""
function gibbs_init(rng::AbstractRNG, g::GibbsSetup; cme::AbstractVector, u::AbstractVector,
                    σ::Real, threads::Bool = Threads.nthreads() > 1)
    length(cme) == length(g.cme) && length(u) == length(g.forwards) ||
        throw(DimensionMismatch("θ does not match the setup's free parameters"))
    chain = Xoshiro(rand(rng, UInt64))
    bases = _gibbs_bases(g, cme, u; threads)
    spec = _gibbs_spec(g, σ)
    C = length(bases)
    paths = Vector{Vector{WindowEvents}}(undef, C)
    latents = Vector{Matrix{Float64}}(undef, C)
    for c in 1:C
        data = CellData(g.transcripts[c], g.bulk)
        paths[c], _, latents[c] = csmc_sweep(chain, bases[c], spec, data, nothing; N = g.N,
                                            threads, metabolites = false)
    end
    return GibbsState(collect(Float64, cme), collect(Float64, u), Float64(σ), paths, latents,
                      bases, 0, chain, NamedTuple[])
end

"""
    gibbs_sweep!(s, g; threads = Threads.nthreads() > 1, joint = true,
                 joint_proposals = JOINT_PROPOSALS, joint_scales = JOINT_SCALES, block2_skip = Symbol[]) -> s

One sweep of the chain: block 3 cell by cell, block 1, block 2, the cells' drivers
rebuilt at the new θ, then the joint move for each target in
[`joint_moves`](@ref), `joint_proposals` steps each (`joint = false` turns it off).
Appends to `s.trace` the new values, which windows of which cells changed, each
block's seconds, and each joint target's accepted steps.

`block2_skip` names rate constants block 2 leaves alone, so a test can check the
joint move as their only update.
"""
function gibbs_sweep!(s::GibbsState, g::GibbsSetup; threads::Bool = Threads.nthreads() > 1,
                      joint::Bool = true, joint_proposals::Integer = JOINT_PROPOSALS,
                      joint_scales = JOINT_SCALES, block2_skip = Symbol[])
    rng = s.rng
    C = length(s.paths)
    T = size(g.bulk, 2)
    changed = falses(T, C)
    t3 = @elapsed begin
        spec = _gibbs_spec(g, s.σ)
        total = sum(s.latents)
        for c in 1:C
            others = total .- s.latents[c]
            bulk = bulk_window_observations(g.bulk, others, C)
            data = CellData(g.transcripts[c], g.bulk)
            s.paths[c], ch, lat = csmc_sweep(rng, s.bases[c], spec, data, s.paths[c];
                                             N = g.N, bulk, threads)
            total .+= lat .- s.latents[c]
            s.latents[c] = lat
            changed[:, c] = ch
        end
    end
    labels = first(s.bases).events.labels
    st = Block1State(s.u, s.σ, 0.0, 0)
    t1 = @elapsed begin
        cells = [Block1Cell(s.bases[c], join_path(s.paths[c], labels), zeros(0, 0)) for c in 1:C]
        b = Block1(g.models, cells; forwards = g.forwards, panel = g.panel,
                   save_every = g.window, floor = g.floor, sigma_prior = g.sigma_prior,
                   bulk = g.bulk)
        block1_update!(rng, b, st; threads, update_sigma = :metabolites in g.streams)
    end
    t2 = @elapsed begin
        # Block 2 reads block 1's accepted replay, which ran at the current θ_CME.
        # The promoters, then krnadeg, then any other rate constant, in g.cme's order.
        cme = copy(s.cme)
        ceiling = TURNOVER_CEILING / RNAPOL_KCAT
        npromoters = length(g.tmap.births)
        for (k, js) in enumerate(g.cme_reactions)
            g.cme[k] in block2_skip && continue
            bound = k <= npromoters ? ceiling : Inf
            cme[k] = rate_update(rng, cme[k], sum(st.counts[js]), sum(st.exposure[js]),
                                 g.cme_priors[k]; bound)
        end
    end
    tb = @elapsed begin
        s.cme = cme
        s.u = copy(st.u)
        s.σ = st.σ
        # The latents block 3 left were at the old θF. Block 1's accepted replay
        # has them at the new one, and block 2's values do not move the pools
        # given the path, so these are the latents at the chain's new θ.
        s.latents = st.latents
        s.bases = _gibbs_bases(g, s.cme, s.u; threads)
    end
    moves = joint ? joint_moves(g; scales = joint_scales) : JointMove[]
    accepted = Pair{Symbol, Int}[]
    tj = @elapsed for mv in moves
        push!(accepted, mv.name => joint_rate_move!(s, g, mv; proposals = joint_proposals,
                                                    threads))
    end
    s.sweep += 1
    push!(s.trace, (sweep = s.sweep, cme = copy(s.cme), u = copy(s.u), σ = s.σ,
                    changed = changed,
                    seconds = (b3 = t3, b1 = t1, b2 = t2, rebuild = tb, joint = tj),
                    joint = (; accepted...)))
    return s
end

"""
    gibbs_checkpoint(s) -> NamedTuple

The chain's state as plain data, everything but the drivers, which
[`gibbs_resume`](@ref) rebuilds from θ. A script serializes it.
"""
gibbs_checkpoint(s::GibbsState) =
    (; cme = copy(s.cme), u = copy(s.u), s.σ, paths = deepcopy(s.paths),
     latents = deepcopy(s.latents), s.sweep, rng = copy(s.rng), trace = copy(s.trace))

"""
    gibbs_resume(saved, g; threads = Threads.nthreads() > 1) -> GibbsState

A chain from a [`gibbs_checkpoint`](@ref), its drivers rebuilt at the saved θ.
Continuing it gives what the uninterrupted chain would have.
"""
function gibbs_resume(r::NamedTuple, g::GibbsSetup; threads::Bool = Threads.nthreads() > 1)
    return GibbsState(copy(r.cme), copy(r.u), r.σ, deepcopy(r.paths), deepcopy(r.latents),
                      _gibbs_bases(g, r.cme, r.u; threads), r.sweep, copy(r.rng), copy(r.trace))
end

"""
    block2_reactions(models, labels, tmap, name) -> Vector{Int}

The composed reactions (by index into `labels`, the driver's event log) whose
propensities the rate constant `name` scales linearly, which block 2 reads
(KIM-242):
- a gene's promoter strength: that gene's transcription, `k_g` (times its copy
  number in M13), with `k_g` linear in the strength;
- `:krnadeg`: every transcript's decay;
- M13's `:k_b`: the DnaA walk's bindings and its initiation, each
  `k_b · DnaA · oriC_i` (25 and 1 at 26 sites), so its exposure per unit `k_b` is
  `∫ DnaA · Σ_i oriC_i dt` over them;
- M13's `:k_chg`: the one charging reaction.

Anything else is refused.
"""
function block2_reactions(models, labels, tmap::TranscriptMap, name::Symbol)
    tx = only(m for m in models if m isa CoreATranscription)
    g = findfirst(h -> promoter_param(h.locus) === name, tx.genes)
    g === nothing || return [tmap.births[g]]
    name === :krnadeg && return copy(tmap.deaths)
    hits = [(m, r) for m in models for r in (_rate_reactions(m, name),) if r !== nothing]
    length(hits) == 1 || throw(ArgumentError(
        ":$name is not a rate constant block 2 can update: $(length(hits)) modules " *
        "name reactions it scales"))
    m, local_idx = only(hits)
    idx = [findfirst(==(Symbol(module_id(m), :_, j)), labels) for j in local_idx]
    any(isnothing, idx) && error("a reaction $(module_id(m)) scales by :$name is not in the event log")
    return collect(Int, idx)
end

# The local reactions a module's rate constant scales linearly, or nothing.
_rate_reactions(::AbstractSubModel, ::Symbol) = nothing
_rate_reactions(m::DnaAOriginWalk, name::Symbol) =
    name === :k_b ? vcat(2:m.sites, 2 * m.sites) : nothing     # bindings, initiation
_rate_reactions(::TrnaChargingJump, name::Symbol) = name === :k_chg ? [1] : nothing

export GibbsSetup, gibbs_setup, GibbsState, gibbs_writes, gibbs_init, gibbs_sweep!,
       gibbs_checkpoint, gibbs_resume

"""
Block 3 of the phase 16 sampler: one cell's stochastic path given θ and its
data, by conditional SMC over its 60 s observation windows
(spec/phases/16-recovery.md D16.3, task 16a.7).

Window `m` covers `(60(m − 1), 60m]`. Every particle's proposal for a window is
built outside the SSA, and the hybrid is advanced by replaying it, which is
checked bitwise (V2). So a particle is a driver snapshot, and its randomness is
its own generator, seeded from the sweep's.

**The proposal.** On the jump clock the rate constants change at 60m − 1 s, since
`handshake_step!` rebuilds before the jump step.
1. Over the window's first 59 s, at the window's starting constants `R_{m−1}`,
   each gene's transcript path is the first 59 s of a 60 s bridge from its
   observed count `y_{m−1}` to `y_m`. Every other reaction, translation and
   translocation here, is simulated exactly given those transcripts, by a
   Gillespie on a working copy of the jump state with the composition's own
   propensities.
2. The hybrid replays those 59 s, then runs step 60m's exchange, which rebuilds
   `R_m` from this particle's pools.
3. Over the last second, each gene is bridged from its count at 60m − 1 to `y_m`
   at `R_m`, the other reactions are simulated again, and the events are applied.

**The incremental weight** is target over proposal. The translation path is
proposed from its own conditional, so it cancels, and

```
w_m = g_m(y_met) · Π_g P_{R_{m−1}}(y_m | y_{m−1}; 60) · P_{R_m}(y_m | c_g; 1) / P_{R_{m−1}}(y_m | c_g; 1)
```

where `c_g` is gene g's count at 60m − 1 and `g_m` is window m's metabolite
likelihood at 60m. The transition probabilities differ between particles,
because each particle's constants are rebuilt from its own pools
(spec/phases/16-recovery.md §12, the #80 review).
"""

"""
    TranscriptMap(states, births, deaths[, walk])

Which jump states are the observed transcripts, and which composed reactions
make and remove each one, by index into the driver's jump state and its event
log. [`transcript_map`](@ref) builds the reduced model's, M0's and M13's.

`walk` (empty unless transcription reads a copy number, as M13's does) is the
reactions of the module that owns the genes' copy numbers, M13's DnaA walk and
its fork (KIM-242). That module reads only its own states, so a window's proposal
simulates its path over the whole window first, and then bridges each gene given
the copy number that path sets.
"""
struct TranscriptMap
    states::Vector{Int}
    births::Vector{Int}
    deaths::Vector{Int}
    walk::Vector{Int}
end
TranscriptMap(states, births, deaths) = TranscriptMap(states, births, deaths, Int[])

"""
    transcript_map(d, models) -> TranscriptMap

The transcripts of a reduced syn3A composition (the full model or M0), in transcription's gene
order, with transcription's and decay's reactions for each.
"""
function transcript_map(d::HandshakeDriver, models::AbstractVector{<:AbstractSubModel})
    tx = only(m for m in models if m isa CoreATranscription)
    dec = only(m for m in models if m isa CoreATranscriptDecay)
    names = _block_names(models, :jump)
    labels = d.events.labels
    states = [findfirst(==(transcript_state(g.locus)), names) for g in tx.genes]
    births = [findfirst(==(Symbol(:CoreATranscription_, i)), labels) for i in eachindex(tx.genes)]
    jdec = [findfirst(h -> h.locus === g.locus, dec.genes) for g in tx.genes]
    deaths = [findfirst(==(Symbol(:CoreATranscriptDecay_, j)), labels) for j in jdec]
    any(isnothing, vcat(states, births, deaths)) && error("a transcript's state or reaction is missing")
    return TranscriptMap(states, births, deaths, tx.copy_number ? _walk_reactions(d, models, tx) : Int[])
end

# The composed reactions of the one jump module that owns every transcribed gene's
# copy number (M13's DnaAOriginWalk). Its path is simulated ahead of the bridges,
# which is exact only if its propensities read nothing but its own states and
# constants that no rebuild refreshes, so anything else is refused.
function _walk_reactions(d::HandshakeDriver, models, tx)
    owners = unique(m for m in models for g in tx.genes
                    if formalism(m) === :jump && gene_state(g.locus) in states(m))
    length(owners) == 1 && all(g -> gene_state(g.locus) in states(only(owners)), tx.genes) ||
        error("transcription reads copy numbers that one jump module must own, found $(length(owners))")
    w = only(owners)
    id = module_id(w)
    isempty(inputs(w)) || error(
        "$id reads $(inputs(w)), so its path cannot be simulated ahead of the window's other reactions")
    any(r -> module_id(r.model) === id, d.rebuilds) && error(
        "$id's rate constants are rebuilt, so its path cannot be simulated ahead of the window")
    idx = [findfirst(==(Symbol(id, :_, j)), d.events.labels) for j in eachindex(reactions(w))]
    any(isnothing, idx) && error("a reaction of $id is missing from the driver's event log")
    return collect(Int, idx)
end

"""
    CellData(transcripts, metabolites)

One cell's observations by window: `transcripts` is genes × windows, the exact
counts at 60m for m = 1..T, in the [`TranscriptMap`](@ref)'s order, and
`metabolites` is panel × windows, the observed values at the same saves.
"""
struct CellData
    transcripts::Matrix{Int}
    metabolites::Matrix{Float64}
end

"""
    CSMCSpec(tmap, panel_rows; sigma, floor = 1.0, window = 60, cap_floor)

What a sweep holds fixed: the transcript map, the ODE rows of the observed panel,
the metabolite noise σ and its floor, the window in handshakes, and the floor
under every bridge's count cap (`bridge_cap` of the data's largest count).
"""
struct CSMCSpec
    tmap::TranscriptMap
    panel_rows::Vector{Int}
    sigma::Float64
    floor::Float64
    window::Int
    cap_floor::Int
end
CSMCSpec(tmap::TranscriptMap, panel_rows::AbstractVector{Int}; sigma::Real, floor::Real = 1.0,
         window::Integer = 60, cap_floor::Integer) =
    CSMCSpec(tmap, collect(panel_rows), Float64(sigma), Float64(floor), Int(window), Int(cap_floor))

"""
    BulkObservation(z, others, ncells)

One save's bulk metabolite term, as one cell's update sees it
(spec/phases/16-recovery.md §3 and D16.3, §12 2026-10-05). `z` is the observed bulk
value per panel pool, `others` the other cells' summed latent at that save, and
`ncells` the population size C. A particle with latent `x` is scored at the
population mean `(others + x)/C`.
"""
struct BulkObservation
    z::Vector{Float64}
    others::Vector{Float64}
    ncells::Int
end

"""
    bulk_window_observations(z, others, ncells) -> Vector{BulkObservation}

One [`BulkObservation`](@ref) per window from `z` and `others`, both panel × windows.
"""
bulk_window_observations(z::AbstractMatrix, others::AbstractMatrix, ncells::Integer) =
    [BulkObservation(z[:, m], others[:, m], Int(ncells)) for m in axes(z, 2)]

"""
    WindowEvents(times, reactions)

One window's events for one particle, in order, by composed reaction index.
"""
struct WindowEvents
    times::Vector{Float64}
    reactions::Vector{Int}
end

# A working jump state that the composed affects can mutate.
mutable struct _WorkU{U}
    u::U
end

# Gene g's birth rate and per-transcript death rate at the driver's live state.
# The death propensity is first order, so its rate at a count of one is μ.
function _birth_death(d::HandshakeDriver, tm::TranscriptMap, g::Int, u = d.jump.u)
    rates = d.events.rates
    k = rates[tm.births[g]](u, d.jump.p, d.jump.t)
    u1 = copy(u)
    u1[tm.states[g]] = 1
    μ = rates[tm.deaths[g]](u1, d.jump.p, d.jump.t)
    return k, μ
end

_chain(k, μ, τ, a, cap_floor) = TranscriptChain(k, μ, adequate_cap(k, μ, τ, a; floor = cap_floor))

"""
    propose_events(rng, d, spec, imposed, t0, t1; u0 = d.jump.u, free) -> WindowEvents

Every event over `[t0, t1)` given the imposed transcript events: those are
applied at their times, and every other reaction is simulated exactly from the
jump state `u0` (by default the driver's live state) and the driver's constants,
with the composition's own propensities, on a working copy. The driver is not
changed.

`free` names the simulated reactions; by default every reaction but the
transcripts' births and deaths.
"""
function propose_events(rng::AbstractRNG, d::HandshakeDriver, spec::CSMCSpec,
                        imposed::WindowEvents, t0::Real, t1::Real; u0 = d.jump.u,
                        free::Union{Nothing, AbstractVector{Int}} = nothing)
    tm = spec.tmap
    if free === nothing
        fixed = Set(vcat(tm.births, tm.deaths))
        free = [j for j in eachindex(d.events.rates) if !(j in fixed)]
    end
    rates, affects, p = d.events.rates, d.events.affects, d.jump.p
    w = _WorkU(copy(u0))
    times, rxns = Float64[], Int[]
    t = Float64(t0)
    k = 1
    λ = zeros(length(free))
    while true
        for (i, j) in enumerate(free)
            λ[i] = rates[j](w.u, p, t)
        end
        total = sum(λ)
        tnext = total > 0 ? t + randexp(rng) / total : Inf
        timp = k <= length(imposed.times) ? imposed.times[k] : Inf
        if timp <= tnext && timp < t1
            affects[imposed.reactions[k]](w)
            push!(times, timp)
            push!(rxns, imposed.reactions[k])
            t = timp
            k += 1
        elseif tnext < t1
            c = rand(rng) * total
            i = findfirst(>=(c), cumsum(λ))
            # Rounding can leave c above the cumulative sum: take the last
            # reaction that can fire, never one with zero propensity.
            i === nothing && (i = findlast(>(0), λ))
            affects[free[i]](w)
            push!(times, tnext)
            push!(rxns, free[i])
            t = tnext
        else
            break
        end
    end
    return WindowEvents(times, rxns)
end

const _NO_EVENTS = WindowEvents(Float64[], Int[])

# Each gene's rates over [t0, t0 + τ) from the jump state `u`, given the copy-number
# module's events `walk` over that span (absolute times): `(k, μ, s, k2)`, the
# birth rate `k` before `t0 + s` and `k2` from it, or `s = -1` when it does not
# change (KIM-242). Each rate is the composition's own propensity on a working
# state with the walk's events applied, so a fork's copy shows as whatever rate it
# sets. A gene is copied at most once, so a second change is refused.
function _birth_pieces(d::HandshakeDriver, tm::TranscriptMap, u, walk::WindowEvents, t0, τ)
    pieces = map(eachindex(tm.states)) do g
        k, μ = _birth_death(d, tm, g, u)
        (k = k, μ = μ, s = -1.0, k2 = k)
    end
    isempty(walk.times) && return pieces
    w = _WorkU(copy(u))
    rates = d.events.rates
    for (x, j) in zip(walk.times, walk.reactions)
        t0 <= x < t0 + τ || error("a walk event at $x lies outside [$t0, $(t0 + τ))")
        d.events.affects[j](w)
        for g in eachindex(pieces)
            kx = rates[tm.births[g]](w.u, d.jump.p, d.jump.t)
            kx == pieces[g].k2 && continue
            pieces[g].s < 0 || error("gene $g's birth rate changes twice inside [$t0, $(t0 + τ))")
            pieces[g] = (; pieces[g]..., s = Float64(x - t0), k2 = kx)
        end
    end
    return pieces
end

# The genes proposed forward rather than bridged in a window (KIM-306): those whose
# birth rate at the window's starting constants is 0 over the whole window (`k` and
# `k2` both 0), as when a pool transcription's rebuild reads is drained to 0. The
# target still allows such a gene births in the window's last second, at the
# constants rebuilt at 60m − 1, but a bridge at rate 0 cannot propose one. So its
# first 59 s are simulated forward from the composition's own law, which cancels in
# the weight, and only its last second is bridged, at the rebuilt constants. The
# choice reads only the particle's own window-start state and walk path, which the
# proposal conditions on, so the weight stays exact.
_forward_genes(pieces) = Int[g for g in eachindex(pieces) if pieces[g].k == 0 && pieces[g].k2 == 0]

# The forward genes' births and deaths, which the window's first 59 s simulate.
_forward_reactions(tm::TranscriptMap, genes) = Int[j for g in genes for j in (tm.births[g], tm.deaths[g])]

# A gene's chain over τ from count `a`: one chain when its rate is constant, or the
# two pieces of a rate that steps at `s`, under a common cap. The cap is adequate
# for the larger rate over the whole span, which bounds the piecewise chain's
# truncation mass, since a birth-death chain with a lower birth rate stays below it.
function _gene_chains(pc, τ, a, cap_floor)
    pc.s < 0 && return _chain(pc.k, pc.μ, τ, a, cap_floor), nothing
    pc.s == 0 && return _chain(pc.k2, pc.μ, τ, a, cap_floor), nothing
    cap = adequate_cap(max(pc.k, pc.k2), pc.μ, τ, a; floor = cap_floor)
    return TranscriptChain(pc.k, pc.μ, cap), TranscriptChain(pc.k2, pc.μ, cap)
end

function _sample_gene(rng, pc, τ, a, b, cap_floor)
    c1, c2 = _gene_chains(pc, τ, a, cap_floor)
    c2 === nothing && return sample_bridge(rng, c1, τ, a, b)
    return sample_piecewise_bridge(rng, c1, c2, pc.s, τ, a, b)
end

function _gene_transition(pc, τ, a, b, cap_floor)
    c1, c2 = _gene_chains(pc, τ, a, cap_floor)
    c2 === nothing && return transition_probability(c1, τ, a, b)
    return piecewise_transition_probability(c1, c2, pc.s, τ, a, b)
end

# Bridge every gene over `τ` from its count in `u` to `yend`, keeping events
# before `keep`, as absolute times from `t0`. Returns the imposed events and
# each gene's count at `t0 + keep`. `walk` is the copy-number module's events over
# the span, which set each gene's birth rate. Genes in `skip` are not bridged: they
# get no events, and their count is their count in `u`.
function _bridge_genes(rng, d, spec, u, yend, t0, τ, keep; walk::WindowEvents = _NO_EVENTS,
                       skip = ())
    tm = spec.tmap
    pieces = _birth_pieces(d, tm, u, walk, t0, τ)
    ts, rs = Float64[], Int[]
    counts = Int[]
    for g in eachindex(tm.states)
        a = u[tm.states[g]]
        if g in skip                     # proposed forward instead (KIM-306)
            push!(counts, a)
            continue
        end
        times, deltas = _sample_gene(rng, pieces[g], τ, a, yend[g], spec.cap_floor)
        c = a
        for (x, δ) in zip(times, deltas)
            x < keep || break
            push!(ts, t0 + x)
            push!(rs, δ > 0 ? tm.births[g] : tm.deaths[g])
            c += δ
        end
        push!(counts, c)
    end
    o = sortperm(ts)
    return WindowEvents(ts[o], rs[o]), counts
end

# The log transition probability of every gene from `ystart` to `yend` over τ
# at the live constants, and each chain, at the counts in `u`, given the
# copy-number module's events `walk` over [t0, t0 + τ). Genes in `skip` are left
# out of the sum.
function _log_transitions(d, spec, u, ystart, yend, τ; walk::WindowEvents = _NO_EVENTS,
                          t0 = d.jump.t, skip = ())
    tm = spec.tmap
    pieces = _birth_pieces(d, tm, u, walk, t0, τ)
    s = 0.0
    for g in eachindex(tm.states)
        g in skip && continue
        s += log(_gene_transition(pieces[g], τ, ystart[g], yend[g], spec.cap_floor))
    end
    return s
end

# Whether a window is proposed second by second (KIM-242). The 59 s proposal holds
# the jump block's constants and counters frozen, which is exact only when no
# rebuild refreshes a constant inside the window and the transcripts' birth rate
# is set by the window's constants alone. M13 breaks both: charging's counts are
# rebuilt at every 1 s handshake, its propensity reads counters each handshake
# drains, and transcription reads a copy number the walk changes.
_stepwise(d::HandshakeDriver, spec::CSMCSpec) =
    !isempty(spec.tmap.walk) || any(r -> r.steps < spec.window, d.rebuilds)

# The events of `ev` in [lo, hi), and those of the reactions in `set`.
function _between(ev::WindowEvents, lo, hi)
    r = searchsortedfirst(ev.times, lo):(searchsortedfirst(ev.times, hi) - 1)
    return WindowEvents(ev.times[r], ev.reactions[r])
end
function _only(ev::WindowEvents, set)
    keep = [k in set for k in ev.reactions]
    return WindowEvents(ev.times[keep], ev.reactions[keep])
end
function _merge(a::WindowEvents, b::WindowEvents)
    t = vcat(a.times, b.times)
    o = sortperm(t; alg = MergeSort)
    return WindowEvents(t[o], vcat(a.reactions, b.reactions)[o])
end

# `propose_events`'s default: every reaction but the transcripts' births and deaths.
function _free_reactions_default(d::HandshakeDriver, tm::TranscriptMap)
    fixed = Set(vcat(tm.births, tm.deaths))
    return [j for j in eachindex(d.events.rates) if !(j in fixed)]
end

# Every reaction the window's proposal simulates: all but the bridged transcripts
# and the walk simulated ahead of them.
function _free_reactions(d::HandshakeDriver, tm::TranscriptMap)
    fixed = Set(vcat(tm.births, tm.deaths, tm.walk))
    return [j for j in eachindex(d.events.rates) if !(j in fixed)]
end

# The window's first `n` handshakes for a fresh particle, proposed second by
# second as `_last_step!` runs the last: each handshake's exchange first, which
# drains the counters and rebuilds at this particle's pools, then that second's
# events at the fresh constants, `imposed` applied at their times and the rest
# simulated exactly. `extra` adds reactions to those simulated (KIM-306's forward
# genes). Returns the events.
function _propose_stepwise!(rng, d::HandshakeDriver, spec::CSMCSpec, imposed::WindowEvents,
                            n::Integer; extra::AbstractVector{Int} = Int[])
    free = vcat(_free_reactions(d, spec.tmap), extra)
    times, rxns = Float64[], Int[]
    for _ in 1:n
        ev = _last_step!(d, e -> begin
            lo = e.jump.t
            hi = lo + e.interval
            propose_events(rng, e, spec, _between(imposed, lo, hi), lo, hi; free)
        end)
        append!(times, ev.times)
        append!(rxns, ev.reactions)
    end
    return WindowEvents(times, rxns)
end

"""
    window_log_weight(lp60_prev, lp1_new, lp1_prev, loglik_met) -> Float64

The incremental log weight: `log P_{R_{m−1}}(y_m | y_{m−1}; 60) + log P_{R_m}(y_m | c; 1)
− log P_{R_{m−1}}(y_m | c; 1)`, summed over genes, plus the metabolite
log-likelihood. A gene proposed forward over the first 59 s (its birth rate 0 at
`R_{m−1}`, KIM-306) contributes its last-second term alone; the caller leaves it
out of the other two sums.
"""
window_log_weight(lp60_prev, lp1_new, lp1_prev, loglik_met) =
    lp60_prev + lp1_new - lp1_prev + loglik_met

_panel_latent(d::HandshakeDriver, spec::CSMCSpec) =
    [d.ode.u[i] * d.factor + d.rounding.remainders[i] for i in spec.panel_rows]

# The bulk log-likelihood with this particle's latent in the population mean.
function _metabolite_loglik(d::HandshakeDriver, spec::CSMCSpec, y::BulkObservation)
    s = 0.0
    for (j, x) in enumerate(_panel_latent(d, spec))
        xbar = (y.others[j] + x) / y.ncells
        s += logpdf(Normal(log(max(xbar, spec.floor)), spec.sigma), log(y.z[j]))
    end
    return s
end

# No metabolite term: the transcripts alone weight the particles.
_metabolite_loglik(::HandshakeDriver, ::CSMCSpec, ::Nothing) = 0.0

# The panel's lognormal log-likelihood at the driver's live state.
function _metabolite_loglik(d::HandshakeDriver, spec::CSMCSpec, y::AbstractVector)
    s = 0.0
    for (j, i) in enumerate(spec.panel_rows)
        x = d.ode.u[i] * d.factor + d.rounding.remainders[i]
        s += logpdf(Normal(log(max(x, spec.floor)), spec.sigma), log(y[j]))
    end
    return s
end

# Apply `events` from the driver's current time through the end of the
# handshake that contains `t_end`: whole handshakes by replay, with the events
# each one owns.
function _replay_events!(d::HandshakeDriver, events::WindowEvents, nsteps::Integer)
    path = JumpPath(events.times, events.reactions, d.events.labels)
    r = PathReplay(path, d)
    for _ in 1:nsteps
        replay_step!(d, r)
    end
    r.next == length(events.times) + 1 || error("events beyond the replayed handshakes")
    return d
end

# Step 60m: the exchange, which rebuilds R_m, then the jump interval with
# `events`. The tail of `replay_step!`, with the events supplied after the
# exchange because they are proposed at R_m.
function _last_step!(d::HandshakeDriver, events_after_exchange)
    _, drained, clipped = _exchange!(d)
    target = d.jump.t + d.interval
    ev = events_after_exchange(d)
    affects = d.events.affects
    for (x, k) in zip(ev.times, ev.reactions)
        d.jump.t <= x < target || error("an event at $x lies outside [$(d.jump.t), $target)")
        affects[k](d.jump)
    end
    d.jump.tprev = d.jump.t
    d.jump.t = target
    _close_handshake!(d, drained, clipped)
    return ev
end

"""
    advance_window!(rng, d, spec, y_prev, y_end, ymet; fixed = nothing, head = nothing)
        -> (log_weight, events)

Advance one particle across one window and return its incremental log weight and
the window's events. With `fixed` (a reference particle's [`WindowEvents`](@ref))
the events are replayed rather than proposed, and the same weight is computed for
them. With `head = (events, s)`, the events before `s` are kept and the rest of
the window is drawn from the proposal's own conditional given them: each gene's
bridge from its count at `s` to `y_end`, the other reactions forward from the
state at `s`, then the last second as usual. `s` must lie in the window's first
59 s. This is [`annealed_window`](@ref)'s move. The driver ends at 60m, and its
transcripts are checked against `y_end`.

**Second by second (M13, KIM-242).** When a rebuild refreshes constants inside
the window or transcription reads a copy number, a fresh particle's first 59 s are
proposed one handshake at a time, as the last second always is: the exchange, then
that second's events at the fresh constants and drained counters. The copy-number
module's path (M13's walk) is simulated over the whole window first, since it reads
only its own states, and each gene is bridged given the birth rate it sets, which
steps at most once ([`sample_piecewise_bridge`](@ref)). The weight is the same
expression, each transition probability taken under that piecewise rate; the
walk's proposal is its own law, so it cancels. The reference reads its piecewise
rates from its own walk events. A head (annealing) is refused here.

**A gene whose birth rate is 0 (KIM-306).** When a gene's birth rate at the
window's starting constants is 0 over the whole window, as when a pool its rebuild
reads is drained to 0, a bridge at that rate cannot propose a birth, but the target
allows births in the last second, at the constants rebuilt at 60m − 1. Such a gene
is proposed forward instead: its first 59 s are simulated from the composition's
own law with the other reactions, and only its last second is bridged. Its factor
in the weight is then its last-second transition probability alone, since its
first 59 s cancel. The choice reads only this particle's window-start state and
walk path, so the weight stays exact. A reference whose forward gene has a birth in
the first 59 s has target density zero, and gets weight zero.
"""
function advance_window!(rng::AbstractRNG, d::HandshakeDriver, spec::CSMCSpec,
                         y_prev::AbstractVector{<:Integer}, y_end::AbstractVector{<:Integer},
                         ymet; fixed::Union{Nothing, WindowEvents} = nothing,
                         head::Union{Nothing, Tuple{WindowEvents, Float64}} = nothing)
    fixed === nothing || head === nothing ||
        throw(ArgumentError("a window is either replayed or proposed from a head, not both"))
    tm = spec.tmap
    W = spec.window
    t0 = d.jump.t
    tlast = t0 + (W - 1) * d.interval            # 60m − 1
    tend = t0 + W * d.interval
    stepwise = _stepwise(d, spec)
    stepwise && head !== nothing && throw(ArgumentError(
        "an annealed window's head move holds the constants frozen, which this " *
        "composition's window, proposed second by second, does not allow (KIM-242)"))
    u0 = copy(d.jump.u)
    [u0[s] for s in tm.states] == y_prev || error("the particle's transcripts are not y_{m−1}")
    # The copy-number module's path over the whole window: drawn from its own law
    # for a fresh particle, the reference's own otherwise. Empty without one.
    walk = isempty(tm.walk) ? _NO_EVENTS :
           fixed === nothing ? propose_events(rng, d, spec, _NO_EVENTS, t0, tend; free = tm.walk) :
           _only(fixed, Set(tm.walk))
    # The genes whose birth rate is 0 over the whole window at its starting
    # constants are proposed forward, not bridged, over the first 59 s (KIM-306).
    pieces0 = _birth_pieces(d, tm, u0, walk, t0, W * d.interval)
    fwd = _forward_genes(pieces0)
    free59 = isempty(fwd) ? nothing : vcat(_free_reactions_default(d, tm), _forward_reactions(tm, fwd))
    lp60 = _log_transitions(d, spec, u0, y_prev, y_end, W * d.interval; walk, t0, skip = fwd)
    # A proposal cannot reach y_end at these constants: its target density is
    # zero, so it gets weight zero and is not advanced. It is never resampled.
    fixed === nothing && lp60 == -Inf && return -Inf, WindowEvents(Float64[], Int[])

    if fixed === nothing && head === nothing && stepwise
        imposed, _ = _bridge_genes(rng, d, spec, u0, y_end, t0, W * d.interval,
                                   (W - 1) * d.interval; walk, skip = fwd)
        first_part = _propose_stepwise!(rng, d, spec, _merge(_between(walk, t0, tlast), imposed),
                                        W - 1; extra = _forward_reactions(tm, fwd))
    elseif fixed === nothing && head === nothing
        imposed, _ = _bridge_genes(rng, d, spec, u0, y_end, t0, W * d.interval,
                                   (W - 1) * d.interval; skip = fwd)
        first_part = propose_events(rng, d, spec, imposed, t0, tlast; free = free59)
    elseif fixed === nothing
        hev, s = head
        t0 <= s < tlast || throw(ArgumentError("the head's cut $s lies outside [$t0, $tlast)"))
        k = searchsortedfirst(hev.times, s)
        # The jump state at s: the window's start with the head's events applied.
        w = _WorkU(copy(u0))
        for j in view(hev.reactions, 1:(k - 1))
            d.events.affects[j](w)
        end
        imposed, _ = _bridge_genes(rng, d, spec, w.u, y_end, s, t0 + W * d.interval - s, tlast - s;
                                   skip = fwd)
        tail = propose_events(rng, d, spec, imposed, s, tlast; u0 = w.u, free = free59)
        first_part = WindowEvents(vcat(hev.times[1:(k - 1)], tail.times),
                                  vcat(hev.reactions[1:(k - 1)], tail.reactions))
    else
        cut = searchsortedfirst(fixed.times, tlast)
        first_part = WindowEvents(fixed.times[1:cut - 1], fixed.reactions[1:cut - 1])
    end
    # A fresh particle proposed second by second is already at 60m − 1.
    fixed === nothing && head === nothing && stepwise || _replay_events!(d, first_part, W - 1)
    c = [d.jump.u[s] for s in tm.states]
    lastwalk = _between(walk, tlast, tend)
    lp1_prev = _log_transitions(d, spec, d.jump.u, c, y_end, d.interval;   # still R_{m−1}
                                walk = lastwalk, t0 = tlast, skip = fwd)
    # A forward gene at rate 0 has target density zero over the first 59 s if they
    # hold a birth. Only a reference can, if θ moved under it.
    zero_births = Set(tm.births[g] for g in fwd if pieces0[g].k == 0 && pieces0[g].k2 == 0)
    lp_fwd = fixed !== nothing && any(in(zero_births), first_part.reactions) ? -Inf : 0.0

    lp1_new = Ref(0.0)
    last = _last_step!(d, e -> begin
        lp1_new[] = _log_transitions(e, spec, e.jump.u, c, y_end, e.interval;   # R_m
                                     walk = lastwalk, t0 = tlast)
        if fixed === nothing && lp1_new[] == -Inf
            WindowEvents(Float64[], Int[])      # weight zero, as above
        elseif fixed === nothing && stepwise
            imp, _ = _bridge_genes(rng, e, spec, e.jump.u, y_end, tlast, e.interval, e.interval;
                                   walk = lastwalk)
            propose_events(rng, e, spec, _merge(lastwalk, imp), tlast, tlast + e.interval;
                           free = _free_reactions(e, tm))
        elseif fixed === nothing
            imp, _ = _bridge_genes(rng, e, spec, e.jump.u, y_end, tlast, e.interval, e.interval)
            propose_events(rng, e, spec, imp, tlast, tlast + e.interval)
        else
            cut = searchsortedfirst(fixed.times, tlast)
            WindowEvents(fixed.times[cut:end], fixed.reactions[cut:end])
        end
    end)
    lp1_new[] == -Inf && fixed === nothing && return -Inf, WindowEvents(Float64[], Int[])
    [d.jump.u[s] for s in tm.states] == y_end || error(
        "the window ended at transcripts $([d.jump.u[s] for s in tm.states]), not $y_end")
    lw = window_log_weight(lp60, lp1_new[], lp1_prev, _metabolite_loglik(d, spec, ymet)) + lp_fwd
    return lw, WindowEvents(vcat(first_part.times, last.times),
                            vcat(first_part.reactions, last.reactions))
end

_normalise(lw) = (w = exp.(lw .- maximum(lw)); w ./ sum(w))

# f(i) for i in 1:n, on Julia's threads when `threads` is set. Each call must
# write only its own slots. Each thread takes the next i as it frees up, so a slow
# call does not hold back a chunk behind it. The first error stops the threads
# taking more, and is thrown as itself rather than wrapped in a
# `TaskFailedException`, so a refusal keeps its type either way. The counter hands
# out i in order and the calls in flight finish, so the error thrown is the lowest
# failing i's, as the serial loop's would be.
function _each(f, n::Integer, threads::Bool)
    if !threads || n <= 1
        foreach(f, 1:n)
        return nothing
    end
    next = Threads.Atomic{Int}(1)
    stop = Threads.Atomic{Bool}(false)
    failed = Ref{Any}(nothing)
    lk = ReentrantLock()
    @sync for _ in 1:min(n, Threads.nthreads())
        Threads.@spawn while !stop[]
            i = Threads.atomic_add!(next, 1)
            i > n && break
            try
                f(i)
            catch e
                lock(lk) do
                    (failed[] === nothing || i < failed[][1]) && (failed[] = (i, e))
                end
                stop[] = true
            end
        end
    end
    failed[] === nothing || throw(failed[][2])
    return nothing
end

function _categorical(rng::AbstractRNG, w)
    u = rand(rng)
    c = 0.0
    for i in eachindex(w)
        c += w[i]
        u < c && return i
    end
    # Rounding can leave u above the sum: the last particle with weight, never
    # one with weight zero.
    return findlast(>(0), w)
end

# The log density of `ref`'s windows m..m+L−1 given a particle's state at the
# start of window m: path density plus metabolite likelihood, by replay.
function _future_logdensity(d0::HandshakeDriver, spec::CSMCSpec, data::CellData,
                            ref::Vector{WindowEvents}, m::Int, L::Int)
    d = restore(d0)
    T = size(data.transcripts, 2)
    s = 0.0
    for j in m:min(T, m + L - 1)
        path = JumpPath(ref[j].times, ref[j].reactions, d.events.labels)
        r = PathReplay(path, d; density = true)
        for _ in 1:spec.window
            replay_step!(d, r)
        end
        s += path_logdensity(r) + _metabolite_loglik(d, spec, view(data.metabolites, :, j))
    end
    return s
end

"""
    geometric_schedule(K; β1 = 1e-4) -> Vector{Float64}

`K` inverse temperatures rising geometrically from `β1` to exactly 1, for
[`annealed_window`](@ref) (spec/phases/16-recovery.md D16.3, §12 2026-10-02).
"""
function geometric_schedule(K::Integer; β1::Real = 1e-4)
    K >= 1 || throw(ArgumentError("a schedule needs at least one stage"))
    0 < β1 <= 1 || throw(ArgumentError("β1 must lie in (0, 1]"))
    K == 1 && return [1.0]
    β = [β1 * (1 / β1)^((k - 1) / (K - 1)) for k in 1:K]
    β[end] = 1.0
    return β
end

function _check_schedule(schedule)
    isempty(schedule) && throw(ArgumentError("a schedule needs at least one stage"))
    first(schedule) > 0 && issorted(schedule; lt = <=) && last(schedule) == 1 ||
        throw(ArgumentError("a schedule must rise strictly from above 0 to exactly 1"))
    return nothing
end

# One stage move at β, from the window-start driver `d`: keep `x` before a cut s
# drawn uniformly in the window's first 59 s, and redraw the rest from the
# proposal's conditional. The proposal cancels against the target π_β ∝ q · w^β,
# so the acceptance is min(1, (w′/w)^β), and the move is π_β-reversible. Returns
# the path, its log weight, and its driver at the window's end, or `nothing` for
# the driver when the move is rejected.
function _stage_move(rng, d, spec, y_prev, y_end, ymet, x::WindowEvents, lwx, β)
    s = d.jump.t + rand(rng) * (spec.window - 1) * d.interval
    e = restore(d)
    lw, ev = advance_window!(rng, e, spec, y_prev, y_end, ymet; head = (x, s))
    isfinite(lw) && log(rand(rng)) < β * (lw - lwx) && return ev, lw, e
    return x, lwx, nothing
end

"""
    annealed_window(rng, d, spec, y_prev, y_end, ymet, schedule; fixed = nothing)
        -> (log_weight, events, driver)

One particle's window by annealed importance sampling (spec/phases/16-recovery.md
D16.3, §12 2026-10-02). `d` is the particle at the window's start, and it is not
changed. The tempered targets are π_β ∝ q · w^β, where q is
[`advance_window!`](@ref)'s proposal and w its incremental weight, at each β of
`schedule`, which rises to 1. Each stage is one move: keep the path before a
uniform cut and redraw the rest from q's conditional, accepted at min(1, (w′/w)^β).

- **A fresh particle** draws x₀ from q and moves it through the stages. Its log
  weight is the AIS log weight, Σₖ (βₖ − βₖ₋₁) log w(xₖ₋₁), whose exponential is
  an unbiased estimate of ∫ q·w. Its events are the chain's final state.
- **The reference** (`fixed`) keeps its path. Its auxiliary chain is drawn
  backwards, xₖ₋₁ by the stage-k move from xₖ, for k = K down to 1, which is the
  extended target's conditional because each move is its own reversal. Its weight
  is computed the same way.

Returns the log weight, the window's events, and the particle's driver at 60m. A
proposal that cannot reach `y_end` has log weight −Inf.
"""
function annealed_window(rng::AbstractRNG, d::HandshakeDriver, spec::CSMCSpec,
                         y_prev::AbstractVector{<:Integer}, y_end::AbstractVector{<:Integer},
                         ymet, schedule::AbstractVector{<:Real};
                         fixed::Union{Nothing, WindowEvents} = nothing)
    _check_schedule(schedule)
    K = length(schedule)
    if fixed === nothing
        final = restore(d)
        lwx, x = advance_window!(rng, final, spec, y_prev, y_end, ymet)
        isfinite(lwx) || return -Inf, x, final
        logw = 0.0
        βprev = 0.0
        for β in schedule
            logw += (β - βprev) * lwx
            x, lwx, e = _stage_move(rng, d, spec, y_prev, y_end, ymet, x, lwx, β)
            e === nothing || (final = e)
            βprev = β
        end
        return logw, x, final
    end
    final = restore(d)
    lwx, _ = advance_window!(rng, final, spec, y_prev, y_end, ymet; fixed)
    x = fixed
    lws = zeros(K)                       # lws[k] = log w(x_{k−1})
    for k in K:-1:1
        x, lwx, _ = _stage_move(rng, d, spec, y_prev, y_end, ymet, x, lwx, schedule[k])
        lws[k] = lwx
    end
    logw = sum((schedule[k] - (k == 1 ? 0.0 : schedule[k - 1])) * lws[k] for k in 1:K)
    return logw, fixed, final
end

"""
    csmc_sweep(rng, base, spec, data, ref; N, lag = 0, schedule = nothing, bulk = nothing,
               threads = Threads.nthreads() > 1) -> (path, changed, latent)

One conditional SMC sweep for one cell (spec/phases/16-recovery.md D16.3).
`base` is the cell's driver at t = 0 at the current θ, `ref` the current path as
one [`WindowEvents`](@ref) per window, and `N` the particle count, the reference
included. Returns the new path and, per window, whether its events changed.

- `schedule` (a rising vector ending at 1, as [`geometric_schedule`](@ref) gives)
  anneals each particle's window by [`annealed_window`](@ref). It needs `lag = 0`.
- `lag = 0` is particle Gibbs: the reference keeps its own ancestor.
- `lag = L > 0` is ancestor sampling truncated at `L` windows. The reference's
  ancestor at window m is drawn in proportion to each candidate's weight times
  the density of the reference's next `L` windows from that candidate's state.
  At `L ≥ T` that is full PGAS, which is exact. Below it, the dropped windows
  bias the kernel (D16.5).

Each particle draws from its own generator, seeded from `rng`, so a sweep is
reproducible from one seed and uses no global stream.

`bulk` (one [`BulkObservation`](@ref) per window) replaces the per-cell panel in
`data.metabolites` with the bulk likelihood at the population mean, this cell's
particle substituted (§12 2026-10-05). `latent` is the returned path's panel
latent at each window's end, panel × windows, so a caller updating cells in turn
can refresh the others' sums without a replay.

`threads` runs each window's particles on Julia's threads. The result is
bitwise the same either way.

With `ref = nothing` no particle is pinned: the sweep is a plain SMC, and its
draw a fresh path, which is how a chain starts (16a.9a). `metabolites = false`
drops the metabolite term from the weight, so only the transcripts weigh.
"""
function csmc_sweep(rng::AbstractRNG, base::HandshakeDriver, spec::CSMCSpec, data::CellData,
                    ref::Union{Nothing, Vector{WindowEvents}}; N::Integer, lag::Integer = 0,
                    schedule::Union{Nothing, AbstractVector{<:Real}} = nothing,
                    bulk::Union{Nothing, AbstractVector{BulkObservation}} = nothing,
                    threads::Bool = Threads.nthreads() > 1, metabolites::Bool = true)
    T = size(data.transcripts, 2)
    pinned = ref !== nothing
    pinned || lag == 0 || throw(ArgumentError("ancestor sampling needs a reference"))
    bulk === nothing || length(bulk) == T ||
        throw(ArgumentError("$(length(bulk)) bulk observations for $T windows"))
    lag > 0 && bulk !== nothing &&
        throw(ArgumentError("ancestor sampling's future density does not score bulk data"))
    obs(m) = !metabolites ? nothing : bulk === nothing ? view(data.metabolites, :, m) : bulk[m]
    if schedule !== nothing
        lag == 0 || throw(ArgumentError("an annealed window runs under particle Gibbs only (lag = 0)"))
        _check_schedule(schedule)
    end
    !pinned || length(ref) == T ||
        throw(ArgumentError("the reference has $(length(ref)) windows, not $T"))
    N >= 2 || throw(ArgumentError("need at least two particles"))
    if _stepwise(base, spec)
        lag == 0 || throw(ArgumentError(
            "ancestor sampling is not supported for a composition whose windows are " *
            "proposed second by second (KIM-242); run particle Gibbs (lag = 0)"))
        schedule === nothing || throw(ArgumentError(
            "an annealed window is not supported for a composition whose windows are " *
            "proposed second by second (KIM-242)"))
    end
    y0 = [base.jump.u[s] for s in spec.tmap.states]
    particles = [restore(base) for _ in 1:N]
    events = Matrix{WindowEvents}(undef, N, T)
    ancestors = zeros(Int, N, T)
    lw = zeros(N)
    lat = Matrix{Vector{Float64}}(undef, N, T)
    for m in 1:T
        yprev = m == 1 ? y0 : data.transcripts[:, m - 1]
        if m > 1
            w = _normalise(lw)
            a = [_categorical(rng, w) for _ in 1:N]
            if lag > 0
                la = [log(w[i]) + _future_logdensity(particles[i], spec, data, ref, m, lag)
                      for i in 1:N]
                a[1] = _categorical(rng, _normalise(la))
            elseif pinned
                a[1] = 1
            end
            particles .= [restore(particles[a[i]]) for i in 1:N]
            ancestors[:, m] = a
        else
            ancestors[:, 1] = 1:N
        end
        seeds = rand(rng, UInt64, N)
        # Each particle owns its driver, its generator and its output slots, so
        # the particles of a window run in parallel and the sweep does not
        # depend on the schedule. Resampling stays on this task.
        _each(N, threads) do i
            prng = Xoshiro(seeds[i])
            fixed = pinned && i == 1 ? ref[m] : nothing
            if schedule === nothing
                lw[i], events[i, m] = advance_window!(prng, particles[i], spec, yprev,
                                                      data.transcripts[:, m], obs(m); fixed)
            else
                lw[i], events[i, m], particles[i] =
                    annealed_window(prng, particles[i], spec, yprev, data.transcripts[:, m],
                                    obs(m), schedule; fixed)
            end
            lat[i, m] = _panel_latent(particles[i], spec)
        end
        # A weight the resampling cannot use is a broken invariant, not a draw:
        # the reference must have positive target density, and no weight is NaN.
        pinned && !isfinite(lw[1]) && error(
            "window $m: the reference's log weight is $(lw[1]); its path has no " *
            "positive density under the target at this θ, or the proposal misses it")
        any(isnan, lw) && error("window $m: NaN log weights at particles $(findall(isnan, lw))")
    end
    k = _categorical(rng, _normalise(lw))
    path = Vector{WindowEvents}(undef, T)
    latent = zeros(length(spec.panel_rows), T)
    for m in T:-1:1
        path[m] = events[k, m]
        latent[:, m] = lat[k, m]
        k = ancestors[k, m]
    end
    changed = pinned ?
        [path[m].times != ref[m].times || path[m].reactions != ref[m].reactions for m in 1:T] :
        trues(T)
    return path, changed, latent
end

"""
    window_events(path, T; window = 60.0) -> Vector{WindowEvents}

A recorded [`JumpPath`](@ref) split into its `T` windows, `[60(m − 1), 60m)`.
"""
function window_events(path::JumpPath, T::Integer; window::Real = 60.0)
    out = WindowEvents[]
    for m in 1:T
        idx = findall(t -> (m - 1) * window <= t < m * window, path.times)
        push!(out, WindowEvents(path.times[idx], path.reactions[idx]))
    end
    return out
end

"The windows' events joined back into one [`JumpPath`](@ref)."
join_path(ws::AbstractVector{WindowEvents}, labels) =
    JumpPath(reduce(vcat, [w.times for w in ws]), reduce(vcat, [w.reactions for w in ws]), labels)

export TranscriptMap, transcript_map, CellData, CSMCSpec, WindowEvents, propose_events,
       window_log_weight, advance_window!, csmc_sweep, window_events, join_path,
       geometric_schedule, annealed_window, BulkObservation, bulk_window_observations

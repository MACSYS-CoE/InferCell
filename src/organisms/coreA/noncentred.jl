"""
A joint move for a rate constant and its reactions' paths in the exact sampler
(KIM-265).

Block 2 updates a rate from the firings and exposures of paths that block 3 drew at
that rate, so where those reactions fire thousands of times per cell (M13's DnaA
walk and its charging reaction) the conditional is far narrower than the posterior,
and the rate barely moves (KIM-245's pilot). This move changes the rate and the
paths together, by a partially non-centred parametrisation (Papaspiliopoulos,
Roberts and Sköld 2007, Statist. Sci. 22:59).

**The augmentation.** Let S be every reaction of the module the rate belongs to, and
of every jump module whose rate constants read what S's modules produce
([`joint_channels`](@ref); for M13's `k_chg`, translation too, KIM-268). By the
random time change (Kurtz), each reaction j in S fires when its integrated propensity
`Λ_j(t) = ∫ λ_j dt` reaches the next point of its own unit-rate Poisson process
`P_j`. The move's state is the rate, the points of every j in S (its *clocks*), and
the firing times of every reaction outside S (held *centred*). The path is a
deterministic function of the three.

- **Clocks from a path.** Given a path at the current rate, the points up to
  `Λ_j(T)` are the integrated propensities at j's firings. The point after them is
  `Λ_j(T) + Exp(1)`, by memorylessness, and any later point is the one before it plus
  `Exp(1)`. They are drawn only as a proposal needs them, and kept for the rest of
  the move ([`_nc_extract`](@ref)).
- **A path from clocks.** At a proposed rate, each cell is replayed handshake by
  handshake. The centred firings are applied at their fixed times, and each S
  reaction fires when its clock is reached, by the next-reaction method with every S
  propensity recomputed after each firing ([`_nc_retime`](@ref)). Propensities are
  constant between firings inside a handshake, because rate constants change only at
  a rebuild ([`path_logdensity`](@ref)), so the times are exact.
- **The target** on `x = ln θ`, with the clocks fixed, is the prior `Normal(x; μ, s)`
  (the LogNormal prior carried to `x`, as [`rate_log_conditional`](@ref) has it),
  plus every cell's path density over the centred reactions, plus the bulk
  likelihood at the cells' mean latent. The S reactions' own density, written in
  their clocks, is a product of unit exponentials that does not depend on θ, so it
  cancels from the ratio, and the map from clocks to times needs no Jacobian.
- **The move** is a random-walk Metropolis step on `x` with a fixed scale, over
  every cell at once, since the rate is pinned by counts pooled over all of them.
  The transcripts' births and deaths are centred, so every proposed path meets the
  observed counts. A proposal under which a centred firing has zero propensity has
  zero density and is rejected.

The clocks are refreshed from the path at every move, which is a Gibbs update of the
auxiliary points given the path, so the chain keeps no state beyond the path.
"""

"The rate constants the joint move updates, in the order a sweep moves them (KIM-265)."
const JOINT_TARGETS = (:k_chg, :k_b)

"""
    JOINT_SCALES

The joint move's random-walk scale on `ln θ` for each target, fixed in advance
(no adaptation). Set from the probe on KIM-245's pilot state
(`dev/scripts/m13_exact_mix/probe_result.md`, jobs 22358414-5). On ref_3, k_chg's
target falls by 50-120 at ±0.1 and jitters by several units at ±0.01, so its scale
is 0.01. k_b's falls by at most about 0.3 at ±0.1, so its scale is 0.1.
"""
const JOINT_SCALES = Dict(:k_chg => 0.01, :k_b => 0.1)

"The joint move's steps per target per sweep, by default (the same probe: about 100 s each on 50 cells)."
const JOINT_PROPOSALS = 5

"""
    joint_channels(models, labels, name; observed = Int[]) -> Vector{Int}

The set S the joint move for rate constant `name` re-times, as composed reactions (by
index into `labels`, the driver's event log), found from the model:

1. every reaction of the one module whose reactions `name` scales;
2. then, until nothing changes, every reaction of each further jump module with a
   `RateConstantEdge` in on a species that a module already in S produces (an `:out`
   edge). A centred reaction whose rate constant is rebuilt from what S makes would
   otherwise see its rate move under a proposal at fixed firing times (KIM-268).

A whole module joins, not only the reactions whose rate constant reads the edge,
because a module's reactions can also read each other's states directly. M13's
translocation reads the cytosolic ptsG that ptsG translation makes.

For M13's `:k_b` this is the DnaA walk and its fork, since the walk has no
`:out` edge. For `:k_chg` it is the charging reaction and all three translation
reactions. Translation's rate constants read charged tRNA, and translocation reads
ptsG translation's product. Nothing else reads a species S produces through a
`RateConstantEdge`, except charging itself on `M_trna_c`.

`observed` holds reactions that must stay centred, because their firings meet the
data (the transcripts' births and deaths). It is an error for S to reach one.
"""
function joint_channels(models, labels, name::Symbol;
                        observed::AbstractVector{<:Integer} = Int[])
    hits = [m for m in models if _rate_reactions(m, name) !== nothing]
    length(hits) == 1 || throw(ArgumentError(
        ":$name is not a rate constant the joint move can update: $(length(hits)) modules " *
        "name reactions it scales"))
    inS = Any[only(hits)]
    made = Set{Symbol}()
    while true
        for m in inS, e in coupling(m)
            e.direction === :out && push!(made, e.species)
        end
        new = [m for m in models
               if formalism(m) === :jump && !any(x -> x === m, inS) &&
                  any(e -> e isa RateConstantEdge && e.direction === :in &&
                           e.species in made, coupling(m))]
        isempty(new) && break
        append!(inS, new)
    end
    idx = Int[]
    for m in inS
        id = module_id(m)
        for j in eachindex(reactions(m))
            i = findfirst(==(Symbol(id, :_, j)), labels)
            i === nothing && error("a reaction of $id is missing from the driver's event log")
            i in observed && throw(ArgumentError(
                "the joint move for :$name would re-time $(labels[i]), whose firings " *
                "meet the data; it must stay centred"))
            push!(idx, i)
        end
    end
    return idx
end

"""
    JointMove(name, k, channels, w)

One target of the joint move: its name, its index in the setup's `cme`, the
reactions S it re-times ([`joint_channels`](@ref)), and its random-walk scale on
`ln θ`.
"""
struct JointMove
    name::Symbol
    k::Int
    channels::Vector{Int}
    w::Float64
end

"""
    joint_moves(g; scales = JOINT_SCALES) -> Vector{JointMove}

The joint moves a setup's chain makes: one per [`JOINT_TARGETS`](@ref) name among
its free rate constants, in that order. Empty for M0 and the reduced model, whose
chains are then unchanged.
"""
function joint_moves(g::GibbsSetup; scales = JOINT_SCALES)
    labels = first(g.pristine).events.labels
    out = JointMove[]
    for name in JOINT_TARGETS
        k = findfirst(==(name), g.cme)
        k === nothing && continue
        S = joint_channels(g.models, labels, name;
                           observed = vcat(g.tmap.births, g.tmap.deaths))
        push!(out, JointMove(name, k, S, Float64(scales[name])))
    end
    return out
end

# One cell's clocks: for each channel of S (in the move's order), its unit-rate
# points, extended as a proposal needs them from the cell's own generator.
mutable struct _NCClocks
    points::Vector{Vector{Float64}}
    rng::Xoshiro
end

# The point `i` of channel `s`, drawing the points up to it if needed.
function _nc_point!(cl::_NCClocks, s::Int, i::Int)
    pts = cl.points[s]
    while length(pts) < i
        push!(pts, last(pts) + randexp(cl.rng))
    end
    return pts[i]
end

# A cell's panel latent at the save just reached, as block 1 reads it.
_nc_latent!(lat, d, rows, k) =
    for (j, i) in enumerate(rows)
        lat[j, k] = d.ode.u[i] * d.factor + d.rounding.remainders[i]
    end

"""
    _nc_extract(base, path, S, nsave, save_every, rows, rng)
        -> (clocks, fixed_times, fixed_reactions, logpath, latents, slogpath)

Replay `path` from `base` (a t = 0 driver at the current θ), as
[`replay_step!`](@ref) does, and read off what the move holds fixed: each S
reaction's clock points (the integrated propensity at each of its firings, then
`Λ(T) + Exp(1)`), and the centred firings. `logpath` is the path's log-density over
the centred reactions only, and `latents` the panel latent at each save.
`slogpath` is the S reactions' own log-density, which the move does not need: the
two add to [`path_logdensity`](@ref)'s, which the test checks.
"""
function _nc_extract(base::HandshakeDriver, path::JumpPath, S::Vector{Int}, nsave::Int,
                     save_every::Int, rows::Vector{Int}, rng::Xoshiro)
    d = restore(base)
    rates, affects = d.events.rates, d.events.affects
    nr = length(rates)
    slot = zeros(Int, nr)
    for (s, j) in enumerate(S)
        slot[j] = s
    end
    exposure = zeros(nr)
    points = [Float64[] for _ in S]
    logsum = 0.0
    slogsum = 0.0
    fixed_t, fixed_k = Float64[], Int[]
    latents = zeros(length(rows), nsave)
    pt, pk = path.times, path.reactions
    nxt = searchsortedfirst(pt, d.jump.t)
    for k in 1:nsave
        for _ in 1:save_every
            _, drained, clipped = _exchange!(d)
            target = d.jump.t + d.interval
            t = d.jump.t
            while nxt <= length(pt) && pt[nxt] < target
                τ, r = pt[nxt], pk[nxt]
                _nc_accrue!(exposure, rates, d, t, τ)
                λ = rates[r](d.jump.u, d.jump.p, τ)
                if slot[r] > 0
                    push!(points[slot[r]], exposure[r])
                    slogsum += λ > 0 ? log(λ) : -Inf
                else
                    logsum += λ > 0 ? log(λ) : -Inf
                    push!(fixed_t, τ)
                    push!(fixed_k, r)
                end
                affects[r](d.jump)
                t = τ
                nxt += 1
            end
            _nc_accrue!(exposure, rates, d, t, target)
            d.jump.tprev = d.jump.t
            d.jump.t = target
            _close_handshake!(d, drained, clipped)
        end
        _nc_latent!(latents, d, rows, k)
    end
    for (s, j) in enumerate(S)
        push!(points[s], exposure[j] + randexp(rng))
    end
    centred, own = 0.0, 0.0
    for j in 1:nr
        slot[j] == 0 ? (centred += exposure[j]) : (own += exposure[j])
    end
    logpath = logsum == -Inf ? -Inf : logsum - centred
    slogpath = slogsum == -Inf ? -Inf : slogsum - own
    return _NCClocks(points, rng), fixed_t, fixed_k, logpath, latents, slogpath
end

# Every propensity's integral over [t0, t1) at the current state, as
# `_accrue_exposure!` adds it in a replay.
function _nc_accrue!(exposure, rates, d, t0, t1)
    dt = t1 - t0
    dt > 0 || return nothing
    u, p = d.jump.u, d.jump.p
    for j in eachindex(rates)
        exposure[j] += rates[j](u, p, t0) * dt
    end
    return nothing
end

"""
    _nc_retime(base, fixed_times, fixed_reactions, S, clocks, nsave, save_every, rows)
        -> (times, reactions, logpath, latents)

The path the move proposes: replay from `base` (a t = 0 driver at the proposed θ),
applying each centred firing at its fixed time and firing each S reaction when its
integrated propensity reaches its next clock point. Every S propensity is recomputed
after every firing, of either kind, so the firing times are those of the random time
change exactly. Returns the merged path, its log-density over the centred reactions, and the panel
latent at each save. If a centred firing has zero propensity it returns at once with
log-density `-Inf` and the path and latents only partly filled.
"""
function _nc_retime(base::HandshakeDriver, fixed_t::Vector{Float64}, fixed_k::Vector{Int},
                    S::Vector{Int}, cl::_NCClocks, nsave::Int, save_every::Int,
                    rows::Vector{Int})
    d = restore(base)
    rates, affects = d.events.rates, d.events.affects
    nr = length(rates)
    centred = trues(nr)
    centred[S] .= false
    exposure = zeros(nr)              # centred reactions only
    Λ = zeros(length(S))              # S reactions' integrated propensities
    fired = zeros(Int, length(S))     # how many points of each S clock are used
    λS = zeros(length(S))
    logsum = 0.0
    times, rxns = Float64[], Int[]
    latents = zeros(length(rows), nsave)
    nf = length(fixed_t)
    f = searchsortedfirst(fixed_t, d.jump.t)
    for k in 1:nsave
        for _ in 1:save_every
            _, drained, clipped = _exchange!(d)
            target = d.jump.t + d.interval
            t = d.jump.t
            while true
                u, p = d.jump.u, d.jump.p
                tS, sS = Inf, 0
                for (s, j) in enumerate(S)
                    λ = rates[j](u, p, t)
                    λS[s] = λ
                    if λ > 0
                        # Roundoff can leave Λ a hair past the point; fire at t then.
                        τ = t + max(_nc_point!(cl, s, fired[s] + 1) - Λ[s], 0.0) / λ
                        τ < tS && ((tS, sS) = (τ, s))
                    end
                end
                tF = f <= nf ? fixed_t[f] : Inf
                τ = min(tS, tF)
                τ < target || break
                dt = τ - t
                if dt > 0
                    for j in 1:nr
                        centred[j] && (exposure[j] += rates[j](u, p, t) * dt)
                    end
                    for s in eachindex(S)
                        Λ[s] += λS[s] * dt
                    end
                end
                if tF <= tS
                    r = fixed_k[f]
                    λ = rates[r](u, p, τ)
                    # A centred firing with zero propensity: zero density, so stop here
                    # rather than replay an impossible path on.
                    λ > 0 || return times, rxns, -Inf, latents
                    logsum += log(λ)
                    f += 1
                else
                    r = S[sS]
                    fired[sS] += 1
                    Λ[sS] = cl.points[sS][fired[sS]]     # exactly at the point, no drift
                end
                push!(times, τ)
                push!(rxns, r)
                affects[r](d.jump)
                t = τ
            end
            dt = target - t
            if dt > 0
                u, p = d.jump.u, d.jump.p
                for j in 1:nr
                    centred[j] && (exposure[j] += rates[j](u, p, t) * dt)
                end
                for s in eachindex(S)
                    Λ[s] += λS[s] * dt
                end
            end
            d.jump.tprev = d.jump.t
            d.jump.t = target
            _close_handshake!(d, drained, clipped)
        end
        _nc_latent!(latents, d, rows, k)
    end
    return times, rxns, logsum - sum(exposure), latents
end

# The bulk term's squared log residuals at the cells' mean latent, and their count,
# as block 1 scores them.
function _nc_bulk(g::GibbsSetup, latents)
    isempty(g.rows) && return 0.0, 0
    C = length(latents)
    xsum = sum(latents)
    sumsq = 0.0
    n = 0
    for k in axes(g.bulk, 2), j in axes(g.bulk, 1)
        sumsq += (log(g.bulk[j, k]) - log(max(xsum[j, k] / C, g.floor)))^2
        n += 1
    end
    return sumsq, n
end

"""
    joint_log_target(g, mv, x, logpaths, latents, σ) -> Float64

The joint move's log target at `x = ln θ` for target `mv`: the prior on `x`, the
cells' centred path log-densities, and the bulk likelihood at σ.
"""
function joint_log_target(g::GibbsSetup, mv::JointMove, x::Real, logpaths, latents, σ::Real)
    μ, s = params(g.cme_priors[mv.k])
    lp = sum(logpaths)
    lp == -Inf && return -Inf
    ss, n = _nc_bulk(g, latents)
    return logpdf(Normal(μ, s), x) + lp + _log_lognormal(ss, n, σ)
end

"""
    joint_rate_move!(s, g, mv; proposals = 1, threads = Threads.nthreads() > 1,
                     target = joint_log_target) -> Int

`proposals` Metropolis steps of the joint move for target `mv` on chain `s`, all
cells at once, with the clocks drawn once from the current path and kept across the
steps. On an accepted step the rate, every cell's path, its latents and its t = 0
driver move together. Returns how many steps were accepted.

`target` is the log target, [`joint_log_target`](@ref) unless a check swaps in a
deliberately wrong one to show the Geweke test can see it
(`dev/scripts/m13_exact_mix/geweke_joint.jl`, mode `sabotage`).

Every random number comes from `s.rng` in a fixed order (one seed per cell, then one
normal and one uniform per step), and each cell draws its clocks from its own
generator, so a threaded move equals an unthreaded one bitwise.
"""
function joint_rate_move!(s, g::GibbsSetup, mv::JointMove; proposals::Integer = 1,
                          threads::Bool = Threads.nthreads() > 1,
                          target = joint_log_target)
    C = length(s.paths)
    T = size(g.bulk, 2)
    labels = first(s.bases).events.labels
    interval = first(s.bases).interval
    seeds = [rand(s.rng, UInt64) for _ in 1:C]
    clocks = Vector{_NCClocks}(undef, C)
    fixed_t = Vector{Vector{Float64}}(undef, C)
    fixed_k = Vector{Vector{Int}}(undef, C)
    logpaths = zeros(C)
    latents = Vector{Matrix{Float64}}(undef, C)
    _each(C, threads) do c
        clocks[c], fixed_t[c], fixed_k[c], logpaths[c], latents[c], _ =
            _nc_extract(s.bases[c], join_path(s.paths[c], labels), mv.channels, T, g.window,
                        g.rows, Xoshiro(seeds[c]))
    end
    x = log(s.cme[mv.k])
    current = target(g, mv, x, logpaths, latents, s.σ)
    isfinite(current) || error(
        "the joint move for :$(mv.name) starts where the target is $current; the chain's " *
        "path should have positive density at its own θ")
    accepted = 0
    for _ in 1:proposals
        x1 = x + mv.w * randn(s.rng)
        logu = log(rand(s.rng))
        cme1 = copy(s.cme)
        cme1[mv.k] = exp(x1)
        bases1 = _gibbs_bases(g, cme1, s.u; threads)
        paths1 = Vector{JumpPath}(undef, C)
        logpaths1 = zeros(C)
        latents1 = Vector{Matrix{Float64}}(undef, C)
        _each(C, threads) do c
            tt, rr, logpaths1[c], latents1[c] =
                _nc_retime(bases1[c], fixed_t[c], fixed_k[c], mv.channels, clocks[c], T,
                           g.window, g.rows)
            paths1[c] = JumpPath(tt, rr, labels)
        end
        proposed = target(g, mv, x1, logpaths1, latents1, s.σ)
        if logu < proposed - current
            x, current = x1, proposed
            s.cme = cme1
            s.bases = bases1
            s.paths = [window_events(p, T; window = g.window * interval) for p in paths1]
            s.latents = latents1
            accepted += 1
        end
    end
    return accepted
end

export JOINT_TARGETS, JOINT_SCALES, JOINT_PROPOSALS, joint_channels, JointMove, joint_moves,
       joint_log_target, joint_rate_move!

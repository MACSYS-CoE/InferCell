"""
Track B's approximate likelihood, and NUTS on it (spec/phases/approximate-method.md
§3, task B5; §12 2026-10-23, "B5 as planned").

For θ, with σ_b sampled beside it,

```
p̃(θ | D) ∝ p(θ) · Π_cells Π_g L_tx,g(θ; k̄_tx(θ)) · N(log z; m(θ) + δ, σ_b² I + S)
```

- `m(θ)` is `log max(x̄, 1)` on the panel at the 60 s saves, with x̄ in particles,
  from route (ii) ([`build_mean_field_problem`](@ref)).
- `k̄_tx(θ)` are the transcription constants route (ii) rebuilt, read at t = 0 and
  at each switch, `60m − 1`, from the route's own pools. They are scored by B1's
  exact factor ([`transcript_loglik`](@ref)).
- δ and S come from a reference ensemble at a reference θ and are held fixed
  ([`reference_ensemble`](@ref), [`delta_and_S`](@ref)). At δ = 0 and S = 0 the
  bulk factor is block 1's lognormal.

The density is over x = (log θ, log σ_b), with the exact sampler's priors: a
`Normal` on each log, and each reverse constant derived through Haldane with no
prior term. A θ the route or the factor cannot score has density −∞, not an error.
"""

"""
    MixedSetup

What a fit of the mixed likelihood holds fixed: the original composition, its route
(ii) build, one [`TranscriptFactor`](@ref) per cell, where each gene's rebuilt
constant sits, the panel rows, the save and switch times, the log bulk record, δ
and S, the parameters with their priors on the log scale, and the data streams
scored. Built by [`mixed_setup`](@ref).
"""
struct MixedSetup{R <: MeanFieldRoute}
    models::Vector{AbstractSubModel}
    route::R
    factors::Vector{TranscriptFactor}
    loci::Vector{Symbol}
    lengths::Vector{Int}
    tx_slots::Vector{Tuple{Int, Int}}
    rows::Vector{Int}
    saves::Vector{Float64}
    switches::Vector{Float64}
    logz::Vector{Float64}
    delta::Vector{Float64}
    S::Matrix{Float64}
    rate_ratio::Matrix{Float64}
    floor::Float64
    names::Vector{Symbol}
    forwards::Vector{Symbol}
    prior_mu::Vector{Float64}
    prior_sd::Vector{Float64}
    sigma_prior::Normal{Float64}
    abstol::Float64
    reltol::Float64
    maxiters::Int
    box_sd::Float64
    streams::Vector{Symbol}
end

const MIXED_STREAMS = (:tx, :bulk)

"""
    mixed_setup(ds; models = m0_models(), targets = M0_TARGETS, panel = M0_PANEL,
                delta = nothing, S = nothing, floor = 1.0,
                sigma_prior = SIGMA_MET_PRIOR, window = 60, abstol = 1e-10,
                reltol = 1e-8, maxiters = 10^4, box_sd = 6,
                streams = (:tx, :bulk), closure = :ca) -> MixedSetup

A fit's fixed ingredients for a dataset `ds` with a bulk record, as
[`m0_dataset`](@ref) returns. `delta` (panel × saves, or its `vec`) and `S`
(square, in the same order, pools fastest) default to zero, which is pass 1 of
the reference θ (§12 2026-10-23, "B5 as planned").

Each cell's transcripts start from the composition's fixed initial condition,
since the record drops t = 0. `abstol` and `reltol` are route (ii)'s solve
tolerances, [`solve_mean_field`](@ref)'s by default. `maxiters` caps its steps: an
ordinary M0 solve takes about 1,200 out to ±4 prior SD. x outside the box
`prior mean ± box_sd · prior SD`, per coordinate, has density −∞ and is not solved
(§12 2026-10-23, "B5's support box"). Each gene's factor is sized for the support:
`kmax = TURNOVER_CEILING / (len − 1)`, which bounds the transcription constant, and
`μmin` = krnadeg's prior quantile at 1e-6 over `len`.

`streams` names the data scored (§12 2026-10-24, "B7 as planned"): `:tx`, the
transcript factors, and `:bulk`, the bulk factor. A fit with one stream keeps
the other's prior: with `(:tx,)`, σ_b's posterior is its prior. The rate support
the factors were sized for is checked only when `:tx` is scored.

A dataset that records its `targets`, as [`corea_dataset`](@ref) does, must be
given the same `targets` here, so a fit cannot score a different free set from
the one its truth was drawn over.

On M13 (`models = m13_models(), targets = M13_TARGETS`; KIM-243, route R1)
`closure` picks the DnaA × site closure, `:ca` or `:pm` ([`SiteBinding`](@ref));
charging is a product of means read from the live pools ([`PendingDebits`](@ref)).
With `copy_number` transcription the factor scores each piece of a window at
`k_g · Ḡ_g`, Ḡ_g the route's mean copy number averaged over that piece, and
`kmax` doubles, since one origin at most doubles a gene.
"""
function mixed_setup(ds; models = m0_models(), targets = M0_TARGETS,
                     panel::AbstractVector{Symbol} = M0_PANEL, delta = nothing, S = nothing,
                     rate_ratio = nothing, floor::Real = 1.0,
                     sigma_prior::LogNormal = SIGMA_MET_PRIOR, window::Real = 60,
                     abstol::Real = 1e-10, reltol::Real = 1e-8, maxiters::Integer = 10^4,
                     box_sd::Real = 6, streams = MIXED_STREAMS, closure::Symbol = :ca)
    st = collect(Symbol, streams)
    !isempty(st) && allunique(st) && all(in(MIXED_STREAMS), st) || throw(ArgumentError(
        "streams must be distinct entries of $MIXED_STREAMS, got $(Tuple(st))"))
    hasproperty(ds, :targets) && collect(Symbol, ds.targets) != collect(Symbol, targets) &&
        throw(ArgumentError("the dataset's truth was drawn over $(ds.targets), but " *
                            "targets = $(collect(Symbol, targets)); pass the dataset's"))
    ms = collect(AbstractSubModel, models)
    times = Float64.(ds.times)
    M = length(times)
    times == window .* (1:M) || throw(ArgumentError(
        "the record's saves must be every $window s from $window s, as the rebuild's are"))
    tx = only(m for m in ms if m isa CoreATranscription)
    loci = [g.locus for g in tx.genes]
    lens = [g.length for g in tx.genes]
    dosage = tx.copy_number ? [gene_state(l) for l in loci] : Symbol[]
    rt = build_mean_field_problem(ms; tspan = (0.0, times[end]), complete = true, closure,
                                  integrate = dosage)
    dec = only(m for m in ms if m isa CoreATranscriptDecay)
    [g.length for g in dec.genes] == lens || error(
        "transcription and decay disagree on the genes or their lengths")
    tx_slots = map(loci) do l
        name = Symbol(:k_tx_, l)
        hits = [(i, j) for (i, r) in enumerate(rt.rebuilds) for (j, n) in enumerate(r.names)
                if n === name]
        length(hits) == 1 || error("route (ii) rebuilds :$name $(length(hits)) times, not once")
        only(hits)
    end
    rt.rebuild_times == times .- rt.interval || throw(ArgumentError(
        "route (ii)'s switches $(rt.rebuild_times) are not one handshake before the saves"))

    gi = [findfirst(==(l), ds.genes) for l in loci]
    any(isnothing, gi) && error("the dataset does not record every transcribed gene")
    y0 = map(loci) do l
        v = rt.prob.u0[findfirst(==(transcript_state(l)), rt.state_names)]
        isinteger(v) || error("the initial transcript count of $l is $v, not whole")
        Int(v)
    end
    krnadeg_prior = _parameter_by_name(ms, :krnadeg).prior
    kmax = (tx.copy_number ? 2 : 1) .* TURNOVER_CEILING ./ (lens .- 1)
    μmin = quantile(krnadeg_prior, 1e-6) ./ lens
    factors = [TranscriptFactor(y0, Matrix{Int}(ds.transcripts[c, gi, :]); kmax, μmin)
               for c in axes(ds.transcripts, 1)]

    rows = [findfirst(==(o), rt.state_names) for o in panel]
    any(isnothing, rows) && error("route (ii) does not hold every panel pool")
    size(ds.bulk) == (length(panel), M) || throw(DimensionMismatch(
        "the bulk record is $(size(ds.bulk)), not $(length(panel)) pools × $M saves"))
    n = length(panel) * M
    δ = delta === nothing ? zeros(n) : Float64.(vec(delta))
    Σ = S === nothing ? zeros(n, n) : Matrix{Float64}(S)
    length(δ) == n && size(Σ) == (n, n) || throw(DimensionMismatch(
        "δ and S must have $n entries per side, pools fastest"))

    switches = vcat(0.0, rt.rebuild_times)
    R = rate_ratio === nothing ? ones(Float64, length(loci), length(switches)) :
        Matrix{Float64}(rate_ratio)
    size(R) == (length(loci), length(switches)) || throw(DimensionMismatch(
        "rate_ratio must be $(length(loci)) genes × $(length(switches)) switches, got $(size(R))"))
    all(r -> isfinite(r) && r > 0, R) ||
        throw(ArgumentError("rate_ratio entries must be finite and positive"))

    priors = map(n -> _parameter_by_name(ms, n).prior, targets)
    all(p -> p isa LogNormal, priors) || throw(ArgumentError("every target needs a LogNormal prior"))
    forwards = [r.forward for r in haldane_relations(ms) if r.forward in targets]
    return MixedSetup(ms, rt, factors, loci, lens, tx_slots, rows, times,
                      switches, vec(log.(ds.bulk)), δ, Σ, R, Float64(floor),
                      collect(Symbol, targets), forwards,
                      [Float64(params(p)[1]) for p in priors],
                      [Float64(params(p)[2]) for p in priors],
                      Normal(Float64.(params(sigma_prior))...), Float64(abstol), Float64(reltol),
                      Int(maxiters), Float64(box_sd), st)
end

"""
    with_reference(s, delta, S; rate_ratio = nothing) -> MixedSetup

`s` with δ and S replaced (pass 2 of the reference θ), and optionally the
transcript-factor Jensen rate-ratio correction `rate_ratio` (`R(θ_ref)`, genes ×
switches; [`transcription_rate_ratio`](@ref)). Leaving `rate_ratio = nothing`
keeps `s.rate_ratio` (all ones by default).
"""
function with_reference(s::MixedSetup, delta, S; rate_ratio = nothing)
    δ, Σ = Float64.(vec(delta)), Matrix{Float64}(S)
    length(δ) == length(s.delta) && size(Σ) == size(s.S) ||
        throw(DimensionMismatch("δ or S does not match the setup's panel × saves"))
    R = rate_ratio === nothing ? s.rate_ratio : Matrix{Float64}(rate_ratio)
    size(R) == (length(s.loci), length(s.switches)) || throw(DimensionMismatch(
        "rate_ratio must be $(length(s.loci)) genes × $(length(s.switches)) switches, got $(size(R))"))
    all(r -> isfinite(r) && r > 0, R) ||
        throw(ArgumentError("rate_ratio entries must be finite and positive"))
    return MixedSetup(s.models, s.route, s.factors, s.loci, s.lengths, s.tx_slots, s.rows,
                      s.saves, s.switches, s.logz, δ, Σ, R, s.floor, s.names, s.forwards,
                      s.prior_mu, s.prior_sd, s.sigma_prior, s.abstol, s.reltol,
                      s.maxiters, s.box_sd, s.streams)
end

"""
    mixed_parameter_names(s) -> Vector{Symbol}

The coordinates of x: `log_<target>` for each target, then `log_sigma_b`.
"""
mixed_parameter_names(s::MixedSetup) = _log_names(s.names)

# The chain coordinates for a list of targets, shared with `infer`'s exact route.
_log_names(targets) = vcat([Symbol(:log_, n) for n in targets], :log_sigma_b)

"""
    mixed_prior_median(s) -> Vector{Float64}

x at the prior median: each log prior's mean.
"""
mixed_prior_median(s::MixedSetup) = vcat(s.prior_mu, s.sigma_prior.μ)

"""
    mixed_prior_sd(s) -> Vector{Float64}

Each coordinate of x's prior SD, in `mixed_parameter_names`' order.
"""
mixed_prior_sd(s::MixedSetup) = vcat(s.prior_sd, s.sigma_prior.σ)

"""
    mixed_box(s) -> (lower, upper)

The support box in x: each coordinate's prior mean ± `box_sd` prior SDs.
"""
function mixed_box(s::MixedSetup)
    sd = mixed_prior_sd(s)
    return (mixed_prior_median(s) .- s.box_sd .* sd, mixed_prior_median(s) .+ s.box_sd .* sd)
end

# Every parameter write for θ, each reverse constant derived through Haldane.
function _mixed_writes(s::MixedSetup, θ::AbstractVector)
    plain = [n => v for (n, v) in zip(s.names, θ) if !(n in s.forwards)]
    derived = derived_ode_values(s.models, [n => v for (n, v) in zip(s.names, θ) if n in s.forwards])
    return vcat(plain, derived)
end

# Route (ii) at θ, saved at t = 0, the switches and the saves; `nothing` when the
# route cannot run there (an overdraw, or a solve that does not succeed).
function _mixed_solve(s::MixedSetup, θ::AbstractVector)
    p = mean_field_parameters(s.route, _mixed_writes(s, θ))
    saveat = sort(unique(vcat(s.switches, s.saves)))
    sol = try
        solve_mean_field(s.route; p, saveat, abstol = s.abstol, reltol = s.reltol,
                         maxiters = s.maxiters)
    catch e
        e isa PoolOverdraw && return nothing
        rethrow()
    end
    successful_retcode(sol) || return nothing
    return (; sol, p)
end

_state_at(sol, t) = sol.u[findfirst(τ -> isapprox(τ, t; atol = 1e-9), sol.t)]

"""
    route_transcription_rates(s, sol, p) -> Matrix

The transcription constants route (ii) ran, genes × (windows + 1), in the order
[`transcript_loglik`](@ref) reads them. Column 1 is rebuilt from the pools at
t = 0, and column m + 1 from those at the switch `60m − 1`. `sol` must be saved
at both. Generic in the solution's number type.
"""
route_transcription_rates(s::MixedSetup, sol, p) =
    transcription_rates_from_states(s, p, [_state_at(sol, t) for t in s.switches])

"""
    transcription_rates_from_states(s, p, states) -> Matrix

The transcription constants the 60 s rebuild writes at parameters `p` from the
route states `states`, one per switch in `s.switches`' order: genes ×
(windows + 1). [`route_transcription_rates`](@ref) is this at route (ii)'s own
solve. The modular arm's data plug-in passes states built from the observed
panel instead ([`panel_plugin_states`](@ref)). Generic in `p`'s number type.
"""
function transcription_rates_from_states(s::MixedSetup, p, states::AbstractVector)
    length(states) == length(s.switches) || throw(DimensionMismatch(
        "$(length(states)) states for $(length(s.switches)) switches"))
    rt = s.route
    cols = map(zip(s.switches, states)) do (t, u)
        vals = Dict(i => _route_rebuilt_values(rt.rebuilds[i], p, u, t)
                    for i in unique(first.(s.tx_slots)))
        [vals[i][j] for (i, j) in s.tx_slots]
    end
    return reduce(hcat, cols)
end

"""
    mean_field_log_bulk(s, sol) -> Vector

`log max(x̄, floor)` on the panel at the saves, pools fastest, with x̄ in
particles at the route's live volume.
"""
function mean_field_log_bulk(s::MixedSetup, sol)
    rt = s.route
    out = map(s.saves) do t
        u = _state_at(sol, t)
        f = _route_geometry(rt, rt.n_idx == 0 ? zero(eltype(u)) : u[rt.n_idx]).factor
        [log(max(u[i] * f, s.floor)) for i in s.rows]
    end
    return reduce(vcat, out)
end

"""
    bulk_loglik(s, m, σ) -> Real

`log N(log z; m + δ, σ² I + S)`, one Cholesky per call.
"""
function bulk_loglik(s::MixedSetup, m::AbstractVector, σ::Real)
    r = s.logz .- m .- s.delta
    Σ = s.S + σ^2 * I
    C = cholesky(Symmetric(Σ))
    return -(dot(r, C \ r) + logdet(C) + length(r) * log(2π)) / 2
end

"""
    mixed_loglik(s, x) -> Real

The transcript and bulk factors at x = (log θ, log σ_b), without the prior, each
when its stream is scored (`s.streams`). −Inf outside the support box
([`mixed_box`](@ref)), where route (ii) cannot run or reaches its step cap, or,
when the transcripts are scored, where a rate leaves the support the factors
were sized for (§12 2026-10-23, "B5 as planned" and "B5's support box").
"""
function mixed_loglik(s::MixedSetup, x::AbstractVector)
    n = length(s.names)
    lo, hi = mixed_box(s)
    all(i -> lo[i] <= _primal(x[i]) <= hi[i], eachindex(lo)) || return oftype(exp(x[n + 1]), -Inf)
    θ = exp.(x[1:n])
    σ = exp(x[n + 1])
    r = _mixed_solve(s, θ)
    r === nothing && return oftype(σ, -Inf)
    tx = :tx in s.streams ?
         _tx_factor(s, route_transcription_rates(s, r.sol, r.p) .* s.rate_ratio, θ, σ, route_dosage(s, r.sol)) :
         zero(σ)
    isfinite(tx) || return tx
    bulk = :bulk in s.streams ? bulk_loglik(s, mean_field_log_bulk(s, r.sol), σ) : zero(σ)
    return tx + bulk
end

# The transcript factor at rates `k` and θ's krnadeg, or −Inf where a rate
# leaves the support the factors were sized for. With `dosage`, (Ḡ₀, Ḡ₁) from
# `route_dosage`, each window's 59 s piece runs at `k[:, m] .* Ḡ₀[:, m]` and its last
# second at `k[:, m + 1] .* Ḡ₁[:, m]`.
function _tx_factor(s::MixedSetup, k, θ, σ, dosage = nothing)
    μ = θ[findfirst(==(:krnadeg), s.names)] ./ s.lengths
    M = size(k, 2) - 1
    k0, k1 = dosage === nothing ? (k, k) :
             (k[:, 1:M] .* dosage[1], k[:, 2:(M + 1)] .* dosage[2])
    f1 = first(s.factors)
    for g in eachindex(μ)
        _primal(μ[g]) >= f1.μmin[g] || return oftype(σ, -Inf)
        all(j -> _primal(k0[g, j]) <= f1.kmax[g], axes(k0, 2)) || return oftype(σ, -Inf)
        all(j -> _primal(k1[g, j]) <= f1.kmax[g], axes(k1, 2)) || return oftype(σ, -Inf)
    end
    dosage === nothing && return transcript_loglik(s.factors, k, μ)
    return transcript_loglik(s.factors, k0, k1, μ)
end

"""
    route_dosage(s, sol) -> Union{Nothing, Tuple{Matrix, Matrix}}

Each transcribed gene's mean copy number averaged over each piece of each window,
from route (ii)'s running integrals of the gene states (KIM-243): `(Ḡ₀, Ḡ₁)`, genes ×
windows, over window m's first piece, from its start to the switch `60m − 1`, and
over its last second. `nothing` when transcription keeps the genes fixed, as on M0.
"""
function route_dosage(s::MixedSetup, sol)
    rows = _dosage_rows(s)
    rows === nothing && return nothing
    cum(t) = (u = _state_at(sol, t); [u[i] for i in rows])
    starts = vcat(0.0, s.saves[1:(end - 1)])
    sw = s.switches[2:end]
    a = reduce(hcat, [(cum(t1) .- cum(t0)) ./ (t1 - t0) for (t0, t1) in zip(starts, sw)])
    b = reduce(hcat, [(cum(t1) .- cum(t0)) ./ (t1 - t0) for (t0, t1) in zip(sw, s.saves)])
    return (a, b)
end

# The route's rows of each gene's running dosage integral, or `nothing`.
function _dosage_rows(s::MixedSetup)
    names = s.route.state_names
    rows = [findfirst(==(Symbol(:integral_, gene_state(l))), names) for l in s.loci]
    all(isnothing, rows) && return nothing
    any(isnothing, rows) && error("route (ii) integrates some genes' dosage, not all")
    return Vector{Int}(rows)
end

"""
    mixed_log_prior(s, x) -> Real

The prior on x: a `Normal` on each log target, and σ_b's on log σ_b.
"""
mixed_log_prior(s::MixedSetup, x::AbstractVector) =
    sum(logpdf(Normal(μ, sd), xi) for (μ, sd, xi) in zip(s.prior_mu, s.prior_sd, x)) +
    logpdf(s.sigma_prior, x[end])

"""
    mixed_logdensity(s, x) -> Real

The approximate posterior's log density at x = (log θ, log σ_b), up to a constant.
"""
function mixed_logdensity(s::MixedSetup, x::AbstractVector)
    ll = mixed_loglik(s, x)
    isfinite(ll) || return ll
    return mixed_log_prior(s, x) + ll
end

@model function _mixed_model(s::MixedSetup)
    x ~ MvNormal(mixed_prior_median(s), Diagonal(mixed_prior_sd(s) .^ 2))
    Turing.@addlogprob! mixed_loglik(s, x)
end

"""
    mixed_model(s) -> DynamicPPL.Model

The approximate posterior as a Turing model over the vector `x`, ready for
`sample(mixed_model(s), NUTS(), n)`. The prior is [`mixed_log_prior`](@ref)'s, and
`x[i]` is [`mixed_parameter_names`](@ref)`(s)[i]`.
"""
mixed_model(s::MixedSetup) = _mixed_model(s)

"""
    reference_theta(s; x0 = mixed_prior_median(s), maxiters = 200, reltol = 1e-10,
                    xtol = 1e-6) -> NamedTuple

Pass 1 of the reference θ (§12 2026-10-23, "B5 as planned"): the MAP of
`mixed_model(s)` from `x0`, bounded by the support box ([`mixed_box`](@ref)),
where `s` normally has δ = 0 and S = 0. If the optimiser fails, stops at
`maxiters` without converging, or ends at a non-finite density, the prior median
is used. Returns `(x, method, logdensity)`, with `method` `:map` or `:prior_median`.

The optimiser also stops once the objective's relative change between iterations
falls to `reltol`, in LBFGS and in Fminbox's outer loop (§12 2026-10-25): the ODE
solves' error leaves the gradient a noise floor near 1e-6 on some datasets, so
Optim's own test, |g| ≤ 1e-8, may never pass. It also stops once a step moves x by
at most `xtol` in every coordinate (§12 2026-10-26): on r33 the objective's noise kept
the relative-change test from firing for hours after x had settled. `reltol = 0` and
`xtol = 0` restore Optim's tests alone.
"""
function reference_theta(s::MixedSetup; x0::AbstractVector = mixed_prior_median(s),
                         maxiters::Integer = 200, reltol::Real = 1e-10, xtol::Real = 1e-6)
    res = try
        lb, ub = mixed_box(s)
        maximum_a_posteriori(mixed_model(s); initial_params = InitFromParams((; x = collect(Float64, x0))),
                             lb = (; x = lb), ub = (; x = ub), maxiters, reltol = Float64(reltol),
                             outer_f_reltol = Float64(reltol), x_abstol = Float64(xtol),
                             outer_x_abstol = Float64(xtol))
    catch e
        e isa InterruptException && rethrow()
        @warn "reference_theta: the MAP failed, so the prior median is used" exception = e
        nothing
    end
    if res !== nothing && successful_retcode(res.optim_result) && isfinite(res.lp)
        return (x = collect(Float64, res.params[@varname(x)]), method = :map, logdensity = res.lp)
    end
    x = mixed_prior_median(s)
    return (x = x, method = :prior_median, logdensity = mixed_logdensity(s, x))
end

"""
    mixed_theta_values(s, x) -> Vector{Pair{Symbol, Float64}}

Every parameter write for x's θ, reverse constants derived: what the reference
composition runs at.
"""
mixed_theta_values(s::MixedSetup, x::AbstractVector) =
    [n => Float64(v) for (n, v) in _mixed_writes(s, exp.(x[1:length(s.names)]))]

"""
    reference_ensemble(values, seeds; models = m0_models(), horizon = M0_HORIZON_S,
                       panel = M0_PANEL) -> Array{Float64, 3}

The reference composition at `values`, one cell per seed, as
[`generate_dataset`](@ref) runs a dataset's cells. Returns the panel in particles,
cells × pools × saves, without t = 0.
"""
function reference_ensemble(values, seeds::AbstractVector{<:Integer};
                            models = m0_models(), horizon::Real = M0_HORIZON_S,
                            panel::AbstractVector{Symbol} = M0_PANEL)
    ms = collect(AbstractSubModel, models)
    assert_haldane(ms, values)
    function build()
        d = build_problem(ms; tspan = (0.0, Float64(horizon)), complete = true)
        set_parameters!(d, ms, values)
        return ms, d
    end
    e = emit_ensemble(build, seeds)
    keep = findall(>(0), e.times)
    return e.counts[:, state_rows(collect(panel), e.species), keep]
end

const REFERENCE_SEED_OFFSET = 89_000_000_000

"""
    reference_seeds(ds, n) -> Vector{Int}

The `n` cell seeds of `ds`'s reference ensemble (§12 2026-10-23, "B5 as planned"):
drawn from a generator seeded at the dataset's replicate seed plus
`REFERENCE_SEED_OFFSET`, so each dataset has its own range. They are refused if
one repeats or meets one of the dataset's cell seeds.
"""
function reference_seeds(ds, n::Integer)
    seeds = Int.(rand(Xoshiro(REFERENCE_SEED_OFFSET + ds.replicate_seed), UInt32, n))
    allunique(seeds) && isdisjoint(seeds, ds.seeds) || error(
        "replicate $(ds.replicate_seed)'s reference seeds repeat or meet its cells'")
    return seeds
end

const CHAIN_SEED_OFFSET = 90_000_000_000

"""
    mixed_chain_seeds(ds, n; arm = 0) -> Vector{Int}

The seeds of `n` NUTS chains on `ds` (§12 2026-10-24, "B7 as planned"):
`CHAIN_SEED_OFFSET + 64 · replicate seed + 16 · arm + c` for chain c, so each
dataset and each arm of a fit on it (`0 ≤ arm < 4`, `n ≤ 16`) has its own. They
are above every `UInt32`, so disjoint from the dataset's cell seeds and its
reference seeds by construction, and refused if not.
"""
function mixed_chain_seeds(ds, n::Integer; arm::Integer = 0)
    0 <= arm < 4 && 1 <= n <= 16 || throw(ArgumentError("need 0 ≤ arm < 4 and 1 ≤ n ≤ 16"))
    seeds = [CHAIN_SEED_OFFSET + 64 * ds.replicate_seed + 16 * arm + c for c in 1:n]
    all(>(typemax(UInt32)), seeds) && isdisjoint(seeds, ds.seeds) || error(
        "replicate $(ds.replicate_seed)'s chain seeds meet its cells'")
    return seeds
end

"""
    mixed_jittered_start(rng, s, centre; scale = 0.25, tries = 20) -> (x, tries)

A chain's start: `centre` plus `scale` prior SDs of Normal noise per coordinate,
clamped to the support box ([`mixed_box`](@ref)). A draw whose log density is
not finite is redrawn, up to `tries` times, and the number of draws is returned.
"""
function mixed_jittered_start(rng::AbstractRNG, s::MixedSetup, centre::AbstractVector;
                              scale::Real = 0.25, tries::Integer = 20)
    lo, hi = mixed_box(s)
    sd = mixed_prior_sd(s)
    for k in 1:tries
        x = clamp.(centre .+ scale .* sd .* randn(rng, length(sd)), lo, hi)
        isfinite(mixed_logdensity(s, x)) && return (x = x, tries = k)
    end
    error("no finite start in $tries draws about $centre")
end

"""
    delta_and_S(cells, m_ref; C) -> (delta, S)

δ and S from a reference ensemble `cells` (cells × pools × saves, in particles)
and the mean field's `m_ref` = [`mean_field_log_bulk`](@ref) at the same θ, pools
fastest (§12 2026-10-23, "B5 as planned"):
- δ = `log max(x̄, 1) − m_ref`, with x̄ the mean over every cell;
- S = Cov(per-cell counts) / (x̄ x̄ᵀ C), the delta method's covariance of
  `log x̄_C` for a C-cell mean.
"""
function delta_and_S(cells::AbstractArray{<:Real, 3}, m_ref::AbstractVector; C::Integer)
    X = reshape(cells, size(cells, 1), :)
    size(X, 2) == length(m_ref) || throw(DimensionMismatch(
        "the ensemble has $(size(X, 2)) pool × save entries and m_ref $(length(m_ref))"))
    size(X, 1) > 1 || throw(ArgumentError("S needs at least two cells"))
    x̄ = vec(mean(X; dims = 1))
    δ = log.(max.(x̄, 1.0)) .- m_ref
    S = cov(X) ./ (x̄ * x̄') ./ C
    return (delta = δ, S = Matrix(Symmetric(S)))
end

"""
    transcription_rate_ratio(s, x_ref, cells) -> Matrix{Float64}

KIM-225's Jensen rate-ratio correction `R(θ_ref)` for the transcript factor:
`R[g, m] = mean_c(k_g(θ_ref, cell c)) / k_g(θ_ref, mean field)` over the
reference ensemble `cells` (cells × panel × saves, in particles, as
[`reference_ensemble`](@ref) returns), evaluated at `x_ref` (`θ_ref`).

Column 1 (`t = 0`) is identically 1 because every cell shares the fixed initial
condition. Column `m + 1` (switch `60m − 1`) compares each cell's panel at save
`60m` against route (ii)'s mean-field panel at save `60m`, using route (ii)'s
volume and non-panel pools at `x_ref`.
"""
function transcription_rate_ratio(s::MixedSetup, x_ref::AbstractVector{<:Real},
                                  cells::AbstractArray{<:Real, 3})
    size(cells, 2) == length(s.rows) && size(cells, 3) == length(s.saves) ||
        throw(DimensionMismatch(
            "cells is $(size(cells)), not cells × $(length(s.rows)) panel × $(length(s.saves)) saves"))
    size(cells, 1) >= 1 || throw(ArgumentError("cells must have at least one cell"))
    θr = exp.(Float64.(x_ref[1:length(s.names)]))
    r = _mixed_solve(s, θr)
    r === nothing && error("route (ii) cannot run at x_ref")
    rt = s.route
    u0 = Vector{Float64}(_state_at(r.sol, 0.0))
    mf_saves = [Vector{Float64}(_state_at(r.sol, t)) for t in s.saves]
    factors = [_route_geometry(rt, rt.n_idx == 0 ? 0.0 : u[rt.n_idx]).factor for u in mf_saves]
    K_mf = transcription_rates_from_states(s, r.p, vcat([u0], mf_saves))
    K_cell = zeros(Float64, size(K_mf))
    states_c = vcat([u0], [copy(u) for u in mf_saves])
    for c in axes(cells, 1)
        for m in eachindex(s.saves)
            u = states_c[m + 1]
            f = factors[m]
            for (q, row) in enumerate(s.rows)
                u[row] = cells[c, q, m] / f
            end
        end
        K_cell .+= transcription_rates_from_states(s, r.p, states_c)
    end
    K_cell ./= size(cells, 1)
    R = K_cell ./ K_mf
    R[:, 1] .= 1.0
    return R
end

# ---------------------------------------------------------------- the modular arm

# KIM-116 (Spec D7; Decision log 2026-11-19): the reduced model inferred one block
# at a time. Stage 1 fits the stochastic block (the promoters and krnadeg) to the
# transcripts; stage 2 fits ENO, FBA and σ_b to the bulk panel with stage 1's values
# fixed. Two stage 1s: the factor cut, `mixed_setup(…; streams = (:tx,))` over every
# coordinate, which still solves route (ii); and the data plug-in, which reads the
# transcription rates from the observed panel and solves nothing.

"""
    panel_plugin_states(s, sol_ref) -> Vector{Vector{Float64}}

The route states the data plug-in rebuilds the transcription rates from, one per
switch in `s.switches`' order (KIM-116, Decision log 2026-11-19). Each is
`sol_ref`'s state at that time (route (ii) at the reference θ, saved at t = 0 and
the saves), with every panel pool replaced by the observed bulk:
`exp(log z − δ)` in particles, over the reference state's particles-per-mM factor.

- Column 1, t = 0, is the reference state at t = 0, the fixed initial condition.
- Switch `60m − 1` takes save `60m`'s observation, the save one handshake after it.
- Pools the rebuild reads but the panel does not hold come from the reference state.
  On the reduced model these are CTP and UTP, which are chemostats. The cell volume
  comes from it too, through the membrane count.
"""
function panel_plugin_states(s::MixedSetup, sol_ref)
    rt = s.route
    P = length(s.rows)
    u0 = Vector{Float64}(_state_at(sol_ref, 0.0))
    cols = map(enumerate(s.saves)) do (m, t)
        u = Vector{Float64}(_state_at(sol_ref, t))
        f = _route_geometry(rt, rt.n_idx == 0 ? 0.0 : u[rt.n_idx]).factor
        for (q, row) in enumerate(s.rows)
            i = (m - 1) * P + q
            u[row] = exp(s.logz[i] - s.delta[i]) / f
        end
        u
    end
    return vcat([u0], cols)
end

"""
    panel_plugin_states(s, x_ref::AbstractVector) -> Vector{Vector{Float64}}

[`panel_plugin_states`](@ref) with the reference state taken from route (ii)'s
solve at `x_ref`, which is θ_ref when used as KIM-116 specifies.
"""
function panel_plugin_states(s::MixedSetup, x_ref::AbstractVector{<:Real})
    r = _mixed_solve(s, exp.(Float64.(x_ref[1:length(s.names)])))
    r === nothing && error("route (ii) cannot run at the reference x")
    return panel_plugin_states(s, r.sol)
end

"""
    plugin_loglik(s, states, x) -> Real

The data plug-in's stage-1 log-likelihood. It is the transcript factor, with
the rates rebuilt at x's θ from fixed route states (see
[`panel_plugin_states`](@ref)), and it needs no solve. Only the promoters and
krnadeg move it. It is −Inf outside the support box, or where a rate leaves the
factors' support, as [`mixed_loglik`](@ref) is.
"""
function plugin_loglik(s::MixedSetup, states::AbstractVector, x::AbstractVector)
    n = length(s.names)
    lo, hi = mixed_box(s)
    all(i -> lo[i] <= _primal(x[i]) <= hi[i], eachindex(lo)) || return oftype(exp(x[n + 1]), -Inf)
    θ = exp.(x[1:n])
    σ = exp(x[n + 1])
    _dosage_rows(s) === nothing || throw(ArgumentError(
        "the data plug-in reads no copy number; this setup transcribes at k_g · G_g"))
    p = mean_field_parameters(s.route, _mixed_writes(s, θ))
    return _tx_factor(s, transcription_rates_from_states(s, p, states), θ, σ)
end

"""
    ModularStage

One stage of the modular arm: a log-likelihood over the full coordinate vector
x of `s` ([`mixed_parameter_names`](@ref)), sampled in the coordinates `free`,
with every other coordinate held at `x`'s value. Built by [`modular_stage`](@ref).
"""
struct ModularStage{F}
    s::MixedSetup
    free::Vector{Int}
    x::Vector{Float64}
    loglik::F
end

"""
    modular_stage(s, free, x; loglik = mixed_loglik) -> ModularStage

A stage over the coordinates `free` (indices or names into
[`mixed_parameter_names`](@ref)), with the rest fixed at `x`'s values.
`loglik(s, x_full)` scores the full vector. Stage 2 is `s` with
`streams = (:bulk,)`, `free` ENO, FBA and σ_b, and `x` a stage-1 draw. The data
plug-in's stage 1 passes `loglik = (s, x) -> plugin_loglik(s, states, x)`.
"""
function modular_stage(s::MixedSetup, free::AbstractVector, x::AbstractVector;
                       loglik = mixed_loglik)
    names = mixed_parameter_names(s)
    idx = map(free) do f
        f isa Integer && return Int(f)
        i = findfirst(==(Symbol(f)), names)
        i === nothing && throw(ArgumentError("no coordinate $f in $(names)"))
        i
    end
    !isempty(idx) && allunique(idx) && all(in(eachindex(names)), idx) ||
        throw(ArgumentError("free must be distinct coordinates of x"))
    length(x) == length(names) || throw(DimensionMismatch("x has $(length(x)) entries, not $(length(names))"))
    return ModularStage(s, sort(idx), Vector{Float64}(x), loglik)
end

"""
    stage_x(st, z) -> Vector

The full coordinate vector: `st.x` with `z` in the stage's free coordinates.
"""
function stage_x(st::ModularStage, z::AbstractVector)
    x = Vector{promote_type(Float64, eltype(z))}(st.x)
    x[st.free] = z
    return x
end

"""
    stage_x0(st) -> Vector{Float64}

The stage's free coordinates at `st.x`.
"""
stage_x0(st::ModularStage) = st.x[st.free]

"""
    stage_logdensity(st, z) -> Real

The stage's log density at its free coordinates `z`, up to a constant. The prior is
on the free coordinates only, as in [`mixed_log_prior`](@ref).
"""
function stage_logdensity(st::ModularStage, z::AbstractVector)
    ll = st.loglik(st.s, stage_x(st, z))
    isfinite(ll) || return ll
    μ, sd = mixed_prior_median(st.s)[st.free], mixed_prior_sd(st.s)[st.free]
    return sum(logpdf(Normal(m, d), zi) for (m, d, zi) in zip(μ, sd, z)) + ll
end

@model function _stage_model(st::ModularStage)
    z ~ MvNormal(mixed_prior_median(st.s)[st.free], Diagonal(mixed_prior_sd(st.s)[st.free] .^ 2))
    Turing.@addlogprob! st.loglik(st.s, stage_x(st, z))
end

"""
    modular_model(st) -> DynamicPPL.Model

The stage as a Turing model over its free coordinates `z`, as [`mixed_model`](@ref)
is over x.
"""
modular_model(st::ModularStage) = _stage_model(st)

export MixedSetup, mixed_setup, with_reference, mixed_parameter_names, mixed_prior_median,
       mixed_prior_sd, mixed_box,
       route_transcription_rates, mean_field_log_bulk, bulk_loglik, mixed_loglik,
       mixed_log_prior, mixed_logdensity, mixed_model, reference_theta, mixed_theta_values,
       reference_ensemble, reference_seeds, delta_and_S, transcription_rate_ratio,
       mixed_chain_seeds,
       mixed_jittered_start, transcription_rates_from_states, panel_plugin_states,
       plugin_loglik, route_dosage, ModularStage, modular_stage, stage_x, stage_x0, stage_logdensity,
       modular_model

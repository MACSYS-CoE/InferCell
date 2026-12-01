# Core A′ lumped tRNA charging (spec §11 phase 9).
#
# One reaction, and the only one in the ODE block that is ours rather than the
# published model's:
#
#     M_trna_c + ATP  ->  M_trna_chg_c + AMP + PPi
#     v = k_chg · [M_trna_c] · [M_atp_c]
#
# It replaces the published model's twenty per-amino-acid chains of five
# reactions each, whose four constants are hard-coded inline with no priors to
# inherit (spec §3). It is integrated deterministically, in the ODE block, per
# §4 D13: the registry marks both tRNA species `:metabolite` regime, and the
# scoping note always placed the step on the ODE side.
#
# This module owns the tRNA pair. It reads ATP and contributes to ATP, AMP and
# pyrophosphate, which nucleotide recycling owns, through phase 1's contribution
# channel. Standalone it has no consumer of charged tRNA, so the pool saturates
# and the flux goes to zero; its acceptance test is therefore a composition with
# a translation-demand double (spec task 9.5).

"""
The two states this module integrates, derived from the registry's `:trna`
group so membership and order are the registry's (`states` must increase in
`species_index`).
"""
const CHARGING_STATES = species_in_group(:trna)

# ----------------------------------------------------------------------
# The demand, and the derivation of k_chg from it (spec §4 D14).
#
# The residue count and the cycle length are written here, in this file, and
# nowhere imported from. Phase 8's drain double carries the same demand as
# `RECYCLING_DRAIN_*`; reading it from there would let this module calibrate
# against the number it is then checked against (spec §12, 2026-09-11).
# ----------------------------------------------------------------------

"Residues charged over one cycle: a full proteome doubling of the reduced model's loci."
const CHARGING_RESIDUES_PER_CYCLE = 3_484_518
"The published cell cycle, in seconds."
const CHARGING_CYCLE_S = 6300.0

"""
    charging_demand_per_s() -> Float64

The published residue demand, 3,484,518 / 6,300 = 553.10 residues per second.
"""
charging_demand_per_s() = CHARGING_RESIDUES_PER_CYCLE / CHARGING_CYCLE_S

"""
    charging_demand_mM_per_s() -> Float64

[`charging_demand_per_s`](@ref) as a concentration flux, at the registry's
volume through [`corea_particles_per_mM`](@ref) rather than a transcribed
20,180 (spec §12, 2026-09-10): 0.027408 mM/s.
"""
charging_demand_mM_per_s() = charging_demand_per_s() / corea_particles_per_mM()

"""
Asserted defaults for the tRNA pool (spec §12, 2026-09-23). Neither comes from
the published model, which has twenty per-amino-acid pools and no lumped one.

- `pool_mM = 0.25` — the total, charged plus uncharged: 5,045 particles, the
  order of bacterial tRNA concentrations scaled to Syn3A's volume.
- `charged_fraction = 0.8` — a typical bacterial charged fraction.
"""
const CHARGING_POOL_DEFAULTS = (pool_mM = 0.25, charged_fraction = 0.8)

"""
    derive_k_chg(; pool_mM, charged_fraction, atp_mM) -> Float64

The rate constant that makes `k_chg·[M_trna_c]·[M_atp_c]` equal the published
demand at the nominal pools, where `[M_trna_c] = (1 − charged_fraction)·pool_mM`:

    k_chg = charging_demand_mM_per_s() / ((1 − charged_fraction) · pool_mM · atp_mM)

At the defaults and the registry's 3.6529 mM ATP this is 0.15006 /(mM·s).
`k_chg` is the **derived** quantity here (D14): change the pool and it follows.
"""
function derive_k_chg(; pool_mM::Real = CHARGING_POOL_DEFAULTS.pool_mM,
                      charged_fraction::Real = CHARGING_POOL_DEFAULTS.charged_fraction,
                      atp_mM::Real = species_entry(:M_atp_c).initial_value)
    pool_mM > 0 || throw(ArgumentError("pool_mM must be positive, got $pool_mM"))
    0 <= charged_fraction < 1 || throw(ArgumentError(
        "charged_fraction must lie in [0, 1), got $charged_fraction; at 1 there " *
        "is no uncharged tRNA to charge and no k_chg meets the demand"))
    return charging_demand_mM_per_s() / ((1 - charged_fraction) * pool_mM * atp_mM)
end

_charging_source(identifier) = ParameterSource("asserted: spec §4 D14";
                                              table = "tRNA charging",
                                              identifier = identifier,
                                              informedness = :asserted)

"""
    TrnaCharging(; pool_mM, charged_fraction, k_chg = nothing, free_k_chg = false)

The lumped charging step. The initial uncharged and charged pools are
`(1 − charged_fraction)·pool_mM` and `charged_fraction·pool_mM`; the registry
records no value for either (spec §4 D14).

`k_chg = nothing`, the default, derives it through [`derive_k_chg`](@ref). A
number overrides the derivation, which is for doubles and hand-checked tests,
and the override is recorded in the parameter's provenance rather than hidden.

The pool size, the charged fraction and `k_chg` are all `:asserted` parameters,
so they reach [`reduction_declarations`](@ref)'s asserted-prior enumeration.
Only `k_chg` can be freed, through `free_k_chg = true`, which moves it from the
struct into the parameter vector. The pool quantities set the initial
conditions and, through the derivation, `k_chg`, both once at construction;
freeing them in the vector would re-derive neither, and a freed initial
condition is sampled and then ignored (spec §12, 2026-09-10), so they are
always fixed.
"""
struct TrnaCharging <: AbstractSubModel
    params::Vector{InferParameter}
    k_held::Float64
    k_slot::Int
end

function TrnaCharging(; pool_mM::Real = CHARGING_POOL_DEFAULTS.pool_mM,
                      charged_fraction::Real = CHARGING_POOL_DEFAULTS.charged_fraction,
                      k_chg::Union{Real, Nothing} = nothing,
                      free_k_chg::Bool = false)
    derived = derive_k_chg(; pool_mM, charged_fraction)
    k = k_chg === nothing ? derived : Float64(k_chg)
    k > 0 || throw(ArgumentError("k_chg must be positive, got $k"))
    k_note = k_chg === nothing ? "derived from demand and pool (D14)" :
                                 "override of the D14 derivation ($(derived))"
    trna0 = (1 - charged_fraction) * pool_mM
    trna_chg0 = charged_fraction * pool_mM
    params = InferParameter[
        InferParameter(k, LogNormal(log(k), log(2.0)), !free_k_chg,
                       :k_chg, :TrnaCharging, :rate,
                       _charging_source("k_chg: " * k_note)),
        InferParameter(pool_mM, LogNormal(log(pool_mM), log(2.0)), true,
                       :trna_pool_mM, :TrnaCharging, :rate,
                       _charging_source("total tRNA pool")),
        # Truncated to [0, 1]: a fraction outside it is not a fraction, and at 1
        # the derivation has no uncharged pool to charge.
        InferParameter(charged_fraction, truncated(Normal(charged_fraction, 0.1), 0, 1), true,
                       :trna_charged_fraction, :TrnaCharging, :rate,
                       _charging_source("nominal charged fraction")),
        InferParameter(trna0, Normal(trna0, 0.1), true,
                       Symbol(CHARGING_STATES[1], "0"), :TrnaCharging,
                       :initial_condition),
        InferParameter(trna_chg0, Normal(trna_chg0, 0.1), true,
                       Symbol(CHARGING_STATES[2], "0"), :TrnaCharging,
                       :initial_condition),
    ]
    # `k_chg` is this module's only freeable parameter, so if it is free it is
    # the first entry of the module's free list.
    return TrnaCharging(params, k, free_k_chg ? 1 : 0)
end

"""
    charging_derivation(m::TrnaCharging) -> NamedTuple

What `k_chg` was derived from, so a report can show the chain rather than the
number: demand, pool, split, the ATP it was calibrated at, and the result.
`derived_k_chg` is what that chain gives; `k_chg` is what the module runs, and
the two differ exactly when `overridden` is true.
"""
function charging_derivation(m::TrnaCharging)
    val(n) = only(p.value for p in m.params if p.name === n)
    pool, f = val(:trna_pool_mM), val(:trna_charged_fraction)
    derived = derive_k_chg(pool_mM = pool, charged_fraction = f)
    return (demand_per_s = charging_demand_per_s(),
            demand_mM_per_s = charging_demand_mM_per_s(),
            pool_mM = pool, charged_fraction = f,
            atp_mM = species_entry(:M_atp_c).initial_value,
            derived_k_chg = derived, k_chg = m.k_held,
            overridden = m.k_held != derived)
end

"""
The boundary: three currency edges on pools nucleotide recycling owns. The
charging step is the principal consumer of ATP's turnover (~81%, spec §4 D13)
and a principal producer of AMP and pyrophosphate, so it declares all three. As
a jump module it could not have executed these against ODE states (D13); in the
ODE block they run through phase 1's contribution channel.

Two more are on the tRNA pair this module owns. They move nothing through the
contribution channel, since the owner's term is already in `dynamics`; they are
the owner's side of translation's counters, without which the resolver reads
the pair as a dead end (spec §11 task 13.1).
"""
const CHARGING_EDGES = CouplingEdge[
    CurrencyEdge(species = :M_atp_c, direction = :in),
    CurrencyEdge(species = :M_amp_c, direction = :out),
    CurrencyEdge(species = :M_ppi_c, direction = :out),
    # The owner's side of translation's two tRNA counters: it charges the
    # uncharged pool translation returns and supplies the charged pool
    # translation draws (spec §11 task 13.1).
    CurrencyEdge(species = :M_trna_c, direction = :in),
    CurrencyEdge(species = :M_trna_chg_c, direction = :out),
]

states(::TrnaCharging) = CHARGING_STATES
coupling(::TrnaCharging) = CHARGING_EDGES
parameters(m::TrnaCharging) = m.params
inputs(::TrnaCharging) = [:M_atp_c]
contributed_states(::TrnaCharging) = [:M_atp_c, :M_amp_c, :M_ppi_c]
formalism(::TrnaCharging) = :ode

"""
    reduction_notes(m::TrnaCharging)

Two declarations, not one, because two separate things here are ours (spec task
9.4):

1. **The lumping.** One reaction replaces the published model's twenty
   per-amino-acid chains of five reactions each. It keeps the published product
   stoichiometry, AMP plus pyrophosphate, over a `trna + 2 ATP -> trna_chg +
   2 ADP + 2 Pi` form. The latter closes the same moieties by fiat and adds two
   more entries to the list of what is ours, and it would put no traffic through
   the adenylate kinase that the published form sends ~553/s through.
2. **The formalism.** Integrating the step deterministically is ours, even
   though its placement in the ODE block is the scoping note's (§4 D13). The
   published model fires it as ~3.49 million stochastic events per cycle.

The first lands under `:lumping` and the second under `:formalism`, so the
lumping is one declaration a report can count (spec §11 task 13.6). A third,
plain note records the chemostatted amino-acid pool, which is ours and which
nothing in the reduced model reads.
"""
reduction_notes(::TrnaCharging) = Any[
    :lumping => "tRNA charging lumped: one reaction M_trna_c + ATP -> M_trna_chg_c + AMP + " *
    "PPi replaces the published 20 per-amino-acid chains of 5 reactions each (100 " *
    "reactions), with one effective tRNA pool whose size and charged fraction are " *
    "asserted by this project. The published AMP + PPi product stoichiometry is " *
    "kept in preference to a 2 ATP -> 2 ADP + 2 Pi form, which would close the " *
    "same moieties by fiat and route no traffic through the adenylate kinase",
    :formalism => "tRNA charging integrated deterministically in the ODE block: the placement " *
    "is the scoping note's, but the formalism is this project's; the published " *
    "model fires charging as ~3.49 million stochastic events per cycle (spec §4 D13)",
    "the amino-acid pool :M_aa_pool_c is a registry chemostat held at an asserted " *
    "0.1 mM, and no Core A′ reaction reads it: the lumped step charges tRNA from " *
    "ATP alone, so the amino acids the published chains consume are neither " *
    "drawn nor limiting. Ours, since its sources are in modules Core A′ cuts " *
    "(spec §3)",
]

# From the parameter vector where free, from the struct where fixed, converted
# to the vector's element type so the right-hand side stays inferable under
# ForwardDiff. The same accessor pattern as `NucleotideRecycling`'s `_k`.
@inline _k_chg(p, m::TrnaCharging) =
    m.k_slot == 0 ? convert(eltype(p), m.k_held) : @inbounds(p[m.k_slot])

"""
    charging_flux(u, p, t, m, u_inputs) -> Real

`k_chg · [M_trna_c] · [M_atp_c]`, in mM/s.
"""
@inline charging_flux(u, p, t, m::TrnaCharging, u_inputs) =
    _k_chg(p, m) * u[1] * u_inputs[1]

# One uncharged tRNA becomes one charged tRNA.
function dynamics(u, p, t, m::TrnaCharging, u_inputs)
    v = charging_flux(u, p, t, m, u_inputs)
    return SA[-v, v]
end

# One ATP consumed; one AMP and one pyrophosphate produced. Three phosphates in,
# one plus two out, so the transfer closes adenylate and phosphate internally
# (spec §3, checks 4 and 4b).
function contributions(u, p, t, m::TrnaCharging, u_inputs)
    v = charging_flux(u, p, t, m, u_inputs)
    return SA[-v, v, v]
end

# ----------------------------------------------------------------------
# Charging as a jump reaction (M13, KIM-241; Linear Spec D14)
#
# M13 promotes the lumped step above from the ODE block to one second-order jump
# reaction of the full cell's form, k · x · y with both reactants multi-copy:
#
#     M_trna_c + M_atp_c  ->  M_trna_chg_c + M_amp_c + M_ppi_c
#     a = k_chg · N_trna · N_atp        (counts, events per second)
#
# Both reactants are pools the ODE block integrates, and translation debits and
# credits the tRNA pair there, so the pair stays an ODE state, owned by
# [`TrnaPools`](@ref), which integrates nothing. [`TrnaChargingJump`](@ref) reads
# both counts at every 1 s handshake through a rate-constant rebuild, and pays for
# each firing through two deferred counters drained at the next handshake, the
# pattern translation uses at 60 s. Between handshakes the counts each firing
# would remove are held back: the propensity reads the pools net of the module's
# own pending debits, so it is second order in the local state. Under a rounding
# policy that writes whole particles (the default), charging cannot draw the
# uncharged pool below zero; ATP can still move between the read and the drain,
# since the ODE block integrates in between, and the drain's clamp covers it.
# ----------------------------------------------------------------------

"""
    TrnaPools(; pool_mM, charged_fraction)

The tRNA pair as ODE states with no reaction of its own, for a composition in
which charging is the jump reaction [`TrnaChargingJump`](@ref) (M13). It owns the
two pools at the same initial values as [`TrnaCharging`](@ref) and declares the
owner's side of the two counters that move them (translation's and charging's),
so the resolver does not read the pair as a dead end. Its derivative is zero: the
pools change only at the handshake, through those counters.
"""
struct TrnaPools <: AbstractSubModel
    params::Vector{InferParameter}
end

function TrnaPools(; pool_mM::Real = CHARGING_POOL_DEFAULTS.pool_mM,
                   charged_fraction::Real = CHARGING_POOL_DEFAULTS.charged_fraction)
    pool_mM > 0 || throw(ArgumentError("pool_mM must be positive, got $pool_mM"))
    0 <= charged_fraction < 1 || throw(ArgumentError(
        "charged_fraction must lie in [0, 1), got $charged_fraction"))
    trna0 = (1 - charged_fraction) * pool_mM
    trna_chg0 = charged_fraction * pool_mM
    return TrnaPools(InferParameter[
        InferParameter(pool_mM, LogNormal(log(pool_mM), log(2.0)), true,
                       :trna_pool_mM, :TrnaPools, :rate,
                       _charging_source("total tRNA pool")),
        InferParameter(charged_fraction, truncated(Normal(charged_fraction, 0.1), 0, 1),
                       true, :trna_charged_fraction, :TrnaPools, :rate,
                       _charging_source("nominal charged fraction")),
        InferParameter(trna0, Normal(trna0, 0.1), true,
                       Symbol(CHARGING_STATES[1], "0"), :TrnaPools, :initial_condition),
        InferParameter(trna_chg0, Normal(trna_chg0, 0.1), true,
                       Symbol(CHARGING_STATES[2], "0"), :TrnaPools, :initial_condition),
    ])
end

states(::TrnaPools) = CHARGING_STATES
parameters(m::TrnaPools) = m.params
formalism(::TrnaPools) = :ode
# The owner's side of the two counters on the pair: charging debits the uncharged
# pool and credits the charged one; translation does the reverse.
coupling(::TrnaPools) = CHARGING_EDGES[4:5]
dynamics(u, p, t, ::TrnaPools) = SA[zero(eltype(u)), zero(eltype(u))]
# No ODE reaction, so no flux to report (`reaction_fluxes`, observables.jl): in M13
# charging is a jump reaction and its firings are counted as events.
reaction_fluxes(u, p, t, ::TrnaPools, u_inputs) = Pair{Symbol, Float64}[]
reduction_notes(::TrnaPools) = Any[
    :lumping => "tRNA charging lumped: one reaction M_trna_c + ATP -> M_trna_chg_c + AMP + " *
    "PPi replaces the published 20 per-amino-acid chains of 5 reactions each (100 " *
    "reactions), with one effective tRNA pool whose size and charged fraction are " *
    "asserted by this project; in M13 it fires as a jump reaction (TrnaChargingJump)",
]

"""
The registry's particles per mM (20,180.39, at the 200 nm radius), at which
[`TrnaChargingJump`](@ref) reads a pool as a count. The rebuild passes
concentrations only, not the driver's live factor, which starts at 20,191.00 (the
502,831 nm² area) and rises as the cell grows. So a count read here is the pool's
particles times f_reg/f_live: 0.05% short at t = 0 and further short as the cell
grows, never more than the particles the pool holds. Charging's flux is then
f_reg/f_live of the ODE form's at the same pools.
"""
const CHARGING_COUNT_FACTOR = corea_particles_per_mM()

"""
    derive_k_chg_count(; kwargs...) -> Float64

[`derive_k_chg`](@ref) in counts: the second-order constant, per particle per
second, that fires the published demand at the nominal pools,
`k_chg / CHARGING_COUNT_FACTOR`, since `k·[trna]·[atp]·f = (k/f)·N_trna·N_atp`.
"""
derive_k_chg_count(; kwargs...) = derive_k_chg(; kwargs...) / CHARGING_COUNT_FACTOR

"The counters a charging firing accrues: what it takes and what it makes."
const CHARGING_JUMP_COUNTERS = (
    (counter = :tRNA_chg, debits = :M_trna_c, produces = (:M_trna_chg_c,)),
    (counter = :ATP_chg, debits = :M_atp_c, produces = (:M_amp_c, :M_ppi_c)),
)

"The two rebuilt slots: each reactant's count at the last handshake."
const CHARGING_COUNT_SLOTS = (:chg_n_trna, :chg_n_atp)

"""
    TrnaChargingJump(; k_chg = derive_k_chg_count(), interval = 1.0,
                     clip = :clamped_deficit_carried, smoothing = nothing)

The lumped charging step as one jump reaction (M13, KIM-241), with propensity

    a = k_chg · max(N_trna − c_trna, 0) · max(N_atp − c_atp, 0)

`N_trna` and `N_atp` are the two pools read as counts at every handshake
(`interval`, 1 s) through a rate-constant rebuild: concentration times
[`CHARGING_COUNT_FACTOR`](@ref), not rounded, so the rate stays differentiable in
the pools. `c_trna` and `c_atp` are this module's two counters, the firings since
the last drain, which the next handshake debits from the pools. So between
handshakes each firing removes one of each reactant from what the propensity reads,
and under a rounding policy that writes whole particles (the default
`:fractional_carry`, and `:stochastic` and `:deterministic`) the uncharged pool
cannot be overdrawn by charging: firings stop once `c ≥ N`, so they number at most
`ceil(N)`, and `N` is at most the pool's whole particles (`CHARGING_COUNT_FACTOR`
is at most the live factor). Under `:continuous` the pool is fractional, `ceil(N)`
can exceed it by less than one, and the drain's clamp takes the excess.

`k_chg` is per particle per second and free: it is an M13 target. Its prior is
LogNormal about the D14 derivation in counts, at gSD 2 (KIM-241; the Decision
log entry of 2026-12-01). The two count slots are free parameters only because
the rebuild fills them; they are not targets.
"""
struct TrnaChargingJump <: AbstractSubModel
    params::Vector{InferParameter}
    edges::Vector{CouplingEdge}
    factor::Float64
end

function TrnaChargingJump(; k_chg::Real = derive_k_chg_count(), interval::Real = 1.0,
                          clip::Symbol = :clamped_deficit_carried,
                          smoothing = nothing)
    k_chg > 0 || throw(ArgumentError("k_chg must be positive, got $k_chg"))
    f = CHARGING_COUNT_FACTOR
    # The slots' declared values are the nominal pools' counts. A driver rebuilds
    # them before the first jump step, so these are read only by a bare module.
    pool = CHARGING_POOL_DEFAULTS
    n_trna0 = _charging_count((1 - pool.charged_fraction) * pool.pool_mM, f)
    n_atp0 = _charging_count(species_entry(:M_atp_c).initial_value, f)
    params = InferParameter[
        InferParameter(Float64(k_chg), LogNormal(log(k_chg), log(2.0)), false,
                       :k_chg, :TrnaChargingJump, :rate,
                       _charging_source("k_chg in counts: derive_k_chg / " *
                                        "corea_particles_per_mM (KIM-241)")),
        InferParameter(n_trna0, LogNormal(log(n_trna0), log(2.0)), false,
                       CHARGING_COUNT_SLOTS[1], :TrnaChargingJump, :rate),
        InferParameter(n_atp0, LogNormal(log(n_atp0), log(2.0)), false,
                       CHARGING_COUNT_SLOTS[2], :TrnaChargingJump, :rate),
    ]
    for c in CHARGING_JUMP_COUNTERS
        push!(params, InferParameter(0.0, Poisson(1.0), true, Symbol(c.counter, "0"),
                                     :TrnaChargingJump, :initial_condition))
    end
    edges = CouplingEdge[
        RateConstantEdge(species = :M_trna_c, direction = :in,
                         cadence = :piecewise_constant, interval = interval),
        RateConstantEdge(species = :M_atp_c, direction = :in,
                         cadence = :piecewise_constant, interval = interval)]
    for c in CHARGING_JUMP_COUNTERS
        push!(edges, DeferredCounterEdge(species = c.debits, direction = :in,
                                         counter = c.counter, clip = clip,
                                         smoothing = smoothing))
        for p in c.produces
            push!(edges, DeferredCounterEdge(species = p, direction = :out,
                                             counter = c.counter, clip = clip,
                                             smoothing = smoothing))
        end
    end
    return TrnaChargingJump(params, edges, f)
end

# A pool read as a count at the count factor. Not rounded: rounding would zero the
# rate's derivative in the pools under ForwardDiff (route R1, KIM-243), and the
# overdraw guard does not need it (see the struct's docstring).
_charging_count(mM, f) = mM * f

states(::TrnaChargingJump) = [c.counter for c in CHARGING_JUMP_COUNTERS]
parameters(m::TrnaChargingJump) = m.params
formalism(::TrnaChargingJump) = :jump
inference_mode(::TrnaChargingJump) = :simulation
coupling(m::TrnaChargingJump) = m.edges
rebuilt_params(::TrnaChargingJump) = collect(CHARGING_COUNT_SLOTS)

"""
    rate_constants(p, t, m::TrnaChargingJump, pools) -> SVector{2}

The two reactants' counts, from `pools` = (`M_trna_c`, `M_atp_c`) in mM, at
[`CHARGING_COUNT_FACTOR`](@ref) and not rounded. Reads nothing from `p`.
"""
function rate_constants(p, t, m::TrnaChargingJump, pools)
    T = promote_type(Float64, eltype(pools))
    return SVector{2, T}(_charging_count(pools[1], m.factor),
                         _charging_count(pools[2], m.factor))
end

"""
    charging_propensity(k, n_trna, n_atp, c_trna, c_atp) -> Real

`k · max(n_trna − c_trna, 0) · max(n_atp − c_atp, 0)`: the jump reaction's
propensity at the handshake counts `n` and the pending firings `c`. The reaction
calls it, and the test checks it against a hand calculation.
"""
charging_propensity(k, n_trna, n_atp, c_trna, c_atp) =
    k * max(n_trna - c_trna, 0) * max(n_atp - c_atp, 0)

"""
    reactions(m::TrnaChargingJump) -> Vector{Reaction}

One reaction: [`charging_propensity`](@ref) over the module's counters, and each
firing adds one to both, which the next handshake drains as one uncharged tRNA
and one ATP debited, one charged tRNA, one AMP and one pyrophosphate credited.
"""
function reactions(::TrnaChargingJump)
    fire! = (u, _) -> (u[1] += 1; u[2] += 1)
    rate = (u, p, t, _) -> charging_propensity(p[1], p[2], p[3], u[1], u[2])
    return Reaction[Reaction(rate, fire!)]
end

reduction_notes(m::TrnaChargingJump) = Any[
    :formalism => "tRNA charging fired as one second-order jump reaction, " *
    "k_chg·N_trna·N_atp in counts, in the stochastic block (M13, KIM-241). Both " *
    "reactants are ODE pools: their counts are read at every 1 s handshake, and each " *
    "firing is paid through deferred counters at the next one. Between handshakes the " *
    "propensity reads the counts net of the firings not yet paid. The counts are read " *
    "at the registry's particles per mM, not the growing cell's, so the flux is " *
    "f_reg/f_live of the ODE form's (0.05% low at t = 0). Ours: the published model " *
    "fires charging within its CME over per-amino-acid chains",
]

export TrnaCharging, CHARGING_STATES,
       CHARGING_POOL_DEFAULTS, charging_flux,
       charging_demand_mM_per_s, derive_k_chg, charging_derivation
export TrnaPools, TrnaChargingJump, CHARGING_COUNT_FACTOR, CHARGING_JUMP_COUNTERS,
       CHARGING_COUNT_SLOTS, derive_k_chg_count, charging_propensity

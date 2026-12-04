"""
The 1 s handshake: executing the coupling the edge kinds declare.

Spec §11 phases 3, 4 and 5. Phase 1 made mass and currency edges execute inside
the ODE block; phase 3 added the catalytic and deferred-counter channels, phase
4 the rate-constant one and phase 5 the volume chain, so six of the seven
[`CouplingEdge`](@ref) kinds now run and one — clamped — remains
declare-and-validate only, its held value still travelling as a fixed
parameter. It advances a jump block and an ODE block by a split-operator
exchange, mirroring the published model's `hookSimulation`
(`dev/notes/well-stirred-minimal-cell.md`): every `delt = 1.0` s the cell is
remeasured from its membrane proteins, counts become initial conditions, the
metabolic block integrates one second, and the accrued costs are debited back.

**Mechanism, chosen in task 3.1: an outer loop over two stepped integrators.**
The two rejected alternatives, and why, are recorded in the pull request. The
short version is that a `JumpProblem` over an `ODEProblem` — the SciML-native
hybrid — makes propensities track the ODE pools *continuously*, which is a
different model from the published one and is not representable alongside the
60 s piecewise-constant rebuild phase 4 adds. An outer loop is the only one of
the three under which "the propensities are bitwise unchanged between
refreshes" is even a statement that can be true.

The two blocks keep **separate state vectors** — the ODE block in mM over
`Float64`, the jump block in particles over `Int` — which is what makes the
conversion below a real boundary rather than a units comment.
"""

# ---------------------------------------------------------------------------
# Counts and concentrations (spec §11 task 3.3)
# ---------------------------------------------------------------------------

"""
Avogadro's constant, mol⁻¹. Exact by the 2019 SI definition, so this is a
definition rather than a measurement and carries no uncertainty.
"""
const AVOGADRO = 6.02214076e23

"""
The published initial cell radius, in nm.

`dev/notes/reduced-syn3a-scoping.md` records the derived figure this must
reproduce: at 200 nm, 1 mM is 20,180 particles.

It is the geometry of a composition whose cell does **not** grow. Phase 5 made
the radius live, and a growing composition takes
[`COREA_INITIAL_SURFACE_AREA_NM2`](@ref) as its primitive instead — which is not
exactly a 200 nm sphere, so its initial factor is 20,190.998 rather than
20,180.39. That is why the two are refused together.
"""
const COREA_INITIAL_RADIUS_NM = 200.0

"""
    cell_volume_litres(radius_nm) -> Float64

Volume of a sphere of the given radius, in litres. The published model's growth
law is surface-area accounting on a sphere, so a radius is the only geometric
quantity the conversion needs.
"""
cell_volume_litres(radius_nm) = (4 / 3) * π * (radius_nm * 1e-9)^3 * 1e3

"""
    particles_per_mM(volume_litres) -> Float64

How many particles one millimolar comes to at this volume. Derived from
[`AVOGADRO`](@ref) rather than hard-coded, so that the 20,180 of the scoping
note is a *reproduced* number and not a transcribed one — a test asserts the
derivation returns it at the published radius.
"""
particles_per_mM(volume_litres) = 1e-3 * volume_litres * AVOGADRO

"""
    corea_particles_per_mM(radius_nm = COREA_INITIAL_RADIUS_NM) -> Float64

The conversion factor at a given radius. 20,180 particles per mM at 200 nm.
"""
corea_particles_per_mM(radius_nm = COREA_INITIAL_RADIUS_NM) =
    particles_per_mM(cell_volume_litres(radius_nm))

# ---------------------------------------------------------------------------
# The growth law (spec §11 phase 5)
#
# The published model's, from `in_out.py:107` by way of
# `dev/notes/well-stirred-minimal-cell.md:178-196`:
#
#     CellSA_Lip  = 0.513 × Σ_lipids(count × headgroup area)
#     CellSA_Prot = 28.0 nm² × Σ(membrane protein counts)
#     r = sqrt(CellSA / 4π);  V = (4/3) π r³
#
# Core A′ keeps only the protein term for its own membrane protein and freezes
# the rest, because the lipid module is cut and non-ptsG membrane growth is
# exogenous — ours, not the model's (spec §3). `driver_declarations` labels
# both that and the footprint.
# ---------------------------------------------------------------------------

"""
The per-protein membrane footprint, in nm², that surface area is accumulated at.

**Calibrated, not measured.** The published model chose 28.0 nm² to reproduce
54% membrane protein coverage for the ~9,600 membrane proteins it carries, so
it is a fitted constant of that model rather than a measurement of a protein.
`getProtSA`'s own docstring says 35 nm² while its code uses 28.0; the code is
what runs, so the code governs and the contradiction is recorded here rather
than silently resolved. [`driver_declarations`](@ref) labels it, so the caveat
reaches a report and not only this docstring.
"""
const MEMBRANE_PROTEIN_FOOTPRINT_NM2 = 28.0

"""
The published initial membrane surface area, in nm².

`setICs_two.py:342` sets 231,875 nm² of lipid and 270,956 nm² of protein,
totalling 502,831 nm². It is the *primitive*: the radius is derived from it,
not the other way round, which is what makes the scoping note's growth
arithmetic close — 831 ptsG copies at 28.0 nm² are 23,268 nm² of it, so
doubling them gives 526,099 nm², 204.61 nm and 1.07× the volume.

Note it is not exactly a 200 nm sphere. 4π(200 nm)² is 502,654.8 nm², so this
area is 176 nm² larger and [`radius_from_area_nm`](@ref) returns 200.035 nm.
Both `dev/notes/well-stirred-minimal-cell.md:194` and the scoping note say "r =
200.0 nm exactly"; that is four significant figures, and the published 200 nm
is reproduced at the precision the source states it.
"""
const COREA_INITIAL_SURFACE_AREA_NM2 = 502831.0

"""
    surface_area_nm2(baseline_nm2, n_membrane, footprint_nm2) -> Float64

Membrane surface area, in nm²: a frozen baseline plus one footprint per
membrane protein.

The baseline is everything the reduced model does not integrate — the lipid leaflet and
the 92 membrane-protein loci outside the reduction. Holding it constant is the
exogenous-membrane-growth reduction of spec §3, and it is why growth reaches
only ~1.07× rather than the published 2×.
"""
surface_area_nm2(baseline_nm2, n_membrane, footprint_nm2 = MEMBRANE_PROTEIN_FOOTPRINT_NM2) =
    baseline_nm2 + footprint_nm2 * n_membrane

"""
    membrane_area_baseline_nm2(total_nm2, n_membrane, footprint_nm2) -> Float64

The frozen part of the surface area, derived so that a composition holding
`n_membrane` membrane proteins starts at exactly `total_nm2`.

Derived rather than written down: for the reduced syn3A model it is
502,831 − 831 × 28.0 = 479,563 nm², and typing that number instead would be one
more place for the three it is derived from to drift apart. Getting the offset
wrong is the failure that makes doubling ptsG double the whole cell, so it is
asserted directly as well as through the growth arithmetic.
"""
membrane_area_baseline_nm2(total_nm2, n_membrane,
                           footprint_nm2 = MEMBRANE_PROTEIN_FOOTPRINT_NM2) =
    total_nm2 - footprint_nm2 * n_membrane

"""
    radius_from_area_nm(area_nm2) -> Float64

The radius, in nm, of the sphere with this surface area — the published
`cellRadius = sqrt(SurfaceArea / 4π)` of `in_out.py:107`.

At the published initial area it returns 200.035 nm, reproducing the source's
200 nm to the four significant figures the source states it in; see
[`COREA_INITIAL_SURFACE_AREA_NM2`](@ref) for the 176 nm² this differs from an
exact 200 nm sphere by.
"""
radius_from_area_nm(area_nm2) = sqrt(area_nm2 / (4 * π))

"""
    corea_volume_cap_litres(initial_volume_litres) -> Float64

The volume growth stops at: exactly twice the initial volume, as
`in_out.py:107` does.

The published model hard-codes `6.70e-17` L, which is twice its own *rounded*
3.35e-17; taking twice the computed initial volume gives 6.7057e-17, and the
difference is the rounding rather than a different rule. The cap is applied to
the volume and not to the radius or the area, again as the published code does
— an equivalent cap on area would carry a factor of 2^(2/3), and mirroring the
published form keeps the reported radius uncapped exactly as upstream leaves
it.
"""
corea_volume_cap_litres(initial_volume_litres) = 2 * initial_volume_litres

"""
    counts_to_mM(n, factor) -> Float64

Particles to millimolar. Exact division: no policy applies in this direction,
because the target is continuous.
"""
counts_to_mM(n, factor) = n / factor

"""
Rounding policies for writing a continuous quantity back as whole particles.

Spec §3, check 0. Across the ~6,300 handshakes of a full cycle the three
policies have three different *signatures*, and the check is on the signature
rather than on any single magnitude:

- `:fractional_carry` — the remainder is carried to the next handshake, so the
  quantisation injected at each hook **telescopes**: the emitted counts track
  the exact running total and what is left is one carry, bounded by half a
  particle and not growing with the handshake count. The default, and the only
  policy under which the tolerance principle of §3 tests the integrator rather
  than the rounding. Note the telescoping is a statement about the injected
  perturbations, not about the residual of the trajectory they are injected
  into: a nonlinear right-hand side does not preserve it, which is why task
  3.4 asserts exactness on a frozen pool.
- `:stochastic` — round up with probability equal to the fraction. Unbiased, so
  the residual accumulates as the **square root** of the handshake count, about
  0.002 mM over a cycle.
- `:deterministic` — round to nearest, discarding the remainder. Biased, so the
  residual accumulates **linearly**: up to 0.5 particle × 6,300 = 3,150
  particles, about 0.156 mM per species, roughly 140× the integrator bound.
  **Rejected by the spec.** It is implemented only so that check 0 can
  demonstrate the signature that rejects it; selecting it is a labelled
  departure from this project's own policy.
- `:continuous` — no rounding: the pool is written back as the continuous
  quantity it is, and nothing is carried. Not a way of emitting counts at all,
  and **ours**, labelled as a departure. It exists for the model a
  gradient-based sampler differentiates (spec §11 task 14c.7): under the other
  three every debited pool the next interval integrates from is a whole
  particle count, a step function of every ODE parameter, whose derivative is
  zero almost everywhere. Fractional carry stays the policy that generates data.
"""
const ROUNDING_POLICIES = (:fractional_carry, :stochastic, :deterministic, :continuous)

"""
    RoundingState(policy; nspecies)

The carried remainders, one per species, and the policy that governs them.

The remainder vector is live state, not bookkeeping: under `:fractional_carry`
it is exactly what makes the round trip lossless, and it is the reason the
policy is a field on the driver rather than a call-site argument. The other two
policies carry no state and leave it at zero, which is itself worth being able
to assert.
"""
struct RoundingState
    policy::Symbol
    remainders::Vector{Float64}

    function RoundingState(policy::Symbol, remainders::Vector{Float64})
        _check_vocab(:RoundingState, :policy, policy, ROUNDING_POLICIES)
        return new(policy, remainders)
    end
end

RoundingState(policy::Symbol = :fractional_carry; nspecies::Integer = 0) =
    RoundingState(policy, zeros(Float64, nspecies))

"""
    round_to_counts!(state, i, x) -> Int, or Float64 under `:continuous`

Emit whole particles for the continuous quantity `x` at slot `i`, under the
state's policy, updating its carried remainder. Under `:continuous` it returns
`x` itself and carries nothing.

Fractional carry rounds the *carry-adjusted* value to nearest rather than
flooring it. Flooring is the textbook formulation and is wrong here: a quantity
that is already an exact integer arrives one ulp low after a division and a
multiplication, so `floor` would emit `n - 1` and leave a carry of nearly one,
making the counts oscillate around the right answer instead of sitting on it.
Rounding to nearest keeps the carry in [-0.5, 0.5] and returns `n` exactly,
which is what task 3.4 asserts over 600 handshakes.
"""
function round_to_counts!(state::RoundingState, i::Integer, x::Real)
    if state.policy === :fractional_carry
        total = x + state.remainders[i]
        n = round(Int, total)
        state.remainders[i] = total - n
        return n
    elseif state.policy === :continuous
        return float(x)
    elseif state.policy === :stochastic
        base = floor(x)
        n = Int(base) + (rand() < (x - base) ? 1 : 0)
        return n
    else  # :deterministic — biased, and rejected; kept so check 0 can show why
        return round(Int, x)
    end
end

export AVOGADRO, COREA_INITIAL_RADIUS_NM, cell_volume_litres, particles_per_mM,
       corea_particles_per_mM, counts_to_mM, ROUNDING_POLICIES, RoundingState,
       round_to_counts!
export MEMBRANE_PROTEIN_FOOTPRINT_NM2, COREA_INITIAL_SURFACE_AREA_NM2,
       surface_area_nm2, membrane_area_baseline_nm2, radius_from_area_nm,
       corea_volume_cap_litres

# ---------------------------------------------------------------------------
# Lowered exchange records (spec §11 tasks 3.5 and 3.6)
#
# The resolved graph is a description; these are the executable form of it.
# They are built once, at build time, with every index already resolved, so
# that the per-handshake loop touches no symbol lookup and no edge object. The
# wave-0 review left this as an advisory ("lower ResolvedEdges into concrete
# typed callback state before any hot path iterates them"); at 6,300 handshakes
# per trajectory it is what keeps task 3.8's measurement honest.
# ---------------------------------------------------------------------------

"""
    CatalyticExchange

One [`CatalyticEdge`](@ref) made executable: a protein count in the jump block
fills a named rate-law parameter of an ODE module, converted to mM. No mass
moves — that is the edge kind's defining property — so this writes a parameter
and never a state.
"""
struct CatalyticExchange
    count_idx::Int        # the protein's slot in the jump block's state vector
    param_idx::Int        # the slot it fills in the ODE block's parameter vector
    species::Symbol
    param_slot::Symbol
    declared_by::Symbol
end

"""
    GeometryExchange

One inbound [`VolumeEdge`](@ref) made executable: the cell's geometry fills a
named rate-law parameter of an ODE module, at every handshake.

Structurally this is [`CatalyticExchange`](@ref) with the source removed and a
`quantity` added. There is no `count_idx`, and that absence *is* the channel: the value comes from a
driver field rather than from any block's state vector, because the geometry is
a sum over every flagged state in the composition and belongs to no module.
`species` therefore records which of the declaring module's own rate laws is
geometry-dependent, and is never read to produce the value.
"""
struct GeometryExchange
    param_idx::Int        # the slot it fills in the ODE block's parameter vector
    quantity::Symbol      # which geometric quantity, and so which unit
    species::Symbol       # the declarer's own state whose rate law reads it
    param_slot::Symbol
    declared_by::Symbol
end

"""
    DeferredDebit

One [`DeferredCounterEdge`](@ref) made executable. The stochastic block accrues
a cost in whole particles; the hook debits it against an ODE pool one step
later and, under the published `:clamped_deficit_carried` policy, floors the
pool at zero and carries the shortfall to the next handshake.

`deficit` is the carried shortfall, in particles, and is the interface's
`max(0, ·)` in its stateful form — the quantity check 7's census counts and the
one [`obstructs_gradients`](@ref) is about. `clipped` records whether the last
drain carried one, judged as the census judges it: against the accrued cost, not
against zero, since a smoothed drain leaves a residue at every step (spec §11
task 14c.4).

`pool_idx` is `0` for a **registry chemostat**, which no module may integrate
and so has no slot (spec §11 task 13.9). A chemostat holds its concentration
whatever is taken from it or returned to it, so it pays a debit in full, never
clips, and is never written; `exchanged` is the running total of particles that
crossed into or out of it, which is what a moiety closure has to account for.
`stoich` is the edge's `stoichiometry`, read on the product side only.
"""
mutable struct DeferredDebit
    counter_idx::Int      # the accrual counter's slot in the jump state vector
    pool_idx::Int         # the debited pool's slot in the ODE state vector; 0 for a chemostat
    sign::Int             # -1 where the module consumes the pool, +1 where it produces
    stoich::Float64       # particles credited per unit paid; 1 on a consumer
    clip::Symbol
    smoothing::Union{Float64, Nothing}
    deficit::Float64
    clipped::Bool         # whether the last drain carried a deficit, by check 7's predicate
    exchanged::Float64    # particles a chemostat has absorbed or supplied; 0 otherwise
    species::Symbol
    counter::Symbol
    declared_by::Symbol
end

# One counter may feed several pools — the published charged-tRNA transfer is
# exactly that shape, debiting the charged pool and crediting the uncharged one
# from a single accrual (spec §3). So the counter is read and cleared *once* per
# handshake, before any pool is touched, and every debit on it sees the same
# accrued value. Reading it inside the per-pool loop would let the first debit
# zero it and hand every later one a silent zero.
struct _CounterRead
    counter_idx::Int
    debit_idxs::Vector{Int}   # positions in `driver.debits` fed by this counter
end

"""
    RateConstantRebuild

One module's [`RateConstantEdge`](@ref) declarations made executable: the 60 s
rebuild, and the only ODE→stochastic channel in the model.

Every `steps` handshakes the hook reads the pools the module's inbound
rate-constant edges name, calls its [`rate_constants`](@ref), and writes the
results into the jump block's **parameter vector** at the slots
[`rebuilt_params`](@ref) names. Between refreshes nothing touches them, which
is what makes the coupling the published piecewise-constant one rather than an
accidental continuous one.

The record is per module rather than per edge: one pool feeds many constants —
the nucleotide pools set all seventeen transcription rate constants — so the
edges name the inputs and the module names the outputs.

A pool that is a registry chemostat has `pool_idxs` entry `0` and is read from
`pool_held` instead, the value the composition clamps it at (spec §11 task
13.9). Transcription's CTP and UTP are the case.

`pool_override` is `nothing` unless [`override_rebuild_pools!`](@ref) set it, in
which case the rebuild reads reference pools in place of live ones (issue #88).
"""
mutable struct RateConstantRebuild
    model::AbstractSubModel
    p_idxs::Vector{Int}       # global jump-parameter slots of the module's own free params
    fill_idxs::Vector{Int}    # the slots the rebuild fills, in rebuilt_params order
    pool_idxs::Vector{Int}    # global ODE state indices of the pools, in edge order; 0 for a chemostat
    pool_held::Vector{Float64} # a chemostat's held value in mM; NaN for a live pool
    steps::Int                # handshakes between refreshes
    interval::Float64
    names::Vector{Symbol}     # rebuilt_params(m), for reports and refusals
    species::Vector{Symbol}   # the pools, in the same order as `pool_idxs`
    declared_by::Symbol
    n_refreshes::Int
    pool_override::Union{Nothing, Function}   # (species, t) -> mM or nothing; see override_rebuild_pools!
end

"""
    GrowthChain

One membrane-protein state made executable: the count whose footprint enters
the cell's surface area, and so its radius, its volume, and every
count-to-concentration conversion (spec §11 phase 5).

The record carries which block the state lives in, because the two are read
differently. A `:jump` state is already a count. An `:ode` state is a
concentration, and its count is `u * factor` at the factor in force at that
hook — which is the published semantics, where the particle map is master at
the hook instant. It is used as a continuous value rather than rounded, so the
geometry adds no quantisation of its own to check 0's round trip.

This is the one channel on neither clock: it is recomputed at every handshake,
as `calcCellVolume(pmap)` is called at every hook of the published model, and
it has no declared interval to be piecewise-constant between.
"""
struct GrowthChain
    idx::Int              # the state's slot in its own block's state vector
    block::Symbol         # :jump — a count — or :ode — a concentration
    species::Symbol
    declared_by::Symbol
end

# ---------------------------------------------------------------------------
# The driver
# ---------------------------------------------------------------------------

"""
    ContributionRecord

One mass or currency flow a module executes into a state another module in its
own block owns: an ODE module's term through the contribution channel
(`channel = :contribution`, phase 1), or a jump module's declared peer write
(`channel = :peer_write`, phase 2). Both are wired by the block builders, not by
the hook, and neither was recorded anywhere a check could read until task 13.2
asked whether every declared edge is executed.
"""
struct ContributionRecord
    species::Symbol
    declared_by::Symbol
    channel::Symbol
end

"""
    HandshakeDriver

A mixed ODE/jump composition, advanced by a split-operator exchange.

Holds two live integrators and the lowered exchange records between them.
`interval` is the exchange period — 1.0 s, the published model's `delt` — and
`drain_interval` how often the deferred counters are debited, which defaults to
`interval` and is a labelled reduction when it is coarser (spec §4 D10). The
60 s rate-constant rebuild runs on each [`RateConstantRebuild`](@ref)'s own
declared schedule. The volume chain runs on neither clock: every handshake, the
[`GrowthChain`](@ref) counts set `area_nm2`, hence `radius_nm`, hence
`volume_litres`, hence `factor` — and a change in `factor` dilutes every ODE
state in `dilute_idxs` at constant particle count, which is what makes growth
the sixth coupling channel rather than a reported diagnostic.

`factor` is therefore live. A composition that flags no membrane protein leaves
`growth` and `dilute_idxs` empty, the update is skipped entirely, and `factor`
is the build-time constant it was before phase 5.

`n_handshakes`, `n_drains` and `n_clipped` are check 7's census: how many
exchanges ran, how many of them applied a debit, and at how many of *those* any
deferred counter carried a deficit. K5 is scored from the last two, and the
denominator is the drain count rather than the handshake count — see
[`clipping_census`](@ref).
"""
mutable struct HandshakeDriver{OI, JI}
    ode::OI
    jump::JI
    interval::Float64
    drain_interval::Float64               # how often the deferred counters are debited
    steps_per_drain::Int                  # that interval, in handshakes
    factor::Float64                       # particles per mM, at the *live* volume
    rounding::RoundingState
    catalytic::Vector{CatalyticExchange}
    geometry::Vector{GeometryExchange}  # the volume channel's inbound half
    debits::Vector{DeferredDebit}
    counters::Vector{_CounterRead}        # debits grouped by the counter feeding them
    contributions::Vector{ContributionRecord} # in-block flows into a peer's state
    rebuilds::Vector{RateConstantRebuild} # the 60 s rate-constant channel
    growth::Vector{GrowthChain}           # the volume channel, on neither clock
    dilute_idxs::Vector{Int}              # ODE states growth dilutes; empty when it is inert
    area_baseline_nm2::Float64            # the frozen, exogenous part of the surface area
    footprint_nm2::Float64                # nm² of surface area per membrane protein
    volume_cap_litres::Float64            # growth stops here: twice the initial volume
    area_nm2::Float64                     # live, recomputed at every handshake
    radius_nm::Float64                    # live, and *uncapped*, as the published code leaves it
    volume_litres::Float64                # live, and capped
    initial_area_nm2::Float64             # what the frozen baseline is a fraction of
    initial_volume_litres::Float64        # what fractional growth is reported against
    t_end::Float64                        # the declared end of both blocks' tspan
    n_handshakes::Int
    n_drains::Int
    n_clipped::Int
    events::JumpEventLog                  # the stochastic block's firings, when recording
end

"""
    clipping_census(driver) -> NamedTuple

Check 7 on this driver: the number of handshakes run, the number of them that
applied a debit, the number of *those* at which any deferred counter carried a
deficit, the fraction, the carried deficits and the accrual still sitting in
the counters. Spec §3 check 7 requires **zero at published parameters**; more
than 5% of prior draws clipping puts the non-smooth drain in the operating
regime and fires K5.

**`fraction` is per drain, not per handshake.** Only a drain can clip, so at a
`drain_interval` coarser than the exchange a per-handshake denominator would
dilute the fraction by exactly `steps_per_drain` — at 60 s, a run in which
*every* debit clipped would report 1.7% and pass K5's 5% gate. `pending` exists
for the same reason: between drains the accrual sits in the jump block's
counters rather than in any `deficit`, so without it the ledger reads closed
while a period of cost is unpaid.

Note that a coarse drain changes what this census is *about*, in both
directions: each debit is `steps_per_drain` times larger against the same pool,
so it clips more readily, while there are that many fewer of them. Check 7 and
K5 are scored at the published 1 s drain (spec §12, 2026-09-05).
"""
clipping_census(d::HandshakeDriver) = (handshakes = d.n_handshakes,
                                       drains = d.n_drains,
                                       clipped = d.n_clipped,
                                       fraction = d.n_drains == 0 ? 0.0 :
                                                  d.n_clipped / d.n_drains,
                                       deficits = [b.deficit for b in d.debits],
                                       pending = [float(d.jump.u[c.counter_idx])
                                                  for c in d.counters])

"""
    chemostat_census(driver) -> Vector{NamedTuple}

What every deferred channel on a registry chemostat has moved: one row per
channel, with the chemostat, the counter, `sign` (-1 where the chemostat
supplied the particles, +1 where it absorbed them) and the running total in
particles. A chemostat is an open boundary, so a moiety that passes through
one does not close on the integrated pools alone, and this is the term that
closes it.

**Rows count particles of what the counter moved, not of the chemostat.** On
`M_ctp_c` a `CTP_mRNA` row (sign -1) is CTP supplied, three phosphates of which
two leave as the PPi it credits, while a `CMP_mRNAdeg` row (sign +1) is CMP
returned, one phosphate. A phosphate closure has to weight each row by what its
counter carries, read from the module's counter table, not by the species.
"""
chemostat_census(d::HandshakeDriver) =
    [(species = b.species, counter = b.counter, sign = b.sign,
      particles = b.exchanged, declared_by = b.declared_by)
     for b in d.debits if b.pool_idx == 0]

"""
    rebuild_census(driver) -> Vector{NamedTuple}

How many times each rate-constant rebuild has fired, and on what schedule. One
row per rebuilding module: its id, the parameters it rebuilds, the pools it
reads, its declared interval and the refresh count.
"""
rebuild_census(d::HandshakeDriver) =
    [(module_id = r.declared_by, params = copy(r.names), pools = copy(r.species),
      interval = r.interval, refreshes = r.n_refreshes) for r in d.rebuilds]

"""
    growth_census(driver) -> NamedTuple

Where the volume chain stands: the flagged states and the block each is read
from, the total membrane count, the frozen baseline and the footprint, and the
live area, radius, volume and conversion factor — with `fractional` the volume
against its initial value and `capped` whether growth has reached the 2× stop, `diluted_states` how many ODE
states growth rescales, and `consumers` one row per inbound `VolumeEdge` — the
declaring module, its slot, and the value read back out of the ODE parameter
vector.

`fractional` is the reportable growth quantity. There is deliberately no
doubling time here; see [`reporting_constraints`](@ref) and
[`doubling_time`](@ref), which refuses to compute one.
"""
function growth_census(d::HandshakeDriver)
    n = isempty(d.growth) ? 0.0 : sum(_membrane_count(d, g) for g in d.growth)
    return (states = [(species = g.species, block = g.block,
                       declared_by = g.declared_by) for g in d.growth],
            n_membrane = n,
            baseline_nm2 = d.area_baseline_nm2,
            footprint_nm2 = d.footprint_nm2,
            area_nm2 = d.area_nm2,
            radius_nm = d.radius_nm,
            volume_litres = d.volume_litres,
            factor = d.factor,
            fractional = d.volume_litres / d.initial_volume_litres,
            capped = d.volume_litres >= d.volume_cap_litres,
            diluted_states = length(d.dilute_idxs),
            # The inbound half. A channel with no state of its own is otherwise
            # invisible from outside: without this row a census would report a
            # growing cell and say nothing about that growth now steering a rate
            # law. `value` is **read back from the parameter vector**, not
            # recomputed: recomputing would report the right geometry even if
            # the write never landed, which is the one thing this row exists to
            # witness. Above the cap it is not `radius_nm` — see
            # `_geometry_value`. Before the first handshake it is still the
            # module's declared value.
            consumers = [(species = g.species, quantity = g.quantity,
                          param_slot = g.param_slot, declared_by = g.declared_by,
                          value = d.ode.p[g.param_idx])
                         for g in d.geometry])
end

"""
    solver_settings(driver) -> NamedTuple

The ODE block's integrator and tolerances, `(solver, abstol, reltol)`, read back
from the live integrator rather than from the keywords the build was called
with, so what is reported is what runs (spec §11 task 13.5). Spec §3 pins
Rodas5P at `abstol = 1e-10` mM and `reltol = 1e-8`, which are the build's
defaults.
"""
solver_settings(d::HandshakeDriver) = (solver = nameof(typeof(d.ode.alg)),
                                       abstol = d.ode.opts.abstol,
                                       reltol = d.ode.opts.reltol)

"""
    driver_written_params(driver) -> Vector{NamedTuple}

Every parameter slot the driver overwrites during a trajectory: the catalytic
channel's, the inbound volume channel's, and the 60 s rebuild's.

These are free parameters, so `build_turing_model` and the ABC path both sample
them — and the driver then overwrites the drawn value. **A posterior for one of
these slots is its prior and is not an identifiability result.** The warning is
`rebuilt_params`' (see its docstring) and applies to all three channels;
enumerating them is the first step to excluding them, which belongs to the
inference phases 15 to 17 (spec §11 task 5b.10), not to this function — and not
to task 13.3, which is hybrid dispatch.
"""
driver_written_params(d::HandshakeDriver) = vcat(
    [(param_slot = c.param_slot, channel = :catalytic, declared_by = c.declared_by)
     for c in d.catalytic],
    [(param_slot = g.param_slot, channel = :volume, declared_by = g.declared_by)
     for g in d.geometry],
    [(param_slot = s, channel = :rate_constant, declared_by = r.declared_by)
     for r in d.rebuilds for s in r.names])

export ContributionRecord, unexecuted_edges, assert_edges_executed
export CatalyticExchange, GeometryExchange, DeferredDebit, RateConstantRebuild,
       GrowthChain, HandshakeDriver, clipping_census, rebuild_census, chemostat_census,
       growth_census, driver_written_params, radius_from_volume_nm, solver_settings

# ---------------------------------------------------------------------------
# Building a hybrid composition (spec §11 task 3.2)
# ---------------------------------------------------------------------------

# A pool of Float64s as a static vector. `_svec` in the orchestrator does the
# same for indices; this is its floating-point twin, and it exists because the
# same construction appears at four sites, three of them in the per-handshake
# path.
_fvec(v) = SVector{length(v), Float64}(Tuple(v))

# A hook fires only at a handshake — the one instant at which the two blocks
# agree on a state — so a period between handshakes is unreachable, and rounding
# one silently would run a cadence nobody declared. Written once because the
# drain interval and the rebuild interval are held to the same rule, and a
# silent divergence between two copies of it is exactly the failure the rule
# exists to prevent.
function _handshake_steps(period, interval, subject)
    n = round(Int, period / interval)
    (n >= 1 && isapprox(n * interval, period; rtol = 1e-12)) || throw(ArgumentError(
        "$subject of $period s is not a whole number of $(interval) s handshakes. " *
        "It is applied at a handshake — the only instant at which the two blocks " *
        "agree on a state — so a period between handshakes is unreachable"))
    return n
end

# Where a species sits in one block's composed state vector, or `nothing`.
# Blocks are built by the existing homogeneous paths, so the layout is
# `_build_contexts`': models in order, each contributing its `states` in order.
function _block_state_index(models::Vector{<:AbstractSubModel}, s::Symbol)
    i = 0
    for m in models, st in states(m)
        i += 1
        st === s && return i
    end
    return nothing
end

# The ODE block's parameter layout, taken from the builder's own contexts
# rather than re-derived. `_build_p0` and `_build_contexts` already agree on the
# first-seen-by-name dedup; a third implementation of that rule here would be one
# more thing to keep in step, and the failure if it drifted would be a silent
# write to the wrong rate-law slot. `_block_param_names`, which `set_parameters!`
# uses, reads the same contexts for the same reason.

# A registry chemostat is held rather than integrated, and the resolver refuses
# any module that would integrate one. So an edge naming it has no owner by
# construction, and that is the one case in which "no ODE module integrates this
# pool" is not a missing module (spec §12, 2026-09-10 E).
_ownerless_chemostat(s::Symbol) = is_registered(s) && is_chemostatted(s)

# The value a chemostat is held at: the composition's clamp on it, which the
# resolver has already checked against the registry and against every other
# clamp on the same species, or else the registry's own value.
function _chemostat_value(models, s::Symbol, id::Symbol)
    for m in models, e in coupling(m)
        e isa ClampedEdge && e.species === s && e.held_value !== nothing &&
            return e.held_value
    end
    v = held_value(s)
    v === nothing && throw(ArgumentError(
        "Module $id rebuilds its rate constants from the chemostat :$s, but " *
        "nothing gives it a value: no module in this composition clamps it with " *
        "a held_value, and the registry imports none. A rebuild reads the " *
        "concentration the pool is held at; declare a ClampedEdge with that " *
        "value"))
    return v
end

# Lower every edge that crosses the formalism boundary into an executable
# record, with every index resolved at build time. An edge whose two ends are in
# one block is that block's own business — phase 1's contribution channel or
# phase 2's peer writes — and is deliberately not the driver's.
# One writer per ODE parameter slot, across every channel that writes one.
# `slot_owners` guards a different thing — two *modules* declaring a free
# parameter of the same name — and cannot see one module declaring two edges
# into one slot. Both would lower, both would write at step 0/1, and the last
# would win silently: the loser's rate law then runs on a number it never asked
# for, fully declared, fully lowered and reported by every census. This closes
# that for the geometry channel and, as a side effect, for two catalytic edges
# into one slot, which is a hole the catalytic channel has today.
function _claim_slot!(filled, slot::Symbol, id::Symbol, what::AbstractString)
    prev = get(filled, slot, nothing)
    prev === nothing || throw(ArgumentError(
        "Module $id fills the parameter slot :$slot from $what, but $(prev[1]) " *
        "already fills it from $(prev[2]). Both write it at every handshake and " *
        "the later write wins, so one of the two channels would be declared, " *
        "lowered, reported and have no effect. One writer per slot"))
    filled[slot] = (id, what)
    return nothing
end

function _lower_exchanges(models, ode_models, jump_models, ode_contexts)
    catalytic = CatalyticExchange[]
    geometry = GeometryExchange[]
    debits = DeferredDebit[]

    # param_slot => (module, what claimed it). See `_claim_slot!`.
    filled = Dict{Symbol, Tuple{Symbol, String}}()

    # A rate-law slot must belong to exactly one ODE module. Two modules
    # declaring a free parameter of the same name share one slot in the composed
    # vector (`_build_p0` dedups by name), so a catalytic write into it would
    # silently drive the other module's rate law too.
    # Scanned over *both* blocks, for the reason `_lower_rebuilds` scans both:
    # within the ODE block a shared name is one deduplicated slot, so the count
    # would drive the other module's rate law; across the boundary the two
    # blocks hold separate parameter vectors, so the write would land in one and
    # not the other and a single named parameter would carry two values —
    # invisible to `_validate_shared_params`, which compares declared values and
    # finds them equal.
    slot_owners = Dict{Symbol, Vector{Symbol}}()
    for m in vcat(ode_models, jump_models), q in model_free_params(parameters(m))
        push!(get!(slot_owners, q.name, Symbol[]), module_id(m))
    end

    for (i, m) in enumerate(ode_models)
        id = module_id(m)
        own = model_free_params(parameters(m))
        for e in coupling(m)
            e isa CatalyticEdge || continue
            # A catalytic channel is lowered from the ODE side only. The jump
            # module owning the count may name the same channel from its own
            # side, but only the consuming module has a `param_slot` — the slot
            # is a position in *its* rate law — so the peer declaration is the
            # same channel described twice and is not lowered again.
            count_idx = _block_state_index(jump_models, e.species)
            count_idx === nothing && throw(ArgumentError(
                "Module $id declares a CatalyticEdge on :$(e.species), but no " *
                "jump module in this composition owns that state. A catalytic " *
                "edge across the boundary reads a count from the stochastic " *
                "block; compose the module that owns :$(e.species), or drop " *
                "the edge"))
            j = findfirst(q -> q.name === e.param_slot, own)
            j === nothing && throw(ArgumentError(
                "Module $id declares a CatalyticEdge filling the parameter " *
                "slot :$(e.param_slot), which is not one of its own free " *
                "parameters. The slot names the rate-law parameter the count " *
                "fills, so it must exist on the module whose rate law it " *
                "belongs to; its free parameters are $([q.name for q in own])"))
            holders = slot_owners[e.param_slot]
            length(holders) == 1 || throw(ArgumentError(
                "Module $id fills the parameter slot :$(e.param_slot) from a " *
                "catalytic edge, but $(join(holders, " and ")) each declare a " *
                "free parameter of that name. Within the metabolic block those " *
                "are one deduplicated slot, so the count would drive every one " *
                "of those rate laws; across the boundary they are two slots in " *
                "two parameter vectors, so the write would land in one and leave " *
                "the other. Give the slot a name unique to $id"))
            _claim_slot!(filled, e.param_slot, id, "a catalytic edge")
            push!(catalytic, CatalyticExchange(count_idx, ode_contexts[i].param_idxs[j],
                                               e.species, e.param_slot, id))
        end

        # The volume channel's inbound half. Lowered here rather than in
        # `_lower_growth` for two reasons: this is the only place with
        # `ode_contexts`, which is the one thing that maps a slot name to a
        # position in `d.ode.p`, and `slot_owners` above is needed verbatim.
        # The outbound half stays in `_lower_growth`, which is the same split
        # the catalytic channel already uses — lowered from the consuming side,
        # merely declared from the producing one.
        for e in coupling(m)
            e isa VolumeEdge && is_consumer(e) || continue
            j = findfirst(q -> q.name === e.param_slot, own)
            j === nothing && throw(ArgumentError(
                "Module $id declares an inbound VolumeEdge filling the " *
                "parameter slot :$(e.param_slot), which is not one of its own " *
                "free parameters. Only free parameters reach the composed " *
                "parameter vector, so a fixed one is not a slot the driver can " *
                "write; its free parameters are $([q.name for q in own])"))
            holders = slot_owners[e.param_slot]
            length(holders) == 1 || throw(ArgumentError(
                "Module $id fills the parameter slot :$(e.param_slot) from an " *
                "inbound VolumeEdge, but $(join(holders, " and ")) each declare " *
                "a free parameter of that name. Within the metabolic block those " *
                "are one deduplicated slot, so the geometry would drive every " *
                "one of those rate laws; across the boundary they are two slots " *
                "in two parameter vectors, so the write would land in one and " *
                "leave the other. Give the slot a name unique to $id"))
            _claim_slot!(filled, e.param_slot, id, "an inbound VolumeEdge")
            push!(geometry, GeometryExchange(ode_contexts[i].param_idxs[j],
                                             e.quantity, e.species, e.param_slot, id))
        end
    end

    # The mirror trap, in the shape of the catalytic one below. A jump module's
    # `param_slot` is a position in its own propensity vector; the geometry
    # write targets `d.ode.p`, so this edge would resolve and never execute —
    # and if it were resolved against the ODE block's layout instead it would be
    # an in-range, type-correct write into an unrelated rate law, which is worse.
    for m in jump_models, e in coupling(m)
        e isa VolumeEdge && is_consumer(e) || continue
        throw(ArgumentError(
            "Module $(module_id(m)) is a jump module and declares an inbound " *
            "VolumeEdge on :$(e.species). The geometry re-enters the " *
            "*deterministic* block: the write fills a slot in the ODE parameter " *
            "vector, and this module's parameters live in the propensity vector, " *
            "which nothing here writes. A propensity that must track a pool goes " *
            "through a RateConstantEdge and `rebuilt_params`; there is no " *
            "geometry-to-propensity channel, and this refuses one rather than " *
            "resolving and doing nothing"))
    end

    # Deferred counters are lowered from the side that owns the counter — the
    # block that accrues the cost. That side's `direction` is the one that means
    # something: `:in` where it draws the pool down, `:out` where it produces
    # into it. The pool's owner may name the same channel from its own side with
    # the opposite direction; taking the sign from whichever declaration came
    # first would let composition order decide whether a cost is debited or
    # credited.
    seen = Set{Tuple{Symbol, Symbol}}()
    for m in models
        id = module_id(m)
        for e in coupling(m)
            e isa DeferredCounterEdge || continue
            # Not a declaration this module can speak for: it does not own the
            # counter, so it is either the pool owner's mirror of a channel the
            # accruing side lowers, or an orphan. The loop below decides which.
            _block_state_index([m], e.counter) === nothing && continue
            counter_idx = _block_state_index(jump_models, e.counter)
            counter_idx === nothing && throw(ArgumentError(
                "Module $id accrues into :$(e.counter), which it owns itself but " *
                "which is not a jump-block state. A deferred counter is the " *
                "stochastic block's accrual slot, cleared by the hook every " *
                "handshake; an ODE module's own state cannot be one"))
            is_registered(e.counter) && throw(ArgumentError(
                "Module $id accrues into :$(e.counter), which is a Core A′ " *
                "registry species. A deferred counter is an accrual slot the " *
                "hook clears every handshake, not a modelled pool; clearing a " *
                "registry species would destroy it once per second"))
            pool_idx = _block_state_index(ode_models, e.species)
            # A chemostat takes the debit or the credit with no owner behind it.
            pool_idx === nothing && _ownerless_chemostat(e.species) && (pool_idx = 0)
            pool_idx === nothing && throw(ArgumentError(
                "Module $id declares a DeferredCounterEdge debiting " *
                ":$(e.species), but no ODE module in this composition " *
                "integrates that pool. The hook debits a continuous pool; " *
                "compose the module that owns :$(e.species)"))
            # One channel is one debit however many times it is declared.
            key = (e.counter, e.species)
            key in seen && continue
            push!(seen, key)
            push!(debits, DeferredDebit(counter_idx,
                                        pool_idx, mass_contribution(e),
                                        e.stoichiometry, e.clip,
                                        e.smoothing, 0.0, false, 0.0, e.species, e.counter,
                                        id))
        end
    end

    # Every declared channel must have been lowered by the side that owns its
    # counter. Two ways it might not have been, and both are silent without this:
    # no module owns the counter at all, or the only module that declared the
    # channel was the pool's owner, whose declaration this driver does not act
    # on. A cost that is declared and never debited is the failure the deferred
    # counter exists to prevent, and it leaves a clean census behind it.
    for m in models, e in coupling(m)
        e isa DeferredCounterEdge || continue
        (e.counter, e.species) in seen && continue
        owner = _block_state_index(jump_models, e.counter) === nothing ? nothing :
                first(md for md in jump_models
                      if _block_state_index([md], e.counter) !== nothing)
        owner === nothing && throw(ArgumentError(
            "Module $(module_id(m)) declares a DeferredCounterEdge accruing " *
            "into :$(e.counter), but no jump module in this composition owns " *
            "that state. The counter is the stochastic block's accrual slot; " *
            "it must be a state of a :jump module"))
        throw(ArgumentError(
            "Module $(module_id(m)) declares the deferred channel " *
            ":$(e.counter) → :$(e.species), but $(module_id(owner)), which owns " *
            "the counter, declares no matching edge. The channel is lowered " *
            "from the accruing side, so this one would never fire: the counter " *
            "would grow without bound, the pool would never be debited, and the " *
            "clipping census would report nothing wrong. Declare it on " *
            "$(module_id(owner)) as well"))
    end

    # The same trap on the catalytic side: an edge declared only by the jump
    # module that owns the count names no rate law, so nothing is written and
    # the ODE module silently keeps its nominal enzyme concentration.
    lowered_catalytic = Set{Symbol}(c.species for c in catalytic)
    for m in jump_models, e in coupling(m)
        e isa CatalyticEdge || continue
        e.species in lowered_catalytic && continue
        throw(ArgumentError(
            "Module $(module_id(m)) declares a CatalyticEdge on :$(e.species), " *
            "which it owns, but no ODE module in this composition declares the " *
            "matching channel. `param_slot` names a position in the *consuming* " *
            "module's rate law, so the channel is lowered from the ODE side; " *
            "declared only from here it would never write anything"))
    end

    # Several producers on a counter with one consumer are a reaction: ATP → ADP +
    # Pi credits both products from what the ATP actually paid, each scaled by
    # its stoichiometry (spec §11 task 13.10). Without a consumer there is no
    # payment to scale from, so each producer would be credited the raw
    # accrual; one such producer is a pure production, two are one event
    # counted twice. Refuse that shape rather than guess which was meant.
    for c in unique(b.counter for b in debits)
        consumers = [b for b in debits if b.counter === c && b.sign < 0]
        producers = [b for b in debits if b.counter === c && b.sign > 0]
        # Every consumer on a counter pays the whole accrual, and the credit is
        # their sum. With products that is one event credited once per
        # consumer: A + B → C would mint a C for each reactant. The extent of a
        # multi-reactant event is not what any one consumer paid, so refuse the
        # shape rather than pick a rule for it no model yet needs.
        length(consumers) > 1 && !isempty(producers) && throw(ArgumentError(
            "Counter :$c debits more than one pool — " *
            "$(join((string(":", b.species) for b in consumers), ", ")) — and " *
            "credits $(join((string(":", b.species) for b in producers), ", ")). " *
            "Each debit pays the whole accrual and the credit is their sum, so " *
            "every product would be credited once per reactant. Split the " *
            "reactants across counters, or drop the credits"))
        isempty(consumers) || continue
        length(producers) <= 1 || throw(ArgumentError(
            "Counter :$c credits more than one pool — " *
            "$(join((string(":", b.species) for b in producers), ", ")) — and " *
            "debits none, so there is no payment to scale the credits from and " *
            "each would receive the whole accrual. Declare the consumer the " *
            "event draws on, or split the accrual across separate counters"))
    end

    # Group the debits by counter, so the hook reads and clears each counter
    # once and every pool it feeds sees the same accrued value.
    groups = _CounterRead[]
    for (k, b) in enumerate(debits)
        g = findfirst(c -> c.counter_idx == b.counter_idx, groups)
        g === nothing ? push!(groups, _CounterRead(b.counter_idx, [k])) :
                        push!(groups[g].debit_idxs, k)
    end
    return catalytic, geometry, debits, groups
end

# Lower the rate-constant channel (spec §11 phase 4). One record per jump module
# that rebuilds anything, with every index resolved at build time.
#
# The channel is lowered from the module whose constants are rebuilt — the side
# that declares `:in`, by the direction convention wave 0 pinned. Unlike a
# deferred counter, no mass moves, so the pool's owner has nothing to execute
# and is not required to mirror the declaration; an `:out` edge with no `:in`
# counterpart is refused below, because that one *is* a channel declared and
# never run.
function _lower_rebuilds(ode_models, jump_models, jump_contexts, interval)
    models = vcat(ode_models, jump_models)
    rebuilds = RateConstantRebuild[]

    # A rebuilt slot must belong to exactly one jump module, for the reason a
    # catalytic `param_slot` must: `_build_p0` deduplicates free parameters by
    # name into one slot, so rebuilding a shared name would drive the other
    # module's propensities too. With seventeen genes and a handful of shared
    # gene-expression globals, reusing a name is the obvious mistake.
    # Scanned over *both* blocks. Within the jump block a shared name is one
    # slot, so the rebuild would drive the other module's propensities. Across
    # the boundary the two blocks hold separate parameter vectors, so the hook
    # would rewrite only the jump block's copy and the two would silently carry
    # different values for one named parameter — which `_validate_shared_params`
    # cannot catch, because it compares *declared* values and they agree.
    slot_owners = Dict{Symbol, Vector{Symbol}}()
    for m in vcat(jump_models, ode_models), q in model_free_params(parameters(m))
        push!(get!(slot_owners, q.name, Symbol[]), module_id(m))
    end

    for m in ode_models
        isempty(rebuilt_params(m)) || throw(ArgumentError(
            "Module $(module_id(m)) is an :ode sub-model and declares " *
            "rebuilt_params. The rate-constant channel rebuilds the *stochastic* " *
            "block's constants from live pools; an ODE module reads a pool it " *
            "does not own directly, through inputs() and a mass or currency edge"))
    end

    for (i, m) in enumerate(jump_models)
        id = module_id(m)
        names = rebuilt_params(m)
        edges = [e for e in coupling(m) if e isa RateConstantEdge && is_consumer(e)]

        # The direction convention wave 0 pinned: the module whose constants are
        # rebuilt declares `:in`, the pool's owner `:out`. So an outbound edge on
        # a jump module is the convention read backwards, and without this it is
        # the *quiet* mistake — the inbound form throws for a missing
        # `rebuilt_params`, while the outbound one falls through the filter above
        # and composes with the stochastic block silently keeping its nominal
        # constants for the whole trajectory.
        for e in coupling(m)
            e isa RateConstantEdge && is_producer(e) || continue
            throw(ArgumentError(
                "Module $id is a :jump module and declares an *outbound* " *
                "RateConstantEdge on :$(e.species). The direction follows the " *
                "information: the module whose rate constants are rebuilt from " *
                "the pool declares :in, and the pool's owner declares :out. As " *
                "written this channel is lowered by nobody and $id would keep " *
                "its nominal rate constants for the whole trajectory; declare " *
                "direction = :in"))
        end

        if isempty(names) && isempty(edges)
            continue
        end
        isempty(edges) && throw(ArgumentError(
            "Module $id declares rebuilt_params $(names) but no inbound " *
            "RateConstantEdge. The rebuild reads the pools its edges name, so " *
            "with none declared there is nothing to rebuild from; declare the " *
            "edge, or drop the rebuilt parameters"))
        isempty(names) && throw(ArgumentError(
            "Module $id declares an inbound RateConstantEdge on " *
            "$(join((string(":", e.species) for e in edges), ", ")) but no " *
            "rebuilt_params, so the channel would be declared and never " *
            "executed: the pool would be read by nothing and the module would " *
            "keep its nominal rate constants for the whole trajectory. Name the " *
            "parameters the rebuild fills, or drop the edge"))

        # Task 4.4. The mechanism chosen in task 3.1 — an outer loop over two
        # stepped integrators — holds the constants between refreshes by
        # construction, which is precisely what makes task 4.3's assertion
        # possible. A genuinely continuous cadence needs propensities that track
        # the pools between handshakes, which is the `JumpProblem` over
        # `ODEProblem` shape task 3.1 rejected. Refuse it by name rather than
        # silently discard the cadence field, or run it at 1 s and call that
        # continuous.
        for e in edges
            e.cadence === :continuous && throw(ArgumentError(
                "Module $id declares a RateConstantEdge on :$(e.species) with " *
                "cadence = :continuous, which the handshake driver cannot " *
                "execute. It advances the two blocks by an outer split-operator " *
                "loop (spec §11 task 3.1), so a rate constant is by construction " *
                "held between refreshes; propensities tracking a pool " *
                "continuously would need a JumpProblem over an ODEProblem, which " *
                "that task rejected. Declare cadence = :piecewise_constant with " *
                "a shorter interval instead — that is what a cadence-sensitivity " *
                "comparison varies (spec §10 R11) — or drop the edge"))
        end

        # Every rebuilt name must be one of this module's own free parameters:
        # the slot is a position in *its* propensities, exactly as a catalytic
        # `param_slot` is a position in the consuming module's rate law.
        own = model_free_params(parameters(m))
        ctx = jump_contexts[i]
        fill_idxs = Int[]
        for n in names
            j = findfirst(q -> q.name === n, own)
            j === nothing && throw(ArgumentError(
                "Module $id names :$n in rebuilt_params, which is not one of its " *
                "own free parameters. The rebuild fills a slot in this module's " *
                "own parameter vector; its free parameters are " *
                "$([q.name for q in own])"))
            holders = slot_owners[n]
            length(holders) == 1 || throw(ArgumentError(
                "Module $id rebuilds :$n, but $(join(holders, " and ")) each " *
                "declare a free parameter of that name. Within the stochastic " *
                "block those are one deduplicated slot, so the rebuild would " *
                "drive every one of those modules' propensities; across the " *
                "boundary they are two slots in two parameter vectors, so the " *
                "hook would rewrite one and leave the other, and one named " *
                "parameter would carry two values. Give the parameter a name " *
                "unique to $id"))
            push!(fill_idxs, ctx.param_idxs[j])
        end

        # The refresh interval is the edge's, not the driver's, and the rebuild
        # can only fire at a handshake — that is the one instant at which the two
        # blocks agree on a state. So an interval that is not a whole number of
        # handshakes is unreachable, and rounding it silently would run a cadence
        # nobody declared.
        declared = unique(e.interval for e in edges)
        length(declared) == 1 || throw(ArgumentError(
            "Module $id declares rate-constant edges with different intervals " *
            "($(join(declared, ", "))). One module rebuilds its constants on one " *
            "schedule; split the pools across modules, or declare one interval"))
        iv = first(declared)
        steps = _handshake_steps(iv, interval, "Module $id's rate-constant interval")

        pool_idxs = Int[]
        pool_held = Float64[]
        for e in edges
            k = _block_state_index(ode_models, e.species)
            # A chemostat has no slot; the rebuild reads its held value.
            if k === nothing && _ownerless_chemostat(e.species)
                push!(pool_idxs, 0)
                push!(pool_held, _chemostat_value(models, e.species, id))
                continue
            end
            k === nothing && throw(ArgumentError(
                "Module $id declares an inbound RateConstantEdge on " *
                ":$(e.species), but no ODE module in this composition integrates " *
                "that pool. The rebuild reads a live concentration from the " *
                "metabolic block; compose the module that owns :$(e.species), or " *
                "drop the edge"))
            push!(pool_idxs, k)
            push!(pool_held, NaN)
        end

        push!(rebuilds, RateConstantRebuild(m, collect(Int, ctx.param_idxs), fill_idxs,
                                            pool_idxs, pool_held, steps, Float64(iv), collect(names),
                                            [e.species for e in edges], id, 0, nothing))
    end

    # The mirror trap: the pool's owner names the channel, nothing consumes it.
    # Nothing would be rebuilt and nothing would say so.
    consumed = Set{Symbol}(s for r in rebuilds for s in r.species)
    for m in ode_models, e in coupling(m)
        e isa RateConstantEdge || continue
        is_producer(e) || continue
        e.species in consumed && continue
        throw(ArgumentError(
            "Module $(module_id(m)) declares an outbound RateConstantEdge on " *
            ":$(e.species), but no jump module in this composition rebuilds any " *
            "constant from it. The channel is lowered from the side whose " *
            "constants are rebuilt, so this declaration would never fire and the " *
            "stochastic block would keep its nominal rate constants. Compose the " *
            "module that reads :$(e.species), or drop the edge"))
    end

    return rebuilds
end

# ---------------------------------------------------------------------------
# Lowering the volume channel (spec §11 phase 5 tasks 5.1 and 5.3)
# ---------------------------------------------------------------------------

# One membrane protein's count. A jump state is already whole particles; an ODE
# state is a concentration, and its count is read at the factor in force at this
# hook — the published semantics, where the particle map is master at the hook
# instant. Continuous rather than rounded, so the geometry adds no quantisation
# of its own on top of the rounding policy check 0 is about.
_membrane_count(d::HandshakeDriver, g::GrowthChain) =
    g.block === :jump ? float(d.jump.u[g.idx]) : d.ode.u[g.idx] * d.factor

"""
    radius_from_volume_nm(volume_litres) -> Float64

The radius, in nm, of the sphere of this volume — the inverse of
[`cell_volume_litres`](@ref).
"""
radius_from_volume_nm(volume_litres) =
    cbrt(3 * volume_litres / (4 * π * 1e3)) * 1e9

# What a rate law receives, as against what `growth_census` reports.
#
# The two agree everywhere except above the growth cap. `_update_volume!` caps
# the volume and leaves the radius uncapped, as `in_out.py:107` does, so above
# the cap `d.radius_nm` and `d.volume_litres` describe different cells. Phase 5
# could accept that because the radius was only *reported*. Once it drives a
# rate law it cannot be: the whole content of the lactate exporter's `3P/r` is
# that `3/r` is the surface-to-volume ratio of a sphere, and the cap is exactly
# what breaks that identity.
#
# So above the cap the radius and area a rate law sees are reconstructed from
# the capped volume, and the three quantities again describe one sphere.
# `driver_declarations` carries that departure. The volume itself is the same
# number either way — it *is* the cap up there — so only the radius and the
# area ever differ from what the census reports.
#
# Below the cap nothing is reconstructed. The reported geometry is already one
# sphere: `volume_litres` was computed from `radius_nm`, which was computed
# from `area_nm2`. Deriving anyway would round trip radius → volume → radius
# and lose an ulp, handing a fixed cell at exactly 200 nm a rate law reading
# 200.00000000000003 for no reason.
function _geometry_value(d::HandshakeDriver, q::Symbol)
    capped = d.volume_litres >= d.volume_cap_litres
    r = capped ? radius_from_volume_nm(d.volume_litres) : d.radius_nm
    q === :radius_nm && return r
    q === :volume_litres && return d.volume_litres
    q === :area_nm2 && return capped ? 4 * π * r^2 : d.area_nm2
    # Not reachable: the edge constructor checks the vocabulary. Named rather
    # than left to a MethodError so a new quantity added to VOLUME_QUANTITIES
    # and forgotten here fails where the omission is.
    error("Internal: :$q is not one of $VOLUME_QUANTITIES, which the VolumeEdge " *
          "constructor should have refused")
end

# Bind `membrane_protein_states` to the `VolumeEdge`s that declare the channel,
# and resolve every flagged state to an index in its own block. The sweep in
# `membrane_protein_states(models)` has already refused a flag on a state its
# declarer does not own, and the same species flagged twice; what is left here
# is the edge pairing, which is the phase-4 rule applied to a new channel — a
# declaration with no edge is a channel executed undeclared, and an edge with
# nothing declared is a channel declared and never executed.
function _lower_growth(models, ode_models, jump_models)
    flagged = membrane_protein_states(models)

    for m in models
        id = module_id(m)
        names = membrane_protein_states(m)
        # Outbound only. The inbound half is a different channel wearing the
        # same edge type — it fills a rate-law slot rather than the surface
        # area — and it is lowered in `_lower_exchanges`, which is the only
        # place with the parameter-index map. Every check below pairs a
        # membrane-protein *flag* against an edge, so an inbound edge in the
        # set would misfire on all five: most sharply at the `e.species in
        # names` check, which would tell an exporter that both flags ptsG and
        # reads the radius that its lactate edge names an unflagged species.
        edges = [e for e in coupling(m) if e isa VolumeEdge && is_producer(e)]

        isempty(names) && isempty(edges) && continue

        isempty(edges) && throw(ArgumentError(
            "Module $id flags $(names) as membrane protein(s) but declares no " *
            "outbound VolumeEdge. The count would set the cell's surface area with " *
            "nothing declaring that it does, so the channel would execute " *
            "undeclared and reach no report; declare an outbound VolumeEdge on " *
            "each flagged state, or drop the flag"))
        isempty(names) && throw(ArgumentError(
            "Module $id declares an outbound VolumeEdge on " *
            "$(join((string(":", e.species) for e in edges), ", ")) but flags no " *
            "membrane_protein_states, so the channel would be declared and never " *
            "executed: the count would enter no surface area and the volume would " *
            "stay at its initial value for the whole trajectory. Flag the states " *
            "whose counts set the area, or drop the edge"))

        edged = Set(e.species for e in edges)
        for e in edges
            e.species in names || throw(ArgumentError(
                "Module $id declares an outbound VolumeEdge on :$(e.species) but " *
                "does not flag it in membrane_protein_states, so that state's " *
                "count would reach no surface area. Flag it, or move the edge to " *
                "a state that is flagged"))
        end
        for st in names
            st in edged || throw(ArgumentError(
                "Module $id flags :$st as a membrane protein but declares no " *
                "VolumeEdge on it, so its contribution to the surface area would " *
                "be executed without a declaration. One outbound edge per flagged " *
                "state"))
        end
    end

    growth = GrowthChain[]
    for m in models
        block = formalism(m) === :jump ? :jump : :ode
        peers = block === :jump ? jump_models : ode_models
        for st in membrane_protein_states(m)
            idx = _block_state_index(peers, st)
            idx === nothing && error(
                "Internal: :$st is flagged by $(module_id(m)) but is not in the " *
                "$block block's state vector")
            push!(growth, GrowthChain(idx, block, st, module_id(m)))
        end
    end

    # Which ODE states growth dilutes. Everything inside the cell, which is
    # everything except what a module declares referred to another volume.
    exempt = Dict{Symbol, Symbol}()
    membrane = Set(flagged)
    for m in models
        id = module_id(m)
        names = extracellular_states(m)
        isempty(names) && continue
        formalism(m) === :ode || throw(ArgumentError(
            "Module $id is a :$(formalism(m)) module and declares " *
            "extracellular_states $(names). Its states are counts, not " *
            "concentrations, and growth dilutes concentrations — there is " *
            "nothing here to exempt"))
        own = states(m)
        for st in names
            st in own || throw(ArgumentError(
                "Module $id declares :$st extracellular, but does not own it — " *
                "states($id) is $own. The exemption is declared by the module " *
                "that integrates the state"))
            st in membrane && throw(ArgumentError(
                "Module $id declares :$st both extracellular and a membrane " *
                "protein. A membrane protein's count is read from its " *
                "concentration, so exempting it from dilution would make the " *
                "surface area depend on the volume it sets. Drop one"))
            exempt[st] = id
        end
    end

    dilute = Int[]
    if !isempty(growth)
        i = 0
        for m in ode_models, st in states(m)
            i += 1
            haskey(exempt, st) || push!(dilute, i)
        end
    end

    return growth, dilute
end

"""
    _build_hybrid_problem(models; tspan, interval, rounding, radius_nm,
                          ode_solver, abstol, reltol)

The mixed-formalism branch of [`build_problem`](@ref), which is how callers
reach it. Returns a [`HandshakeDriver`](@ref) rather than a
SciML problem, because the two blocks are advanced separately and there is no
single problem object that means what the published coupling means.

Keyword arguments beyond `tspan` are the driver's declared policy: the exchange
`interval` (1 s, the published `delt`), the `rounding` policy (spec check 0),
the cell geometry behind the count↔concentration conversion, and the ODE solver
with its pinned tolerances (spec §3, the tolerance principle).

The geometry is stated one way or the other, never both. A composition that
flags no membrane protein has a fixed cell, given by `radius_nm`. One that does
has a growing cell, and `initial_surface_area_nm2` is the primitive the initial
radius is derived from — the published 502,831 nm², which is not exactly a
200 nm sphere (see [`COREA_INITIAL_SURFACE_AREA_NM2`](@ref)). Passing
`radius_nm` alongside a live growth chain is refused rather than silently
ignored, because the two would disagree in the fourth significant figure.
"""
function _build_hybrid_problem(models::Vector{<:AbstractSubModel};
                               tspan = (0.0, 100.0),
                               interval = 1.0,
                               drain_interval = nothing,
                               rounding = :fractional_carry,
                               radius_nm = nothing,
                               initial_surface_area_nm2 = nothing,
                               footprint_nm2 = nothing,
                               ode_solver = Rodas5P(),
                               abstol = 1e-10, reltol = 1e-8,
                               complete = false)
    interval > 0 || throw(ArgumentError(
        "The handshake interval must be positive, got $interval"))
    drain = drain_interval === nothing ? Float64(interval) : Float64(drain_interval)
    drain > 0 || throw(ArgumentError(
        "The drain interval must be positive, got $drain"))
    steps_per_drain = _handshake_steps(drain, interval, "The drain interval")
    _validate_shared_params(models)
    # The contract is validated over the whole composition, not per block: a
    # boundary crossing is by definition not visible from one side.
    # `complete = true` makes closure a build failure (spec §11 task 13.1).
    resolve_coupling(models; complete)

    ode_models = AbstractSubModel[m for m in models if formalism(m) === :ode]
    jump_models = AbstractSubModel[m for m in models if formalism(m) === :jump]
    isempty(ode_models) && error(
        "A hybrid composition needs at least one :ode sub-model; this one has none")
    isempty(jump_models) && error(
        "A hybrid composition needs at least one :jump sub-model; this one has none")

    # `_check_state_ownership` already spans both blocks — it iterates every
    # model in the composition regardless of formalism — but it skips any name
    # the registry does not know. So a *non-registry* name owned on both sides
    # passes it, and the transcripts phase 10 owns are non-registry by task
    # 10.2. A name owned in both blocks is two different states wearing one
    # name, and every cross-block reference to it — a catalytic count, a debited
    # pool — would silently resolve to whichever block happened to be asked.
    # That is the aliasing bug phase 2 fixed inside a block, arriving between
    # them.
    ode_owned = Dict{Symbol, Symbol}()
    for m in ode_models, s in states(m)
        ode_owned[s] = module_id(m)
    end
    jump_owned = Dict{Symbol, Symbol}()
    for m in jump_models, s in states(m)
        jump_owned[s] = module_id(m)
        haskey(ode_owned, s) && error(
            "State :$s is owned in both blocks of this hybrid composition — by " *
            "$(ode_owned[s]) on the ODE side and $(module_id(m)) on the jump " *
            "side. The blocks hold separate state vectors, so one name for two " *
            "states makes every crossing that mentions :$s ambiguous. Rename " *
            "one, or compose only the module that should own it")
    end

    # `inputs()` and `written_states()` are wired inside a block, by that block's
    # own builder, from that block's own state vector. Naming a state the other
    # block owns therefore cannot work — and left to the block builders it fails
    # as "not owned by any sub-model", which is true of that block and useless as
    # a diagnosis. Say what is actually wrong, and what the boundary offers
    # instead.
    for (block, foreign, other) in ((ode_models, jump_owned, "jump"),
                                    (jump_models, ode_owned, "ODE"))
        for m in block
            for s in inputs(m)
                haskey(foreign, s) && error(
                    "Module $(module_id(m)) lists :$s in inputs(), but :$s is " *
                    "owned by $(foreign[s]) in the $other block. inputs() is " *
                    "resolved within a block, so it cannot reach across the " *
                    "boundary. State crosses it through a declared edge that " *
                    "the handshake executes: a CatalyticEdge to read a count " *
                    "into a rate-law parameter, or a DeferredCounterEdge to " *
                    "debit a pool")
            end
            for s in written_states(m)
                haskey(foreign, s) && error(
                    "Module $(module_id(m)) lists :$s in written_states(), but " *
                    ":$s is owned by $(foreign[s]) in the $other block. A jump " *
                    "module's affect writes its own block's vector and cannot " *
                    "reach the other; debit an ODE pool through a " *
                    "DeferredCounterEdge, which the hook applies between steps")
            end
        end
    end

    catalytic, geometry, debits, counters = _lower_exchanges(
        models, ode_models, jump_models, _build_contexts(ode_models))
    rebuilds = _lower_rebuilds(ode_models, jump_models, _build_contexts(jump_models),
                               Float64(interval))
    growth, dilute = _lower_growth(models, ode_models, jump_models)

    # With a growing cell the *area* is the primitive and the radius follows
    # from it; with a fixed one the radius is given and the area is whatever
    # sphere it is. Stating both would be stating the geometry twice, and the
    # published area is not exactly a 200 nm sphere, so the two would disagree.
    if isempty(growth)
        # A fixed cell. The two growth keywords would be accepted and never
        # read, which `build_problem`'s own keyword guard calls worse than
        # refusing them.
        for (name, value) in ((:initial_surface_area_nm2, initial_surface_area_nm2),
                              (:footprint_nm2, footprint_nm2))
            value === nothing || throw(ArgumentError(
                "$name = $value was passed, but no module in this composition " *
                "flags a membrane protein, so its cell does not grow and the " *
                "value would be accepted and never read. Flag the states whose " *
                "counts set the surface area, or pass radius_nm for a fixed cell"))
        end
        radius0 = radius_nm === nothing ? COREA_INITIAL_RADIUS_NM : Float64(radius_nm)
        area0 = 4 * π * radius0^2
    else
        radius_nm === nothing || throw(ArgumentError(
            "This composition flags membrane proteins, so its cell grows and its " *
            "geometry comes from initial_surface_area_nm2 — the published " *
            "502,831 nm², which is 176 nm² larger than a 200 nm sphere. Passing " *
            "radius_nm = $radius_nm alongside it would state the geometry twice, " *
            "and the two disagree in the fourth significant figure. Pass one"))
        area0 = initial_surface_area_nm2 === nothing ?
                COREA_INITIAL_SURFACE_AREA_NM2 : Float64(initial_surface_area_nm2)
        area0 > 0 || throw(ArgumentError(
            "The initial surface area must be positive, got $area0"))
        radius0 = radius_from_area_nm(area0)
    end
    footprint = footprint_nm2 === nothing ? MEMBRANE_PROTEIN_FOOTPRINT_NM2 :
                Float64(footprint_nm2)
    footprint > 0 || throw(ArgumentError(
        "The membrane-protein footprint must be positive, got $footprint. At " *
        "zero the chain would be declared, labelled and frozen"))
    volume0 = cell_volume_litres(radius0)
    factor = particles_per_mM(volume0)

    # The contract was resolved above, over the whole composition. The block
    # builders must not resolve it again on their own module subset: from one
    # side a boundary crossing looks like an edge naming an absent peer.
    ode_prob = _build_ode_problem(ode_models; tspan = tspan, validate = false)
    events = JumpEventLog()
    jump_prob = _build_jump_problem(jump_models; tspan = tspan, validate = false, events)

    ode_integ = init(ode_prob, ode_solver; abstol = abstol, reltol = reltol,
                     save_everystep = false)
    jump_integ = init(jump_prob, SSAStepper())

    d = HandshakeDriver(ode_integ, jump_integ, Float64(interval), drain,
                        steps_per_drain, factor,
                        RoundingState(rounding; nspecies = length(ode_prob.u0)),
                        catalytic, geometry, debits, counters,
                        _lower_contributions(ode_models, jump_models), rebuilds,
                        growth, dilute,
                        0.0, footprint,
                        corea_volume_cap_litres(volume0),
                        area0, radius0, volume0, area0, volume0,
                        Float64(tspan[2]), 0, 0, 0, events)

    # The baseline is derived, never typed: it is whatever makes this
    # composition's own initial counts come to the declared initial area. For
    # Core A′ that is 502,831 − 831 × 28.0 = 479,563 nm², and it is frozen — the
    # lipid leaflet and the 92 membrane-protein loci outside the reduction do
    # not grow, which is the exogenous-membrane-growth reduction of spec §3 and
    # why growth reaches ~1.07× rather than the published 2×.
    #
    # It reads the counts back through `_membrane_count`, so build time and every
    # handshake agree on what a count is by construction rather than by two
    # implementations staying in step.
    if !isempty(growth)
        n0 = sum(_membrane_count(d, g) for g in growth)
        base = membrane_area_baseline_nm2(area0, n0, d.footprint_nm2)
        base >= 0 || throw(ArgumentError(
            "This composition's $(round(n0; digits = 1)) initial membrane " *
            "protein(s) at $(d.footprint_nm2) nm² come to more than the " *
            "$area0 nm² initial surface area, so the frozen baseline would be " *
            "$(round(base; digits = 1)) nm². Area would then be a steeply " *
            "super-linear function of count rather than the published law's " *
            "affine one, and a count falling below its initial value would take " *
            "the radius negative under the square root. Raise " *
            "initial_surface_area_nm2, or flag fewer states"))
        d.area_baseline_nm2 = base
    end

    # Every declared edge must have a record behind it (spec §11 task 13.2). The
    # refusals above catch the shapes known to be inert; this catches the rest,
    # including any shape nobody has thought of yet, by asking the question the
    # other way round.
    assert_edges_executed(models, d)
    return d
end

# The in-block flows the builders wire. The ODE builder wires every
# `contributed_states` entry into its owner's derivative, and throws if the
# owner is absent; the jump builder makes every `written_states` entry writable
# through the `PeerView`. So these lists are what runs, read from the same
# declarations the builders consume.
function _lower_contributions(ode_models, jump_models)
    recs = ContributionRecord[]
    for m in ode_models, s in contributed_states(m)
        push!(recs, ContributionRecord(s, module_id(m), :contribution))
    end
    for m in jump_models, s in written_states(m)
        push!(recs, ContributionRecord(s, module_id(m), :peer_write))
    end
    return recs
end

"""
    unexecuted_edges(models, driver) -> Vector{NamedTuple}

Every declared edge of the composition that no record on the driver executes,
each as `(edge, reason)` with `edge` the [`ResolvedEdge`](@ref) (spec §11 task
13.2). Empty for a composition whose declarations all run. `driver` is a
[`HandshakeDriver`](@ref) or a [`MeanFieldRoute`](@ref), whose records share
these field names.

What counts as executed, per kind:

- **Mass and currency**, declared on a state the declarer does not own: a
  [`ContributionRecord`](@ref) from it on that species. Declared by the state's
  **owner**, the edge is the owner's side of a peer's flow, and the owner's own
  term in `dynamics` is what executes it. Whether the peer is in the
  composition is closure, not execution: a partial composition legitimately
  lacks it, and completeness mode reports the missing half as a dead end (task
  13.1), so it is not failed twice.
- **Deferred counter**: a [`DeferredDebit`](@ref) on its counter and pool. From
  the module that owns the counter the sign must match too, so a second
  declaration that the lowering's dedup dropped does not pass on the first's
  record.
- **Catalytic**: a [`CatalyticExchange`](@ref) filling the declarer's slot, or,
  from the jump module owning the count, one reading that count.
- **Rate constant**: from the rebuilt module, a [`RateConstantRebuild`](@ref) of
  its own reading that pool; from the pool's side, any rebuild reading it.
- **Volume**: outbound, a [`GrowthChain`](@ref) on that state; inbound, a
  [`GeometryExchange`](@ref) filling the declarer's slot.
- **Clamped** is executed when it is *held*: no module integrates the species
  and no record writes it, and its held value is read — by a rebuild, which
  takes it through the chemostat path, or by the declarer as a fixed parameter
  whose source identifies the species and whose value equals the clamp's.
  Anything else is a clamp declared beside a value that travels some other way,
  which is the declare-only state spec §2 G2 records.
"""
function unexecuted_edges(models::Vector{<:AbstractSubModel}, d)
    graph = resolve_coupling(models)
    owner = Dict{Symbol, Symbol}(s => module_id(m) for m in models for s in states(m))
    by_id = Dict{Symbol, AbstractSubModel}(module_id(m) => m for m in models)

    bad = NamedTuple{(:edge, :reason), Tuple{ResolvedEdge, String}}[]
    for r in graph.edges
        e, s, id = r.edge, r.species, r.declared_by
        reason = if r.kind in (:mass, :currency)
            if get(owner, s, nothing) === id
                nothing   # the owner's own term executes it; see the docstring
            else
                any(c -> c.species === s && c.declared_by === id, d.contributions) ?
                    nothing : "no contribution or peer write from $id into :$s"
            end
        elseif r.kind === :deferred_counter
            accruing = get(owner, e.counter, nothing) === id
            any(b -> b.counter === e.counter && b.species === s &&
                     (!accruing || b.sign == mass_contribution(e)), d.debits) ? nothing :
                "no debit or credit of :$s from counter :$(e.counter)"
        elseif r.kind === :catalytic
            any(c -> (c.declared_by === id && c.param_slot === e.param_slot) ||
                     (get(owner, s, nothing) === id && c.species === s),
                d.catalytic) ? nothing : "no catalytic exchange for :$s"
        elseif r.kind === :rate_constant
            any(rb -> s in rb.species &&
                      (formalism(by_id[id]) === :ode || rb.declared_by === id),
                d.rebuilds) ? nothing : "no rebuild reads :$s"
        elseif r.kind === :volume
            is_consumer(e) ?
                (any(g -> g.declared_by === id && g.param_slot === e.param_slot,
                     d.geometry) ? nothing : "no geometry exchange fills :$(e.param_slot)") :
                (any(g -> g.species === s, d.growth) ? nothing :
                     "no growth chain reads :$s")
        elseif r.kind === :clamped
            _clamp_held(e, id, owner, by_id, d)
        else
            "no execution rule for a :$(r.kind) edge"
        end
        reason === nothing || push!(bad, (edge = r, reason = reason))
    end
    return bad
end

function _clamp_held(e::ClampedEdge, id, owner, by_id, d)
    s = e.species
    haskey(owner, s) && return "held, but :$s is integrated by $(owner[s])"
    any(c -> c.species === s, d.contributions) && return "held, but a record writes :$s"
    any(rb -> s in rb.species, d.rebuilds) && return nothing
    held = e.held_value === nothing ? held_value(s) : e.held_value
    read = held !== nothing && any(parameters(by_id[id])) do p
        p.fixed && p.value == held && p.provenance !== nothing &&
            p.provenance.identifier == String(s)
    end
    return read ? nothing :
        "held at $held, but neither a rebuild nor a fixed parameter of $id reads it"
end

"""
    assert_edges_executed(models, driver)

Throw if any declared edge of the composition is not executed by the driver,
naming each one (spec §11 task 13.2). The hybrid build calls this last, so a
declared-but-inert edge fails the build rather than passing silently.
"""
function assert_edges_executed(models::Vector{<:AbstractSubModel}, d)
    bad = unexecuted_edges(models, d)
    isempty(bad) && return nothing
    lines = ["$(length(bad)) declared edge(s) that nothing in this composition executes:"]
    for (r, why) in bad
        push!(lines, "  $(r.kind) on :$(r.species) ($(r.edge.direction)) declared by " *
                     "$(r.declared_by): $why")
    end
    push!(lines, "An edge that resolves and never runs is the failure the " *
                 "contract exists to prevent; wire it, or drop the declaration")
    throw(ArgumentError(join(lines, "\n")))
end

# ---------------------------------------------------------------------------
# The exchange itself (spec §11 tasks 3.4, 3.5, 3.6)
# ---------------------------------------------------------------------------

# The ODE block is built out-of-place over an `SVector` (the state-container
# decision of task 1.6), so a debit reassigns the state rather than mutating
# it, and the integrator is told its state moved under it.
function _set_ode_state!(integ, i::Int, v)
    u = integ.u
    if u isa SVector
        integ.u = setindex(u, v, i)
    else
        u[i] = v
    end
    derivative_discontinuity!(integ, true)
    return nothing
end

# Recompute the cell from its membrane proteins, and dilute the ODE block if it
# grew (spec §11 phase 5 tasks 5.3 and 5.4).
#
# The published model calls `calcCellVolume(pmap)` at every hook and derives
# every concentration from the particle map, so growth dilutes the ODE block for
# free. Ours holds the ODE state in mM between hooks, so the dilution has to be
# applied: the count is the conserved quantity, and each state is rewritten as
# the count it held divided by the new factor. That order is what makes "no
# change in any count" true rather than approximately intended — going through
# the volume ratio instead would conserve the ratio and let the counts drift.
#
# Exactness is one ulp, not bitwise: `(u * f_old) / f_new * f_new` need not
# return `u * f_old` in binary floating point. The tests assert the counts to
# that, and say so.
#
# The cap is applied to the volume, as `in_out.py:107` applies it, and the
# radius is left uncapped exactly as upstream leaves it. Core A′ reaches ~1.07×,
# so the cap is never approached outside a test that drives it there.
function _update_volume!(d::HandshakeDriver)
    isempty(d.growth) && return nothing
    n = 0.0
    for g in d.growth
        n += _membrane_count(d, g)
    end
    area = surface_area_nm2(d.area_baseline_nm2, n, d.footprint_nm2)
    radius = radius_from_area_nm(area)
    volume = min(cell_volume_litres(radius), d.volume_cap_litres)
    d.area_nm2 = area
    d.radius_nm = radius
    d.volume_litres = volume

    factor = particles_per_mM(volume)
    if factor != d.factor
        old = d.factor
        for i in d.dilute_idxs
            _set_ode_state!(d.ode, i, (d.ode.u[i] * old) / factor)
        end
        d.factor = factor
    end
    return nothing
end

# max(0, x), smoothed. Used only under `clip = :smoothed`, which is a labelled
# departure from the published model; `smoothing` is its width and the edge
# refuses to be constructed without one.
function _soft_excess(x, width)
    z = x / width
    # `exp(z)` overflows for large z. At the cut the two branches differ by
    # `width * log1p(exp(-30))`, about fourteen ulps of the result — negligible
    # against a quantity that is about to be rounded to whole particles, but not
    # exact, so it is stated rather than claimed away.
    return z > 30 ? x : width * log1p(exp(z))
end

"""
    handshake_step!(driver) -> driver

One exchange, in the published model's order: the cell is remeasured from its
membrane proteins, counts become rate-law parameters, the metabolic block
integrates one interval, the accrued costs are debited against the pools, and
then the stochastic block advances one interval.

The debit runs *after* the ODE step and before the jump step, which is what
makes it deferred: the cost accrued during one stochastic interval is paid at
the next hook, exactly as `hookSimulation` does it.
"""
function handshake_step!(d::HandshakeDriver)
    rebuilt, drained, clipped = _exchange!(d)

    # 4. Advance the stochastic block one interval.
    #
    # The hook cleared the counters, and `Direct` caches propensities and their
    # total between events. Nothing in the phase-3 toy's rate laws reads a
    # counter, so the cache would happen to stay correct — but that is a
    # property of the toy, not of the mechanism, and a module whose propensity
    # reads a state the hook touches would be silently wrong. A rebuild is not
    # a matter of luck at all: it rewrites the parameters every propensity is
    # computed from. Rebuild the aggregation whenever either happened.
    if rebuilt || (drained && !isempty(d.debits))
        reset_aggregated_jumps!(d.jump)
    end
    step!(d.jump, d.interval, true)
    _close_handshake!(d, drained, clipped)
    return d
end

function _close_handshake!(d::HandshakeDriver, drained::Bool, clipped::Bool)
    d.n_handshakes += 1
    drained && (d.n_drains += 1)
    clipped && (d.n_clipped += 1)
    return nothing
end

# Steps 0 to 3b of a handshake: everything but the stochastic block's advance,
# which a replay supplies from a recorded path instead of the SSA. Returns
# whether a rebuild ran, whether a drain ran, and whether any drain clipped.
function _exchange!(d::HandshakeDriver)
    step = d.n_handshakes + 1

    # 0. Growth. It runs first so that every conversion in this exchange — the
    # catalytic write below, the debit's mM-to-particles, the write-back — uses
    # one volume, the one the cell has at this hook. A composition flagging no
    # membrane protein returns immediately and its factor never moves.
    _update_volume!(d)

    # 0b. The volume channel's inbound half: the cell's geometry re-enters an
    # ODE rate law as a parameter (spec §11 task 7.2's 3P/r). After the
    # recompute, so the value is this hook's and not the last one's; before the
    # ODE step, so the first derivative of the interval already sees it.
    #
    # Deliberately *outside* `_update_volume!`, which returns early when nothing
    # flags a membrane protein. A cell that does not grow still has a real
    # radius, and writing that constant is what makes a fixed-cell composition
    # run the same rate law as a growing one — without it the slot would silently
    # keep whatever the module declared, which for a geometry slot is a
    # placeholder rather than a nominal.
    for g in d.geometry
        d.ode.p[g.param_idx] = _geometry_value(d, g.quantity)
    end

    # 1. The enzyme-concentration channel: counts fill rate-law parameter slots.
    for c in d.catalytic
        d.ode.p[c.param_idx] = counts_to_mM(d.jump.u[c.count_idx], d.factor)
    end

    # 2. Integrate the metabolic block one interval.
    target = d.ode.t + d.interval
    step!(d.ode, d.interval, true)
    _assert_ode_advanced(d, target)

    # 3. Debit the deferred counters against their pools.
    #
    # Each counter is read and cleared once, before any pool it feeds is
    # touched, so that a counter feeding several pools hands the same accrued
    # value to all of them. The published charged-tRNA transfer is exactly that
    # shape — one accrual debiting the charged pool and crediting the uncharged
    # one (spec §3) — and reading the counter inside the pool loop would give
    # the second pool a silent zero.
    #
    # `drain_interval` decides how often. At the default of one handshake this
    # is the published 1 s drain; coarser, the counters accrue across several
    # handshakes and the pool sees one aggregate debit, which is the reduction
    # spec §4 D10 measures the cost of and `driver_declarations` labels.
    clipped = false
    drained = step % d.steps_per_drain == 0
    if drained
        for g in d.counters
            accrued_now = float(d.jump.u[g.counter_idx])
            d.jump.u[g.counter_idx] = 0

            # Consumers first, and remember what they actually paid. A credit on the
            # same accrual must match the debit, not the demand: if the drawn pool
            # clips, only what left it may arrive anywhere else. Crediting the raw
            # accrual would create matter out of a shortfall — and on the charged-tRNA
            # transfer this shape exists for, it would do so every time the charged
            # pool ran dry.
            paid_total = 0.0
            consumers = false
            for k in g.debit_idxs
                b = d.debits[k]
                b.sign < 0 || continue
                consumers = true
                if b.pool_idx == 0
                    # A chemostat holds whatever is taken, so it pays in full
                    # and is not written. Nothing clips, nothing is carried.
                    b.exchanged += accrued_now
                    paid_total += accrued_now
                    continue
                end
                accrued = accrued_now + b.deficit
                pool = d.ode.u[b.pool_idx] * d.factor     # the pool, in particles

                if b.clip === :clamped_deficit_carried
                    paid = min(accrued, max(pool, 0.0))
                elseif b.clip === :unclamped
                    paid = accrued
                else                                      # :smoothed
                    paid = accrued - _soft_excess(accrued - pool, b.smoothing)
                end
                b.deficit = accrued - paid
                paid_total += paid

                # Whether this handshake clipped, judged against the cost rather
                # than against zero. Under `:smoothed` the softplus leaves a
                # strictly positive residue at every step however deep the pool, so
                # a `deficit > 0` test would report every handshake as clipping —
                # and `:smoothed` is exactly the policy adopted to escape the
                # clamped counter's gradient obstruction, so the census that scores
                # K5 would be uninformative precisely where it is needed.
                b.clipped = b.deficit > _CLIP_ATOL * max(accrued, 1.0)
                b.clipped && (clipped = true)
                _write_pool!(d, b.pool_idx, pool - paid)
            end

            # Then the producers, crediting what was taken rather than what was
            # asked for, scaled by each product's stoichiometry. With no consumer
            # on this counter there is nothing to match, and the accrual is a
            # pure production.
            credit = consumers ? paid_total : accrued_now
            for k in g.debit_idxs
                b = d.debits[k]
                b.sign > 0 || continue
                b.deficit = 0.0
                amount = b.stoich * credit
                if b.pool_idx == 0
                    b.exchanged += amount                 # a chemostat absorbs it
                else
                    _write_pool!(d, b.pool_idx, d.ode.u[b.pool_idx] * d.factor + amount)
                end
            end
        end
    end

    # 3b. The 60 s rebuild: live pools become the stochastic block's rate
    # constants, on each module's own declared schedule (spec §11 phase 4).
    #
    # It runs after the debit, so the pools it reads are the ones the hook just
    # left behind — the published order. The values go into the jump block's
    # parameter vector rather than onto the sub-model, so `remake(prob; p = θ)`
    # and `model_free_params` still see them.
    rebuilt = false
    for r in d.rebuilds
        step % r.steps == 0 || continue
        _apply_rebuild!(d, r)
        r.n_refreshes += 1
        rebuilt = true
    end
    return rebuilt, drained, clipped
end

# One rebuild: the module's rate constants from the live pools, written into the
# jump block's parameter slots. Shared by the 60 s schedule and `set_parameters!`.
function _apply_rebuild!(d::HandshakeDriver, r::RateConstantRebuild)
    vals = rate_constants(view(d.jump.p, r.p_idxs), d.ode.t, r.model,
                          _fvec(_rebuild_pools(d, r)))
    length(vals) == length(r.fill_idxs) || error(
        "rate_constants() for $(r.declared_by) returned $(length(vals)) " *
        "value$(length(vals) == 1 ? "" : "s") but rebuilt_params() names " *
        "$(length(r.fill_idxs)) parameter$(length(r.fill_idxs) == 1 ? "" : "s") " *
        "($(r.names)); return a static vector of the same length")
    for (k, v) in zip(r.fill_idxs, vals)
        d.jump.p[k] = v
    end
    return nothing
end

# The pools a rebuild reads, in edge order: a live ODE state, or a chemostat's
# held value — unless an override supplies a reference value for the pool.
function _rebuild_pools(d::HandshakeDriver, r::RateConstantRebuild)
    live(j, k) = k == 0 ? r.pool_held[j] : d.ode.u[k]
    f = r.pool_override
    f === nothing && return [live(j, k) for (j, k) in enumerate(r.pool_idxs)]
    return map(enumerate(r.pool_idxs)) do (j, k)
        v = f(r.species[j], d.ode.t)
        v === nothing ? live(j, k) : Float64(v)
    end
end

"""
    override_rebuild_pools!(d::HandshakeDriver, f) -> d

Make every rate-constant rebuild read reference pools rather than live ones:
`f(species::Symbol, t::Float64)` returns the pool's concentration in mM at a
rebuild at time `t`, or `nothing` to read it live. `f = nothing` restores the
published behaviour. Nothing is rebuilt here: the override takes effect at the
next rebuild, on the schedule or from [`set_parameters!`](@ref), so an override
that always answers `nothing` leaves a run bitwise unchanged.

A dynamical reduction of the reverse edge (pools → rate constants), not part of
the published model: [`driver_declarations`](@ref) labels it. Issue #88 task A3
uses it to measure what freezing that edge, at nominal or population-mean
pools, costs.
"""
function override_rebuild_pools!(d::HandshakeDriver, f::Union{Nothing, Function})
    for r in d.rebuilds
        r.pool_override = f
    end
    return d
end

export override_rebuild_pools!

# A shortfall this far below the cost is the smoothing's own residue rather
# than a pool that ran dry. Loose enough to stay right at a smoothing width
# comparable to the pool, tight enough that missing a real one-particle
# shortfall would need an accrual above a million particles.
const _CLIP_ATOL = 1e-6

# Back to a concentration through whole particles, under the driver's stated
# policy. This is the round trip check 0 is about: a pool is a continuous
# quantity between hooks and a particle count across them.
function _write_pool!(d::HandshakeDriver, idx::Int, particles)
    n = round_to_counts!(d.rounding, idx, particles)
    _set_ode_state!(d.ode, idx, counts_to_mM(n, d.factor))
    return nothing
end

# `step!` returns normally when the solve has failed: it breaks out of its loop
# on a non-success retcode, leaving `t` where it was. Without this the driver
# would keep looping over a frozen — or NaN — state, incrementing the handshake
# count and reporting a clean census. The clamped debit pins a pool at exactly
# zero every time it clips, which is enough to put a rate law with that pool in
# a denominator into `Unstable`, so this is a reachable state and not a
# defensive flourish.
function _assert_ode_advanced(d::HandshakeDriver, target)
    ok = d.ode.sol.retcode === ReturnCode.Default || d.ode.sol.retcode === ReturnCode.Success
    (ok && isapprox(d.ode.t, target; atol = 1e-9, rtol = 1e-12)) || throw(
        MetabolicBlockStalled(Float64(target), d.n_handshakes + 1, Float64(d.ode.t),
                              Symbol(d.ode.sol.retcode)))
    return nothing
end

"""
    MetabolicBlockStalled <: Exception

Thrown by the handshake driver when the metabolic block's solve stops short of a
handshake: the solver returned a non-success `retcode`, and the trajectory from
there would be a frozen state advanced by a counter. `target` is the time it was
to reach, `handshake` the exchange, and `t` where it stopped. `predict` keeps such
a cell as a failed run (`:not_advanced`), and matches it by this type.
"""
struct MetabolicBlockStalled <: Exception
    target::Float64
    handshake::Int
    t::Float64
    retcode::Symbol
end

Base.showerror(io::IO, e::MetabolicBlockStalled) = print(io,
    "The metabolic block failed to advance to t = $(e.target) at handshake " *
    "$(e.handshake): it stopped at t = $(e.t) with retcode $(e.retcode). The " *
    "trajectory from here would be a frozen state advanced by a counter, so the " *
    "run stops instead")

export MetabolicBlockStalled

# Free-parameter names in the order the block's parameter vector holds them,
# read off the builder's own contexts rather than re-deriving its dedup rule
# (see the note above `_ownerless_chemostat`).
function _block_param_names(models)
    ctxs = _build_contexts(collect(AbstractSubModel, models))
    names = Symbol[]
    for (m, ctx) in zip(models, ctxs), (q, k) in zip(model_free_params(parameters(m)),
                                                     ctx.param_idxs)
        k > length(names) && resize!(names, k)
        names[k] = q.name
    end
    return names
end

"""
    set_parameters!(driver, models, values) -> driver

Write `name => value` pairs into a built driver's parameter vectors, before its
first handshake. `models` is the composition the driver was built from, and it
fixes where each name lives. This is how a prior draw reaches a trajectory
(spec §11 tasks 14.8 and 14c.2).

A name must be a free parameter of the composition, and it may not be a slot the
driver itself writes ([`driver_written_params`](@ref)), since the driver would
overwrite the draw at the first handshake and the run would silently use the
nominal value.

A stochastic-block parameter can feed the 60 s rebuild: transcription's rate
constants are functions of its promoter strengths. A rebuild first fires at the
end of its first interval, so the rate constants of a module whose parameters
changed are recomputed here from the initial pools, as its constructor
computed them from the nominal values. The propensity aggregation is then
rebuilt. A value equal to the one already held is not written, so a draw at the
nominal values leaves the driver exactly as built.
"""
function set_parameters!(d::HandshakeDriver, models::AbstractVector{<:AbstractSubModel},
                         values)
    d.n_handshakes == 0 || throw(ArgumentError(
        "set_parameters! after $(d.n_handshakes) handshakes: a parameter changed " *
        "mid-trajectory is a different model from the one either value describes"))
    ode_names = _block_param_names([m for m in models if formalism(m) === :ode])
    jump_names = _block_param_names([m for m in models if formalism(m) === :jump])
    length(ode_names) == length(d.ode.p) && length(jump_names) == length(d.jump.p) ||
        throw(ArgumentError(
            "The models name $(length(ode_names)) ODE and $(length(jump_names)) jump " *
            "free parameters, but the driver holds $(length(d.ode.p)) and " *
            "$(length(d.jump.p)). Pass the composition the driver was built from"))
    written = Set(w.param_slot for w in driver_written_params(d))
    changed_jump = Int[]
    for (name, v) in values
        name in written && throw(ArgumentError(
            ":$name is a slot the driver writes at every handshake or rebuild, so " *
            "a value set here would be overwritten before it was used"))
        # A name free in both blocks would be one parameter held in two slots,
        # and writing one would run the blocks at different values. Core A′ has
        # none (spec §4 D13); refuse rather than pick a block.
        i = findfirst(==(name), ode_names)
        i !== nothing && name in jump_names && throw(ArgumentError(
            ":$name is free in both blocks, so it has two slots and one value " *
            "would leave the other block at its nominal"))
        if i !== nothing
            d.ode.p[i] = v
            continue
        end
        j = findfirst(==(name), jump_names)
        j === nothing && throw(ArgumentError(
            ":$name is not a free parameter of this composition; free it in its " *
            "module's constructor"))
        if d.jump.p[j] != v
            d.jump.p[j] = v
            push!(changed_jump, j)
        end
    end
    isempty(changed_jump) && return d
    for r in d.rebuilds
        any(in(changed_jump), r.p_idxs) && _apply_rebuild!(d, r)
    end
    reset_aggregated_jumps!(d.jump)
    return d
end

export set_parameters!

"""
    run_handshake!(driver, n_steps) -> NamedTuple

Run `n_steps` exchanges, recording the two blocks' states after each.

Returns `(; t, ode, ode_p, jump, jump_p, growth, census, rebuilds)` — the
handshake times, the ODE state in mM and the jump state in particles at each of
them, both blocks' parameter vectors at each of them, the cell's geometry at
each of them, check 7's census and [`rebuild_census`](@ref). The record is per
handshake rather than per solver step because the handshake is the only instant
at which the two blocks agree on a state.

`ode_p`, `jump_p` and `growth` are what make the channels with no state of their
own observable from the outside: a refresh count is read off `jump_p` by counting
the handshakes at which a rebuilt slot changed, the growth law is read off
`growth` rather than asserted from the counts that produced it, and the catalytic
and inbound-volume writes are read off `ode_p` — without which nothing shows that
a write landed in the slot it was declared for.
"""
function run_handshake!(d::HandshakeDriver, n_steps::Integer)
    (d.n_handshakes + n_steps) % d.steps_per_drain == 0 || error(
        "$n_steps handshakes from handshake $(d.n_handshakes) would end at " *
        "handshake $(d.n_handshakes + n_steps), which is not a multiple of the " *
        "$(d.steps_per_drain)-handshake drain interval. The run would stop with up " *
        "to $(d.steps_per_drain - 1) exchanges of accrued cost still in the " *
        "counters and never debited, so the recorded pools would be high by an " *
        "amount nothing in the census names. Run a whole number of drain " *
        "intervals, or step with handshake_step! if a mid-period state is what " *
        "you want")
    finish = d.ode.t + n_steps * d.interval
    finish <= d.t_end + 1e-9 || error(
        "$n_steps handshakes of $(d.interval) s from t = $(d.ode.t) would reach " *
        "t = $finish, past the tspan both blocks were built with, which ends at " *
        "$(d.t_end). Build the driver with a tspan that covers the run")
    t = Vector{Float64}(undef, n_steps)
    ode = Vector{Vector{Float64}}(undef, n_steps)
    ode_p = Vector{Vector{Float64}}(undef, n_steps)
    jump = Vector{Vector{Int}}(undef, n_steps)
    jump_p = Vector{Vector{Float64}}(undef, n_steps)
    growth = Vector{@NamedTuple{area_nm2::Float64, radius_nm::Float64,
                                volume_litres::Float64, factor::Float64,
                                fractional::Float64, capped::Bool}}(undef, n_steps)
    for i in 1:n_steps
        handshake_step!(d)
        t[i] = d.ode.t
        ode[i] = collect(Float64, d.ode.u)
        ode_p[i] = collect(Float64, d.ode.p)
        jump[i] = collect(Int, d.jump.u)
        jump_p[i] = collect(Float64, d.jump.p)
        growth[i] = (area_nm2 = d.area_nm2, radius_nm = d.radius_nm,
                     volume_litres = d.volume_litres, factor = d.factor,
                     fractional = d.volume_litres / d.initial_volume_litres,
                     capped = d.volume_litres >= d.volume_cap_litres)
    end
    return (t = t, ode = ode, ode_p = ode_p, jump = jump, jump_p = jump_p,
            growth = growth, census = clipping_census(d),
            rebuilds = rebuild_census(d))
end

# ---------------------------------------------------------------------------
# The channel's gain (spec §11 task 4.5)
# ---------------------------------------------------------------------------

"""
    rate_constant_elasticity(driver; rel = 1e-4) -> Vector{NamedTuple}

The gain of the rate-constant channel: the elasticity

```
ε = d ln k / d ln pool
```

of every rebuilt rate constant with respect to every pool its module reads, at
the driver's **current** pool concentrations, by a central difference in log
space.

One row per (module, parameter, pool) triple, carrying the pool concentration
it was measured at. This is the diagnostic behind §6 F1's reverse-channel rows:
`dev/notes/reduced-syn3a-scoping.md` measures the real transcription channel at
0.044–0.051, and phase 10 compares against that.

An elasticity is a local derivative, so it is a function of the pools and not a
constant of the model. Spec §10 R8 requires the channel gains to be reported as
functions of the quantities we assert rather than as point values, which is why
the pool concentration travels with the number.
"""
function rate_constant_elasticity(d::HandshakeDriver; rel = 1e-4)
    rows = NamedTuple[]
    for r in d.rebuilds
        pools = _rebuild_pools(d, r)
        p_local = collect(Float64, view(d.jump.p, r.p_idxs))
        k_at(v) = rate_constants(p_local, d.ode.t, r.model, _fvec(v))
        base = collect(Float64, k_at(pools))
        for (j, species) in enumerate(r.species)
            x = pools[j]
            x > 0 || throw(ArgumentError(
                "The elasticity of $(r.declared_by)'s rate constants to :$species " *
                "is a log derivative, and :$species is at $x mM. Measure it at a " *
                "positive pool concentration"))
            up, down = copy(pools), copy(pools)
            up[j] = x * (1 + rel)
            down[j] = x * (1 - rel)
            ku, kd = k_at(up), k_at(down)
            for (i, name) in enumerate(r.names)
                base[i] > 0 || throw(ArgumentError(
                    "The elasticity of :$name is a log derivative and :$name " *
                    "rebuilds to $(base[i]) at the current pools. Measure it " *
                    "where the rate constant is positive"))
                eps = (log(ku[i]) - log(kd[i])) / (log(up[j]) - log(down[j]))
                push!(rows, (module_id = r.declared_by, param = name,
                             pool = species, concentration = x,
                             rate_constant = base[i], elasticity = eps))
            end
        end
    end
    return rows
end

# ---------------------------------------------------------------------------
# Driver-level departures from the published model (spec §6 T2)
# ---------------------------------------------------------------------------

"""
    driver_declarations(driver) -> Vector{ReductionLabel}

Departures from the published model carried by the **driver's policy** rather
than by any module's declarations.

[`reduction_declarations`](@ref) enumerates what the sub-models declare, and
cannot see this: the drain granularity and the count-to-concentration rounding
policy are fields on the driver. Both are rows in spec §6 T2, and both are
departures a result could depend on unremarked — which is the failure the
labelling exists to prevent. Call it beside `reduction_declarations`, not
instead of it.
"""
function driver_declarations(d::HandshakeDriver)
    labels = ReductionLabel[]
    # The drain granularity and the rounding reach every report, departing or
    # not (spec §11 task 13.6): a report silent on them cannot be told apart
    # from one whose driver was never asked.
    d.drain_interval > d.interval || push!(labels, ReductionLabel(
        :driver_policy, :drain_interval,
        "the deferred counters are debited at every $(d.interval) s handshake, " *
        "the published model's granularity. A coarser drain would be a labelled " *
        "reduction, and on the assembled Core A′ none is affordable: task 13.4 " *
        "measured the final paired difference at up to 53% for a 5 s drain and " *
        "288% for 60 s, against spec §4 D10's one percent (job 17298253)"))
    for r in d.rebuilds
        r.pool_override === nothing || push!(labels, ReductionLabel(
            :rebuild_pool_override, r.declared_by,
            "$(r.declared_by)'s rate constants are rebuilt from reference pools " *
            "supplied by `override_rebuild_pools!`, not the live ones, so the reverse " *
            "edge (pools → rate constants) is cut where the override answers. **Ours**: " *
            "a dynamical reduction whose cost is to be measured (issue #88 task A3)"))
    end
    d.rounding.policy === :fractional_carry && push!(labels, ReductionLabel(
        :driver_policy, :fractional_carry,
        "counts are written back under fractional carry, this project's policy " *
        "(spec §3 check 0) and the only one whose round trip is exact"))
    if d.drain_interval > d.interval
        push!(labels, ReductionLabel(
            :coarse_drain, :drain_interval,
            "the deferred counters are debited every $(d.drain_interval) s rather " *
            "than at every $(d.interval) s handshake, so the pools see one " *
            "aggregate drain where the published model applies " *
            "$(d.steps_per_drain) — a labelled reduction whose cost spec §4 D10 " *
            "requires to be measured, not assumed"))
    end
    if d.rounding.policy !== :fractional_carry
        push!(labels, ReductionLabel(
            :rounding_policy, d.rounding.policy,
            "counts are written back under the :$(d.rounding.policy) rounding " *
            "policy rather than fractional carry, which is the only policy whose " *
            "round trip is exact (spec §3, check 0)" *
            (d.rounding.policy === :deterministic ?
             " — and deterministic rounding is rejected by the spec, its residual " *
             "accumulating linearly in the handshake count" :
             d.rounding.policy === :continuous ?
             " — pools are written back as continuous quantities, not particle " *
             "counts, so the ODE block is differentiable through the handshake; " *
             "ours, for the model a gradient sampler differentiates, while " *
             "synthetic data comes from fractional carry (spec §11 task 14c.7). " *
             "Measured cost on Core A′ against fractional carry (spec §11 task " *
             "14c.5, jobs 17671709 and 17695360): measured on the sampler model " *
             "and attributed to continuous pools by a 2×2 on four seeds. While " *
             "the stochastic paths still match, GTP runs high during runs of " *
             "clipped GTP drains, by more than 1% of max(pool, 500 particles) in " *
             "51 of 5,000 cells and by 21.3 particles in the worst of four " *
             "examined; the end-of-cycle ensemble does not shift beyond what " *
             "200 cells resolve" : "")))
    end
    if !isempty(d.growth)
        push!(labels, ReductionLabel(
            :calibrated_constant, :membrane_footprint_nm2,
            "surface area accumulates at $(d.footprint_nm2) nm² per membrane " *
            "protein, which is the published model's *calibrated* constant — " *
            "chosen to reproduce 54% membrane coverage for its ~9,600 membrane " *
            "proteins — and not a measurement of a protein. `getProtSA`'s own " *
            "docstring says 35 nm² while its code uses 28.0; the code is what " *
            "runs, so the code is what is ported, and the contradiction is " *
            "recorded rather than resolved"))
        push!(labels, ReductionLabel(
            :exogenous_growth, :membrane_area_baseline,
            "$(round(d.area_baseline_nm2; digits = 1)) nm² of the initial " *
            "$(round(d.initial_area_nm2; digits = 1)) nm² surface area is held " *
            "frozen: " *
            "the lipid leaflet and every membrane-protein locus outside this " *
            "reduction are exogenous, so only the flagged proteins grow the " *
            "cell. **Ours, not the published model's**, which grows both terms " *
            "— and it is why growth reaches ~1.07× rather than approaching the " *
            "2× cap the published model stops at"))
    end
    if !isempty(d.geometry)
        push!(labels, ReductionLabel(
            :capped_rate_law_geometry, :inbound_volume_channel,
            "above the growth cap, the radius and area a rate law receives " *
            "through an inbound VolumeEdge are reconstructed from the *capped* " *
            "volume, so the three quantities still describe one sphere. Below " *
            "the cap nothing is reconstructed and the delivered geometry is the " *
            "reported one exactly; the delivered *volume* is the reported one " *
            "everywhere, since above the cap it is the cap. **Ours**: the published " *
            "model caps the volume and reports an uncapped radius, which is " *
            "harmless while the radius is only reported and wrong once it drives " *
            "a rate law, because `3P/r` is the surface-to-volume ratio of a " *
            "sphere and the cap is exactly what breaks that identity"))
    end
    return labels
end

"""
    reduction_declarations(models, driver) -> Vector{ReductionLabel}
    reduction_report(models, driver) -> String

The composition's declared departures together with the driver's own policy.

[`reduction_declarations`](@ref) enumerates what the sub-models declare and
structurally cannot see a field on the driver; [`driver_declarations`](@ref)
covers the rest. Spec §6 F11's enumeration panel and §6 T2 are generated from
these two-argument forms, because a result produced under a coarse drain or a
non-carry rounding policy that carried only the one-argument enumeration would
be exactly the unlabelled departure §6 T2 exists to prevent.
"""
function reduction_declarations(models::Vector{<:AbstractSubModel}, d::HandshakeDriver)
    # An asserted prior on a slot the driver overwrites at every handshake is
    # never what the rate law runs on, so it is reported apart from the priors
    # an inference might free (spec §11 task 13.6).
    written = Set(w.param_slot for w in driver_written_params(d))
    labels = map(reduction_declarations(models)) do l
        l.category === :asserted_prior && l.subject in written || return l
        ReductionLabel(:discarded_prior, l.subject,
                       "prior on :$(l.subject) is asserted by this project and " *
                       "discarded: the driver overwrites the slot at every " *
                       "handshake, so a posterior for it is its prior")
    end
    return vcat(labels, driver_declarations(d))
end

reduction_report(models::Vector{<:AbstractSubModel}, d::HandshakeDriver) =
    _reduction_report(reduction_declarations(models, d); driver_seen = true)

# ---------------------------------------------------------------------------
# What growth may be reported as (spec §11 task 5.6)
# ---------------------------------------------------------------------------

"""
The verdicts a [`ReportingConstraint`](@ref) can carry. `:refused` means the
quantity is not computable from this model at all and asking for it throws.
"""
const REPORTING_VERDICTS = (:refused,)

"""
    ReportingConstraint

A quantity this model may not be used to report, why, and what to report
instead.

Spec §7 makes "no comparison to syn3A's 105-minute doubling time" a non-goal
and requires that **the code refuse the comparison rather than the prose**. A
docstring saying so is not retrievable from a composed model; this is. Phase 14
task 14.9 reports the nominal trajectory's growth against it.
"""
struct ReportingConstraint
    quantity::Symbol
    verdict::Symbol
    reason::String
    instead::Vector{Symbol}

    function ReportingConstraint(quantity, verdict, reason, instead)
        _check_vocab(:ReportingConstraint, :verdict, verdict, REPORTING_VERDICTS)
        return new(quantity, verdict, reason, collect(Symbol, instead))
    end
end

"""
    reporting_constraints(driver) -> Vector{ReportingConstraint}

What this composed model's growth may and may not be reported as.

One entry today: the doubling time. The reduced model removes roughly 92% of the cell, so
it is not built to reproduce the 105-minute figure and any comparison to it
would be meaningless — a consequence of the reduction rather than a defect in
it. Growth is reported as fractional growth or time-to-threshold, both of which
[`growth_report`](@ref) returns.

The constraint does not depend on whether this particular composition grows: it
is a statement about the reduction, and a composition with a frozen cell is no
more entitled to a doubling time than one with a live one.
"""
reporting_constraints(::HandshakeDriver) = [
    ReportingConstraint(
        :doubling_time, :refused,
        "Core A′ removes roughly 92% of the cell, so it is not built to " *
        "reproduce syn3A's 105-minute doubling time and no result here is to " *
        "be compared to it. Non-ptsG membrane growth is exogenous besides, so " *
        "the growth law here is driven by one protein rather than by a cell " *
        "(spec §1, §7)",
        [:fractional_growth, :time_to_threshold])]

"""
    growth_report(driver) -> NamedTuple

The growth this driver may be reported as: `fractional`, the volume against its
initial value, with the geometry it came from and whether the 2× cap has been
reached.

There is deliberately no doubling time and no growth rate here; see
[`reporting_constraints`](@ref) and [`doubling_time`](@ref).
"""
growth_report(d::HandshakeDriver) =
    (t = d.ode.t,
     fractional = d.volume_litres / d.initial_volume_litres,
     volume_litres = d.volume_litres,
     initial_volume_litres = d.initial_volume_litres,
     radius_nm = d.radius_nm,
     area_nm2 = d.area_nm2,
     capped = d.volume_litres >= d.volume_cap_litres,
     growing = !isempty(d.growth))

"""
    time_to_threshold(record, threshold) -> Union{Float64, Nothing}

The first handshake time at which fractional volume reaches `threshold`, from a
[`run_handshake!`](@ref) record, or `nothing` if it never does.

The second of the two admissible growth reportings. It is read off the recorded
trajectory rather than extrapolated from a rate, because a rate is one algebraic
step from the doubling time [`doubling_time`](@ref) refuses.

**A threshold at or above 2.0 is refused**, for the same reason and by the same
argument. Growth stops at exactly twice the initial volume, so `fractional`
saturates there: a query at 2.0 would return the handshake at which growth
*stopped* rather than the one at which the cell doubled, and would be a doubling
time wearing another name. The record carries `capped` so a caller can see which
handshakes are at the stop.
"""
function time_to_threshold(record, threshold)
    threshold < 2.0 || error(
        "time_to_threshold refuses a threshold of $threshold. Growth stops at " *
        "exactly twice the initial volume, so fractional volume saturates at " *
        "2.0 and this query would return the handshake at which growth stopped, " *
        "not one at which the cell reached $threshold — a doubling time wearing " *
        "another name, and doubling_time refuses it for the reasons in " *
        "reporting_constraints. Ask for a threshold below 2.0")
    for (i, g) in enumerate(record.growth)
        g.fractional >= threshold && return record.t[i]
    end
    return nothing
end

"""
    doubling_time(driver)

Always throws. The one quantity this model refuses to compute.

Spec §7 rules the comparison out by construction, and §11 task 5.6 requires the
refusal to live in the code rather than in the prose, so that a later analysis
meets it at the call rather than in a paragraph it may not have read. Use
[`growth_report`](@ref)'s `fractional` or [`time_to_threshold`](@ref).
"""
function doubling_time(d::HandshakeDriver)
    c = only(filter(c -> c.quantity === :doubling_time, reporting_constraints(d)))
    error("doubling_time is refused for this model. $(c.reason). Report " *
          "$(join(("`" * string(q) * "`" for q in c.instead), " or ")) " *
          "instead — growth_report(driver) and time_to_threshold(record, x) " *
          "return them")
end

export handshake_step!, run_handshake!, rate_constant_elasticity,
       driver_declarations, REPORTING_VERDICTS, ReportingConstraint,
       reporting_constraints, growth_report, time_to_threshold, doubling_time

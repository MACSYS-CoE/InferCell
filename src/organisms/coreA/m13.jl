"""
M13, the exact-check model (KIM-241; Linear Spec D14).

M0 with what the full cell adds, small enough for M0's exact sampler: gene copy
number, DnaA binding at a 0/1 site with its threshold kept, and tRNA charging as one
second-order jump reaction. `dev/notes/2026-11-26-kim177-nonclosure/README.md` §5
gives the skeleton; the Decision log entries of 2026-11-27 and 2026-12-01 give the
threshold, the charging form, the free set and the window.

- [`DnaAOriginWalk`](@ref) makes DnaA at `k_D`, walks it onto one origin in a chain
  of binding steps (each `k_b · D · W_i`, the DnaA × 0/1-site kind), starts a fork
  at the last binding, and copies ptsG and then GAPD in two fork steps, the full
  cell's order on fork CC.
- [`CoreATranscription`](@ref) with `copy_number = true` transcribes at
  `k_g · G_g`, reading each gene's copy number from the walk's module.
- [`TrnaChargingJump`](@ref) replaces M0's lumped ODE charging, and
  [`TrnaPools`](@ref) keeps the tRNA pair in the ODE block.

Everything else is M0's: the ODE modules, decay, translation, the held enzymes, the
600 s window and the panel. Two switches turn the additions off; with both off
[`m13_models`](@ref) is [`m0_models`](@ref).
"""

"""
    M13_WALK

The walk's design (KIM-241 item 2), fitted by exact first-passage algebra in
`dev/scripts/m13_model/walk_design.jl` to an elasticity of initiation time to DnaA
of −11 with 90% of cells initiating inside 600 s, and checked by the forward
ensemble in `dev/scripts/m13_model/`. The chain length is the rule's in
`dev/scripts/m13_model/walk_design_result.md`: the smallest that needs at most
10,000 walk events per passage. Fields:

- `sites`: binding steps from the free origin to initiation (26), the last one
  irreversible;
- `D0`: initial DnaA, the full cell's initial `M_DnaA_c` (148);
- `k_D`: DnaA production, `D0 / 6300` per s, so DnaA doubles over the published
  cycle;
- `k_b`: binding, per DnaA per s (the target `:k_b`'s prior centre);
- `k_u`: the tip DnaA's unbinding, per s;
- `k_f1`, `k_f2`: the two fork steps, per s. ptsG is copied at the first and GAPD
  at the second, with the full cell's 68 : 104 split of fork CC's steps at one fork
  speed, 68 steps in 60 s.
"""
const M13_WALK = (sites = 26, D0 = 148, k_D = 148 / 6300,
                  k_b = 0.0923243, k_u = 15.8354,
                  k_f1 = 1 / 60, k_f2 = 68 / (104 * 60))

"The two genes M13 replicates, in the order fork CC copies them."
const M13_FORK_GENES = [:JCVISYN3A_0779, :JCVISYN3A_0607]

"The walk's state names: the free DnaA, the origin's occupancy chain and the forks."
const M13_DNAA = :DnaA
"""
    m13_origin_state(i) -> Symbol

The origin state with `i` DnaA bound, `oriC_000` to `oriC_998`. Zero-padded to
three digits: an initial condition is named `<state>0`, and the orchestrator matches
a state against both `<state>0` and `<state>`, so unpadded, oriC_1's initial
condition `:oriC_10` would also match the state oriC_10.
"""
m13_origin_state(i::Integer) = Symbol("oriC_", lpad(i, 3, '0'))
const M13_FORKS = (:fork_1, :fork_2)

"""
    DnaAOriginWalk(; sites, D0, k_D, k_b, k_u, k_f1, k_f2)

One origin and the fork it starts (M13, KIM-241). States, all counts:
`DnaA`; `oriC_000` … `oriC_<sites−1>` ([`m13_origin_state`](@ref), zero-padded),
a 0/1 token for how many DnaA are bound (`oriC_000` is the free origin, 1 at the
start); `fork_1`, a fork that has not yet
copied ptsG; `fork_2`, one between ptsG and GAPD; and the two genes' copy
numbers, [`gene_state`](@ref), 1 at the start.

Reactions:

| | Reaction | Propensity |
|---|---|---|
| production | ∅ → DnaA | `k_D` |
| binding, i = 0 … sites−2 | DnaA + oriC_i → oriC_(i+1) | `k_b · DnaA · oriC_i` |
| unbinding, i = 1 … sites−1 | oriC_i → oriC_(i−1) + DnaA | `k_u · oriC_i` |
| initiation | DnaA + oriC_(sites−1) → fork_1 | `k_b · DnaA · oriC_(sites−1)` |
| fork step 1 | fork_1 → fork_2 + G_0779 | `k_f1 · fork_1` |
| fork step 2 | fork_2 → G_0607 | `k_f2 · fork_2` |

Every binding consumes one DnaA and every unbinding releases one, as at the full
cell's origin; the DnaA bound when the fork starts stay bound, since nothing after
initiation reads DnaA. `k_b` is free (an M13 target, prior gSD 2 about the fitted
value); the other rates and the initial DnaA are fixed and held on the struct.
"""
struct DnaAOriginWalk <: AbstractSubModel
    sites::Int
    k_D::Float64
    k_u::Float64
    k_f1::Float64
    k_f2::Float64
    params::Vector{InferParameter}
end

function DnaAOriginWalk(; sites::Integer = M13_WALK.sites, D0::Integer = M13_WALK.D0,
                        k_D::Real = M13_WALK.k_D, k_b::Real = M13_WALK.k_b,
                        k_u::Real = M13_WALK.k_u, k_f1::Real = M13_WALK.k_f1,
                        k_f2::Real = M13_WALK.k_f2)
    1 <= sites <= 999 || throw(ArgumentError(
        "the walk needs 1 to 999 binding steps (three-digit state names), got $sites"))
    D0 >= 0 || throw(ArgumentError("D0 must be a count, got $D0"))
    for (nm, v) in ((:k_D, k_D), (:k_b, k_b), (:k_u, k_u), (:k_f1, k_f1), (:k_f2, k_f2))
        v > 0 || throw(ArgumentError("$nm must be positive, got $v"))
    end
    src(id) = ParameterSource("asserted: KIM-241 (M13 walk design)"; identifier = id,
                              informedness = :asserted)
    params = InferParameter[
        InferParameter(Float64(k_b), LogNormal(log(k_b), log(2.0)), false,
                       :k_b, :DnaAOriginWalk, :rate, src("k_b")),
    ]
    for (nm, v) in ((:k_D, k_D), (:k_u, k_u), (:k_f1, k_f1), (:k_f2, k_f2))
        push!(params, InferParameter(Float64(v), LogNormal(log(v), log(2.0)), true,
                                     Symbol("m13_", nm), :DnaAOriginWalk, :rate, src(string(nm))))
    end
    ic(s, v) = InferParameter(Float64(v), Poisson(max(v, 1)), true, Symbol(s, "0"),
                              :DnaAOriginWalk, :initial_condition)
    push!(params, ic(M13_DNAA, D0))
    for i in 0:sites-1
        push!(params, ic(m13_origin_state(i), i == 0 ? 1 : 0))
    end
    foreach(f -> push!(params, ic(f, 0)), M13_FORKS)
    foreach(g -> push!(params, ic(gene_state(g), 1)), M13_FORK_GENES)
    return DnaAOriginWalk(sites, k_D, k_u, k_f1, k_f2, params)
end

states(m::DnaAOriginWalk) = vcat([M13_DNAA], [m13_origin_state(i) for i in 0:m.sites-1],
                                 collect(M13_FORKS), gene_state.(M13_FORK_GENES))
parameters(m::DnaAOriginWalk) = m.params
formalism(::DnaAOriginWalk) = :jump
inference_mode(::DnaAOriginWalk) = :simulation

function reactions(m::DnaAOriginWalk)
    n = m.sites
    iD = 1
    iW(i) = 2 + i                       # oriC_i, i = 0 … n−1
    iF1, iF2 = n + 2, n + 3
    iG0779, iG0607 = n + 4, n + 5
    k_D, k_u, k_f1, k_f2 = m.k_D, m.k_u, m.k_f1, m.k_f2
    rxns = Reaction[]
    push!(rxns, Reaction((u, p, t, _) -> k_D, (u, _) -> (u[iD] += 1)))
    for i in 0:n-2
        a, b = iW(i), iW(i + 1)
        push!(rxns, Reaction((u, p, t, _) -> p[1] * u[iD] * u[a],
                             (u, _) -> (u[iD] -= 1; u[a] -= 1; u[b] += 1)))
    end
    for i in 1:n-1
        a, b = iW(i), iW(i - 1)
        push!(rxns, Reaction((u, p, t, _) -> k_u * u[a],
                             (u, _) -> (u[a] -= 1; u[b] += 1; u[iD] += 1)))
    end
    ilast = iW(n - 1)
    push!(rxns, Reaction((u, p, t, _) -> p[1] * u[iD] * u[ilast],
                         (u, _) -> (u[iD] -= 1; u[ilast] -= 1; u[iF1] += 1)))
    push!(rxns, Reaction((u, p, t, _) -> k_f1 * u[iF1],
                         (u, _) -> (u[iF1] -= 1; u[iF2] += 1; u[iG0779] += 1)))
    push!(rxns, Reaction((u, p, t, _) -> k_f2 * u[iF2],
                         (u, _) -> (u[iF2] -= 1; u[iG0607] += 1)))
    return rxns
end

reduction_notes(m::DnaAOriginWalk) = Any[
    :lumping => "M13's origin: the full cell's DnaA cascade at one origin (reactions " *
    "1595-1656 and 1783-1812) and the initiation are a chain of $(m.sites) binding " *
    "steps with tip unbinding, fitted to the full cell's elasticity of initiation time " *
    "to DnaA (about -11) rather than copied site by site; DnaA is made at a constant " *
    "rate, not translated. Ours (KIM-241)",
    :lumping => "M13's fork: fork CC's 68 steps to ptsG and 104 more to GAPD are two " *
    "exponential steps, at a fork speed chosen so both genes can be copied inside " *
    "600 s. Ours (KIM-241)",
]

"""
    M13_TARGETS

M13's free parameters apart from σ: M0's five ([`M0_TARGETS`](@ref)), the DnaA
binding constant `:k_b` and the charging constant `:k_chg` (Decision log
2026-12-01). With σ, drawn separately as for M0, eight.
"""
const M13_TARGETS = vcat(M0_TARGETS, [:k_b, :k_chg])

"""
    m13_models(; replication = true, charging = :jump, smoothing = nothing,
               walk = (;)) -> Vector{AbstractSubModel}

The M13 composition. `replication = true` adds [`DnaAOriginWalk`](@ref) and
transcribes at `k_g · G_g`; `charging = :jump` replaces M0's lumped ODE charging
with [`TrnaPools`](@ref) and [`TrnaChargingJump`](@ref). With `replication =
false` and `charging = :ode` it is [`m0_models`](@ref), module for module.
`walk` passes keywords to `DnaAOriginWalk`, for the design runs.
"""
function m13_models(; replication::Bool = true, charging::Symbol = :jump,
                    smoothing::Union{Nothing, Real} = nothing, walk = (;))
    charging in (:jump, :ode) || throw(ArgumentError(
        "charging must be :jump or :ode, not :$charging"))
    ms = m0_models(; smoothing)
    (replication || charging === :jump) || return ms
    drain = smoothing === nothing ? (clip = :clamped_deficit_carried, smoothing = nothing) :
                                    (clip = :smoothed, smoothing = Float64(smoothing))
    out = AbstractSubModel[]
    for m in ms
        if m isa TrnaCharging && charging === :jump
            push!(out, TrnaPools())
        elseif m isa CoreATranscription && replication
            push!(out, CoreATranscription(; genes = m.genes, copy_number = true, drain...))
        elseif m isa CoreATranslation && charging === :jump
            # Charging before translation: the hook drains counters in composition
            # order, so the tRNA charged in a second reaches the charged pool before
            # translation's debit for that second, as M0's ODE charging does by
            # integrating before the drain. The other order lags charging by one
            # handshake, and translation's debit then clamps where M0's never does.
            push!(out, TrnaChargingJump(; drain...))
            push!(out, m)
        else
            push!(out, m)
        end
    end
    replication && push!(out, DnaAOriginWalk(; walk...))
    return out
end

"""
    build_m13(; tspan = (0.0, M0_HORIZON_S), replication = true, charging = :jump,
              smoothing = nothing, walk = (;), kwargs...) -> HandshakeDriver

Build M13 in completeness mode, as [`build_m0`](@ref) builds M0.
"""
build_m13(; tspan = (0.0, M0_HORIZON_S), replication::Bool = true,
          charging::Symbol = :jump, smoothing::Union{Nothing, Real} = nothing,
          walk = (;), kwargs...) =
    build_problem(m13_models(; replication, charging, smoothing, walk);
                  tspan, complete = true, kwargs...)

"""
    m13_dataset(replicate_seed; ncells = 50, horizon = M0_HORIZON_S,
                replication = true, charging = :jump) -> NamedTuple

One M13 replicate, everything drawn from one recorded seed, in
[`m0_dataset`](@ref)'s order and with its observation model: a truth over
[`M13_TARGETS`](@ref) drawn from the prior, σ from [`SIGMA_MET_PRIOR`](@ref), the
cell seeds, the noise seed and the bulk seed. [`M0_PANEL`](@ref) is observed in
bulk at σ, and M0's two transcripts exactly. The t = 0 save is dropped.

With `replication = false` and `charging = :ode` the composition is M0's and the
truth is drawn over [`M0_TARGETS`](@ref), so the record is `m0_dataset`'s, bitwise
(KIM-241 item 1). A mixed setting is refused: its composition lacks one of
`M13_TARGETS`.
"""
function m13_dataset(replicate_seed::Integer; ncells::Integer = 50,
                     horizon::Real = M0_HORIZON_S, replication::Bool = true,
                     charging::Symbol = :jump)
    rng = Xoshiro(replicate_seed)
    models = m13_models(; replication, charging)
    m0 = !replication && charging === :ode
    m0 || (replication && charging === :jump) || throw(ArgumentError(
        "m13_dataset builds M13 (both switches on) or M0 (both off). A mixed " *
        "composition lacks one of M13_TARGETS: :k_b without the walk, or :k_chg " *
        "fixed in M0's ODE charging"))
    targets = m0 ? M0_TARGETS : M13_TARGETS
    truth = draw_truth(rng, models; names = targets, purpose = :calibration)
    σ = rand(rng, SIGMA_MET_PRIOR)
    cells = Int.(rand(rng, UInt32, ncells))
    allunique(cells) || error("replicate $replicate_seed drew a repeated cell seed")
    noise_seed = Int(rand(rng, UInt32))
    bulk_seed = Int(rand(rng, UInt32))
    noise = NoiseModel(Modality(:metabolite, :lognormal, M0_PANEL; floor = 1.0,
                                prior = SIGMA_MET_PRIOR),
                       Modality(:transcript, :poisson,
                                [transcript_state(g) for g in M0_GENES]))
    ds = generate_dataset(truth, cells; models, horizon, noise, noise_seed,
                          scales = Dict(:sigma_metabolite => σ), names = targets)
    keep = findall(>(0), ds.times)
    latent = ds.latent[:, :, keep]
    bulk = observe_bulk(latent, ds.species, M0_PANEL; sigma = σ, noise_seed = bulk_seed)
    return (; ds..., times = ds.times[keep], latent,
            transcripts = ds.transcripts[:, :, keep], observed = ds.observed[:, :, keep],
            sigma = σ, replicate_seed = Int(replicate_seed), noise = noise,
            bulk, bulk_seed, replication, charging)
end

export M13_WALK, M13_FORK_GENES, M13_DNAA, M13_FORKS, M13_TARGETS, DnaAOriginWalk,
       m13_origin_state, m13_models, build_m13, m13_dataset

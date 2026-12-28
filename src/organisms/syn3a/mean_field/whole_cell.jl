# The whole-cell mean field of the full syn3A model (KIM-233): the inference
# description M15's chains run on (Decision log 2026-11-29, Spec D11). Ported from
# KIM-195's `dev/scripts/fullcell_route_cost/model.jl` and the `simulate` of its
# `route_cost_meanfield.jl`, onto the model definition in `../model/`.
#
# One deterministic ODE on all 2,661 CME counts, solved one minute at a time:
#   - first-order reactions (LM type 1): propensity k·x;
#   - second-order reactions (type 2, 363): k·x_a·x_b, the product of means (not exact);
#   - the 175 ODE fluxes (mM/s), turned into counts/s at the minute's volume;
#   - the hook's 26 cost counters, kept as states and paid into their pools at
#     κ·c·p/(p + 1), κ = 1 s⁻¹ (Decision log 2026-11-28); the 4 NMP counters, which the
#     hook pays without a clamp, at κ·c;
#   - at each minute boundary the CME rate constants, the enzyme concentrations, the
#     volume and the surface areas are rebuilt from the mean state (`syn3a_rebuild!`)
#     and held for the minute.
# Each simplification is declared by `route_declarations`.

const SYN3A_KAPPA = 1.0                 # s⁻¹: the hook pays every 1 s
const SYN3A_DNTP_THROTTLE_K = 50.0      # counts: live dNTP saturation for DNA replication

"""The payment rate and its derivatives in the counter c and the pool p."""
@inline function _syn3a_pay_rate(c, p, clamp::Bool)
    clamp || return SYN3A_KAPPA * c, SYN3A_KAPPA * one(c), zero(c)
    d = p + 1
    return SYN3A_KAPPA * c * p / d, SYN3A_KAPPA * p / d, SYN3A_KAPPA * c / (d * d)
end

"""Live intra-minute dNTP saturation factor `∏_q x_q/(x_q + K)` for replication elongation."""
@inline function _syn3a_dntp_sat_val(x, idx::NTuple{4, Int}, K::Float64)
    T = eltype(x)
    K <= 0.0 && return one(T)
    z = zero(T)
    x1 = ifelse(x[idx[1]] > z, x[idx[1]], z)
    x2 = ifelse(x[idx[2]] > z, x[idx[2]], z)
    x3 = ifelse(x[idx[3]] > z, x[idx[3]], z)
    x4 = ifelse(x[idx[4]] > z, x[idx[4]], z)
    return (x1 / (x1 + K)) * (x2 / (x2 + K)) * (x3 / (x3 + K)) * (x4 / (x4 + K))
end

"""Live dNTP saturation factor and its partial derivatives in the four dNTP counts."""
@inline function _syn3a_dntp_sat_val_grad(x, idx::NTuple{4, Int}, K::Float64)
    T = eltype(x)
    z = zero(T)
    K <= 0.0 && return one(T), (z, z, z, z)
    u1 = x[idx[1]]; u2 = x[idx[2]]; u3 = x[idx[3]]; u4 = x[idx[4]]
    x1 = ifelse(u1 > z, u1, z); x2 = ifelse(u2 > z, u2, z)
    x3 = ifelse(u3 > z, u3, z); x4 = ifelse(u4 > z, u4, z)
    d1i = one(T) / (x1 + K); d2i = one(T) / (x2 + K)
    d3i = one(T) / (x3 + K); d4i = one(T) / (x4 + K)
    f1 = x1 * d1i; f2 = x2 * d2i; f3 = x3 * d3i; f4 = x4 * d4i
    s = f1 * f2 * f3 * f4
    g1 = ifelse(u1 > z, K * d1i * d1i * f2 * f3 * f4, z)
    g2 = ifelse(u2 > z, f1 * K * d2i * d2i * f3 * f4, z)
    g3 = ifelse(u3 > z, f1 * f2 * K * d3i * d3i * f4, z)
    g4 = ifelse(u4 > z, f1 * f2 * f3 * K * d4i * d4i, z)
    return s, (g1, g2, g3, g4)
end

@inline function _syn3a_inv_s0(mf, x)
    T = eltype(x)
    mf.dntp_throttle_K <= 0.0 && return one(T)
    s0 = _syn3a_dntp_sat_val(x, mf.dntp_idx, mf.dntp_throttle_K)
    return s0 > 1e-12 ? inv(s0) : zero(T)
end

"""
    AbstractSyn3AMeanField

Supertype for full-cell mean-field descriptions plugged into [`Syn3AMixedSetup`](@ref):
the mechanistic ODE description ([`Syn3AMeanField`](@ref)) and differentiable learned
surrogates ([`Syn3AMeanFieldSurrogate`](@ref)). Every subtype implements
`route_declarations` so any module swap is audited in the declared-reduction manifest.
"""
abstract type AbstractSyn3AMeanField end

"""
    Syn3AMeanField

The whole-cell mean field on a `Syn3AModel`: the model, the flux function, and
the analytic Jacobian's sparsity pattern with each term's slot in it. Build it with
`build_syn3a_mean_field` and solve it with `solve_syn3a_mean_field`.

`route_declarations(mf)` gives its own departures from the full model as SpeedyCell
runs it (the route comparison's README §2.1, KIM-195) as `ReductionLabel`s: the minute
cadence, the continuous payment, its clamp, the hook's rounding, and the
product-of-means closure.
"""
struct Syn3AMeanField{F} <: AbstractSyn3AMeanField
    model::Syn3AModel
    flux::F                                     # flux(V, y, p, k)
    reads::Vector{Vector{Int}}                  # flux j reads these ODE species
    proto::SparseMatrixCSC{Float64, Int}        # the Jacobian's pattern
    pos_a::Vector{Int}                          # stoichiometry entry e → slot of (row, ra)
    pos_b::Vector{Int}                          # … slot of (row, rb), or 0
    ode_pos::Vector{Tuple{Int, Int, Int, Float64}}   # (slot, flux j, ODE species read r, S coef)
    pay_pos::Vector{Vector{Tuple{Int, Int}}}    # payment q, change e → (slot of counter, slot of pool or 0)
    dntp_throttle_K::Float64                    # > 0 enables live intra-minute dNTP saturation on replication
    dntp_idx::NTuple{4, Int}                    # (M_datp_c, M_dttp_c, M_dctp_c, M_dgtp_c)
    rep_mask::BitVector                         # replication elongation reactions producing dTTP_DNArep
    dntp_pos::Vector{Vector{Tuple{Float64, NTuple{4, Int}}}} # reaction j → (coef, 4 dNTP Jacobian slots)
end

"""
    build_syn3a_mean_field(m = syn3a_model(); flux = syn3a_flux!, reads = SYN3A_FLUX_READS,
                           dntp_throttle_K = 0.0) -> Syn3AMeanField

The whole-cell mean field on `m`, with the fluxes generated from the vendored
`params/ode_reactions.csv` (`syn3a_flux!`).

When `dntp_throttle_K > 0` (e.g. `SYN3A_DNTP_THROTTLE_K = 50.0`), the 493 DNA replication
elongation reactions (producing `dTTP_DNArep`) are scaled inside each 60 s segment by
`s(x) / s(x(t0))` where `s(x) = ∏_{q ∈ dNTP} x_q / (x_q + K)`. This equals 1 at segment
start `t0` and smoothly throttles replication if any dNTP pool nears depletion inside the
minute, preventing the 60 s Nyquist sawtooth oscillation on `M_dttp_c`.
"""
function build_syn3a_mean_field(m::Syn3AModel = syn3a_model(); flux = syn3a_flux!,
                                reads = SYN3A_FLUX_READS, dntp_throttle_K::Real = 0.0)
    m.ode_ids == SYN3A_FLUX_ODE_IDS && m.enzyme_nodes == SYN3A_FLUX_ENZYME_NODES &&
        size(m.S, 2) == SYN3A_NFLUX ||
        error("the model's ODE tables are not the ones syn3a_flux! was generated from")
    K_dntp = Float64(dntp_throttle_K)
    K_dntp >= 0.0 || throw(ArgumentError("dntp_throttle_K must be non-negative, got $K_dntp"))
    n = m.n
    S = m.S
    rep_mask = falses(m.nr)
    dntp_idx = (0, 0, 0, 0)
    if K_dntp > 0.0
        i_dttp_rep = findfirst(==("dTTP_DNArep"), m.names)
        i_dttp_rep === nothing && error("dTTP_DNArep not found in Syn3AModel species")
        for j in 1:m.nr
            for e in m.ptr[j]:(m.ptr[j + 1] - 1)
                if m.row[e] == i_dttp_rep && m.coef[e] > 0
                    rep_mask[j] = true
                    break
                end
            end
        end
        dntp_names = ("M_datp_c", "M_dttp_c", "M_dctp_c", "M_dgtp_c")
        dntp_vec = [findfirst(==(nm), m.names) for nm in dntp_names]
        any(isnothing, dntp_vec) && error("dNTP species missing from Syn3AModel")
        dntp_idx = NTuple{4, Int}(dntp_vec)
    end
    # The Jacobian's pattern: CME entries, ODE entries, payment entries, optional dNTP throttle, diagonal.
    I = Int[]
    J = Int[]
    for j in 1:m.nr, e in m.ptr[j]:(m.ptr[j + 1] - 1)
        push!(I, m.row[e]); push!(J, m.ra[j])
        m.rb[j] > 0 && (push!(I, m.row[e]); push!(J, m.rb[j]))
    end
    if K_dntp > 0.0
        for j in 1:m.nr
            rep_mask[j] || continue
            for e in m.ptr[j]:(m.ptr[j + 1] - 1), q in dntp_idx
                push!(I, m.row[e]); push!(J, q)
            end
        end
    end
    for j in 1:size(S, 2), q in nzrange(S, j), r in reads[j]
        push!(I, m.ode_cme[rowvals(S)[q]]); push!(J, m.ode_cme[r])
    end
    for (c, p, ch) in m.pay, (r, _) in ch
        push!(I, r); push!(J, c)
        p > 0 && (push!(I, r); push!(J, p))
    end
    append!(I, 1:n)
    append!(J, 1:n)
    proto = sparse(I, J, zeros(length(I)), n, n)
    # Fill structural entries with 1.0 (never 0.0) so downstream sparse factorizations
    # (e.g. LinearSolve's NonstructuralZeros.Auto) cannot drop structural positions.
    fill!(nonzeros(proto), 1.0)
    slotof(i, c) = (rg = nzrange(proto, c); rg[findfirst(==(i), view(rowvals(proto), rg))])
    pos_a = zeros(Int, length(m.row))
    pos_b = zeros(Int, length(m.row))
    for j in 1:m.nr, e in m.ptr[j]:(m.ptr[j + 1] - 1)
        pos_a[e] = slotof(m.row[e], m.ra[j])
        m.rb[j] > 0 && (pos_b[e] = slotof(m.row[e], m.rb[j]))
    end
    ode_pos = Tuple{Int, Int, Int, Float64}[]
    for j in 1:size(S, 2), q in nzrange(S, j), r in reads[j]
        push!(ode_pos, (slotof(m.ode_cme[rowvals(S)[q]], m.ode_cme[r]), j, r, nonzeros(S)[q]))
    end
    pay_pos = [[(slotof(r, c), p > 0 ? slotof(r, p) : 0) for (r, _) in ch] for (c, p, ch) in m.pay]
    dntp_pos = [Vector{Tuple{Float64, NTuple{4, Int}}}() for _ in 1:m.nr]
    if K_dntp > 0.0
        for j in 1:m.nr
            rep_mask[j] || continue
            dntp_pos[j] = [(m.coef[e], ntuple(k -> slotof(m.row[e], dntp_idx[k]), 4))
                           for e in m.ptr[j]:(m.ptr[j + 1] - 1)]
        end
    end
    return Syn3AMeanField(m, flux, reads, proto, pos_a, pos_b, ode_pos, pay_pos,
                          K_dntp, dntp_idx, rep_mask, dntp_pos)
end

# ---------------------------------------------------------------------------------------
# The right-hand side and its Jacobian, for one minute

"""
    Syn3ASegRHS(mf, minute)

The mean field's right-hand side for one minute, `f(du, x, _, t)`, with the minute's
rates, enzyme levels, constants and volume held.
"""
struct Syn3ASegRHS{T, K, F}
    mf::Syn3AMeanField{F}
    mn::Syn3AMinute{T, K}
    inv_s0::T
end

function Syn3ASegRHS(mf::Syn3AMeanField{F}, mn::Syn3AMinute{T, K}) where {T, K, F}
    mf.dntp_throttle_K == 0.0 ||
        throw(ArgumentError("Syn3ASegRHS requires inv_s0 when dntp_throttle_K > 0"))
    return Syn3ASegRHS{T, K, F}(mf, mn, one(T))
end

function (f::Syn3ASegRHS)(du, x, _, t)
    mf = f.mf
    m = mf.model
    mn = f.mn
    fill!(du, zero(eltype(du)))
    has_dntp = mf.dntp_throttle_K > 0.0
    scale = has_dntp ? _syn3a_dntp_sat_val(x, mf.dntp_idx, mf.dntp_throttle_K) * f.inv_s0 : one(eltype(x))
    @inbounds for j in 1:m.nr
        a = m.rb[j] > 0 ? mn.k[j] * x[m.ra[j]] * x[m.rb[j]] : mn.k[j] * x[m.ra[j]]
        if has_dntp && mf.rep_mask[j]
            a *= scale
        end
        for e in m.ptr[j]:(m.ptr[j + 1] - 1)
            du[m.row[e]] += m.coef[e] * a
        end
    end
    @inbounds for (c, p, ch) in m.pay
        P, _, _ = _syn3a_pay_rate(x[c], p > 0 ? x[p] : zero(eltype(x)), p > 0)
        for (r, d) in ch
            du[r] += d * P
        end
    end
    y = [x[i] / mn.c for i in m.ode_cme]
    S = m.S
    Vf = similar(y, promote_type(eltype(y), eltype(mn.p), eltype(mn.kode)), size(S, 2))
    f.mf.flux(Vf, y, mn.p, mn.kode)
    @inbounds for j in 1:size(S, 2), q in nzrange(S, j)
        du[m.ode_cme[rowvals(S)[q]]] += mn.c * nonzeros(S)[q] * Vf[j]
    end
    return nothing
end

"""
    Syn3ASegJac(rhs)

The analytic Jacobian of a `Syn3ASegRHS`, written into the non-zeros of a copy
of the mean field's `proto`: exact for the CME and payment terms, and a ForwardDiff
Jacobian of the fluxes for the ODE part.
"""
struct Syn3ASegJac{T, K, F}
    f::Syn3ASegRHS{T, K, F}
end

function (jf::Syn3ASegJac)(J, x, _, t)
    mf = jf.f.mf
    m = mf.model
    mn = jf.f.mn
    nz = nonzeros(J)
    _syn3a_segjac_kinetics!(nz, mf, mn, x, jf.f.inv_s0)
    # The ODE part: d(count_i)/dt = c·Σ_j S_ij V_j(x/c), so ∂/∂x_r = Σ_j S_ij ∂V_j/∂y_r.
    y = [x[i] / mn.c for i in m.ode_cme]
    S = m.S
    fl(yy) = (V = similar(yy, promote_type(eltype(yy), eltype(mn.p), eltype(mn.kode)), size(S, 2));
              mf.flux(V, yy, mn.p, mn.kode); V)
    dV = ForwardDiff.jacobian(fl, y)
    @inbounds for (slot, j, r, s) in mf.ode_pos
        nz[slot] += s * dV[j, r]
    end
    return nothing
end

# The Jacobian's CME and payment entries, written into `nz` (zeroed first); exact. Shared
# by `Syn3ASegJac` and the coloured `Syn3ASegJacColour` (adjoint.jl, KIM-234).
function _syn3a_segjac_kinetics!(nz, mf::Syn3AMeanField, mn::Syn3AMinute, x, inv_s0 = one(eltype(x)))
    m = mf.model
    fill!(nz, zero(eltype(nz)))
    has_dntp = mf.dntp_throttle_K > 0.0
    sv, ds = has_dntp ? _syn3a_dntp_sat_val_grad(x, mf.dntp_idx, mf.dntp_throttle_K) :
                        (one(eltype(x)), (zero(eltype(x)), zero(eltype(x)), zero(eltype(x)), zero(eltype(x))))
    scale = has_dntp ? sv * inv_s0 : one(eltype(x))
    @inbounds for j in 1:m.nr
        kj = (has_dntp && mf.rep_mask[j]) ? mn.k[j] * scale : mn.k[j]
        for e in m.ptr[j]:(m.ptr[j + 1] - 1)
            c = m.coef[e] * kj
            if m.rb[j] > 0
                nz[mf.pos_a[e]] += c * x[m.rb[j]]
                nz[mf.pos_b[e]] += c * x[m.ra[j]]
            else
                nz[mf.pos_a[e]] += c
            end
        end
        if has_dntp && mf.rep_mask[j]
            a0 = (m.rb[j] > 0 ? mn.k[j] * x[m.ra[j]] * x[m.rb[j]] : mn.k[j] * x[m.ra[j]]) * inv_s0
            for (coef, slots) in mf.dntp_pos[j]
                ca = coef * a0
                nz[slots[1]] += ca * ds[1]
                nz[slots[2]] += ca * ds[2]
                nz[slots[3]] += ca * ds[3]
                nz[slots[4]] += ca * ds[4]
            end
        end
    end
    @inbounds for (q, (c, p, ch)) in enumerate(m.pay)
        _, dc, dp = _syn3a_pay_rate(x[c], p > 0 ? x[p] : zero(eltype(x)), p > 0)
        for (e, (r, d)) in enumerate(ch)
            sc, sp = mf.pay_pos[q][e]
            nz[sc] += d * dc
            sp > 0 && (nz[sp] += d * dp)
        end
    end
    return nz
end

_syn3a_tgrad!(dT, u, p, t) = (fill!(dT, zero(eltype(dT))); nothing)

# ---------------------------------------------------------------------------------------
# The solve, one minute at a time

"""
    syn3a_mean_field_solver() -> Rodas5P

The mean field's solver, KIM-195's: Rodas5P with a sparse KLU factorization of W on
the analytic Jacobian's pattern.
"""
syn3a_mean_field_solver() = Rodas5P(linsolve = KLUFactorization())

"The segment ends: every minute to `tend`, then `tend` itself."
function _syn3a_segment_ends(tend)
    e = collect(60.0:60.0:tend)
    (isempty(e) || last(e) < tend) && push!(e, tend)
    return e
end

"""
    solve_syn3a_mean_field(mf; θ = ones, tend = 60.0, abstol = 1e-10, reltol = 1e-8,
                           maxiters = 10^5, smooth = true, solver = syn3a_mean_field_solver(),
                           onsegment = nothing) -> NamedTuple

Solve the mean field from procid 1's initial counts at the multipliers θ
(`syn3a_multipliers`; the default is the published model) to `tend` seconds,
one minute segment at a time, at KIM-195's solver and tolerances. Each segment starts
with `syn3a_rebuild!` on the state where the last one ended, and is a fresh
solve. Returns `(saves, u, stats)`: the state at each whole minute, the final state,
and the solver's counts summed over the segments. A segment that fails throws.
`onsegment(sol, minute)`, when given, is called after each segment.

The state's number type is θ's, at least Float64, so a dual-number θ differentiates
the solve.
"""
function solve_syn3a_mean_field(mf::Syn3AMeanField; θ = ones(_syn3a_nparams(mf.model)),
                                tend::Real = 60.0, abstol = 1e-10, reltol = 1e-8,
                                maxiters::Integer = 10^5, smooth::Bool = true,
                                solver = syn3a_mean_field_solver(), onsegment = nothing)
    m = mf.model
    T = promote_type(Float64, eltype(θ))
    x = convert(Vector{T}, copy(m.x0))
    saves = Vector{Vector{T}}()
    stats = Dict{Symbol, Int}()
    t0 = 0.0
    for (s, t1) in enumerate(_syn3a_segment_ends(Float64(tend)))
        mn = syn3a_rebuild!(x, m, θ; first = s == 1, smooth)
        inv_s0 = convert(eltype(mn.k), _syn3a_inv_s0(mf, x))
        f = Syn3ASegRHS(mf, mn, inv_s0)
        fun = ODEFunction{true, FullSpecialize}(f; jac = Syn3ASegJac(f),
                                                jac_prototype = copy(mf.proto), tgrad = _syn3a_tgrad!)
        prob = ODEProblem(fun, x, (t0, t1))
        sol = solve(prob, solver; abstol, reltol, maxiters, dense = false,
                    save_everystep = false, save_start = false)
        successful_retcode(sol) || error("segment $s ($(t0)–$(t1) s): $(sol.retcode)")
        for k in (:nf, :njacs, :nw, :nsolve, :naccept, :nreject)
            stats[k] = get(stats, k, 0) + getfield(sol.stats, k)
        end
        onsegment === nothing || onsegment(sol, mn)
        x = copy(sol.u[end])
        t1 % 60 == 0 && push!(saves, copy(x))
        t0 = t1
    end
    return (saves = saves, u = x, stats = stats)
end

# ---------------------------------------------------------------------------------------
# What this mean field departs from

# route_declarations(mf::Syn3AMeanField) -> Vector{ReductionLabel}: the whole-cell mean
# field's own departures (see `Syn3AMeanField`). A comment, not a docstring:
# `route_declarations` is exported, and the docs build (checkdocs = :exports) fails on a
# documented method that no API page includes.
function route_declarations(mf::Syn3AMeanField)
    m = mf.model
    npay = length(m.pay)
    nnmp = count(p -> p[2] == 0, m.pay)
    ntype2 = count(==(2), m.lm_type)
    decls = [
        ReductionLabel(:formalism, :minute_cadence,
            "the enzyme concentrations, the volume and the surface areas are rebuilt " *
            "every 60 s, with the CME rate constants, from the mean state, and held for " *
            "the minute; SpeedyCell's hook rebuilds them every 1 s"),
        ReductionLabel(:formalism, :continuous_payment,
            "the hook's $npay cost counters are states, paid into their pools " *
            "continuously, where the hook pays min(counter, pool) once a second; the " *
            "$nnmp NMP counters, which the hook pays without a clamp, at κ·c, " *
            "κ = $(SYN3A_KAPPA) s⁻¹"),
        ReductionLabel(:smoothed_counter, :payment_clamp,
            "the other $(npay - nnmp) counters are paid at κ·c·p/(p + 1) from a pool " *
            "holding p counts: the whole counter at rate κ while p ≫ 1, falling to zero " *
            "as the pool empties, so no pool goes negative (Decision log 2026-11-28)"),
        ReductionLabel(:rounding_policy, :hook_rounding,
            "the counts, CellSA_Lip, CellSA_Prot and CellV are kept continuous, where the " *
            "hook rounds the ODE state to counts each second, rounds CellSA_Lip and " *
            "CellV and truncates CellSA_Prot; the rate rules' one round is the identity"),
        ReductionLabel(:formalism, :product_of_means,
            "Syn3AMeanField: E[x_a·x_b] of each of the $ntype2 second-order CME " *
            "reactions is closed as the product of means, E[x_a]·E[x_b], which drops " *
            "their covariance (KIM-233, route R1)"),
    ]
    if mf.dntp_throttle_K > 0.0
        nrep = count(mf.rep_mask)
        push!(decls, ReductionLabel(:smoothed_counter, :live_dntp_saturation,
            "the $nrep DNA replication elongation reactions are multiplied inside each 60 s " *
            "segment by s(x)/s(x(t0)) with s(x) = ∏_{q ∈ dNTP} x_q/(x_q + K), " *
            "K = $(mf.dntp_throttle_K) counts, preventing the 60 s Nyquist sawtooth on M_dttp_c"))
    end
    return decls
end

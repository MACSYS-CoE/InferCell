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

"""The payment rate and its derivatives in the counter c and the pool p."""
@inline function _syn3a_pay_rate(c, p, clamp::Bool)
    clamp || return SYN3A_KAPPA * c, SYN3A_KAPPA * one(c), zero(c)
    d = p + 1
    return SYN3A_KAPPA * c * p / d, SYN3A_KAPPA * p / d, SYN3A_KAPPA * c / (d * d)
end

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
struct Syn3AMeanField{F}
    model::Syn3AModel
    flux::F                                     # flux(V, y, p, k)
    reads::Vector{Vector{Int}}                  # flux j reads these ODE species
    proto::SparseMatrixCSC{Float64, Int}        # the Jacobian's pattern
    pos_a::Vector{Int}                          # stoichiometry entry e → slot of (row, ra)
    pos_b::Vector{Int}                          # … slot of (row, rb), or 0
    ode_pos::Vector{Tuple{Int, Int, Int, Float64}}   # (slot, flux j, ODE species read r, S coef)
    pay_pos::Vector{Vector{Tuple{Int, Int}}}    # payment q, change e → (slot of counter, slot of pool or 0)
end

"""
    build_syn3a_mean_field(m = syn3a_model()) -> Syn3AMeanField

The whole-cell mean field on `m`, with the fluxes generated from the vendored
`params/ode_reactions.csv` (`syn3a_flux!`).
"""
function build_syn3a_mean_field(m::Syn3AModel = syn3a_model(); flux = syn3a_flux!,
                                reads = SYN3A_FLUX_READS)
    m.ode_ids == SYN3A_FLUX_ODE_IDS && m.enzyme_nodes == SYN3A_FLUX_ENZYME_NODES &&
        size(m.S, 2) == SYN3A_NFLUX ||
        error("the model's ODE tables are not the ones syn3a_flux! was generated from")
    n = m.n
    S = m.S
    # The Jacobian's pattern: CME entries, ODE entries, payment entries, the diagonal.
    I = Int[]
    J = Int[]
    for j in 1:m.nr, e in m.ptr[j]:(m.ptr[j + 1] - 1)
        push!(I, m.row[e]); push!(J, m.ra[j])
        m.rb[j] > 0 && (push!(I, m.row[e]); push!(J, m.rb[j]))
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
    return Syn3AMeanField(m, flux, reads, proto, pos_a, pos_b, ode_pos, pay_pos)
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
end

function (f::Syn3ASegRHS)(du, x, _, t)
    m = f.mf.model
    mn = f.mn
    fill!(du, zero(eltype(du)))
    @inbounds for j in 1:m.nr
        a = m.rb[j] > 0 ? mn.k[j] * x[m.ra[j]] * x[m.rb[j]] : mn.k[j] * x[m.ra[j]]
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
    _syn3a_segjac_kinetics!(nz, mf, mn, x)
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
function _syn3a_segjac_kinetics!(nz, mf::Syn3AMeanField, mn::Syn3AMinute, x)
    m = mf.model
    fill!(nz, zero(eltype(nz)))
    @inbounds for j in 1:m.nr
        kj = mn.k[j]
        for e in m.ptr[j]:(m.ptr[j + 1] - 1)
            c = m.coef[e] * kj
            if m.rb[j] > 0
                nz[mf.pos_a[e]] += c * x[m.rb[j]]
                nz[mf.pos_b[e]] += c * x[m.ra[j]]
            else
                nz[mf.pos_a[e]] += c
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
        f = Syn3ASegRHS(mf, mn)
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
    return [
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
end

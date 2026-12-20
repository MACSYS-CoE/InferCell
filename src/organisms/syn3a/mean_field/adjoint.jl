# The whole-cell mean field's gradient for a block of named constants (KIM-234): the
# segment-wise continuous adjoint that KIM-194 chose (KIM-227's `adjoint.jl`, with the
# coloured flux Jacobian), ported from KIM-195's model onto `Syn3AMeanField` and the 838
# named multipliers θ.
#
# The method. A minute [t0, t1] runs ẋ = f(x; C) with the frozen quantities C = (k, p,
# kode, c) that `syn3a_rebuild!` builds at t0 from x(t0⁻) and θ. For an objective ℓ whose
# dependence on the trajectory is through the states at the whole-minute saves (and,
# optionally, through each minute's rate constants k), the cotangent λ = ∂ℓ/∂x runs
# backward over each minute, λ̇ = −J(x(t))ᵀλ from λ(t1), solved in τ = t1 − t by FBDF with
# KLU on Jᵀ's pattern. Along it μ = ∫ (∂f/∂C)ᵀλ dt, by 4-point Gauss–Legendre on each
# backward step. At t0 the rebuild is pulled back: λ(t0⁻) = (∂x⁺/∂x⁻)ᵀλ(t0⁺) + (∂C/∂x⁻)ᵀμ,
# and θ's share, (∂C/∂θ)ᵀμ, by ForwardDiff over the rebuild's reads and the block.
#
# What differs from KIM-227's script. There θ multiplied each CME reaction's rate after
# the DAG and each ODE constant. Here θ multiplies the named constants: an ODE constant
# enters only kode (∂kode_i/∂θ_i = its published value), but each of the 33 named CME
# constants enters the rate DAG (k) and the hook DAG (p), so the rebuild's θ pull-back
# runs at every minute, the first included. The read set covers both DAGs.
#
# The objective is the caller's: `syn3a_mean_field_vjp` takes ∂ℓ/∂x at each save (and
# ∂ℓ/∂k for each minute, if any) and returns ∂ℓ/∂θ on the block. M15 assembles its
# likelihood from it.

const SYN3A_ADJ_ABS_REL = 1e-2  # backward abstol = reltol · this · max|∂ℓ/∂x at the saves| (KIM-227)

const _SYN3A_GL4 = let a = sqrt(3 / 7 - 2 / 7 * sqrt(6 / 5)), b = sqrt(3 / 7 + 2 / 7 * sqrt(6 / 5))
    wa = (18 + sqrt(30)) / 36
    wb = (18 - sqrt(30)) / 36
    (x = (-b, -a, a, b), w = (wb, wa, wa, wb))
end

# ---------------------------------------------------------------------------------------
# The coloured Jacobian

"""
    Syn3ASegJacColour(rhs)

`Syn3ASegJac` with the fluxes' part from one evaluation of the fluxes under one dual
partial per colour of ∂V/∂y's columns (`_SYN3A_COLOR`, the engine's colouring), in place
of a dense ForwardDiff Jacobian. Each stored entry is the same dual partial either way.
For Float64 states and `syn3a_flux!` only.
"""
struct Syn3ASegJacColour{T, K, F}
    f::Syn3ASegRHS{T, K, F}
    w::_Syn3AJacWork
    src::Vector{Int}            # ode_pos entry q → its stored entry in ∂V/∂y's pattern
end

"Each `ode_pos` entry's stored index in `_SYN3A_DVDY`."
function _syn3a_dvdy_index(mf::Syn3AMeanField)
    mf.flux === syn3a_flux! || throw(ArgumentError("the coloured Jacobian is for syn3a_flux! only"))
    return [(rg = nzrange(_SYN3A_DVDY, r); rg[findfirst(==(j), view(rowvals(_SYN3A_DVDY), rg))])
            for (_, j, r, _) in mf.ode_pos]
end

Syn3ASegJacColour(f::Syn3ASegRHS, src = _syn3a_dvdy_index(f.mf)) = Syn3ASegJacColour(f, _Syn3AJacWork(), src)

function (jf::Syn3ASegJacColour)(J, x, _, t)
    mf = jf.f.mf
    m = mf.model
    mn = jf.f.mn
    nz = nonzeros(J)
    _syn3a_segjac_kinetics!(nz, mf, mn, x, jf.f.inv_s0)
    y = [x[i] / mn.c for i in m.ode_cme]
    dv = nonzeros(_syn3a_dvdy!(jf.w, y, mn.p, mn.kode))
    @inbounds for (q, (slot, _, _, s)) in enumerate(mf.ode_pos)
        nz[slot] += s * dv[jf.src[q]]
    end
    return nothing
end

"The segment Jacobian of kind `jac` (:colour or :dense) on `f`."
function _syn3a_segjac(f::Syn3ASegRHS, jac::Symbol, src)
    jac === :colour && return Syn3ASegJacColour(f, src)
    jac === :dense && return Syn3ASegJac(f)
    throw(ArgumentError("jac must be :colour or :dense, not :$jac"))
end

# ---------------------------------------------------------------------------------------
# The forward solve, stored

"""
    Syn3AForward

The forward solve that `syn3a_mean_field_vjp` runs backward over: each minute's dense
solution, the state before its rebuild and its `Syn3AMinute`; the states at the whole-
minute saves; θ and the solve's settings. Build it with `syn3a_forward_store`.
"""
struct Syn3AForward{F}
    mf::Syn3AMeanField{F}
    θ::Vector{Float64}
    segs::Vector{Any}
    saves::Vector{Vector{Float64}}
    abstol::Float64
    reltol::Float64
    jac::Symbol
    stats::Dict{Symbol, Int}
end

_syn3a_issave(t1) = t1 % 60 == 0

"""
    syn3a_forward_store(mf, θ = ones; tend = 60.0, abstol = 1e-6, reltol = 1e-8,
                        jac = :colour, maxiters = 10^5,
                        solver = syn3a_mean_field_solver()) -> Syn3AForward

The mean field's solve from procid 1's initial counts at the multipliers θ (Float64), one
minute at a time as `solve_syn3a_mean_field` runs it (smooth), keeping each minute's dense
solution for the backward pass. The defaults are KIM-194's working tolerances and the
coloured Jacobian; `jac = :dense` uses `Syn3ASegJac`.
"""
function syn3a_forward_store(mf::Syn3AMeanField, θ::AbstractVector{<:Real} = ones(_syn3a_nparams(mf.model));
                             tend::Real = 60.0, abstol::Real = 1e-6, reltol::Real = 1e-8,
                             jac::Symbol = :colour, maxiters::Integer = 10^5,
                             solver = syn3a_mean_field_solver())
    m = mf.model
    θf = convert(Vector{Float64}, θ)
    length(θf) == _syn3a_nparams(m) || throw(DimensionMismatch("θ has $(length(θf)) multipliers, not $(_syn3a_nparams(m))"))
    src = jac === :colour ? _syn3a_dvdy_index(mf) : Int[]
    x = copy(m.x0)
    segs = Any[]
    saves = Vector{Vector{Float64}}()
    stats = Dict{Symbol, Int}()
    t0 = 0.0
    for (s, t1) in enumerate(_syn3a_segment_ends(Float64(tend)))
        xm = copy(x)
        mn = syn3a_rebuild!(x, m, θf; first = s == 1, smooth = true)
        inv_s0 = _syn3a_inv_s0(mf, x)
        f = Syn3ASegRHS(mf, mn, inv_s0)
        fun = ODEFunction{true, FullSpecialize}(f; jac = _syn3a_segjac(f, jac, src),
                                                jac_prototype = copy(mf.proto), tgrad = _syn3a_tgrad!)
        sol = solve(ODEProblem(fun, x, (t0, t1)), solver; abstol, reltol, maxiters, dense = true,
                    save_everystep = true, save_start = true)
        successful_retcode(sol) || error("forward segment $s ($(t0)–$(t1) s): $(sol.retcode)")
        _syn3a_addstats!(stats, sol.stats)
        push!(segs, (t0 = t0, t1 = t1, xm = xm, mn = mn, inv_s0 = inv_s0, sol = sol, first = s == 1))
        x = copy(sol.u[end])
        _syn3a_issave(t1) && push!(saves, copy(x))
        t0 = t1
    end
    return Syn3AForward(mf, θf, segs, saves, Float64(abstol), Float64(reltol), jac, stats)
end

function _syn3a_addstats!(stats, st)
    for k in (:nf, :njacs, :nw, :nsolve, :naccept, :nreject)
        stats[k] = get(stats, k, 0) + getfield(st, k)
    end
    return stats
end

# ---------------------------------------------------------------------------------------
# The block and the adjoint's fixed parts

"""
    syn3a_block(names; m = syn3a_model()) -> Vector{Int}

The indices of the named constants `names` in `syn3a_param_names` order: a block for
`syn3a_mean_field_vjp`. An unknown or repeated name is an error.
"""
function syn3a_block(names; m::Syn3AModel = syn3a_model())
    slot = Dict(s => i for (i, s) in enumerate(syn3a_param_names(m)))
    idx = map(names) do s
        i = get(slot, String(s), 0)
        i == 0 && throw(ArgumentError("unknown named constant $s (see syn3a_param_names())"))
        i
    end
    allunique(idx) || throw(ArgumentError("a named constant is repeated in the block"))
    return collect(Int, idx)
end

"""Greedy largest-first colouring of columns given each column's rows (KIM-227)."""
function _syn3a_greedy_colour(colrows::Vector{Vector{Int}}, nrows)
    col = zeros(Int, length(colrows))
    used = [Set{Int}() for _ in 1:nrows]
    for c in sortperm(collect(zip(-length.(colrows), eachindex(colrows))))
        k = 1
        while any(k in used[r] for r in colrows[c])
            k += 1
        end
        col[c] = k
        foreach(r -> push!(used[r], k), colrows[c])
    end
    return col, max(1, maximum(col; init = 0))
end

"""
    syn3a_adjoint_setup(mf, block) -> NamedTuple

What `syn3a_mean_field_vjp` needs that depends only on the model and the block: the
fluxes' structural dependence on the enzyme levels p and on the block's ODE constants
(probed by ForwardDiff at two positive points from a fixed hash, as KIM-227 did) and a
colouring of those columns; Jᵀ's pattern; the rebuild's read set R and written set W;
and the block split into ODE and CME constants.
"""
function syn3a_adjoint_setup(mf::Syn3AMeanField, block::AbstractVector{<:Integer})
    m = mf.model
    nk = length(m.k_default)
    np = length(m.enzyme_nodes)
    nf = size(m.S, 2)
    ny = length(m.ode_cme)
    all(i -> 1 <= i <= _syn3a_nparams(m), block) && allunique(block) ||
        throw(ArgumentError("the block must be distinct indices into syn3a_param_names"))
    kb = [i for i in block if i <= nk]                  # ODE constants in the block
    cb = [i for i in block if i > nk]                   # CME constants (indices into θ)
    h(i, t) = 0.5 + ((i * 7919 + t * 104729) % 1000) / 1000
    prow = [Int[] for _ in 1:np]
    krow = [Int[] for _ in kb]
    for t in 1:2
        y = [h(i, t) for i in 1:ny]
        p = [h(i + 500, t) for i in 1:np]
        k = [h(i + 900, t) for i in 1:nk]
        Jp = ForwardDiff.jacobian(pp -> (V = similar(pp, nf); mf.flux(V, y, pp, k); V), p)
        Jk = isempty(kb) ? zeros(nf, 0) :
             ForwardDiff.jacobian(kk -> (V = similar(kk, nf); kf = convert(Vector{eltype(kk)}, k);
                                         kf[kb] .= kk; mf.flux(V, y, p, kf); V), k[kb])
        for a in 1:np, j in 1:nf
            Jp[j, a] != 0 && push!(prow[a], j)
        end
        for (q, _) in enumerate(kb), j in 1:nf
            Jk[j, q] != 0 && push!(krow[q], j)
        end
    end
    prow = unique.(prow)
    krow = unique.(krow)
    col, nc = _syn3a_greedy_colour(vcat(prow, krow), nf)
    pcol = col[1:np]
    kcol = zeros(Int, nk)
    kcol[kb] .= col[(np + 1):end]
    ppairs = [(j, a) for a in 1:np for j in prow[a]]
    kpairs = [(j, kb[q]) for q in eachindex(kb) for j in krow[q]]
    # The rebuild's reads (not the first minute): both DAGs' counts, the lipids and
    # membrane proteins that syn3a_surface! reads, and CellSA; and the entries it writes.
    R = Int[]
    for d in (m.rate_dag, m.hook_dag), i in d.ids
        d.op[i] === :count && push!(R, d.cnt[i])
    end
    append!(R, first.(m.lipids))
    append!(R, m.memprot)
    push!(R, m.i_cellsa)
    mf.dntp_throttle_K > 0.0 && append!(R, mf.dntp_idx)
    R = sort(unique(R))
    W = [m.i_cellsa_lip, m.i_cellsa_prot, m.i_cellsa, m.i_cellv]
    # Jᵀ's pattern, and the map from its stored entries to J's (filled with 1.0, #246).
    Q = copy(mf.proto)
    nonzeros(Q) .= 1:length(nonzeros(Q))
    QT = sparse(transpose(Q))
    perm = round.(Int, nonzeros(QT))
    PT = copy(QT)
    fill!(nonzeros(PT), 1.0)
    return (block = collect(Int, block), kb = kb, cb = cb, pcol = pcol, kcol = kcol, nc = nc,
            ppairs = ppairs, kpairs = kpairs, R = R, W = W, PT = PT, perm = perm,
            src = mf.flux === syn3a_flux! ? _syn3a_dvdy_index(mf) : Int[])
end

# ---------------------------------------------------------------------------------------
# The rebuild's pull-back

struct _Syn3APullbackTag end

"""
    _syn3a_rebuild_pullback(m, xm, θ, cb, λp, μk, μp, μc, R, W; first) -> (λm, gθ)

The pull-back of `syn3a_rebuild!` at the pre-rebuild state `xm` and θ: given λ⁺ =
∂ℓ/∂x(t0⁺) and μ = ∂ℓ/∂(k, p, c), returns ∂ℓ/∂x(t0⁻) (λ⁺ itself on the first minute,
whose state is fixed) and ∂ℓ/∂θ on the CME constants `cb` through k and p. One
ForwardDiff gradient over (x[R], θ[cb]) of s = Σ_{i∈W} λ⁺_i x⁺_i + μ_k·k + μ_p·p + μ_c·c.
The entries outside W pass λ⁺ through.
"""
function _syn3a_rebuild_pullback(m::Syn3AModel, xm, θ, cb, λp, μk, μp, μc, R, W;
                                 first::Bool, mf = nothing, μ_inv_s0::Float64 = 0.0)
    nR = first ? 0 : length(R)
    nR + length(cb) == 0 && return (copy(λp), Float64[])
    function s(z)
        T = eltype(z)
        x = convert(Vector{T}, copy(xm))
        first || (x[R] .= view(z, 1:nR))
        θd = convert(Vector{T}, θ)
        θd[cb] .= view(z, (nR + 1):length(z))
        mn = syn3a_rebuild!(x, m, θd; first, smooth = true)
        acc = zero(T)
        if !first
            for i in W
                acc += λp[i] * x[i]
            end
        end
        for j in eachindex(μk)
            acc += μk[j] * mn.k[j]
        end
        for a in eachindex(μp)
            acc += μp[a] * mn.p[a]
        end
        acc += μc * mn.c
        if mf !== nothing && mf.dntp_throttle_K > 0.0 && !first && μ_inv_s0 != 0.0
            acc += μ_inv_s0 * _syn3a_inv_s0(mf, x)
        end
        return acc
    end
    z0 = vcat(first ? Float64[] : xm[R], θ[cb])
    g = ForwardDiff.gradient(s, z0)
    λm = copy(λp)
    if !first
        λm[W] .= 0.0
        λm[R] .+= view(g, 1:nR)
    end
    return (λm, g[(nR + 1):end])
end

# ---------------------------------------------------------------------------------------
# The backward pass

struct _Syn3AAdjTag end

"""One minute's seeded duals for `_syn3a_mu_node!`: c (the last partial), p and the
block's kode with their colours, and buffers."""
function _syn3a_mu_duals(mf::Syn3AMeanField, mn, ap, ::Val{NC}) where {NC}
    m = mf.model
    Tg = typeof(ForwardDiff.Tag(_Syn3AAdjTag(), Float64))
    N = NC + 1
    sd(c) = ForwardDiff.Partials(ntuple(i -> i == c ? 1.0 : 0.0, Val(N)))
    z = zero(ForwardDiff.Partials{N, Float64})
    cd = ForwardDiff.Dual{Tg}(mn.c, sd(N))
    pd = [ForwardDiff.Dual{Tg}(mn.p[a], ap.pcol[a] > 0 ? sd(ap.pcol[a]) : z) for a in eachindex(mn.p)]
    kd = [ForwardDiff.Dual{Tg}(mn.kode[i], ap.kcol[i] > 0 ? sd(ap.kcol[i]) : z) for i in eachindex(mn.kode)]
    return (cd = cd, pd = pd, kd = kd, y = Vector{typeof(cd)}(undef, length(m.ode_cme)),
            V = Vector{typeof(cd)}(undef, size(m.S, 2)), w = zeros(size(m.S, 2)), N = N)
end

"""μ at one quadrature node: ∂(λᵀf)/∂k for every CME reaction, ∂/∂p, ∂/∂kode on the
block, ∂/∂c, and (when dntp_throttle_K > 0) ∂/∂inv_s0, weighted by wq and added in."""
function _syn3a_mu_node!(acc, mf::Syn3AMeanField, mn, x, λ, wq, ap, du, inv_s0::Float64 = 1.0)
    m = mf.model
    has_dntp = mf.dntp_throttle_K > 0.0
    sv = has_dntp ? _syn3a_dntp_sat_val(x, mf.dntp_idx, mf.dntp_throttle_K) : 1.0
    scale = has_dntp ? sv * inv_s0 : 1.0
    @inbounds for j in 1:m.nr
        q = 0.0
        for e in m.ptr[j]:(m.ptr[j + 1] - 1)
            q += m.coef[e] * λ[m.row[e]]
        end
        a = m.rb[j] > 0 ? x[m.ra[j]] * x[m.rb[j]] : x[m.ra[j]]
        if has_dntp && mf.rep_mask[j]
            acc.k[j] += wq * q * a * scale
            acc.inv_s0[] += wq * q * (mn.k[j] * a) * sv
        else
            acc.k[j] += wq * q * a
        end
    end
    S = m.S
    w = du.w
    fill!(w, 0.0)
    @inbounds for j in 1:size(S, 2), q in nzrange(S, j)
        w[j] += nonzeros(S)[q] * λ[m.ode_cme[rowvals(S)[q]]]
    end
    y = du.y
    V = du.V
    N = du.N
    @inbounds for (r, i) in enumerate(m.ode_cme)
        y[r] = x[i] / du.cd
    end
    mf.flux(V, y, du.pd, du.kd)
    @inbounds for (j, a) in ap.ppairs
        acc.p[a] += wq * mn.c * w[j] * ForwardDiff.partials(V[j])[ap.pcol[a]]
    end
    @inbounds for (j, i) in ap.kpairs
        acc.kode[i] += wq * mn.c * w[j] * ForwardDiff.partials(V[j])[ap.kcol[i]]
    end
    sc = 0.0
    @inbounds for j in eachindex(V)
        sc += w[j] * (ForwardDiff.value(V[j]) + mn.c * ForwardDiff.partials(V[j])[N])
    end
    acc.c[] += wq * sc
    return acc
end

"""λ backward over one minute from λ1 = λ(t1): returns λ(t0⁺), μ over the minute, and
the backward solve's stats."""
function _syn3a_backward_segment(fwd::Syn3AForward, seg, λ1, ob, ap, nc::Val)
    mf = fwd.mf
    m = mf.model
    mn = seg.mn
    t0, t1 = seg.t0, seg.t1
    jf = _syn3a_segjac(Syn3ASegRHS(mf, mn, seg.inv_s0), fwd.jac, ap.src)
    Jx = copy(mf.proto)
    xb = similar(m.x0)
    lastt = Ref(NaN)
    function getJ(t)
        t == lastt[] && return Jx
        seg.sol(xb, t)
        jf(Jx, xb, nothing, t)
        lastt[] = t
        return Jx
    end
    rhs(dλ, λ, _, τ) = (mul!(dλ, transpose(getJ(t1 - τ)), λ); nothing)
    perm = ap.perm
    function jacb(Jb, λ, _, τ)
        nzJ = nonzeros(getJ(t1 - τ))
        nz = nonzeros(Jb)
        @inbounds for q in eachindex(perm)
            nz[q] = nzJ[perm[q]]
        end
        return nothing
    end
    fun = ODEFunction{true, FullSpecialize}(rhs; jac = jacb, jac_prototype = copy(ap.PT))
    solb = solve(ODEProblem(fun, copy(λ1), (0.0, t1 - t0)), FBDF(linsolve = KLUFactorization());
                 abstol = ob.abstol, reltol = ob.reltol, maxiters = 10^5, dense = true, save_everystep = true)
    successful_retcode(solb) || error("backward segment $(t0)–$(t1) s: $(solb.retcode)")
    acc = (k = zeros(m.nr), p = zeros(length(mn.p)), kode = zeros(length(mn.kode)),
           c = Ref(0.0), inv_s0 = Ref(0.0))
    λb = similar(λ1)
    du = _syn3a_mu_duals(mf, mn, ap, nc)
    for q in 1:(length(solb.t) - 1)
        τa, τb = solb.t[q], solb.t[q + 1]
        hh = (τb - τa) / 2
        hh > 0 || continue
        for (ξ, wg) in zip(_SYN3A_GL4.x, _SYN3A_GL4.w)
            τ = (τa + τb) / 2 + hh * ξ
            solb(λb, τ)
            seg.sol(xb, t1 - τ)
            _syn3a_mu_node!(acc, mf, mn, xb, λb, hh * wg, ap, du, seg.inv_s0)
        end
    end
    return copy(solb.u[end]), acc, solb.stats
end

"""
    syn3a_mean_field_vjp(fwd, block, jumps; extra = nothing, log = false,
                         reltol = fwd.reltol, abstol = nothing,
                         setup = syn3a_adjoint_setup(fwd.mf, block), per_reaction = false)
        -> NamedTuple

∂ℓ/∂θ on `block` (indices into `syn3a_param_names`, see `syn3a_block`) for an objective ℓ
of the forward solve `fwd`, by the segment adjoint.

- `jumps[i]` is ∂ℓ/∂x at the i-th whole-minute save (`fwd.saves[i]`), a vector of the
  2,661 counts' cotangents.
- `extra`, when given, is ∂ℓ/∂k for each minute: `extra[s]` is `nothing` or a vector over
  the CME reactions, the cotangent on minute s's rate constants `fwd.segs[s].mn.k`. It is
  where a term that reads the rates (the transcript factor) enters.
- `log = true` gives ∂ℓ/∂log θ.
- The backward solve runs at `reltol` and, unless `abstol` is given, abstol = reltol ·
  `SYN3A_ADJ_ABS_REL` · max|jumps| (KIM-227's rule); with all jumps zero, give `abstol`.
- `per_reaction = true` also returns `dlogk`, Σ over minutes of ∂ℓ/∂k_j · k_j per CME
  reaction: ∂ℓ/∂log of a multiplier on reaction j's rate constant, KIM-227's GE
  coordinate, which the check against its script reads.

Returns `(grad, dlogk, steps = (forward, backward), wall)`.
"""
function syn3a_mean_field_vjp(fwd::Syn3AForward, block::AbstractVector{<:Integer}, jumps;
                              extra = nothing, log::Bool = false, reltol::Real = fwd.reltol,
                              abstol = nothing, setup = syn3a_adjoint_setup(fwd.mf, block),
                              per_reaction::Bool = false)
    ap = setup
    ap.block == block || throw(ArgumentError("the setup is for another block"))
    mf = fwd.mf
    m = mf.model
    segs = fwd.segs
    length(jumps) == length(fwd.saves) ||
        throw(DimensionMismatch("$(length(jumps)) jumps for $(length(fwd.saves)) saves"))
    extra === nothing || length(extra) == length(segs) ||
        throw(DimensionMismatch("extra has $(length(extra)) minutes, the solve $(length(segs))"))
    Λ = maximum((maximum(abs, j; init = 0.0) for j in jumps); init = 0.0)
    babs = abstol === nothing ? (Λ > 0 ? reltol * SYN3A_ADJ_ABS_REL * Λ :
                                 throw(ArgumentError("all jumps are zero: give the backward abstol"))) : abstol
    ob = (abstol = Float64(babs), reltol = Float64(reltol))
    nk = length(m.k_default)
    θ = fwd.θ
    stb = Dict{Symbol, Int}()
    g = zeros(length(block))
    pos = Dict(i => q for (q, i) in enumerate(block))
    μkode = zeros(nk)
    dlogk = per_reaction ? zeros(m.nr) : Float64[]
    λ = zeros(m.n)
    si = length(fwd.saves)
    wall = @elapsed for s in reverse(eachindex(segs))
        seg = segs[s]
        if _syn3a_issave(seg.t1)
            λ .+= jumps[si]
            si -= 1
        end
        λ0, acc, sb = _syn3a_backward_segment(fwd, seg, λ, ob, ap, Val(ap.nc))
        _syn3a_addstats!(stb, sb)
        if extra !== nothing && extra[s] !== nothing
            acc.k .+= extra[s]
        end
        μkode .+= acc.kode
        per_reaction && (dlogk .+= acc.k .* seg.mn.k)
        λ, gc = _syn3a_rebuild_pullback(m, seg.xm, θ, ap.cb, λ0, acc.k, acc.p, acc.c[], ap.R, ap.W;
                                        first = seg.first, mf = mf, μ_inv_s0 = acc.inv_s0[])
        for (q, i) in enumerate(ap.cb)
            g[pos[i]] += gc[q]
        end
    end
    for i in ap.kb
        g[pos[i]] += μkode[i] * m.k_default[i]
    end
    log && (g .*= θ[block])
    nsteps(st) = get(st, :naccept, 0) + get(st, :nreject, 0)
    return (grad = g, dlogk = dlogk, steps = (nsteps(fwd.stats), nsteps(stb)), wall = wall)
end

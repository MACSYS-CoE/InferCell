"""
Mean-field gene expression: the second description of track B's formalism swap
(spec/phases/approximate-method.md, task B2).

A group of `:jump` modules whose propensities are affine in the state, so the
network is first order, has mean equations that close exactly:

```
d E[x] / dt = Σ_r a_r(E[x]) · ν_r
```

where `a_r` is reaction r's propensity and `ν_r` its state change. Given the
rate constants these means are exact, not approximate. The approximation is in
what reads them: a nonlinear module fed the mean sees the Jensen gap.

[`MeanField`](@ref) builds that ODE from the jump modules themselves. It reads
each reaction's propensity closure and gets `ν_r` by applying the reaction's
own `affect!` to zeros, so the two descriptions cannot drift apart. The group
is one `:ode` module because a jump module may write a peer's non-registry
state (decay writes transcription's transcripts), and the ODE path's only
write channel, [`contributions`](@ref), takes registry species alone.
"""

"""
    SiteBinding(protein, sites; bound = 0:length(sites) - 1, held = [], offset = 0,
                closure = :ca)

A moment closure's role (KIM-243, route R1): the reactions of a mean-field group
whose propensity is `k · P · S_i`, a protein count `P` times a one-hot site state
`S_i` (1 when the site holds `bound[i]` proteins, else 0). Their mean is not
closed, since E[P·S_i] needs the joint law. Two closures:

- `:ca`, conservation-aware: E[P·S_i] = (E[P_tot] − bound[i]) · E[S_i], with
  `P_tot = P + Σ_j bound[j]·S_j + Σ_h w_h·x_h + offset`. While the site is
  occupied the free protein is the total less what the site holds, so this is exact
  when the total is deterministic (no protein made or lost; Linear Spec D14, KIM-195
  route table row 1a).
- `:pm`, product of means: E[P]·E[S_i], the reaction's propensity at the means.

`held` pairs each other state that holds protein with its weight, and `offset`
makes `P_tot` the total while a site is occupied: `Σ_h w_h·x_h + offset` must be 0
then. [`MeanField`](@ref) checks the total is conserved by every reaction but the
protein's own sources and sinks; route (ii) checks the offset at the initial state.

A reaction takes the role when its propensity is bilinear in `P` and one `S_i`,
at two points; the role is keyed by the states it names, not by the module.
"""
struct SiteBinding
    protein::Symbol
    sites::Vector{Symbol}
    bound::Vector{Float64}
    held::Vector{Pair{Symbol, Float64}}
    offset::Float64
    closure::Symbol

    function SiteBinding(protein::Symbol, sites::AbstractVector{Symbol};
                         bound = 0:(length(sites) - 1), held = Pair{Symbol, Float64}[],
                         offset::Real = 0, closure::Symbol = :ca)
        closure in (:ca, :pm) || throw(ArgumentError(
            "a site-binding closure is :ca or :pm, got :$closure"))
        length(bound) == length(sites) || throw(DimensionMismatch(
            "$(length(sites)) sites and $(length(bound)) bound counts"))
        allunique(vcat(protein, sites, first.(held))) || throw(ArgumentError(
            "the protein, the sites and the held states must be distinct"))
        new(protein, collect(Symbol, sites), Float64.(collect(bound)),
            [Symbol(first(h)) => Float64(last(h)) for h in held], Float64(offset), closure)
    end
end

"""
    PendingDebits(counters)

A role (KIM-243): reactions that read `counters`, their module's own deferred
counters, as firings not yet paid, as `TrnaChargingJump`'s propensity does
(`k · max(N_trna − c_trna, 0) · max(N_atp − c_atp, 0)`). In a mean field the
counters are cumulative expected drains, debited continuously, so the pools the
propensity reads are already net of every firing: each reaction of the module that
owns them reads them as zero. What is left must be affine in the state. Route (ii)
puts such a module in its own group and reads its rebuilt pools live
([`mean_field_swap`](@ref)), so the propensity is the product of the means at every
instant (Decision log 2026-12-02, "R1 reads the charging pools live").
"""
struct PendingDebits
    counters::Vector{Symbol}
    PendingDebits(counters::AbstractVector{Symbol}) = new(collect(Symbol, counters))
end

const MeanFieldRole = Union{SiteBinding, PendingDebits}

_role_states(r::SiteBinding) = vcat(r.protein, r.sites, first.(r.held))
_role_states(r::PendingDebits) = r.counters

"""
    MeanField(members; edges = :declared, id = :MeanField, roles = [])

One `:ode` module carrying the mean equations of the `:jump` modules
`members`. It has the same states, in member order, and the same parameters.
A member's counters become cumulative expected drains.

Every member input must be another member's state, so the group is closed.
Each reaction's state change must not depend on the state, and each
propensity must be affine in it. Both are checked here, since the means are
exact only for such a network. The exceptions are the reactions a role in
`roles` covers ([`SiteBinding`](@ref), [`PendingDebits`](@ref)), which run under
that role's closure; a role whose states are not all in the group is refused.

`edges = :declared` carries the members' coupling edges and rebuilt
parameters over unchanged. `:none` drops them, for a standalone build at
pinned rate constants. Route (ii), [`build_mean_field_problem`](@ref), executes
them; the plain [`build_problem`](@ref) does not.
"""
struct MeanField{N, K <: Tuple} <: AbstractSubModel
    members::Vector{AbstractSubModel}
    names::Vector{Symbol}
    params::Vector{InferParameter}
    pidx::Vector{Vector{Int}}
    edges::Vector{CouplingEdge}
    rebuilt::Vector{Symbol}
    id::Symbol
    kernel::K
    roles::Vector{MeanFieldRole}
end

function MeanField(members::AbstractVector{<:AbstractSubModel};
                   edges::Symbol = :declared, id::Symbol = :MeanField,
                   roles::AbstractVector = MeanFieldRole[])
    edges in (:declared, :none) || throw(ArgumentError(
        "edges must be :declared or :none, got :$edges"))
    members = collect(AbstractSubModel, members)
    roles = collect(MeanFieldRole, roles)
    for mem in members
        formalism(mem) === :jump || throw(ArgumentError(
            "MeanField takes :jump modules; $(module_id(mem)) is :$(formalism(mem))"))
    end
    names = reduce(vcat, (states(mem) for mem in members); init = Symbol[])
    allunique(names) || throw(ArgumentError("MeanField's members share a state name"))
    params = reduce(vcat, (parameters(mem) for mem in members); init = InferParameter[])
    allunique(p.name for p in params) || throw(ArgumentError(
        "MeanField's members share a parameter name, so their slots would collide"))
    pos = Dict(s => i for (i, s) in enumerate(names))

    sidx, pidx, iidx = Vector{Int}[], Vector{Int}[], Vector{Int}[]
    soff, poff = 0, 0
    for mem in members
        ns, np = length(states(mem)), length(model_free_params(parameters(mem)))
        push!(sidx, collect(soff .+ (1:ns)))
        push!(pidx, collect(poff .+ (1:np)))
        soff += ns
        poff += np
        for s in inputs(mem)
            haskey(pos, s) || throw(ArgumentError(
                "$(module_id(mem)) reads :$s, which no member of the group owns. " *
                "MeanField resolves every input inside the group"))
        end
        push!(iidx, [pos[s] for s in inputs(mem)])
    end

    N = length(names)
    for r in roles, s in _role_states(r)
        haskey(pos, s) || throw(ArgumentError(
            "a $(nameof(typeof(r))) role names :$s, which no member of the group owns"))
    end
    rates, member, cols, closures = Any[], Int[], Vector{Float64}[], Any[]
    for (j, mem) in enumerate(members)
        p = [q.value for q in model_free_params(parameters(mem))]
        writable = Set(findall(in(written_states(mem)), inputs(mem)))
        own = states(mem)
        # The counters this member reads as pending debits, by local position.
        pending = [i for r in roles if r isa PendingDebits for i in findall(in(r.counters), own)]
        for r in reactions(mem)
            col = zeros(N)
            Δu, Δw = _state_change(r, length(sidx[j]), length(iidx[j]), 0.0)
            Δu2, Δw2 = _state_change(r, length(sidx[j]), length(iidx[j]), 7.0)
            Δu == Δu2 && Δw == Δw2 || throw(ArgumentError(
                "A reaction of $(module_id(mem)) changes the state by an amount " *
                "that depends on the state, so its mean equation does not close"))
            all(i in writable || Δw[i] == 0 for i in eachindex(Δw)) || throw(ArgumentError(
                "A reaction of $(module_id(mem)) writes an input it does not list " *
                "in written_states"))
            col[sidx[j]] .+= Δu
            col[iidx[j]] .+= Δw
            closure = isempty(pending) ? nothing : _Zeroed(SVector{length(pending)}(pending))
            ns, ni = length(sidx[j]), length(iidx[j])
            # At the declared values and at all ones, so a zero placeholder
            # cannot hide a nonlinear term.
            affine = all(q -> _check_affine(r, q, ns, ni, closure), (p, ones(length(p))))
            if !affine && closure === nothing
                closure = _site_closure(r, (p, ones(length(p))), roles, own, sidx[j], pos, ns, ni)
                closure === nothing || (affine = true)
            end
            affine || throw(ArgumentError(
                "A propensity of $(module_id(mem)) is not affine in the state, so " *
                "the mean equations do not close and MeanField would not be exact"))
            push!(rates, r.rate)
            push!(member, j)
            push!(cols, col)
            push!(closures, closure === _PM ? nothing : closure)
        end
    end
    ν = isempty(cols) ? zeros(N, 0) : reduce(hcat, cols)
    for r in roles
        r isa SiteBinding && _check_conserved(r, ν, pos)
    end
    nz = [findall(!iszero, view(ν, :, r)) for r in axes(ν, 2)]
    declared = edges === :declared
    es = declared ? reduce(vcat, (coupling(mem) for mem in members); init = CouplingEdge[]) :
         CouplingEdge[]
    rebuilt = declared ? reduce(vcat, (rebuilt_params(mem) for mem in members); init = Symbol[]) :
              Symbol[]
    kernel = Tuple(_kernel_term(rates[r], sidx[member[r]], pidx[member[r]], iidx[member[r]],
                                nz[r], ν[nz[r], r], closures[r]) for r in eachindex(rates))
    return MeanField{N, typeof(kernel)}(members, names, params, pidx, collect(CouplingEdge, es),
                                        rebuilt, id, kernel, roles)
end

# A reaction's closure, applied to the member's local state before its own
# propensity is called: `nothing` reads the means as they are.
# - `_Zeroed`: the local states at `pos` read as zero (PendingDebits).
# - `_SiteCA`: the protein, at local `pos`, reads E[P_tot] − bound, with E[P_tot] =
#   Σ w · u[idx] + c over the group's state and `c` the role's offset (SiteBinding, :ca).
struct _Zeroed{K}
    pos::SVector{K, Int}
end
struct _SiteCA{K}
    pos::Int
    idx::SVector{K, Int}
    w::SVector{K, Float64}
    c::Float64
end
# A site-binding reaction under :pm: matched, so not refused, and read at the means.
const _PM = :pm

@inline _closed(us, u, ::Nothing) = us
@inline function _closed(us, u, z::_Zeroed)
    for j in eachindex(z.pos)
        us = setindex(us, zero(eltype(us)), z.pos[j])
    end
    return us
end
@inline function _closed(us, u, c::_SiteCA)
    tot = c.c + zero(eltype(u))
    for j in eachindex(c.idx)
        tot += c.w[j] * u[c.idx[j]]
    end
    return setindex(us, tot, c.pos)
end

# Which site-binding role, if any, reaction `r` takes: its propensity must be
# `k · P · S_i` for one site, at both parameter vectors in `ps` and at two state
# points. Returns the closure, `_PM` under :pm, or `nothing`.
function _site_closure(r, ps, roles, own, sidx, pos, ns, ni)
    for role in roles
        role isa SiteBinding || continue
        ip = findfirst(==(role.protein), own)
        ip === nothing && continue
        for (i, site) in enumerate(role.sites)
            is = findfirst(==(site), own)
            is === nothing && continue
            _is_bilinear(r, ps, ip, is, ns, ni) || continue
            role.closure === :pm && return _PM
            gidx = vcat(pos[role.protein], [pos[s] for s in role.sites],
                        [pos[first(h)] for h in role.held])
            w = vcat(1.0, role.bound, last.(role.held))
            return _SiteCA(ip, SVector{length(gidx)}(gidx), SVector{length(w)}(w),
                           role.offset - role.bound[i])
        end
    end
    return nothing
end

# a(u) = a(e_P + e_S) · u_P · u_S at two points, with a(e_P + e_S) nonzero.
function _is_bilinear(r, ps, ip, is, ns, ni)
    return all(ps) do p
        e = zeros(ns)
        e[ip] = 1.0
        e[is] = 1.0
        k = r.rate(e, p, 0.0, ones(ni))
        k != 0 || return false
        all((1.7, 0.4)) do s
            u = collect(1.0:ns) .* s .+ 0.3
            w = collect(1.0:ni) .* s
            isapprox(r.rate(u, p, 0.0, w), k * u[ip] * u[is]; rtol = 1e-12)
        end
    end
end

# The role's total is conserved by every reaction but the protein's own sources and
# sinks, so that E[P_tot] − bound is the free protein while a site is occupied.
function _check_conserved(role::SiteBinding, ν, pos)
    c = zeros(size(ν, 1))
    c[pos[role.protein]] = 1.0
    for (s, b) in zip(role.sites, role.bound)
        c[pos[s]] = b
    end
    for (h, w) in role.held
        c[pos[h]] = w
    end
    ip = pos[role.protein]
    for r in axes(ν, 2)
        col = view(ν, :, r)
        all(i -> i == ip || col[i] == 0, eachindex(col)) && continue
        abs(dot(c, col)) <= 1e-12 || throw(ArgumentError(
            "a reaction changes the site-binding total of :$(role.protein) by " *
            "$(dot(c, col)); the conservation-aware closure needs a conserved total"))
    end
    return nothing
end

"""
    site_binding_total(role, names, u) -> Real

E[P_tot] for a [`SiteBinding`](@ref) role at the state `u` with state names
`names`: `P + Σ bound·S + Σ w·held + offset`.
"""
function site_binding_total(role::SiteBinding, names, u)
    at(s) = u[findfirst(==(s), names)]
    return at(role.protein) + sum(b * at(s) for (s, b) in zip(role.sites, role.bound)) +
           sum((w * at(h) for (h, w) in role.held); init = 0.0) + role.offset
end

# One reaction's term in `dynamics`, with its closure and indices concretely
# typed, so the right-hand side neither dispatches nor allocates per call.
_kernel_term(rate, s, p, i, nz, ν, closure = nothing) =
    (; rate, s = SVector{length(s)}(s), p = SVector{length(p)}(p), i = SVector{length(i)}(i),
     nz = SVector{length(nz)}(nz), ν = SVector{length(ν)}(ν), closure)

# A reaction's state change, by applying its affect to a base state of `x`.
function _state_change(r, ns, ni, x)
    u, w = fill(x, ns), fill(x, ni)
    r.affect!(u, w)
    return u .- x, w .- x
end

# Affine in the state: a(u₁) + a(u₂) = a(u₁ + u₂) + a(0), at two fixed points, with
# the reaction's pending-debit counters read as zero when it has them.
function _check_affine(r, p, ns, ni, closure = nothing)
    u1, w1 = collect(1.0:ns) .* 0.7, collect(1.0:ni) .* 1.3
    u2, w2 = reverse(u1) .+ 2.0, reverse(w1) .+ 0.5
    a(u, w) = r.rate(_zeroed(u, closure), p, 0.0, w)
    lhs = a(u1, w1) + a(u2, w2)
    rhs = a(u1 + u2, w1 + w2) + a(zeros(ns), zeros(ni))
    return isapprox(lhs, rhs; rtol = 1e-12, atol = 1e-300)
end

_zeroed(u, ::Nothing) = u
_zeroed(u, z::_Zeroed) = (v = copy(u); v[collect(z.pos)] .= 0; v)

states(m::MeanField) = m.names
parameters(m::MeanField) = m.params
formalism(::MeanField) = :ode
inference_mode(::MeanField) = :differentiable
coupling(m::MeanField) = m.edges
rebuilt_params(m::MeanField) = m.rebuilt
module_id(m::MeanField) = m.id

"""
    dynamics(u, p, t, m::MeanField)

`Σ_r a_r(u) · ν_r`, each propensity read from its member's own closure at the
member's slices of the mean state and the group's parameters.
"""
function dynamics(u, p, t, m::MeanField{N}) where {N}
    T = promote_type(eltype(u), eltype(p))
    du = zeros(MVector{N, T})
    _add_terms!(du, u, p, t, m.kernel)
    return SVector{N, T}(du)
end

# The reactions in order, each adding a_r · ν_r over ν_r's nonzeros. Unrolled at
# compile time: the terms differ in type, and inference does not follow a
# recursion over a tuple this long (52 on the reduced model), so the recursion
# dispatched and copied the tuple's tail at each level (KIM-99).
@generated function _add_terms!(du, u, p, t, ks::Tuple)
    calls = [:(_add_term!(du, u, p, t, ks[$r])) for r in 1:fieldcount(ks)]
    return quote
        $(calls...)
        return du
    end
end

@inline function _add_term!(du, u, p, t, k)
    a = k.rate(_closed(u[k.s], u, k.closure), p[k.p], t, u[k.i])
    for j in eachindex(k.nz)
        du[k.nz[j]] += a * k.ν[j]
    end
    return nothing
end

function reduction_notes(m::MeanField)
    ids = join(string.(module_id.(m.members)), ", ")
    # Exact only with no closure: a role's reactions are not first order, and its
    # note below says what its closure drops.
    exact = isempty(m.roles) ?
            "The network is first order, so given the rate constants the means are exact. " :
            "Given the rate constants the means are exact except where a closure below " *
            "approximates a reaction that is not first order. "
    own = Any[
        :formalism => "$(ids) run as their mean equations ($(m.id)). " * exact *
            "What is dropped is cell-to-cell variation: a nonlinear module fed these " *
            "means sees the Jensen gap (spec/phases/approximate-method.md §3).",
        :coarse_drain => "$(m.id)'s counters accrue the expected drain continuously, " *
            "not in whole events.",
    ]
    for r in m.roles
        push!(own, :formalism => _role_note(r, m.id))
    end
    return vcat(own, reduce(vcat, (reduction_notes(mem) for mem in m.members); init = Any[]))
end

"""
    gene_expression_mean_field(; genes = read_transcription_genes(), edges = :declared, kwargs...)

The reduced syn3A model's gene expression as one [`MeanField`](@ref) module:
transcription, decay and translation, built with `kwargs` (for example the
drain's `clip`) and cut to `genes`, as `m0_models` cuts them.
"""
function gene_expression_mean_field(; genes = read_transcription_genes(),
                                    edges::Symbol = :declared, kwargs...)
    genes = collect(TranscriptionGene, genes)
    return MeanField(AbstractSubModel[CoreATranscription(; genes, kwargs...),
                                      CoreATranscriptDecay(; genes, kwargs...),
                                      CoreATranslation(; genes, kwargs...)];
                     edges, id = :GeneExpressionMeanField)
end

_role_note(r::SiteBinding, id) = r.closure === :ca ?
    "$(id): E[$(r.protein)·site] is closed conservation-aware, (E[total] − bound)·E[site], " *
    "exact only while the total is deterministic (KIM-243, route R1)" :
    "$(id): E[$(r.protein)·site] is closed as the product of means, E[$(r.protein)]·E[site], " *
    "which drops their covariance (KIM-243, route R1)"
_role_note(r::PendingDebits, id) =
    "$(id): the propensity's pending debits ($(join(string.(r.counters), ", "))) read as " *
    "zero, since the mean field debits every firing continuously; route (ii) reads the " *
    "pools live, a product of means at every instant (KIM-243, route R1)"

"""
    mean_field_roles(m; closure = :ca) -> Vector

The closure roles a `:jump` module's reactions take in a mean field (KIM-243): the
M13 origin walk's DnaA × site reactions ([`SiteBinding`](@ref), under `closure`,
`:ca` or `:pm`) and jump charging's pending debits ([`PendingDebits`](@ref)).
Every other module takes none. The roles name states, so a composition with other
modules (the whole cell's, KIM-233) declares its own the same way.
"""
mean_field_roles(::AbstractSubModel; closure::Symbol = :ca) = MeanFieldRole[]

function mean_field_roles(m::DnaAOriginWalk; closure::Symbol = :ca)
    n = m.sites
    ic(s) = only(q.value for q in m.params if q.name === Symbol(s, "0"))
    tail = gene_state(M13_FORK_GENES[2])
    # The DnaA bound at initiation (n) stay with the fork and then with the second
    # copied gene; while a site is occupied the forks are 0 and that gene holds its
    # initial copy, which the offset cancels.
    held = [M13_FORKS[1] => n, M13_FORKS[2] => n, tail => n]
    return MeanFieldRole[SiteBinding(M13_DNAA, [m13_origin_state(i) for i in 0:(n - 1)];
                                     held, offset = -n * ic(tail), closure)]
end

mean_field_roles(m::TrnaChargingJump; closure::Symbol = :ca) =
    MeanFieldRole[PendingDebits(states(m))]

export MeanField, gene_expression_mean_field, SiteBinding, PendingDebits, mean_field_roles,
       site_binding_total

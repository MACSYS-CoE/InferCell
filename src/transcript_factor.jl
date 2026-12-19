"""
The exact transcript factor of track B's approximate likelihood
(spec/phases/approximate-method.md, task B1).

Each gene's transcript count is a birth-death chain observed exactly every 60 s.
The rate constants are piecewise constant, and they change at 60m − 1 s on the
jump clock, since `handshake_step!` rebuilds before the jump step. So window m
runs its first 59 s at the constants `R_{m−1}` and its last second at `R_m`, and
its factor is

```
L_g,m = [ P_{k_{g,m−1}, μ_g}(59) · P_{k_{g,m}, μ_g}(1) ] (y_{m−1}, y_m)
```

the same product the cSMC's particle weights estimate (`window_log_weight`). It
is evaluated here by propagating a row vector through the uniformised chain, so
it costs a few tridiagonal products per window and never forms a matrix.

The factor has to be differentiable, since track B samples it with NUTS. Nothing
in it branches on a rate. The cap is fixed per dataset from the largest birth
rate the prior allows, and the number of uniformisation terms is set from the
primal rate alone, so a dual number only carries through arithmetic.
"""

"""
    TranscriptFactor(y0, y; kmax, μmin, τ = 60, switch = 1, tol = 1e-12)

One cell's transcripts, ready for [`transcript_loglik`](@ref). `y0` holds each
gene's count at t = 0 and `y` its observed counts, genes × windows. Windows are
`τ` long, and the rate constants change `switch` before each window's end.

Each gene's cap is fixed here, once, as the smallest at or above
[`bridge_cap`](@ref) at which [`truncation_mass`](@ref) over `τ` from the
gene's largest count is below `tol` at birth rate `kmax` and death rate
`μmin`, the corner of the prior's support where truncation is worst. Either may
be a scalar or one value per gene. [`transcript_loglik`](@ref) refuses rates
outside that corner, where the cap was not checked.
"""
struct TranscriptFactor
    y0::Vector{Int}
    y::Matrix{Int}
    caps::Vector{Int}
    kmax::Vector{Float64}
    μmin::Vector{Float64}
    τ::Float64
    switch::Float64

    function TranscriptFactor(y0::AbstractVector{<:Integer}, y::AbstractMatrix{<:Integer};
                              kmax, μmin, τ::Real = 60.0, switch::Real = 1.0,
                              tol::Real = 1e-12)
        G = size(y, 1)
        length(y0) == G || throw(DimensionMismatch(
            "y0 has $(length(y0)) genes and y has $G"))
        all(>=(0), y0) && all(>=(0), y) ||
            throw(ArgumentError("transcript counts must be non-negative"))
        0 < switch < τ || throw(ArgumentError("switch must lie in (0, τ), got $switch"))
        kmaxs = _per_gene(kmax, G, :kmax)
        μmins = _per_gene(μmin, G, :μmin)
        caps = map(1:G) do g
            top = max(y0[g], maximum(view(y, g, :); init = 0))
            adequate_cap(kmaxs[g], μmins[g], τ, top; floor = bridge_cap(top), tol = tol)
        end
        new(Vector{Int}(y0), Matrix{Int}(y), caps, kmaxs, μmins, Float64(τ), Float64(switch))
    end
end

function _per_gene(x, G, name)
    xs = x isa Real ? fill(Float64(x), G) : Float64.(collect(x))
    length(xs) == G || throw(DimensionMismatch("$name has $(length(xs)) entries for $G genes"))
    return xs
end

"""
    transcript_loglik(f, k, μ) -> Real
    transcript_loglik(fs, k, μ) -> Real

The exact log-likelihood of one cell's transcripts `f`, or the sum over cells
`fs`, given the birth rates `k` and the per-transcript death rates `μ`.

`k` is genes × (windows + 1). Column j holds the constants in effect from the
start of window j, `R_{j−1}`: window m runs at `k[:, m]` until `switch` before
its end and at `k[:, m + 1]` after. `μ` has one entry per gene,
`krnadeg / len_g`, and is constant. Both may be dual numbers. A birth rate
above the factor's `kmax`, or a death rate below its `μmin`, is an error: the
cap's truncation was checked only inside those bounds.
"""
function transcript_loglik(f::TranscriptFactor, k::AbstractMatrix, μ::AbstractVector)
    _check_rates(f, k, μ)
    T = float(promote_type(eltype(k), eltype(μ)))
    return _cell_loglik(f, _pieces(k)..., μ, nothing, T)
end

# Window m's two pieces from one matrix of constants: `k[:, m]` until the switch and
# `k[:, m + 1]` after.
_pieces(k::AbstractMatrix) = (view(k, :, 1:(size(k, 2) - 1)), view(k, :, 2:size(k, 2)))

"""
    transcript_loglik(f, k0, k1, μ) -> Real
    transcript_loglik(fs, k0, k1, μ) -> Real

As above, with each window's two pieces given their own birth rates (KIM-243):
`k0` and `k1` are genes × windows, and window m runs at `k0[:, m]` until `switch`
before its end and at `k1[:, m]` after. With `k0 = k[:, 1:M]` and
`k1 = k[:, 2:M+1]` it is the method above. Route R1 on M13 passes rates scaled by
each piece's mean gene copy number ([`route_dosage`](@ref)).
"""
function transcript_loglik(f::TranscriptFactor, k0::AbstractMatrix, k1::AbstractMatrix,
                           μ::AbstractVector)
    _check_rates(f, k0, k1, μ)
    T = float(promote_type(eltype(k0), eltype(k1), eltype(μ)))
    return _cell_loglik(f, k0, k1, μ, nothing, T)
end

# The sum over cells, in the order and by the `sum` the single-cell method's callers
# used, with each window's distribution computed once per (gene, window, starting
# count, cap) and shared by every cell that has it: the rates are the same for every
# cell, so the shared vector is the one each cell computed for itself (KIM-99).
function transcript_loglik(fs::AbstractVector{TranscriptFactor}, k::AbstractMatrix, μ::AbstractVector)
    shared = all(f -> f.τ == first(fs).τ && f.switch == first(fs).switch, fs)
    T = float(promote_type(eltype(k), eltype(μ)))
    cache = shared ? Dict{NTuple{4, Int}, Vector{T}}() : nothing
    buf1 = T[]
    buf2 = T[]
    k0, k1 = _pieces(k)
    return sum(f -> (_check_rates(f, k, μ); _cell_loglik(f, k0, k1, μ, cache, T, buf1, buf2)), fs)
end

function transcript_loglik(fs::AbstractVector{TranscriptFactor}, k0::AbstractMatrix,
                           k1::AbstractMatrix, μ::AbstractVector)
    shared = all(f -> f.τ == first(fs).τ && f.switch == first(fs).switch, fs)
    T = float(promote_type(eltype(k0), eltype(k1), eltype(μ)))
    cache = shared ? Dict{NTuple{4, Int}, Vector{T}}() : nothing
    buf1 = T[]
    buf2 = T[]
    return sum(f -> (_check_rates(f, k0, k1, μ); _cell_loglik(f, k0, k1, μ, cache, T, buf1, buf2)), fs)
end

function _cell_loglik(f::TranscriptFactor, k0, k1, μ, cache, ::Type{T},
                      buf1::Vector{T} = T[], buf2::Vector{T} = T[]) where {T}
    G, M = size(f.y)
    s = zero(T)
    for g in 1:G, m in 1:M
        a = m == 1 ? f.y0[g] : f.y[g, m - 1]
        v = cache === nothing ? _window_distribution(f, g, a, k0[g, m], k1[g, m], μ[g], buf1, buf2) :
            get!(() -> _window_distribution(f, g, a, k0[g, m], k1[g, m], μ[g], buf1, buf2), cache,
                 (g, m, a, f.caps[g]))
        s += log(v[f.y[g, m] + 1])
    end
    return s
end

function _check_rates(f::TranscriptFactor, k::AbstractMatrix, μ::AbstractVector)
    G, M = size(f.y)
    size(k) == (G, M + 1) || throw(DimensionMismatch(
        "k is $(size(k)); it needs one row per gene and windows + 1 = $(M + 1) columns"))
    length(μ) == G || throw(DimensionMismatch("μ has $(length(μ)) entries for $G genes"))
    for g in 1:G
        _primal(μ[g]) >= f.μmin[g] || throw(ArgumentError(
            "gene $g's death rate $(_primal(μ[g])) is below the μmin $(f.μmin[g]) its cap was sized for"))
        for j in 1:(M + 1)
            _primal(k[g, j]) <= f.kmax[g] || throw(ArgumentError(
                "gene $g's birth rate $(_primal(k[g, j])) is above the kmax $(f.kmax[g]) its cap was sized for"))
        end
    end
    return nothing
end

# The two-piece form's check: the same bounds, on genes × windows for each piece.
function _check_rates(f::TranscriptFactor, k0::AbstractMatrix, k1::AbstractMatrix,
                      μ::AbstractVector)
    G, M = size(f.y)
    size(k0) == size(k1) == (G, M) || throw(DimensionMismatch(
        "k0 is $(size(k0)) and k1 $(size(k1)); each needs one row per gene and one " *
        "column per window, $((G, M))"))
    _check_rates(f, hcat(k0, k1[:, end]), μ)
    for g in 1:G, j in 1:M
        _primal(k1[g, j]) <= f.kmax[g] || throw(ArgumentError(
            "gene $g's birth rate $(_primal(k1[g, j])) is above the kmax $(f.kmax[g]) its cap was sized for"))
    end
    return nothing
end

# Gene g's count distribution at a window's end, from count `a` at its start,
# at `k0` until `switch` before the end and `k1` after: e_aᵀ P_{k0}(τ − s) P_{k1}(s).
function _window_distribution(f::TranscriptFactor, g, a, k0, k1, μ)
    T = float(promote_type(typeof(k0), typeof(k1), typeof(μ)))
    n = f.caps[g] + 1
    return _window_distribution(f, g, a, k0, k1, μ, Vector{T}(undef, n), Vector{T}(undef, n))
end

# Reuse caller-owned scratch buffers `buf1` and `buf2` across windows/cells so only
# the returned distribution vector `res` allocates (avoiding the ~105 GiB of temporary
# uniformisation vectors that triggered heavy Julia 1.11 GC in KIM-194).
function _window_distribution(f::TranscriptFactor, g, a, k0, k1, μ,
                              buf1::Vector{T}, buf2::Vector{T}) where {T}
    cap = f.caps[g]
    n = cap + 1
    length(buf1) < n && resize!(buf1, n)
    length(buf2) < n && resize!(buf2, n)
    res = Vector{T}(undef, n)
    @inbounds for i in 1:n
        buf1[i] = zero(T)
    end
    @inbounds buf1[a + 1] = one(T)
    _propagate!(buf2, buf1, res, k0, μ, cap, f.τ - f.switch)
    _propagate!(res, buf2, buf1, k1, μ, cap, f.switch)
    return res
end

# vᵀ exp(Q t) by uniformisation, for the chain with births `k` below `cap` and
# deaths `μ·c`. The rate Λ = k + μ·cap bounds every exit rate, so each step's
# matrix I + Q/Λ is non-negative and the series has no cancellation. The term
# count depends only on the primal Λt, so derivatives pass through untouched.
function _propagate(v::AbstractVector, k, μ, cap::Int, t::Float64)
    T = float(promote_type(eltype(v), typeof(k), typeof(μ)))
    n = cap + 1
    cur = Vector{T}(undef, n)
    @inbounds for i in 1:n
        cur[i] = v[i]
    end
    out = Vector{T}(undef, n)
    nxt = Vector{T}(undef, n)
    return _propagate!(out, cur, nxt, k, μ, cap, t)
end

# In-place uniformisation writing `cur[1:cap+1]ᵀ exp(Q t)` into `out[1:cap+1]`,
# ping-ponging `cur` and `nxt` as scratch with zero heap allocations inside the loop.
# `out`, `cur`, and `nxt` must be distinct arrays of length at least `cap + 1`.
function _propagate!(out::Vector{T}, cur::Vector{T}, nxt::Vector{T},
                     k, μ, cap::Int, t::Float64) where {T}
    nlen = cap + 1
    Λ = k + μ * cap
    if !(_primal(Λ) > 0)
        @inbounds for i in 1:nlen
            out[i] = cur[i]
        end
        return out
    end
    invΛ = inv(Λ)
    k_Λ = k * invΛ
    μ_Λ = μ * invΛ
    one_minus_k = 1 - k_Λ
    λ = Λ * t
    logλ = log(λ)
    nterms = _poisson_terms(_primal(λ))
    logw = -λ
    w0 = exp(logw)
    @inbounds for i in 1:nlen
        out[i] = w0 * cur[i]
    end
    for n in 1:nterms
        _uniform_step!(nxt, cur, k_Λ, μ_Λ, one_minus_k, cap)
        cur, nxt = nxt, cur
        logw += logλ - log(Float64(n))
        wn = exp(logw)
        @inbounds for i in 1:nlen
            out[i] += wn * cur[i]
        end
    end
    return out
end

# One uniformised step, vᵀ(I + Q/Λ), written into `w[1:cap+1]` using Q's tridiagonal
# form: count c gains from c − 1 by a birth and from c + 1 by a death, and loses at
# its exit rate. Pre-divided rates k_Λ = k/Λ and μ_Λ = μ/Λ avoid inner-loop divisions.
@inline function _uniform_step!(w::AbstractVector, v::AbstractVector,
                                k_Λ, μ_Λ, one_minus_k, cap::Int)
    if cap == 0
        @inbounds w[1] = v[1]
        return w
    end
    @inbounds begin
        w[1] = v[1] * one_minus_k + v[2] * μ_Λ
        for c in 1:(cap - 1)
            w[c + 1] = v[c + 1] * (one_minus_k - μ_Λ * c) + v[c] * k_Λ + v[c + 2] * (μ_Λ * (c + 1))
        end
        w[cap + 1] = v[cap + 1] * (1 - μ_Λ * cap) + v[cap] * k_Λ
    end
    return w
end

function _uniform_step(v::AbstractVector, k, μ, cap::Int, Λ)
    invΛ = inv(Λ)
    k_Λ = k * invΛ
    μ_Λ = μ * invΛ
    w = similar(v, promote_type(eltype(v), typeof(k), typeof(μ), typeof(Λ)))
    return _uniform_step!(w, v, k_Λ, μ_Λ, 1 - k_Λ, cap)
end

# Enough Poisson(λ) terms that the tail beyond is far below 1e-16: the mean
# plus 12 standard deviations, plus a margin for small λ.
_poisson_terms(λ::Real) = ceil(Int, λ + 12 * sqrt(λ) + 30)

_primal(x::Real) = x
_primal(x::ForwardDiff.Dual) = _primal(ForwardDiff.value(x))

# ---------------------------------------------------------------------------------------
# The factor's gradient in its rates (KIM-234, from KIM-228's `pool_gradient.jl`)

struct _TranscriptWindowTag end

"""
    transcript_rate_gradient(fs, k, μ; workers = 1) -> (value, dk, dμ)

The factor's value over the cells `fs`, as `transcript_loglik(fs, k, μ)` gives it, with
its gradient in the birth rates `dk` (genes × (windows + 1), like `k`) and in the death
rates `dμ` (one per gene).

Window m of gene g reads g's rates only through `k[g, m]`, `k[g, m + 1]` and `μ[g]`, so
one pass per (gene, window, start count, cap) with a dual of width 3 gives every partial,
whatever the number of parameters upstream of the rates (KIM-228). That pass is shared
across cells as `transcript_loglik`'s cache shares it. Genes are spread over `workers`
tasks and summed in gene order, so every `workers` gives the same bits. The value is
summed gene by gene, not cell by cell, so it agrees with `transcript_loglik` to rounding.
"""
function transcript_rate_gradient(fs::AbstractVector{TranscriptFactor}, k::AbstractMatrix{<:Real},
                                  μ::AbstractVector{<:Real}; workers::Integer = 1)
    isempty(fs) && throw(ArgumentError("no cells"))
    for f in fs
        _check_rates(f, k, μ)
    end
    G = size(k, 1)
    all(f -> size(f.y, 1) == G, fs) || throw(DimensionMismatch("the cells hold different numbers of genes"))
    shared = all(f -> f.τ == first(fs).τ && f.switch == first(fs).switch, fs)
    out = Vector{Tuple{Float64, Vector{Float64}, Float64}}(undef, G)
    W = clamp(workers, 1, G)
    if W == 1
        for g in 1:G
            out[g] = _gene_rate_gradient(fs, g, k, μ[g], shared)
        end
    else
        @sync for c in 1:W
            Threads.@spawn for g in c:W:G
                out[g] = _gene_rate_gradient(fs, g, k, μ[g], shared)
            end
        end
    end
    value = foldl(+, (o[1] for o in out))
    dk = reduce(vcat, [permutedims(o[2]) for o in out])
    dμ = [o[3] for o in out]
    return (value = value, dk = dk, dμ = dμ)
end

# Gene g's term over all cells: its value, ∂/∂k[g, :] and ∂/∂μ_g.
function _gene_rate_gradient(fs, g, k, μg, shared::Bool)
    M = size(k, 2) - 1
    D = ForwardDiff.Dual{_TranscriptWindowTag, Float64, 3}
    k0 = [D(Float64(k[g, m]), ForwardDiff.Partials((1.0, 0.0, 0.0))) for m in 1:M]
    k1 = [D(Float64(k[g, m + 1]), ForwardDiff.Partials((0.0, 1.0, 0.0))) for m in 1:M]
    μd = D(Float64(μg), ForwardDiff.Partials((0.0, 0.0, 1.0)))
    cache = Dict{NTuple{3, Int}, Vector{D}}()
    buf1 = D[]
    buf2 = D[]
    val = 0.0
    gk = zeros(M + 1)
    gμ = 0.0
    for f in fs
        cap = f.caps[g]
        for m in 1:M
            a = m == 1 ? f.y0[g] : f.y[g, m - 1]
            v = shared ? get!(() -> _window_distribution(f, g, a, k0[m], k1[m], μd, buf1, buf2), cache, (m, a, cap)) :
                _window_distribution(f, g, a, k0[m], k1[m], μd, buf1, buf2)
            t = log(v[f.y[g, m] + 1])
            val += ForwardDiff.value(t)
            p = ForwardDiff.partials(t)
            gk[m] += p[1]
            gk[m + 1] += p[2]
            gμ += p[3]
        end
    end
    return (val, gk, gμ)
end

"""
    transcript_pool_gradient(dk, rate, P) -> Matrix

The factor's gradient in pool inputs, from its gradient in the rates `dk` (genes ×
switches, from `transcript_rate_gradient`): `rate(g, j, p)` is gene g's birth rate at
switch j when the pools there are the vector `p`, and `P[j]` the pools at switch j.
Column j of the result is Σ_g dk[g, j] · ∇_p rate(g, j, P[j]). The rate law is the
caller's: the full cell's is not the reduced model's.
"""
function transcript_pool_gradient(dk::AbstractMatrix, rate, P::AbstractVector{<:AbstractVector})
    G, J = size(dk)
    length(P) == J || throw(DimensionMismatch("$(length(P)) pool switches for $J rate switches"))
    out = zeros(length(first(P)), J)
    for j in 1:J, g in 1:G
        out[:, j] .+= dk[g, j] .* ForwardDiff.gradient(p -> rate(g, j, p), P[j])
    end
    return out
end

export TranscriptFactor, transcript_loglik

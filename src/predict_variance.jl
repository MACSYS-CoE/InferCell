# The variance split on the crossed matrix (KIM-66): the variance of the
# population mean μ under one of a prediction's weight sets, and its nested
# splits between the inferred θ_I (rows) and the held θ_H (columns), in both
# orders (dev/notes/2026-10-29-cut-predictive-distribution.md §5.2).
#
# Every moment is a weighted U-statistic: a product of two μ̂ enters only when
# the two come from different draws of what is being averaged over, so the cell
# noise ε, which is independent between pairs, cancels from every product. The
# one diagonal term, E[μ²], has its noise τ = σ̂²/n removed. Without a mask the
# estimates are unbiased. Under V the weights are ratio estimates of the
# conditioned law, biased at O(1/K); dev/scripts/variance_split_check_kim66.jl
# measures that bias on a known split.

# Σ over pairs of entries in distinct rows and distinct columns of z_i z_j, from
# the row and column sums: every pair, less those sharing a row or a column,
# plus those sharing both (each entry with itself), which were taken twice.
_offpairs(z) = sum(z)^2 - sum(abs2, sum(z; dims = 2)) - sum(abs2, sum(z; dims = 1)) +
               sum(abs2, z)
_offrows(z) = sum(z)^2 - sum(abs2, sum(z; dims = 2))       # distinct rows only
_offcols(z) = sum(z)^2 - sum(abs2, sum(z; dims = 1))       # distinct columns only

# E[c²] for the conditional mean c along each row (or column): within each line,
# a product of two distinct entries, weighted by the line's mass. A line needs
# two entries with weight. Returns the estimate and the lines it used.
function _line_second_moment(z, w, dims)
    num = vec(sum(z; dims) .^ 2 .- sum(abs2, z; dims))
    den = vec(sum(w; dims) .^ 2 .- sum(abs2, w; dims))
    mass = vec(sum(w; dims))
    use = den .> 0
    any(use) || return NaN, 0
    return sum(mass[use] .* num[use] ./ den[use]) / sum(mass[use]), count(use)
end

"""
    variance_split(p::Prediction; weights = first(keys(p.weights))) -> NamedTuple

The variance of the population mean μ under the weight set `weights` of the
prediction `p` (`:uniform`, or `:per_theta_I` or `:joint` under V), and its nested
splits between the inferred parameters θ_I (the rows) and the held θ_H (the
columns), in both orders (dev/notes/2026-10-29-cut-predictive-distribution.md
§5.2):

```text
I first:  Var[μ] = Var_I[ E(μ | θ_I) ] + E_I[ Var(μ | θ_I) ]
H first:  Var[μ] = Var_H[ E(μ | θ_H) ] + E_H[ Var(μ | θ_H) ]
```

Each moment is a weighted U-statistic on the matrix of μ̂, centred first on its
weighted mean, so the split does not depend on where μ sits. A product of two μ̂
enters only when they come from distinct draws of what is averaged over, so the
cells' Monte Carlo noise cancels from it. The one diagonal term, E[μ²], has the
noise τ = σ̂²/n removed. The crossed design's shared columns then bias nothing.
Without a mask (`:uniform`) every estimate is unbiased. Under V the weights are
ratio estimates of the conditioned law, biased at O(1/K).
`dev/scripts/variance_split_check_kim66.jl` measures that bias on known splits,
and M4's freeze entry records the result.

Returns:
- `total`: Var[μ];
- `i_first = (; between, within)`: Var_I[E(μ | θ_I)] and E_I[Var(μ | θ_I)];
- `h_first = (; between, within)`: Var_H[E(μ | θ_H)] and E_H[Var(μ | θ_H)];
- `held_share = (; i_first, h_first)`: the held parameters' share of `total` in
  each order: `i_first.within / total`, the held parameters with their
  interaction, and `h_first.between / total`, their first-order effect. The gap
  between the orders, `gap = h_first.within − i_first.between`, is the
  interaction plus any dependence V induced. It is taken from the components
  before they are clipped at 0, so it matches the reported ones only when
  nothing is `flagged`;
- `mc`: the noise removed, Σ w τ;
- `flagged`: which of the five components came out negative. Each is reported
  as 0, as the note asks;
- `mc_undefined`: true when no weighted hybrid pair has two finished cells, as
  at `n_cells = 1`. Then σ̂² does not exist, so `total` and both `within` terms
  are NaN. The two `between` terms do not need it;
- `dropped`: the weighted pairs left out because they had under two finished
  cells while others had two, so that one such pair does not blank the split.
  Leaving them out changes the weights as a missing μ̂ does, and they are
  counted here, not hidden;
- `rows` and `columns`: with both groups drawn, the lines with two weighted
  entries that the conditional second moments used; with one, the lines of the
  drawn group that carry weight. `pairs` is the number of weighted pairs;
- `inferred_varies` and `held_varies`: whether each group is drawn. θ_H is
  drawn only with completion and at least two held draws, and θ_I only at two
  or more rows. A group that is not drawn takes no share: its `between` term is 0.

Pairs with no finished run carry no μ̂, so they leave the weights. For the mean
field, τ = 0.
"""
function variance_split(p::Prediction; weights::Symbol = first(keys(p.weights)))
    haskey(p.weights, weights) || throw(ArgumentError(
        "this prediction has weight sets $(keys(p.weights)), not :$weights"))
    τ = _stochastic(p.forward) ? p.sigma2 ./ p.n_ok : zeros(size(p.mu))
    return (; weights, _variance_split(p.mu, τ, p.weights[weights]; held = !isempty(p.held))...)
end

# The split on a matrix of μ̂ with noise τ and weights w0, θ_I down the rows and
# θ_H across the columns; `held` says whether the columns are θ_H draws at all.
function _variance_split(mu::AbstractMatrix, τ::AbstractMatrix, w0::AbstractMatrix;
                         held::Bool)
    M, K = size(mu)
    ok = isfinite.(mu)
    # A pair with under two finished cells has no τ, so its noise cannot be taken
    # out of E[μ²]. If other pairs have one, it leaves the weights and is counted.
    weighted = ok .& (w0 .> 0)
    lacks = weighted .& .!isfinite.(τ)
    dropped = any(lacks) && any(weighted .& .!lacks) ? count(lacks) : 0
    dropped > 0 && (ok = ok .& .!lacks)
    w = w0 .* ok
    W = sum(w)
    W > 0 || throw(ArgumentError("the weight set weighs no pair with a finite μ̂"))
    w = w ./ W
    # Centred on the weighted mean first. Under a mask the U-statistics' pair
    # weights are not `w`'s, so they are not invariant to a shift of μ, and a
    # mean far from zero (Q in particles) would swamp its variance. Without a
    # mask they are invariant, and centring changes nothing.
    y = ifelse.(ok, mu, 0.0)
    y = ifelse.(ok, y .- sum(w .* y), 0.0)
    z = w .* y
    mc_undefined = any(!isfinite(τ[i]) for i in eachindex(w) if w[i] > 0)
    mc = mc_undefined ? NaN : sum(w[i] * τ[i] for i in eachindex(w) if w[i] > 0)
    m2 = sum(w[i] * y[i]^2 for i in eachindex(w) if w[i] > 0) - mc

    rows_vary = M >= 2
    cols_vary = held && K >= 2
    rows_vary || cols_vary || throw(ArgumentError(
        "one row and no held draws: nothing varies, so there is no variance to split"))
    # (E μ)², from products of entries independent in every group that varies.
    sq = rows_vary && cols_vary ? _offpairs(z) / _offpairs(w) :
         rows_vary ? _offrows(z) / _offrows(w) : _offcols(z) / _offcols(w)
    total = m2 - sq
    if rows_vary && cols_vary
        c2, nr = _line_second_moment(z, w, 2)          # along rows: θ_I fixed
        d2, nc = _line_second_moment(z, w, 1)          # along columns: θ_H fixed
        a, c = c2 - sq, d2 - sq
    elseif rows_vary
        a, c, nr, nc = total, 0.0, count(>(0), sum(w; dims = 2)), 0
    else
        a, c, nr, nc = 0.0, total, 0, count(>(0), sum(w; dims = 1))
    end
    b, d = total - a, total - c
    clip(x) = max(x, 0.0)          # max propagates NaN
    t = clip(total)
    return (; total = t, i_first = (; between = clip(a), within = clip(b)),
            h_first = (; between = clip(c), within = clip(d)),
            held_share = (; i_first = clip(b) / t, h_first = clip(c) / t),
            gap = d - a, mc,
            flagged = (; total = total < 0, i_between = a < 0, i_within = b < 0,
                       h_between = c < 0, h_within = d < 0),
            mc_undefined, dropped, rows = nr, columns = nc, pairs = count(>(0), w),
            inferred_varies = rows_vary, held_varies = cols_vary)
end

export variance_split

# ---------------------------------------------------------------------------------
# First-order indices from given data (KIM-186; spec/prereg/kim-180.md §4 with its
# Amendment 1). A prior predictive gives N draws of inputs u (one row per draw, one
# column per constant) and an output T per draw, with v the Monte Carlo variance of
# each draw's T over its cells. Nothing here knows about cells, organisms or widths.
#
# A bootstrap replicate is a vector of multiplicities over the N rows. A row drawn
# twice enters twice: its copies are sorted next to each other and may fall in two
# bins. Every estimator below takes the multiplicities, so the full sample and its
# replicates go through the same code.

_bin_of(r, N, B) = fld((r - 1) * B, N) + 1     # r-th smallest of N in B bins of N/B

# Weighted mean and variance (ddof 0) over the rows with multiplicity m.
function _wmoments(x, m, N)
    μ = 0.0
    @inbounds for j in eachindex(x)
        μ += m[j] * x[j]
    end
    μ /= N
    s = 0.0
    @inbounds for j in eachindex(x)
        s += m[j] * (x[j] - μ)^2
    end
    return μ, s / N
end

# S_i for every column, into S. `ord` holds each column's stable sort order.
# Returns V = Var(T) − mean(v) over the replicate.
function _binned_S!(S, ord, T, v, m, B)
    N = sum(m)
    N > B || throw(ArgumentError("need more rows than bins (N = $N, bins = $B)"))
    tm, tv = _wmoments(T, m, N)
    vm, _ = _wmoments(v, m, N)
    V = tv - vm
    sums, sqs, cnts = zeros(B), zeros(B), zeros(Int, B)
    @inbounds for i in axes(ord, 2)
        fill!(sums, 0.0); fill!(sqs, 0.0); fill!(cnts, 0)
        r = 0
        for j in view(ord, :, i)
            t = T[j] - tm
            for _ in 1:m[j]
                r += 1
                b = _bin_of(r, N, B)
                sums[b] += t; sqs[b] += t * t; cnts[b] += 1
            end
        end
        between, within = 0.0, 0.0
        for b in 1:B
            mb = sums[b] / cnts[b]
            between += cnts[b] * mb^2          # T is centred, so (T̄_b − T̄)² = mb²
            within += sqs[b] - cnts[b] * mb^2
        end
        S[i] = (between / N - (B - 1) / N * within / (N - B)) / V
    end
    return V
end

_column_orders(U) = reduce(hcat, (sortperm(view(U, :, i); alg = MergeSort) for i in axes(U, 2)))

function _check_design(U, T, v)
    size(U, 1) == length(T) == length(v) || throw(DimensionMismatch(
        "U has $(size(U, 1)) rows, T $(length(T)) and v $(length(v))"))
    all(isfinite, U) && all(isfinite, T) && all(isfinite, v) ||
        throw(ArgumentError("U, T and v must be finite"))
end

"""
    first_order_indices(U, T, v; bins = 20) -> (; S, V)

First-order indices of T in each column of U by the given-data binning estimator
(`spec/prereg/kim-180.md` §4.1–4.2). For each column i the N rows are sorted by
`U[:, i]` and split into `bins` bins of equal count (sizes differ by at most one
when `bins` does not divide N), and

```text
S_i = [Σ_b (n_b/N)(T̄_b − T̄)² − ((bins − 1)/N)·W_i] / V,    V = Var(T) − mean(v),
```

with W_i the pooled within-bin variance (divisor N − bins) and Var(T) the variance
with divisor N. The second term removes the between-bin variance that noise alone
gives. `v` is each row's Monte Carlo variance of T; pass zeros if T has none.
"""
function first_order_indices(U::AbstractMatrix, T::AbstractVector, v::AbstractVector;
                             bins::Integer = 20)
    _check_design(U, T, v)
    S = zeros(size(U, 2))
    V = _binned_S!(S, _column_orders(U), T, v, ones(Int, length(T)), bins)
    return (; S, V)
end

"""
    first_order_bootstrap(U, T, v; bins = 20, reps = 1000, rng) -> (; S, V, mults)

The bootstrap over rows of [`first_order_indices`](@ref) (`prereg/kim-180` §4.2): each
replicate resamples the N rows with replacement, carries each row's T and v, and
recomputes V and every S_i on the resample. Returns `S`, a `reps × P` matrix, `V`,
one value per replicate, and `mults`, the `N × reps` multiplicities, so that other
estimators can use the same replicates. The SE of S_i is `std(S[:, i])`, and the SE of
a difference is the SD of the difference within replicates (Amendment 1, item 5).

Pass `mults` (`N × reps`) instead of `rng` to use replicates drawn elsewhere, as the
tie rule's second stage does when it resamples two widths from one stream.
"""
function first_order_bootstrap(U::AbstractMatrix, T::AbstractVector, v::AbstractVector;
                               bins::Integer = 20, reps::Integer = 1000,
                               rng::Union{AbstractRNG, Nothing} = nothing,
                               mults::Union{AbstractMatrix{<:Integer}, Nothing} = nothing)
    _check_design(U, T, v)
    N, P = size(U)
    (rng === nothing) == (mults === nothing) &&
        throw(ArgumentError("pass exactly one of `rng` and `mults`"))
    if mults === nothing
        mults = zeros(Int, N, reps)
        for r in 1:reps, _ in 1:N
            mults[rand(rng, 1:N), r] += 1
        end
    end
    size(mults, 1) == N || throw(DimensionMismatch("mults has $(size(mults, 1)) rows, not $N"))
    reps = size(mults, 2)
    ord = _column_orders(U)
    S, V = zeros(reps, P), zeros(reps)
    s = zeros(P)
    for r in 1:reps
        m = view(mults, :, r)
        V[r] = _binned_S!(s, ord, T, v, m, bins)
        S[r, :] .= s
    end
    return (; S, V, mults)
end

"""
    permutation_threshold(U, T, v; bins = 20, reps = 1000, q = 0.95, rng) -> (; c, maxima)

The family-wise threshold of `prereg/kim-180` §4.3. T is permuted across the rows,
which breaks its link with U, and the largest S_i over all columns is recorded; `c`
is the `q` quantile of the `reps` maxima. Each row's v moves with its T, so V is the
same in every permutation.
"""
function permutation_threshold(U::AbstractMatrix, T::AbstractVector, v::AbstractVector;
                               bins::Integer = 20, reps::Integer = 1000, q::Real = 0.95,
                               rng::AbstractRNG)
    _check_design(U, T, v)
    N, P = size(U)
    ord = _column_orders(U)
    m, s = ones(Int, N), zeros(P)
    maxima = zeros(reps)
    for r in 1:reps
        p = randperm(rng, N)
        _binned_S!(s, ord, T[p], v[p], m, bins)
        maxima[r] = maximum(s)
    end
    return (; c = quantile(maxima, q), maxima)
end

"""
    linear_indices(U, T, v; mult = ones) -> (; L, V)

The linear part of each column's first-order index: L_i = Var(u_i)·β_i² / V, with
β_i = Cov(u_i, T)/Var(u_i). For independent inputs the closed first-order index of a
group of columns is at least the sum of their L_i, with equality when T is linear in
them, so `sum(L[g])` is a lower bound on group g's share that needs no fit.

β_i² is estimated without the noise bias of the squared estimate: with
x_j = (u_ij − ū_i)(T_j − T̄)/Var(u_i), only products x_j·x_k of distinct rows enter,

```text
β̂_i² = [(Σ_j m_j x_j)² − Σ_j m_j² x_j²] / (N² − Σ_j m_j²),
```

so copies of one row in a bootstrap replicate (`mult`) are never paired with each
other. The sample means ū_i and T̄ leave a bias of order 1/N.
"""
function linear_indices(U::AbstractMatrix, T::AbstractVector, v::AbstractVector;
                        mult::AbstractVector{<:Integer} = ones(Int, length(T)))
    _check_design(U, T, v)
    N = sum(mult)
    tm, tv = _wmoments(T, mult, N)
    vm, _ = _wmoments(v, mult, N)
    V = tv - vm
    den = N^2 - sum(abs2, mult)
    L = zeros(size(U, 2))
    @inbounds for i in axes(U, 2)
        u = view(U, :, i)
        um, uv = _wmoments(u, mult, N)
        a, b = 0.0, 0.0
        for j in eachindex(T)
            mult[j] == 0 && continue
            x = (u[j] - um) * (T[j] - tm) / uv
            a += mult[j] * x
            b += mult[j]^2 * x^2
        end
        L[i] = uv * (a^2 - b) / den / V
    end
    return (; L, V)
end

"""
    select_block(S, c; target = 0.80, cap = 25, boot, stage2 = nothing) -> NamedTuple

The block of `prereg/kim-180` §4.4–4.5, with Amendment 1 item 5.

- **Eligible:** the columns with `S_i > c`, ordered by S_i, largest first.
- **k:** the smallest top k whose S_i sum to at least `target`. If that is not reached
  within `cap`, or not at all, k = min(`cap`, number eligible) and the block is capped.
- **The tie:** the k-th and (k+1)-th eligible constants, a and b, tie if
  S_a − S_b < 2 SE, where SE is the SD over `boot` (a `reps × P` matrix of bootstrap
  S) of the difference within replicates. If the (k+1)-th is not eligible, there is
  no tie. k is not recomputed.
- **The second stage:** `stage2 = (; point, boot)`, the mean of S at the other widths
  and its replicates. If |point_a − point_b| ≥ 2 of the SD of their difference over
  `stage2.boot`, the larger is k-th. Otherwise both enter, and the block has k + 1.
  A tie with `stage2 === nothing` throws, because the rule needs it.

Returns `eligible`, `k`, `block`, `capped`, the block's `sum`, the `shortfall`
(`target` less the sum, or 0), and `tie`, which records each stage.
"""
function select_block(S::AbstractVector, c::Real; target::Real = 0.80, cap::Integer = 25,
                      boot::AbstractMatrix, stage2 = nothing)
    size(boot, 2) == length(S) || throw(DimensionMismatch("boot has $(size(boot, 2)) columns"))
    eligible = sort(findall(>(c), S); by = i -> -S[i])
    n = length(eligible)
    k0 = findfirst(>=(target), cumsum(S[eligible]))
    capped = k0 === nothing || k0 > cap
    k = capped ? min(cap, n) : k0
    block = eligible[1:k]
    tie = (; tested = false)
    if 1 <= k < n
        a, b = eligible[k], eligible[k + 1]
        d, se = S[a] - S[b], std(boot[:, a] .- boot[:, b])
        tie = (; tested = true, a, b, d, se, tied = d < 2se)
        if d < 2se
            stage2 === nothing && throw(ArgumentError(
                "constants $a and $b tie at the edge, and the rule's second stage needs `stage2`"))
            d2 = stage2.point[a] - stage2.point[b]
            se2 = std(stage2.boot[:, a] .- stage2.boot[:, b])
            resolved = abs(d2) >= 2se2
            if resolved
                block[k] = d2 > 0 ? a : b
            else
                push!(block, b)
            end
            tie = (; tie..., d2, se2, resolved)
        end
    end
    total = sum(S[block]; init = 0.0)
    return (; eligible, k, block, capped, sum = total, shortfall = max(target - total, 0.0), tie)
end

"""
    group_sums(x, groups) -> Dict

The sum of `x` over each group's columns; `groups[i]` names column i's group.
"""
group_sums(x::AbstractVector, groups::AbstractVector) =
    Dict(g => sum(x[i] for i in eachindex(x) if groups[i] == g) for g in unique(groups))

export first_order_indices, first_order_bootstrap, permutation_threshold, linear_indices,
       select_block, group_sums

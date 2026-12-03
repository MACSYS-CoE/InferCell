# KIM-229: Pareto-smoothed importance sampling (Vehtari, Simpson, Gelman, Yao & Gabry,
# "Pareto smoothed importance sampling", JMLR 25, 2024), written here because no PSIS
# package is in the Manifest. It follows the R package loo's `psis` and `gpdfit`:
# the generalized Pareto fit of Zhang & Stephens (2009), with loo's weakly informative
# prior on k. `check_psis.jl` checks it on weights with a known tail.
#
#   psis(lw) -> (; lw, k, sigma, M, ess, threshold)
#
# `lw` are raw log weights; the result's `lw` are smoothed and normalised (they sum to
# 1 on the linear scale), and `lw_smoothed` are smoothed before normalising, on the
# scale where the largest raw weight is 1. `k` is k̂. `ess` is 1 / Σ w̃². `threshold` is
# min(1 − 1/log10(S), 0.7), above which the estimate is not to be trusted.

using Statistics: mean

# loo::gpdfit. `x` sorted ascending, all > 0 (exceedances over the cutoff).
function gpdfit(x::AbstractVector{<:Real}; prior = 3, min_grid_pts = 30, wip = true)
    N = length(x)
    issorted(x) || error("gpdfit needs x sorted ascending")
    M = min_grid_pts + floor(Int, sqrt(N))
    xstar = x[floor(Int, N / 4 + 0.5)]                 # the first quartile
    theta = [1 / x[N] + (1 - sqrt(M / (j - 0.5))) / prior / xstar for j in 1:M]
    # loo's lx: the profile log-likelihood at each θ, times N.
    l = map(theta) do t
        k = mean(log1p.(-t .* x))
        N * (log(-t / k) - k - 1)
    end
    lmax = maximum(l)
    w = exp.(l .- lmax)
    w ./= sum(w)
    theta_hat = sum(theta .* w)
    k = mean(log1p.(-theta_hat .* x))
    sigma = -k / theta_hat
    # loo's adjust_k_wip: a weakly informative prior that shrinks k towards 0.5.
    wip && (k = k * N / (N + 10) + 10 * 0.5 / (N + 10))
    return k, sigma
end

# The GPD quantile function, loo's qgpd.
qgpd(p, k, sigma) = sigma * expm1(-k * log1p(-p)) / k

function psis(lw_raw::AbstractVector{<:Real})
    S = length(lw_raw)
    all(x -> !isnan(x) && x < Inf, lw_raw) || error("log weights must be finite or -Inf")
    lw = lw_raw .- maximum(lw_raw)                     # the largest weight is 1
    M = ceil(Int, min(0.2 * S, 3 * sqrt(S)))     # loo's n_pareto_tail, r_eff = 1
    order = sortperm(lw)
    tail = order[(S - M + 1):S]                        # the M largest
    cutoff = lw[order[S - M]]                          # the (M + 1)th largest
    k, sigma = Inf, NaN
    if isfinite(cutoff) && M >= 5
        x = exp.(lw[tail]) .- exp(cutoff)
        if all(>(0), x)
            k, sigma = gpdfit(x)
            if isfinite(k)
                p = ((1:M) .- 0.5) ./ M
                smoothed = log.(qgpd.(p, k, sigma) .+ exp(cutoff))
                lw[tail] .= min.(smoothed, 0.0)        # truncated at the largest raw weight
            end
        end
    end
    lw_smoothed = copy(lw)                             # before normalising: max 0
    lse = maximum(lw) + log(sum(exp.(lw .- maximum(lw))))
    lw .-= lse
    w = exp.(lw)
    return (; lw, lw_smoothed, k, sigma, M, ess = 1 / sum(abs2, w),
            threshold = min(1 - 1 / log10(S), 0.7))
end

# Weighted mean and SD of each column of X (draws × parameters) under normalised weights w.
function weighted_moments(X::AbstractMatrix, w::AbstractVector)
    abs(sum(w) - 1) < 1e-10 || error("the weights are not normalised")
    m = vec(sum(w .* X; dims = 1))
    v = vec(sum(w .* (X .- m') .^ 2; dims = 1))
    return m, sqrt.(v)
end

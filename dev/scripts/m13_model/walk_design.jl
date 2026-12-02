# KIM-241 item 2: design the DnaA threshold walk by exact first-passage algebra.
#
# The walk is the M13 model's origin module (src/organisms/coreA/m13.jl) with the
# rest of the cell removed: nothing in the walk reads anything else, so its
# initiation time is exactly this chain's first passage.
#
#   states (w, m): w = 0 … n−1 DnaA bound at the origin, m = DnaA made so far;
#                  free DnaA D = D₀ + m − w.
#   binding    w → w+1     at k_b · D       (w = n−1 → initiation, absorbing)
#   unbinding  w → w−1     at k_u           (w ≥ 1; the tip DnaA leaves)
#   production m → m+1     at k_D           (truncated at m = M, far in the tail)
#
# The estimand (fixed before any ensemble ran):
#   T  = the time of initiation (the n-th binding), from w = 0, m = 0;
#   el = d log E[T] / d log D₀ at fixed n, k_b, k_u, k_D, by a central difference
#        at D₀·e^{±0.05} rounded to whole molecules;
#   P600 = P(T ≤ 600 s), the in-window initiation fraction;
#   events = expected binding plus unbinding firings before initiation.
# E[T] and the events are solved exactly (sparse LU); P600 by uniformization.
#
# The fit, per chain length n, at D₀ = 148 (the full cell's initial M_DnaA_c) and
# k_D = D₀ / 6300 s (DnaA doubles over the published cycle):
#   find ρ = k_b·D₀/k_u and the time scale k_u such that el = −11 and P600 = 0.9.
# P600 = 0.9 leaves a margin over the ≥ 0.8 threshold for the ensemble's noise.
#
#   julia --project dev/scripts/m13_model/walk_design.jl [n …]        (a Slurm core, ~20 min per n)
#   julia --project dev/scripts/m13_model/walk_design.jl sweep n k_b k_u
#
# Checks the solver against the PR #204 review's full-cell chain (n = 30,
# k_b = 0.00495542, k_u = 0.55, no production): 235 s at D = 148, 693 s at D = 129,
# CV 0.79, el ≈ −11 at D = 129.

using SparseArrays
using LinearAlgebra
using Printf

const CYCLE_S = 6300.0
const HORIZON_S = 600.0
const D0 = 148
const KD = D0 / CYCLE_S
const H = 0.05
const EL_TARGET = -11.0
const P_TARGET = 0.9

struct Walk
    n::Int
    kb::Float64
    ku::Float64
    D0::Int
    kD::Float64
    M::Int
end

idx(W::Walk, w, m) = w * (W.M + 1) + m + 1

# The transient generator Q (rows: from) and each state's walk-event rate.
function generator(W::Walk)
    N = W.n * (W.M + 1)
    I, J, V = Int[], Int[], Float64[]
    out = zeros(N)
    evr = zeros(N)
    for w in 0:W.n-1, m in 0:W.M
        i = idx(W, w, m)
        a = W.kb * max(W.D0 + m - w, 0)
        w + 1 < W.n && (push!(I, i); push!(J, idx(W, w + 1, m)); push!(V, a))
        out[i] += a
        evr[i] += a
        if w > 0
            push!(I, i); push!(J, idx(W, w - 1, m)); push!(V, W.ku)
            out[i] += W.ku
            evr[i] += W.ku
        end
        if m < W.M
            push!(I, i); push!(J, idx(W, w, m + 1)); push!(V, W.kD)
            out[i] += W.kD
        end
    end
    return sparse(I, J, V, N, N) - spdiagm(0 => out), evr
end

# E[T], its CV and the expected walk events, from w = 0, m = 0.
function moments(W::Walk)
    Q, evr = generator(W)
    A = -Q
    F = lu(A)
    ET = F \ ones(size(A, 1))
    ET2 = 2 .* (F \ ET)
    e0 = zeros(size(A, 1)); e0[1] = 1
    occ = lu(sparse(transpose(A))) \ e0
    return (ET = ET[1], cv = sqrt(ET2[1] - ET[1]^2) / ET[1], events = dot(occ, evr))
end

# P(T ≤ t) by uniformization of the transient part.
function p_initiated(W::Walk, t = HORIZON_S)
    Q, _ = generator(W)
    Λ = maximum(-diag(Q)) * 1.0001
    P = sparse(transpose(Q)) ./ Λ + I
    v = zeros(size(Q, 1)); v[1] = 1
    acc = zeros(length(v))
    # Poisson(Λt) weights, summed to a tail below 1e-14.
    lw = -Λ * t
    k = 0
    while true
        acc .+= exp(lw) .* v
        k += 1
        lw += log(Λ * t) - log(k)
        k > Λ * t && exp(lw) < 1e-16 && break
        v = P * v
    end
    return 1 - sum(acc)
end

# Production's tail: six times the DnaA made over time T, plus 40, capped at 4000.
# Every caller passes T = 6·E[T], so the tail is 36·k_D·E[T] + 40 DnaA, generous by
# design; the cap binds from E[T] ≈ 4.7e3 s, far past the fitted region (a few
# hundred s). Passages beyond 1e5 s are not fitted at all.
truncation(kD, T) = min(round(Int, kD * 6 * T) + 40, 4000)

function elasticity(n, kb, ku, D0, kD, M)
    D1, D2 = round(Int, D0 * exp(H)), round(Int, D0 * exp(-H))
    T1 = moments(Walk(n, kb, ku, D1, kD, M)).ET
    T2 = moments(Walk(n, kb, ku, D2, kD, M)).ET
    return (log(T1) - log(T2)) / (log(D1) - log(D2))
end

function bisect(f, lo, hi; tol = 1e-4, maxit = 80)
    flo, fhi = f(lo), f(hi)
    sign(flo) == sign(fhi) && return nothing
    for _ in 1:maxit
        mid = (lo + hi) / 2
        fm = f(mid)
        sign(fm) == sign(flo) ? (lo = mid; flo = fm) : (hi = mid)
        hi - lo < tol && break
    end
    return (lo + hi) / 2
end

# The time scale k_u at which P600 = P_TARGET, for a given ρ.
function ku_for(n, ρ)
    g(lku) = begin
        ku = exp(lku); kb = ρ * ku / D0
        ET = moments(Walk(n, kb, ku, D0, KD, 40)).ET
        ET > 1e5 && return -P_TARGET          # no initiation inside 600 s
        p_initiated(Walk(n, kb, ku, D0, KD, truncation(KD, 6 * ET))) - P_TARGET
    end
    l = bisect(g, log(1e-3), log(50.0); tol = 1e-4)
    return l === nothing ? nothing : exp(l)
end

# el at ρ, with the time scale set so P600 = P_TARGET; NaN where no k_u ≤ 50/s
# reaches it.
function el_at_rho(n, ρ)
    ku = ku_for(n, ρ)
    ku === nothing && return (el = NaN, ku = NaN, events = NaN)
    kb = ρ * ku / D0
    M = truncation(KD, 6 * moments(Walk(n, kb, ku, D0, KD, 40)).ET)
    return (el = elasticity(n, kb, ku, D0, KD, M), ku = ku,
            events = moments(Walk(n, kb, ku, D0, KD, M)).events)
end

# A coarse grid in ρ first (printed, so the landscape is on record), then
# bisection inside the first bracket where el crosses the target.
# WALK_GRID="lo:hi:len" narrows the grid (in ρ, log-spaced) for a second pass.
function default_grid()
    lo, hi, len = haskey(ENV, "WALK_GRID") ? parse.(Float64, split(ENV["WALK_GRID"], ":")) :
                  (0.5, 2.5, 17.0)
    return exp.(range(log(lo), log(hi); length = Int(len)))
end

function fit(n; grid = default_grid())
    pts = [el_at_rho(n, ρ) for ρ in grid]
    vals = [q.el for q in pts]
    println("  n = $n grid (ρ: el, k_u, events): ",
            join((@sprintf("%.3f: %.2f, %.3g, %.0f", ρ, q.el, q.ku, q.events)
                  for (ρ, q) in zip(grid, pts)), " | "))
    flush(stdout)
    k = findfirst(i -> isfinite(vals[i]) && isfinite(vals[i + 1]) &&
                       (vals[i] - EL_TARGET) * (vals[i + 1] - EL_TARGET) <= 0, 1:length(grid)-1)
    k === nothing && return nothing
    lρ = bisect(lρ -> el_at_rho(n, exp(lρ)).el - EL_TARGET, log(grid[k]), log(grid[k + 1]);
                tol = 1e-4)
    ρ = exp(lρ)
    ku = ku_for(n, ρ)
    kb = ρ * ku / D0
    M = truncation(KD, 6 * moments(Walk(n, kb, ku, D0, KD, 40)).ET)
    W = Walk(n, kb, ku, D0, KD, M)
    mo = moments(W)
    return (n = n, rho = ρ, kb = kb, ku = ku, ET = mo.ET, cv = mo.cv,
            events = mo.events, P600 = p_initiated(W), el = elasticity(n, kb, ku, D0, KD, M))
end

function check_review()
    println("## Check against the PR #204 review's full-cell walk (no production)\n")
    for D in (148, 129)
        mo = moments(Walk(30, 0.00495542, 0.55, D, 0.0, 0))
        @printf("D = %d: E[T] = %.1f s, CV = %.3f\n", D, mo.ET, mo.cv)
        flush(stdout)
    end
    @printf("el at D = 129: %.3f\n\n", elasticity(30, 0.00495542, 0.55, 129, 0.0, 0))
end

function main(ns)
    check_review()
    println("## Fits at D₀ = $D0, k_D = $(round(KD; sigdigits = 6))/s: el = $EL_TARGET, P600 = $P_TARGET\n")
    println("| n | ρ = k_b·D₀/k_u | k_b (/s) | k_u (/s) | E[T] (s) | CV | P600 | el | events/passage |")
    println("|---|---|---|---|---|---|---|---|---|")
    for n in ns
        r = fit(n)
        if r === nothing
            println("| $n | no crossing of el = $EL_TARGET on the grid | | | | | | | |")
        else
            @printf("| %d | %.4f | %.6g | %.6g | %.1f | %.3f | %.4f | %.3f | %.1f |\n",
                    r.n, r.rho, r.kb, r.ku, r.ET, r.cv, r.P600, r.el, r.events)
        end
        flush(stdout)
    end
end

# What the prior on k_b (LogNormal, gSD 2, about the fit) does to the in-window
# fraction: P600 at k_b·2^z, and the prior mass with P600 ≥ 0.8 and ≤ 0.2,
# by a trapezoid over z ∈ [−4, 4] in steps of 0.25 (a reported finding for
# KIM-244; the prior is Tom's and is not changed).
function prior_sweep(n, kb, ku)
    println("## P600 under the k_b prior (gSD 2) at n = $n, k_b = $kb, k_u = $ku\n")
    println("| z | k_b | E[T] (s) | P600 |")
    println("|---|---|---|---|")
    zs = -4:0.25:4
    ps = Float64[]
    for z in zs
        k = kb * 2.0^z
        ET = moments(Walk(n, k, ku, D0, KD, 40)).ET
        # A passage beyond 1e5 s (or one the solve cannot resolve) has P600 ≈ 0.
        far = !(isfinite(ET) && 0 < ET < 1e5)
        P = far ? 0.0 : p_initiated(Walk(n, k, ku, D0, KD, truncation(KD, 6 * ET)))
        ET = far ? ET : moments(Walk(n, k, ku, D0, KD, truncation(KD, 6 * ET))).ET
        push!(ps, P)
        @printf("| %+.2f | %.5g | %.4g | %.4f |\n", z, k, ET, P)
        flush(stdout)
    end
    φ(z) = exp(-z^2 / 2) / sqrt(2π)
    w = [φ(z) for z in zs]
    w[1] /= 2; w[end] /= 2
    mass(f) = sum((w[i] for i in eachindex(zs) if f(ps[i])); init = 0.0) / sum(w)
    @printf("\nPrior mass with P600 ≥ 0.8: %.3f; with P600 ≤ 0.2: %.3f; between: %.3f\n",
            mass(≥(0.8)), mass(≤(0.2)), mass(p -> 0.2 < p < 0.8))
end

if !isempty(ARGS) && ARGS[1] == "sweep"
    prior_sweep(parse(Int, ARGS[2]), parse(Float64, ARGS[3]), parse(Float64, ARGS[4]))
else
    main(isempty(ARGS) ? [10, 11, 12, 13, 14, 15, 16, 18, 20, 22, 25, 30] : parse.(Int, ARGS))
end

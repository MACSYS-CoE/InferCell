# KIM-243 item 1: the M13 origin walk's exact means with DnaA production off.
#
# With k_D = 0 the walk is a finite chain on the origin's state: site i (i DnaA bound,
# free DnaA D₀ − i), i = 0 … n−1, then fork_1, fork_2 and done (both genes copied),
# with D = D₀ − n after initiation. Its law at t is p₀ᵀ exp(Q t), and every mean the
# mean field carries is linear in it. The generator is walk_design.jl's (KIM-241) with
# the production axis dropped and the fork states appended.
#
# Included by test/test_m13_route.jl and dev/scripts/m13_route/walk_ssa.jl.

using LinearAlgebra

# The generator (rows: from) over sites 0 … n−1, fork_1, fork_2, done.
function walk_generator(n, D0, k_b, k_u, k_f1, k_f2)
    N = n + 3
    Q = zeros(N, N)
    for i in 0:(n - 1)
        Q[i + 1, i + 2] = k_b * (D0 - i)          # binding; i = n−1 initiates, to fork_1
        i > 0 && (Q[i + 1, i] = k_u)              # the tip DnaA unbinds
    end
    Q[n + 1, n + 2] = k_f1
    Q[n + 2, n + 3] = k_f2
    for r in 1:N
        Q[r, r] = -sum(Q[r, :])
    end
    return Q
end

"""
    walk_exact(walk, D0, times) -> Vector{NamedTuple}

The exact law of `walk` (a `DnaAOriginWalk` with `k_D = 0`) at each time, from the
free origin with `D0` DnaA: `p` over the chain's states, and the means and variances
of D, of each site state, of fork_1 and fork_2, and of the two genes.
"""
function walk_exact(walk, D0, times; k_b)
    walk.k_D == 0 || error("the exact chain has no production; build the walk with k_D = 0")
    n = walk.sites
    Q = walk_generator(n, D0, k_b, walk.k_u, walk.k_f1, walk.k_f2)
    p0 = zeros(n + 3)
    p0[1] = 1.0
    D = vcat([D0 - i for i in 0:(n - 1)], fill(D0 - n, 3))
    return map(times) do t
        p = vec(p0' * exp(Q * t))
        ED = sum(p .* D)
        (; t, p, D = ED, varD = sum(p .* (D .- ED) .^ 2), sites = p[1:n], F1 = p[n + 1],
         F2 = p[n + 2], G0779 = 1 + p[n + 2] + p[n + 3], G0607 = 1 + p[n + 3])
    end
end

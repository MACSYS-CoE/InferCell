# KIM-229: a check of psis.jl on weights whose tail is known. No model is evaluated.
#
#   julia --project dev/scripts/fullcell_chain_cost/sampler/check_psis.jl
#
# Gated (exits 1 on a failure):
#   1. Exact Pareto weights, log w = −k log U with U ~ Uniform(0, 1), have GPD shape k.
#      At S = 10⁵ (M = 949 tail draws), over R = 20 replicates, the mean k̂ must be within
#      3 SE of k, for k = 0.2, 0.5 and 0.8. The SE is the MLE's asymptotic (1 + k)/√M,
#      divided by √R. One replicate's k̂ has an SE of about 0.04–0.06 here, so a single
#      draw cannot test the code to better than that.
#   2. A light tail, log w ~ N(0, 0.1²), must give k̂ < 0.2.
#   3. The smoothed weights sum to 1, and before normalising none exceeds the largest raw
#      weight (loo truncates there).
#   4. With q = N(0, 1) and p = N(0, 1.25), the PSIS estimate of E_p[x²] = 1.25 must be
#      within 2% at S = 10⁵.
# Reported only: q = N(0, 1), p = N(0, σ²) for σ² = 1.25, 2 and 4. The weights' tail is
# then exp(c x²/2) with c = 1 − 1/σ², so the shape is c, up to a slowly varying factor
# that biases k̂ at finite S. That is why these are not gated.

include(joinpath(@__DIR__, "psis.jl"))
using Random
using Printf
using Statistics: mean, std

function check_psis()
    rng = Xoshiro(229_000_101)
    S, R = 100_000, 20
    fails = String[]
    println("| case | true k | k̂ (mean of $R) | SD of k̂ | 3 SE bound | M | gated |")
    println("|---|---|---|---|---|---|---|")
    for k in (0.2, 0.5, 0.8)
        ks, M = Float64[], 0
        for _ in 1:R
            lw = -k .* log.(rand(rng, S))
            r = psis(lw)
            push!(ks, r.k)
            M = r.M
            abs(sum(exp.(r.lw)) - 1) < 1e-10 || push!(fails, "weights do not sum to 1")
            maximum(r.lw_smoothed) <= 1e-12 ||
                push!(fails, "a smoothed weight exceeds the largest raw weight")
        end
        bound = 3 * (1 + k) / sqrt(M) / sqrt(R)
        ok = abs(mean(ks) - k) <= bound
        ok || push!(fails, @sprintf("Pareto k = %.1f: mean k̂ = %.4f", k, mean(ks)))
        @printf("| Pareto | %.2f | %.4f | %.4f | %.4f | %d | %s |\n", k, mean(ks), std(ks), bound, M,
                ok ? "pass" : "FAIL")
    end
    lw = 0.1 .* randn(rng, S)
    r = psis(lw)
    ok = r.k < 0.2
    ok || push!(fails, @sprintf("light tail: k̂ = %.4f", r.k))
    @printf("| N(0, 0.1²) log weights | ≈ 0 | %.4f | — | < 0.2 | %d | %s |\n", r.k, r.M, ok ? "pass" : "FAIL")
    println("\n| q = N(0, 1), p = N(0, σ²) | c = 1 − 1/σ² | k̂ | E_p[x²] (truth σ²) | PSIS ESS | gated |")
    println("|---|---|---|---|---|---|")
    for s2 in (1.25, 2.0, 4.0)
        x = randn(rng, S)
        lw = -x .^ 2 ./ (2 * s2) .+ x .^ 2 ./ 2       # log N(x; 0, σ²) − log N(x; 0, 1), up to a constant
        r = psis(lw)
        Ex2 = sum(exp.(r.lw) .* x .^ 2)
        gated = s2 == 1.25
        ok = !gated || abs(Ex2 / s2 - 1) <= 0.02
        ok || push!(fails, @sprintf("σ² = 1.25: E[x²] = %.4f", Ex2))
        @printf("| σ² = %.2f | %.2f | %.4f | %.4f | %.0f | %s |\n", s2, 1 - 1 / s2, r.k, Ex2, r.ess,
                gated ? (ok ? "pass (E[x²])" : "FAIL") : "reported")
    end
    if isempty(fails)
        println("\nAll gated checks pass.")
    else
        println("\nFAILED: ", join(unique(fails), "; "))
        exit(1)
    end
end

check_psis()

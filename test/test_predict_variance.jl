# KIM-66: the variance split on the crossed matrix, and the MC term under unequal
# weights, on made-up matrices with a known split. No cell runs here; the split's
# bias under V is measured by dev/scripts/variance_split_check_kim66.jl.

using Test
using InferCell
using Random
using Statistics: mean, std, var, quantile

# A crossed matrix: θ_I = x down the rows, θ_H = y across, both standard normal,
# μ = a x + b y + g x y, and each μ̂ the mean of n cells with noise sd s. The
# split is known: Var_I[E(μ | x)] = a², Var_H[E(μ | y)] = b², interaction g².
function _crossed(rng, M, K; a = 1.0, b = 0.7, g = 0.5, n = 4, s = 1.0)
    x, y = randn(rng, M), randn(rng, K)
    cells = [a * x[m] + b * y[k] + g * x[m] * y[k] .+ s .* randn(rng, n) for m in 1:M, k in 1:K]
    return mean.(cells), var.(cells) ./ n
end

@testset "KIM-66: the variance split and the MC term" begin
    @testset "unmasked: unbiased for the known split, cells' noise removed" begin
        rng = Xoshiro(66)
        M, K, R = 20, 10, 400
        a, b, g = 1.0, 0.7, 0.5
        est = map(1:R) do _
            mu, τ = _crossed(rng, M, K; a, b, g)
            InferCell._variance_split(mu, τ, fill(1 / (M * K), M, K); held = true)
        end
        for (name, f, truth) in (("total", e -> e.total, a^2 + b^2 + g^2),
                                 ("I first, between", e -> e.i_first.between, a^2),
                                 ("H first, between", e -> e.h_first.between, b^2),
                                 ("I first, within", e -> e.i_first.within, b^2 + g^2),
                                 ("H first, within", e -> e.h_first.within, a^2 + g^2))
            v = f.(est)
            @test abs(mean(v) - truth) <= 4 * std(v) / sqrt(R)
        end
        e = first(est)
        @test e.i_first.between + e.i_first.within ≈ e.total
        @test e.h_first.between + e.h_first.within ≈ e.total
        @test e.held_share.i_first ≈ e.i_first.within / e.total
        @test e.gap ≈ e.h_first.within - e.i_first.between
        @test e.rows == M && e.columns == K && e.pairs == M * K
    end

    # Under a mask the U-statistics' pair weights are not the weights', so the
    # estimator centres μ̂ first: a Q in particles sits ~10⁵ from zero.
    @testset "invariant to where μ sits, masked or not" begin
        rng = Xoshiro(68)
        M, K = 30, 10
        mu, τ = _crossed(rng, M, K)
        v = rand(rng, M, K) .< 0.6
        vw = viability_weights(v)
        for w in (fill(1 / (M * K), M, K), vw.per_theta_I, vw.joint)
            e, f = (InferCell._variance_split(x, τ, w; held = true) for x in (mu, mu .+ 1e5))
            @test e.total ≈ f.total rtol = 1e-8
            @test e.i_first.between ≈ f.i_first.between rtol = 1e-8
            @test e.h_first.between ≈ f.h_first.between rtol = 1e-8
        end
    end

    @testset "rows only, and a column with no μ̂" begin
        rng = Xoshiro(67)
        mu, τ = _crossed(rng, 30, 1; b = 0.0, g = 0.0)
        e = InferCell._variance_split(mu, τ, fill(1 / 30, 30, 1); held = false)
        @test e.held_varies == false && e.h_first.between == 0
        @test e.i_first.between == e.total ≈ var(vec(mu)) - mean(τ)
        mu2, τ2 = _crossed(rng, 5, 4)
        mu2[2, 3] = NaN
        e2 = InferCell._variance_split(mu2, τ2, fill(1 / 20, 5, 4); held = true)
        @test e2.pairs == 19 && isfinite(e2.total)
        # A pair with one finished cell leaves the split and is counted, rather than
        # blanking it; with none that has two, the totals are undefined.
        τ2[1, 1] = NaN
        e3 = InferCell._variance_split(mu2, τ2, fill(1 / 20, 5, 4); held = true)
        @test e3.dropped == 1 && e3.pairs == 18 && !e3.mc_undefined && isfinite(e3.total)
        e4 = InferCell._variance_split(mu2, fill(NaN, 5, 4), fill(1 / 20, 5, 4); held = true)
        @test e4.dropped == 0 && e4.mc_undefined && isnan(e4.total) &&
              isfinite(e4.i_first.between)
        @test_throws ArgumentError InferCell._variance_split(mu2, τ2, zeros(5, 4); held = true)
    end

    # KIM-63's item 1: Σ v(1 − v)τ / (1 − Σv²) is the noise in the reliability-
    # weighted variance for any weights, where Σ vτ is right only for equal ones.
    @testset "the summary's MC term under unequal weights" begin
        rng = Xoshiro(63)
        w = [0.7 0.1 0.1 0.1]
        mu = [1.0 2.0 3.0 4.0]
        n, s = 4, [1.0 2.0 3.0 4.0]
        v = w ./ sum(w)
        truth = sum(v .* (mu .- sum(v .* mu)) .^ 2) / (1 - sum(abs2, v))
        R = 20_000
        d = map(1:R) do _
            cells = [mu[i] .+ s[i] .* randn(rng, n) for i in 1:4]
            q = InferCell._summary(reshape(mean.(cells), 1, 4), reshape(var.(cells), 1, 4),
                                   fill(n, 1, 4), w, 0.0, :hybrid)
            q.var - q.mc
        end
        @test abs(mean(d) - truth) <= 4 * std(d) / sqrt(R)
        τ = s .^ 2 ./ n
        @test sum(v .* (1 .- v) .* τ) / (1 - sum(abs2, v)) != sum(v .* τ)
    end
end

# KIM-186: the given-data first-order indices of prereg/kim-180 §4 (Amendment 1).
@testset "KIM-186: binned first-order indices, bootstrap, permutation, block" begin
    @testset "matches null_sobol.py's S_bin on a closed-form input" begin
        # u and T are closed-form, so numpy (S_bin in
        # dev/scripts/fullcell_doubling_kim180/null_sobol.py, stable sort) and Julia see
        # the same numbers. N = 100 and 20 bins, as S_bin needs equal bins.
        N, P = 100, 3
        U = [sin(i * j * 0.7 + j) + 0.01 * i * cos(j) for i in 1:N, j in 1:P]
        T = [2U[i, 1] + U[i, 2]^2 + 0.5sin(3i) for i in 1:N]
        r = first_order_indices(U, T, zeros(N))
        @test r.S ≈ [0.8649384839848439, 0.17102394684430738, -0.15212021037571213] rtol = 1e-12
        @test r.V ≈ var(T; corrected = false)
    end

    @testset "unbiased for a linear T with noise removed through v" begin
        rng = Xoshiro(186)
        N, P, R = 836, 4, 200
        c = [0.6, 0.4, 0.2, 0.0]
        truth = c .^ 2 ./ sum(abs2, c)
        est = map(1:R) do _
            U = randn(rng, N, P)
            v = 0.1 .+ 0.4 .* rand(rng, N)               # heteroscedastic, known
            T = U * c .+ sqrt.(v) .* randn(rng, N)
            first_order_indices(U, T, v).S
        end
        E = reduce(hcat, est)
        for i in 1:P
            # 20 bins lose a little of a linear effect's variance, so allow 3%.
            @test abs(mean(E[i, :]) - 0.97truth[i]) <= 4std(E[i, :]) / sqrt(R) + 0.03truth[i]
        end
    end

    @testset "a replicate's multiplicities equal the expanded rows" begin
        rng = Xoshiro(1861)
        N, P = 60, 5
        U, T, v = randn(rng, N, P), randn(rng, N), 0.1rand(rng, N)
        m = zeros(Int, N)
        idx = rand(rng, 1:N, N)
        for j in idx
            m[j] += 1
        end
        s = zeros(P)
        V = InferCell._binned_S!(s, InferCell._column_orders(U), T, v, m, 20)
        rows = reduce(vcat, (fill(j, m[j]) for j in 1:N))
        ref = first_order_indices(U[rows, :], T[rows], v[rows])
        @test s ≈ ref.S rtol = 1e-12
        @test V ≈ ref.V rtol = 1e-12
        b = first_order_bootstrap(U, T, v; reps = 3, rng = Xoshiro(7))
        b2 = first_order_bootstrap(U, T, v; reps = 3, rng = Xoshiro(7))
        @test size(b.S) == (3, P) && b.S == b2.S && size(b.mults) == (N, 3)
        @test all(sum(b.mults; dims = 1) .== N)
        s3 = zeros(P)
        InferCell._binned_S!(s3, InferCell._column_orders(U), T, v, b.mults[:, 3], 20)
        @test s3 == b.S[3, :]
        @test first_order_bootstrap(U, T, v; mults = b.mults).S == b.S
        @test_throws ArgumentError first_order_bootstrap(U, T, v)
    end

    @testset "permutation threshold: seeded, and above the null's typical S" begin
        rng = Xoshiro(1862)
        N, P = 836, 50
        U, T = randn(rng, N, P), randn(rng, N)
        p1 = permutation_threshold(U, T, zeros(N); reps = 50, rng = Xoshiro(9))
        p2 = permutation_threshold(U, T, zeros(N); reps = 50, rng = Xoshiro(9))
        @test p1.c == p2.c && length(p1.maxima) == 50
        @test p1.c > quantile(first_order_indices(U, T, zeros(N)).S, 0.5)
    end

    @testset "linear indices: unbiased on a null and on a linear T" begin
        rng = Xoshiro(1863)
        N, R = 400, 300
        c = [0.5, 0.0]
        est = map(1:R) do _
            U = randn(rng, N, 2)
            T = U * c .+ randn(rng, N)
            linear_indices(U, T, zeros(N)).L
        end
        E = reduce(hcat, est)
        truth = c .^ 2 ./ (sum(abs2, c) + 1)
        for i in 1:2
            @test abs(mean(E[i, :]) - truth[i]) <= 4std(E[i, :]) / sqrt(R) + 2 / N
        end
        U, T = randn(rng, N, 2), randn(rng, N)
        @test linear_indices(U, T, zeros(N)).L ==
              linear_indices(U, T, zeros(N); mult = ones(Int, N)).L
    end

    @testset "linear indices: a bootstrap replicate equals the U-statistic over its copies" begin
        # Expand each row into its mult copies; average x_e x_f over ordered pairs of
        # copies from different rows, with moments over the copies and V = Var(T) − mean(v).
        rng = Xoshiro(1864)
        N = 30
        U, T, v = randn(rng, N, 2), randn(rng, N), rand(rng, N)
        mult = zeros(Int, N)
        for _ in 1:N
            mult[rand(rng, 1:N)] += 1
        end
        src = reduce(vcat, [fill(j, mult[j]) for j in 1:N])
        Te, ve = T[src], v[src]
        V = var(Te; corrected = false) - mean(ve)
        L = linear_indices(U, T, v; mult)
        @test L.V ≈ V
        for i in 1:2
            ue = U[src, i]
            uv = var(ue; corrected = false)
            x = (ue .- mean(ue)) .* (Te .- mean(Te)) ./ uv
            num, cnt = 0.0, 0
            for e in eachindex(src), f in eachindex(src)
                src[e] == src[f] && continue
                num += x[e] * x[f]
                cnt += 1
            end
            @test L.L[i] ≈ uv * (num / cnt) / V rtol = 1e-12
        end
    end

    @testset "select_block: plain, capped, ties and their second stage" begin
        P = 6
        S = [0.5, 0.2, 0.15, 0.10, 0.03, 0.01]
        quiet = zeros(10, P)                              # SE 0: no tie possible
        r = select_block(S, 0.05; boot = quiet)
        @test r.eligible == [1, 2, 3, 4] && r.k == 3 && r.block == [1, 2, 3]
        @test !r.capped && r.sum ≈ 0.85 && r.shortfall == 0 && r.tie.tested && !r.tie.tied
        r = select_block(S, 0.05; cap = 2, boot = quiet)
        @test r.capped && r.block == [1, 2] && r.shortfall ≈ 0.10
        r = select_block(S, 0.12; boot = quiet)           # 3 eligible, 0.80 reached at 3
        @test !r.capped && r.block == [1, 2, 3] && !r.tie.tested   # no (k+1)-th eligible
        r = select_block(S, 0.18; boot = quiet)           # 0.80 never reached: all eligible
        @test r.capped && r.block == [1, 2] && r.sum ≈ 0.70 && r.shortfall ≈ 0.10
        @test isempty(select_block(S, 0.9; boot = quiet).block)
        # Constants 3 and 4 differ by 0.05; a noisy bootstrap makes them tie.
        noisy = zeros(10, P)
        noisy[:, 3] .= 0.2 .* (-1) .^ (1:10)
        @test_throws ArgumentError select_block(S, 0.05; boot = noisy)
        favours4 = (; point = [0.5, 0.2, 0.10, 0.18, 0.0, 0.0], boot = zeros(10, P))
        r = select_block(S, 0.05; boot = noisy, stage2 = favours4)
        @test r.tie.tied && r.tie.resolved && r.block == [1, 2, 4] && r.k == 3
        unclear = (; point = favours4.point, boot = noisy)
        r = select_block(S, 0.05; boot = noisy, stage2 = unclear)
        @test r.tie.tied && !r.tie.resolved && r.block == [1, 2, 3, 4]
        @test group_sums([1.0, 2.0, 3.0], ["a", "b", "a"]) == Dict("a" => 4.0, "b" => 2.0)
    end
end

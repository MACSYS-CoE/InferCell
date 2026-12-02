# KIM-228: a unit check of pool_gradient.jl's math on a toy factor, cheap enough for the
# login node. Three of the reduced model's genes, 4 cells, 5 windows, made-up pools that
# vary over the switches, counts drawn exactly. It runs the same checks as the Slurm
# stages, at the same tolerances: (a) central differences, (b) the contraction against
# the width-10 pass, (c) threaded results equal to one worker's, and item 1. It is not a
# result: the numbers that count come from the Slurm jobs on KIM-185's 455-gene factor.
#
#   julia --project [--threads=4] dev/scripts/fullcell_chain_cost/transcript/check_pool_gradient.jl

include(joinpath(@__DIR__, "pool_gradient.jl"))

function toy()
    rng = Xoshiro(22_800_002)
    red = read_transcription_genes()[[1, 5, 9]]
    G, C, M = length(red), 4, 5
    times = collect(0.0:60.0:(60.0 * M)) .- [0.0; fill(1.0, M)]
    base = [1.5e-3, 0.5e-3, 0.4e-3, 0.6e-3]              # ATP, CTP, GTP, UTP, mol/L
    pools = [base .* (1 .+ 0.2 .* randn(rng, 4)) for _ in 1:(M + 1)]
    mods = [CoreATranscription(genes = [g]) for g in red]
    lens = [g.length for g in red]
    S = [g.ptn_count / PROMOTER_DIVISOR for g in red] .* 40   # larger rates, so the counts move
    kd = 4.26926
    μ = kd ./ lens
    k = [rate_constants([S[g]], t, mods[g], P)[1] for g in 1:G, (t, P) in zip(times, pools)]
    kmax = InferCell.TURNOVER_CEILING ./ (lens .- 1)
    μmin = μ ./ 10
    y0 = fill(1, G)
    y = zeros(Int, C, G, M)
    for c in 1:C, g in 1:G
        n = y0[g]
        for m in 1:M
            n = bd_step(rng, n, k[g, m], μ[g], 59.0)
            n = bd_step(rng, n, k[g, m + 1], μ[g], 1.0)
            y[c, g, m] = n
        end
    end
    d = (; genes = red, lens, y0, y, kmax, μmin, times, pools, logS = log.(S), krnadeg = kd)
    return d
end

function check_toy()
    d = toy()
    bs = blocks(d)
    x = vcat(d.logS, log(d.krnadeg))
    P = pool_inputs(d)
    J = stand_in_jacobian(P)
    fs = whole_factors(d)
    say("toy: ", size(d.y), " (cells × genes × windows); counts mean ", sum(d.y) / length(d.y), ", max ", maximum(d.y))
    it1 = item1_check(bs, d, x, P)
    it1.n == 4 * length(P) || error("item 1's count")
    pg = pool_gradient(bs, d, x, P)
    # The value against src's public call on the whole factor at Float64.
    v = wide_whole(fs, bs, d, x, P)
    abs(pg.value - v) / abs(v) <= VALUE_REL || error("value: $(pg.value) against $v")
    # ∂ℓ/∂k against ForwardDiff over the whole rate matrix, through src's public call.
    kmat = reduce(vcat, [permutedims(gene_rates(bs[g], exp(x[g]), P)) for g in eachindex(bs)])
    μs = exp(x[end]) ./ d.lens
    gk = ForwardDiff.gradient(K -> transcript_loglik(fs, K, μs), kmat)
    rk = maximum(abs.(gk .- pg.Gk)) / maximum(abs.(gk))
    say(@sprintf("∂ℓ/∂k against ForwardDiff over all %d rates: %.2e", length(kmat), rk))
    rk <= CONTRACT_REL || error("∂ℓ/∂k does not match")
    # (b)
    cb = contraction_check(pg, J, wide_whole(fs, bs, d, x, seeded_pools(P, J, Val(J_COLS))))
    say(@sprintf("check (b): %.2e, worst column %.2e, value %.2e", cb.rel, cb.col, cb.vrel))
    cb.pass || error("check (b) failed")
    # The per-gene width-10 sum against the whole factor's.
    Pd = seeded_pools(P, J, Val(J_COLS))
    w1, ww = wide_pergene(bs, x, Pd), wide_whole(fs, bs, d, x, Pd)
    rp = maximum(abs.(partials_vec(w1) .- partials_vec(ww))) / maximum(abs.(partials_vec(ww)))
    say(@sprintf("per-gene width-%d sum against the whole factor: %.2e", J_COLS, rp))
    rp < 1e-12 || error("per-gene width pass")
    # (a), on the toy's switches (FD_INPUTS clamp to the last switch)
    ca = fd_check(bs, d, x, P, pg)
    all(c.pass for c in ca) || error("check (a) failed")
    # (c)
    W = Threads.nthreads()
    if W > 1
        pgw = pool_gradient(bs, d, x, P; workers = W)
        (pgw.value == pg.value && pgw.gP == pg.gP && pgw.Gk == pg.Gk) || error("threaded pool gradient differs")
        same_dual(wide_pergene(bs, x, Pd; workers = W), w1) || error("threaded width pass differs")
        say("check (c): $W workers equal one worker's bit for bit")
    else
        say("check (c): skipped, 1 thread")
    end
    say("toy checks PASS")
end

check_toy()

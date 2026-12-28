#!/usr/bin/env julia
# Standalone NUTS chain continuation script for M10 (KIM-97).
# Resumes a partially completed NUTS chain from `rung_<r>/chain_<k>_ckpt.jls`
# (without modifying pipeline.jl, score.jl, or launch.sh) and writes `rung_<r>/chain_<k>.jls`
# in the exact schema expected by pipeline.jl and score.jl.
#
# Usage:
#   julia --project --threads=1 dev/scripts/m10_degradation_ladder/resume_chain.jl <outdir> <rung> <k>

using InferCell
using InferCell: syn3a_model, build_syn3a_mean_field, syn3a_with_reference,
                 syn3a_mixed_parameter_names, syn3a_sample_nuts,
                 syn3a_thin_transcripts, syn3a_ladder_rung_config,
                 syn3a_degradation_setup,
                 SYN3A_M10_PCAP, SYN3A_DNTP_THROTTLE_K
using LinearAlgebra
using Statistics
using Random
using Serialization
using Printf
using Dates
using MCMCChains

const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const M15_ARCHIVE_DIR = "/fred/oz022/tkimpson/infercell-m15-archive-2026-12-20"
const DATASET_PATH = joinpath(M15_ARCHIVE_DIR, "dataset.jls")

const SMOKE = get(ENV, "SMOKE", "0") == "1"
envint(k, d) = (v = strip(get(ENV, k, "")); isempty(v) ? d : parse(Int, v))

const N_CHAINS   = envint("N_CHAINS",   SMOKE ? 2  : 4)
const N_DRAW     = envint("N_DRAW",     SMOKE ? 15 : 300)
const CKPT_EVERY = envint("CKPT_EVERY", SMOKE ? 5  : 10)

const SEED_THIN        = 10_20261222
const SEED_CHAIN_BASE  = 10_030_000
const SEED_RESUME_BASE = 10_040_000

say(s...) = (println(Dates.format(now(), "HH:MM:SS"), "  ", s...); flush(stdout))

function env_meta()
    commit = try readchomp(`git -C $REPO rev-parse HEAD`) catch; "unknown" end
    dirty = try !isempty(readchomp(`git -C $REPO status --porcelain -- src dev/scripts/m10_degradation_ladder`)) catch; true end
    return (; commit, dirty, job = get(ENV, "SLURM_JOB_ID", "local"),
            host = gethostname(), threads = Threads.nthreads(),
            julia = string(VERSION), smoke = SMOKE, timestamp = string(Dates.now()))
end

function load_thinned_transcripts(d, out::AbstractString)
    tt_path = joinpath(out, "thinned_transcripts.jls")
    if isfile(tt_path)
        obj = deserialize(tt_path)
        size(obj.transcripts) == size(d.ds.transcripts) ||
            error("thinned_transcripts.jls shape mismatch")
        return obj.transcripts
    end
    return syn3a_thin_transcripts(Xoshiro(SEED_THIN), Array{Int, 3}(d.ds.transcripts), SYN3A_M10_PCAP)
end

function load_rung_setup(d, r::Int, out::AbstractString;
                         m = syn3a_model(),
                         mf = build_syn3a_mean_field(m; dntp_throttle_K = SYN3A_DNTP_THROTTLE_K))
    cfg = syn3a_ladder_rung_config(r)
    tt = cfg.p_cap < 1.0 ? load_thinned_transcripts(d, out) : nothing
    return syn3a_degradation_setup(
        d.ds, r;
        model = m,
        mf = mf,
        block_names = d.block_names,
        prior_sd = fill(d.prior_sd, length(d.block_names)),
        thinned_transcripts = tt,
    )
end

function build_chains_object(s_p2, final_samples::Vector{Vector{Float64}},
                             final_stats::Vector{NamedTuple}, n_draw::Int)
    D = length(s_p2.block) + 1
    pnames = syn3a_mixed_parameter_names(s_p2)
    intern = [:lp, :n_steps, :tree_depth, :step_size, :acceptance_rate, :numerical_error]
    mat = Matrix{Float64}(undef, n_draw, D + length(intern))
    for row in 1:n_draw
        θ = final_samples[row]
        length(θ) == D || error("Sample $row has length $(length(θ)), expected $D")
        @inbounds for d in 1:D
            mat[row, d] = Float64(θ[d])
        end
        st = final_stats[row]
        mat[row, D + 1] = Float64(st.log_density)
        mat[row, D + 2] = Float64(st.n_steps)
        mat[row, D + 3] = Float64(st.tree_depth)
        mat[row, D + 4] = Float64(st.step_size)
        mat[row, D + 5] = Float64(st.acceptance_rate)
        mat[row, D + 6] = Float64(st.numerical_error)
    end
    return Chains(mat, vcat(pnames, intern), Dict(:internals => intern))
end

function resume_chain(out::AbstractString, r::Int, k::Int)
    1 <= r <= 5 || error("rung r must be in 1:5, got $r")
    1 <= k <= N_CHAINS || error("chain index k=$k out of 1:$N_CHAINS")

    rdir = joinpath(out, "rung_$r")
    out_path = joinpath(rdir, "chain_$k.jls")
    if isfile(out_path)
        say("rung_$r/chain_$k.jls already exists; skipping")
        return
    end

    ckpt_path = joinpath(rdir, "chain_$(k)_ckpt.jls")
    isfile(ckpt_path) || error("Missing checkpoint file: $ckpt_path")
    ckpt = deserialize(ckpt_path)

    d = deserialize(DATASET_PATH)
    p1 = deserialize(joinpath(rdir, "pass1.jls"))
    lap = deserialize(joinpath(rdir, "laplace.jls"))
    m = syn3a_model()
    mf = build_syn3a_mean_field(m; dntp_throttle_K = SYN3A_DNTP_THROTTLE_K)
    s_base = load_rung_setup(d, r, out; m, mf)
    s_p2 = syn3a_with_reference(s_base, p1.delta, p1.S; rate_ratio = p1.rate_ratio)

    orig_adapt = Int(ckpt.total) - N_DRAW
    orig_adapt >= 0 || error("Invalid orig_adapt = $orig_adapt (ckpt.total=$(ckpt.total), N_DRAW=$N_DRAW)")
    prev_end = min(Int(ckpt.iter), Int(ckpt.total))
    prev_range = prev_end > orig_adapt ? ((orig_adapt + 1):prev_end) : (1:0)
    prev_samples = Vector{Float64}[Float64.(copy(ckpt.samples[i])) for i in prev_range]
    prev_stats = NamedTuple[ckpt.stats[i] for i in prev_range]
    n_done = length(prev_samples)

    say(@sprintf("Rung %d Chain %d resume: ckpt.iter=%d/%d (orig_adapt=%d, n_done=%d/%d, ckpt.eps=%.4g)",
                 r, k, ckpt.iter, ckpt.total, orig_adapt, n_done, N_DRAW, ckpt.step_size))

    orig_seed = SEED_CHAIN_BASE + 100 * r + k
    seed_cont = SEED_RESUME_BASE + 100 * r + k
    Σ_lap = Matrix{Float64}(Symmetric(Float64.(lap.Σ)))

    if n_done >= N_DRAW
        final_samples = prev_samples[1:N_DRAW]
        final_stats = prev_stats[1:N_DRAW]
        all_samples = Vector{Float64}[Float64.(copy(ckpt.samples[i])) for i in 1:(orig_adapt + N_DRAW)]
        all_stats = NamedTuple[ckpt.stats[i] for i in 1:(orig_adapt + N_DRAW)]
        adapt_stats = all_stats[1:orig_adapt]

        n_div_adapt = count(st -> st.numerical_error, adapt_stats)
        n_div_draw = count(st -> st.numerical_error, final_stats)
        steps_adapt = sum(st.n_steps for st in adapt_stats; init = 0)
        steps_draw = sum(st.n_steps for st in final_stats; init = 0)

        chain = build_chains_object(s_p2, final_samples, final_stats, N_DRAW)
        meta = env_meta()
        serialize(out_path, (;
            meta, rung = r, k, seed = orig_seed, x0 = Float64.(copy(ckpt.samples[1])),
            adapt_metric = (r >= 4 || lap.is_res.ps.k >= 0.4),
            n_adapt = orig_adapt, n_draw = N_DRAW,
            chain, samples = all_samples, stats = all_stats,
            final_metric = Σ_lap, final_step_size = Float64(ckpt.step_size),
            seconds = Float64(ckpt.elapsed_s),
            n_div_adapt, n_div_draw, steps_adapt, steps_draw,
            resumed = true, n_prev_draws = N_DRAW, n_cont_draws = 0,
        ))
        say("Saved rung_$r/chain_$k.jls directly from completed checkpoint draws ($N_DRAW/$N_DRAW)")
        return
    end

    n_rem = N_DRAW - n_done
    x0_cont = Float64.(copy(ckpt.samples[ckpt.iter]))
    n_adapt_cont = SMOKE ? 10 : 50
    step_size0 = Float64(ckpt.step_size)

    metric0 = if n_done >= 50
        mat_prev = reduce(vcat, transpose.(prev_samples))
        Σ_emp = Matrix{Float64}(Symmetric(cov(mat_prev)))
        cand_m = Matrix{Float64}(Symmetric(0.5 .* Σ_emp .+ 0.5 .* Σ_lap))
        isposdef(cand_m) ? cand_m : Σ_lap
    else
        Σ_lap
    end

    rng = Xoshiro(seed_cont)
    total_cont = n_adapt_cont + n_rem
    say(@sprintf("Rung %d Chain %d continuation (seed=%d): %d warmup (adapt_metric=true, emp_blend=%s, eps0=%.4g) + %d draws = %d total",
                 r, k, seed_cont, n_adapt_cont, string(n_done >= 50 && metric0 !== Σ_lap), step_size0, n_rem, total_cont))

    resume_ckpt_path = joinpath(rdir, "chain_$(k)_resume_ckpt.jls")
    t_start = time()
    θ_hist = Vector{Vector{Float64}}()
    st_hist = NamedTuple[]

    cb = function (i, θ, st, h, κ, adaptor)
        push!(θ_hist, copy(θ))
        push!(st_hist, st)
        if i <= 3 || i == 5 || i % CKPT_EVERY == 0 || i == total_cont
            elapsed_h = (time() - t_start) / 3600
            say(@sprintf("r=%d ch=%d (resume): iter %d/%d (%.2f h) | depth=%d steps=%d eps=%.3g acc=%.2f div=%s lp=%.2f",
                         r, k, i, total_cont, elapsed_h, st.tree_depth, st.n_steps, st.step_size,
                         st.acceptance_rate, st.numerical_error, st.log_density))
        end
        if i % CKPT_EVERY == 0 || i == total_cont
            serialize(resume_ckpt_path, (;
                rung = r, k, iter = i, total = total_cont, samples = θ_hist, stats = st_hist,
                step_size = κ.τ.integrator.ϵ, elapsed_s = time() - t_start,
                orig_iter = Int(ckpt.iter), n_prev_draws = n_done,
            ))
        end
    end

    res = syn3a_sample_nuts(s_p2; rng = rng, x0 = x0_cont, n_samples = total_cont,
                            n_adapts = n_adapt_cont, metric = metric0, adapt_metric = true,
                            step_size = step_size0, max_initial_step = step_size0,
                            target_accept = 0.8, max_depth = SMOKE ? 4 : 8,
                            drop_warmup = true, callback = cb)

    cont_draws = Vector{Float64}[Float64.(copy(x)) for x in res.samples[(n_adapt_cont + 1):end]]
    cont_stats = NamedTuple[st for st in res.stats[(n_adapt_cont + 1):end]]
    length(cont_draws) == n_rem || error("Expected $n_rem continuation draws, got $(length(cont_draws))")

    final_samples = vcat(prev_samples, cont_draws)
    final_stats = vcat(prev_stats, cont_stats)
    length(final_samples) == N_DRAW || error("Expected $N_DRAW final draws, got $(length(final_samples))")

    prev_all_samples = Vector{Float64}[Float64.(copy(ckpt.samples[i])) for i in 1:prev_end]
    prev_all_stats = NamedTuple[ckpt.stats[i] for i in 1:prev_end]
    all_samples = vcat(prev_all_samples, Vector{Float64}[Float64.(copy(x)) for x in res.samples])
    all_stats = vcat(prev_all_stats, NamedTuple[st for st in res.stats])

    n_div_adapt = count(st -> st.is_adapt && st.numerical_error, all_stats)
    n_div_draw = count(st -> st.numerical_error, final_stats)
    steps_adapt = sum(st.n_steps for st in all_stats if st.is_adapt; init = 0)
    steps_draw = sum(st.n_steps for st in final_stats; init = 0)

    say(@sprintf("Rung %d Chain %d resume finished in %.2f h: eps=%.4g, draw_steps=%d, draw_divs=%d",
                 r, k, res.seconds / 3600, res.final_step_size, steps_draw, n_div_draw))

    chain = build_chains_object(s_p2, final_samples, final_stats, N_DRAW)
    meta = env_meta()
    serialize(out_path, (;
        meta, rung = r, k, seed = seed_cont, orig_seed, x0 = x0_cont,
        adapt_metric = true, n_adapt = orig_adapt + n_adapt_cont, n_draw = N_DRAW,
        chain, samples = all_samples, stats = all_stats,
        final_metric = res.final_metric, final_step_size = res.final_step_size,
        seconds = Float64(ckpt.elapsed_s) + res.seconds,
        n_div_adapt, n_div_draw, steps_adapt, steps_draw,
        resumed = true, n_prev_draws = n_done, n_cont_draws = n_rem,
    ))
    isfile(resume_ckpt_path) && rm(resume_ckpt_path)
    say("Saved rung_$r/chain_$k.jls (combined $n_done prev + $n_rem resumed = $N_DRAW draws)")
end

function main()
    length(ARGS) == 3 || error("Usage: resume_chain.jl <outdir> <rung> <k>")
    out = abspath(ARGS[1])
    r = parse(Int, ARGS[2])
    k = parse(Int, ARGS[3])
    say("M10 resume_chain outdir=$out rung=$r k=$k threads=$(Threads.nthreads()) SMOKE=$SMOKE")
    resume_chain(out, r, k)
    say("resume_chain complete.")
end

main()

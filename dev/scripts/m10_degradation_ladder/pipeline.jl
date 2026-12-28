#!/usr/bin/env julia
# M10 (KIM-97): Five-rung observation-degradation ladder on the full JCVI-syn3A cell model.
#
# Reuses M15's archived 50-cell dataset (`/fred/oz022/tkimpson/infercell-m15-archive-2026-12-20/dataset.jls`)
# so all 5 rungs share identical ground-truth parameters `x_true`, latent trajectories, and
# compatibility with M16's archived oracle/prior ensembles.
#
# Usage:
#   julia --project --threads=N dev/scripts/m10_degradation_ladder/pipeline.jl <stage> <outdir> [args...]
#
# Stages:
#   prep      <outdir>               Thin d.ds.transcripts once at SYN3A_M10_PCAP -> thinned_transcripts.jls.
#   pass1     <outdir> <r>           Truth-blind fixed-point reference centering -> rung_<r>/pass1.jls.
#   laplace   <outdir> <r>           Pass 2 MAP + 7x7 Hessian + PSIS Laplace-IS + 1,200 Laplace draws.
#   chain     <outdir> <r> <k>       NUTS chain k in 1..N_CHAINS with checkpointing -> chain_<k>.jls.
#   pred_traj <outdir> <r> <method>  100 draws x 50 cells @ 105 min (0-52 PPC + 53-105 F4C) for laplace|nuts.
#   pred_int  <outdir> <r> <method>  100 draws x 50 paired cells (CHOLt.Const1@0.55) @ 180 min (BLOCK_IDX/N_BLOCKS).

using InferCell
using InferCell: syn3a_model, syn3a_param_names, syn3a_genes, syn3a_engine,
                 syn3a_cell, syn3a_doubling, syn3a_multipliers,
                 build_syn3a_mean_field, syn3a_with_reference,
                 syn3a_mixed_parameter_names, syn3a_mixed_prior_median, syn3a_mixed_prior_sd,
                 syn3a_mixed_box, syn3a_mixed_theta,
                 syn3a_mixed_logdensity, syn3a_mixed_logdensity_and_gradient,
                 syn3a_reference_ensemble, syn3a_delta_S_R,
                 syn3a_map_optimize, syn3a_laplace_hessian, syn3a_sample_nuts,
                 syn3a_thin_transcripts, syn3a_ladder_rung_config,
                 syn3a_degradation_setup, syn3a_laplace_draws,
                 simulate_cells, simulate, Knockdown, intervene,
                 SYN3A_M15_BLOCK, SYN3A_M15_PANEL, SYN3A_M10_PCAP,
                 SYN3A_DEFAULT_PRIOR_GSD, SYN3A_DNTP_THROTTLE_K
using Distributions
using LinearAlgebra
using Statistics
using Random
using Serialization
using Printf
using Dates
using MCMCChains

include(joinpath(@__DIR__, "..", "fullcell_chain_cost", "sampler", "psis.jl"))

const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const M15_ARCHIVE_DIR = "/fred/oz022/tkimpson/infercell-m15-archive-2026-12-20"
const DATASET_PATH = joinpath(M15_ARCHIVE_DIR, "dataset.jls")

const SMOKE = get(ENV, "SMOKE", "0") == "1"
envint(k, d) = (v = strip(get(ENV, k, "")); isempty(v) ? d : parse(Int, v))

const SHORT_NAMES = ["riboKcat", "mRNA_deg", "rnaPolKcat", "CHOLt", "FAt", "FBA", "sigma_b"]

const N_INIT_GRID = envint("N_INIT_GRID", SMOKE ? 16 : 48)
const N_CAND_REF  = envint("N_CAND_REF",  SMOKE ? 12 : 48)
const N_REF_INIT  = envint("N_REF_INIT",  SMOKE ? 12 : 200)
const N_REF       = envint("N_REF",       SMOKE ? 16 : 400)
const N_IS        = envint("N_IS",        SMOKE ? 40 : 2000)
const N_LAP_DRAWS = envint("N_LAP_DRAWS", SMOKE ? 30 : 1200)
const N_CHAINS    = envint("N_CHAINS",    SMOKE ? 2  : 4)
const N_DRAW      = envint("N_DRAW",      SMOKE ? 15 : 300)
const CKPT_EVERY  = envint("CKPT_EVERY",  SMOKE ? 5  : 10)

const N_PRED_DRAWS     = envint("N_PRED_DRAWS",     SMOKE ? 6 : 100)
const N_CELLS          = envint("N_CELLS",          SMOKE ? 6 : 50)
const HORIZON_TRAJ_MIN = envint("HORIZON_TRAJ_MIN", 105)
const TRAJ_MINUTES     = HORIZON_TRAJ_MIN + 1    # 106 (minutes 0..105)
const HORIZON_INT_MIN  = envint("HORIZON_INT_MIN",  180)
const HORIZON_INT_S    = 60.0 * HORIZON_INT_MIN  # 10,800 s

const INTERVENTION_TARGET = "CHOLt.Const1"
const INTERVENTION_DOSE   = 0.55

const BLOCK_IDX = envint("BLOCK_IDX", 1)
const N_BLOCKS  = envint("N_BLOCKS",  1)

# Strictly disjoint deterministic seeds (< 1000 * 2^32)
const SEED_THIN       = 10_20261222
const SEED_IS_BASE    = 10_010_000
const SEED_LAP_BASE   = 10_020_000
const SEED_CHAIN_BASE = 10_030_000
const SEED_REF_BASE   = 10_000_000_000
const SEED_TRAJ_BASE  = 10_100_000_000
const SEED_INT_BASE   = 10_200_000_000

say(s...) = (println(Dates.format(now(), "HH:MM:SS"), "  ", s...); flush(stdout))

function env_meta()
    commit = try readchomp(`git -C $REPO rev-parse HEAD`) catch; "unknown" end
    dirty = try !isempty(readchomp(`git -C $REPO status --porcelain -- src dev/scripts/m10_degradation_ladder`)) catch; true end
    return (; commit, dirty, job = get(ENV, "SLURM_JOB_ID", "local"),
            host = gethostname(), threads = Threads.nthreads(),
            julia = string(VERSION), smoke = SMOKE, timestamp = string(Dates.now()))
end

const CellOutcome = NamedTuple{(:seed, :q, :failure), Tuple{Int, Float64, Symbol}}
to_outcomes(cs::AbstractVector) = CellOutcome[(; seed = c.seed, q = c.q, failure = c.failure) for c in cs]

function rung_dir(out::AbstractString, r::Int)
    1 <= r <= 5 || throw(ArgumentError("rung r must be in 1:5, got $r"))
    return joinpath(out, "rung_$r")
end

function draw_block_range(n_draws::Int)
    1 <= BLOCK_IDX <= N_BLOCKS || error("BLOCK_IDX=$BLOCK_IDX out of 1:$N_BLOCKS")
    per = cld(n_draws, N_BLOCKS)
    lo = (BLOCK_IDX - 1) * per + 1
    hi = min(n_draws, BLOCK_IDX * per)
    lo <= hi || error("Empty block range for BLOCK_IDX=$BLOCK_IDX, N_BLOCKS=$N_BLOCKS, n_draws=$n_draws")
    return lo:hi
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

# ---------------------------------------------------------------------------------------
# Stage: prep

function stage_prep(out::AbstractString)
    mkpath(out)
    path = joinpath(out, "thinned_transcripts.jls")
    if isfile(path)
        say("thinned_transcripts.jls already exists; skipping prep")
        return
    end
    d = deserialize(DATASET_PATH)
    tr = Array{Int, 3}(d.ds.transcripts)
    thinned = syn3a_thin_transcripts(Xoshiro(SEED_THIN), tr, SYN3A_M10_PCAP)
    raw_sum = sum(tr)
    thin_sum = sum(thinned)
    say(@sprintf("Thinned transcripts at p_cap=%.2f (seed=%d): %d -> %d total counts (ratio=%.4f)",
                 SYN3A_M10_PCAP, SEED_THIN, raw_sum, thin_sum, thin_sum / max(raw_sum, 1)))
    serialize(path, (; meta = env_meta(), p_cap = SYN3A_M10_PCAP, seed = SEED_THIN,
                     transcripts = thinned, raw_sum, thin_sum))
    say("Saved $path")
end

# ---------------------------------------------------------------------------------------
# Stage: pass1 <outdir> <r>

function stage_pass1(out::AbstractString, r::Int)
    rdir = rung_dir(out, r)
    mkpath(rdir)
    path = joinpath(rdir, "pass1.jls")
    if isfile(path)
        say("rung_$r/pass1.jls already exists; skipping")
        return
    end

    d = deserialize(DATASET_PATH)
    cfg = syn3a_ladder_rung_config(r)
    m = syn3a_model()
    mf = build_syn3a_mean_field(m; dntp_throttle_K = SYN3A_DNTP_THROTTLE_K)
    s1 = load_rung_setup(d, r, out; m, mf)
    C_data = length(d.ds.seeds)

    say("Rung $r ($(cfg.label)): timing log-density & segment-adjoint gradient...")
    x0 = syn3a_mixed_prior_median(s1)
    syn3a_mixed_logdensity_and_gradient(s1, x0)  # warm up JIT
    t_lp = @elapsed lp0 = syn3a_mixed_logdensity(s1, x0)
    t_grad = @elapsed lp0_g, g0 = syn3a_mixed_logdensity_and_gradient(s1, x0)
    say(@sprintf("Rung %d prior median (δ=0): lp=%.3f, |lp-lp_g|=%.2e; logdensity=%.2f s, logdensity+grad=%.2f s",
                 r, lp0, abs(lp0 - lp0_g), t_lp, t_grad))

    # Disjoint deterministic reference cell seeds for rung r
    ref_seed_idx = 0
    all_ref_seeds = Int[]
    ds_seed_set = Set(Int.(d.ds.seeds))
    function next_ref_seeds(n::Int)
        out_s = Int[]
        sizehint!(out_s, n)
        for _ in 1:n
            ref_seed_idx += 1
            cand = SEED_REF_BASE + (r - 1) * 1_000_000 + ref_seed_idx
            cand in ds_seed_set && error("Reference seed collision with ds.seeds at $cand")
            push!(out_s, cand)
            push!(all_ref_seeds, cand)
        end
        return out_s
    end

    eff_rate_ratio(R_mat) = r == 5 ? ones(Float64, size(R_mat)) : R_mat

    x_init = copy(x0)
    x_init[end] = log(0.5)
    say("Rung $r Pass 1a: running δ=0, R=1 MAP starting from prior median (init σ_b=0.5)...")
    t_map1a = @elapsed mp1a = syn3a_map_optimize(s1; x0 = x_init,
                                                 maxiters = SMOKE ? 12 : (r == 1 ? 60 : 30),
                                                 g_tol = 1e-1, f_reltol = 1e-11, verbose = true)
    say(@sprintf("Rung %d Pass 1a MAP done in %.1f s (%d iters, %d evals, converged=%s, lp=%.3f)",
                 r, t_map1a, mp1a.iters, mp1a.nevals, mp1a.converged, mp1a.lp))
    for i in eachindex(SHORT_NAMES)
        @printf("  %-11s: MAP1a=%+.4f  truth=%+.4f  diff=%+.4f\n",
                SHORT_NAMES[i], mp1a.x[i], d.x_true[i], mp1a.x[i] - d.x_true[i])
    end
    flush(stdout)

    candidates = NamedTuple[]
    x_fp_start_pt = copy(mp1a.x)
    selected_cand = "std"

    if r >= 2
        # Candidate 1 ("std"): center Pass 1a MAP with N_INIT_GRID cells -> 18-iter polish ->
        # re-center with N_CAND_REF cells -> 10-iter polish for apples-to-apples centered lp.
        say("Rung $r Pass 1 candidate [std]: simulating $N_INIT_GRID cells at MAP1a...")
        std_seeds1 = next_ref_seeds(N_INIT_GRID)
        runs_std1 = syn3a_reference_ensemble(s1, mp1a.x, std_seeds1; threaded = true)
        dsr_std1 = syn3a_delta_S_R(s1, mp1a.x, runs_std1; C = C_data)
        s_std1 = syn3a_with_reference(s1, dsr_std1.delta, dsr_std1.S;
                                      rate_ratio = eff_rate_ratio(dsr_std1.rate_ratio))
        x_std0 = copy(mp1a.x); x_std0[end] = log(0.25)
        mp_std1 = syn3a_map_optimize(s_std1; x0 = x_std0, maxiters = SMOKE ? 10 : 18,
                                     g_tol = 1e-1, f_reltol = 1e-11, verbose = false)
        std_seeds2 = next_ref_seeds(N_CAND_REF)
        runs_std2 = syn3a_reference_ensemble(s1, mp_std1.x, std_seeds2; threaded = true)
        dsr_std2 = syn3a_delta_S_R(s1, mp_std1.x, runs_std2; C = C_data)
        s_std2 = syn3a_with_reference(s1, dsr_std2.delta, dsr_std2.S;
                                      rate_ratio = eff_rate_ratio(dsr_std2.rate_ratio))
        mp_std2 = syn3a_map_optimize(s_std2; x0 = mp_std1.x, maxiters = SMOKE ? 6 : 10,
                                     g_tol = 5e-2, f_reltol = 1e-11, verbose = false)
        push!(candidates, (; name = "std", lp = mp_std2.lp, x = copy(mp_std2.x), iters = mp_std1.iters + mp_std2.iters))

        # Candidates 2 & 3: symmetric truth-blind riboKcat sweep (-0.4, +0.4) centered with N_CAND_REF cells.
        for ribo in (-0.4, 0.4)
            cname = @sprintf("ribo=%+.1f", ribo)
            xk = copy(x0)
            xk[1] = ribo
            xk[end] = log(0.25)
            say("Rung $r Pass 1 candidate [$cname]: simulating $N_CAND_REF cells at x0=$xk...")
            c_seeds1 = next_ref_seeds(N_CAND_REF)
            runs_c1 = syn3a_reference_ensemble(s1, xk, c_seeds1; threaded = true)
            dsr_c1 = syn3a_delta_S_R(s1, xk, runs_c1; C = C_data)
            s_c1 = syn3a_with_reference(s1, dsr_c1.delta, dsr_c1.S;
                                        rate_ratio = eff_rate_ratio(dsr_c1.rate_ratio))
            mp_c1 = syn3a_map_optimize(s_c1; x0 = xk, maxiters = SMOKE ? 10 : 22,
                                       g_tol = 1e-1, f_reltol = 1e-11, verbose = false)
            c_seeds2 = next_ref_seeds(N_CAND_REF)
            runs_c2 = syn3a_reference_ensemble(s1, mp_c1.x, c_seeds2; threaded = true)
            dsr_c2 = syn3a_delta_S_R(s1, mp_c1.x, runs_c2; C = C_data)
            s_c2 = syn3a_with_reference(s1, dsr_c2.delta, dsr_c2.S;
                                        rate_ratio = eff_rate_ratio(dsr_c2.rate_ratio))
            mp_c2 = syn3a_map_optimize(s_c2; x0 = mp_c1.x, maxiters = SMOKE ? 6 : 10,
                                       g_tol = 5e-2, f_reltol = 1e-11, verbose = false)
            push!(candidates, (; name = cname, lp = mp_c2.lp, x = copy(mp_c2.x), iters = mp_c1.iters + mp_c2.iters))
        end

        say("Rung $r Pass 1 candidate comparison (self-consistent centered lp):")
        for cand in candidates
            xs_str = join([@sprintf("%+.3f", xi) for xi in cand.x], ", ")
            say(@sprintf("  %-10s: lp=%12.3f  x=[%s]", cand.name, cand.lp, xs_str))
        end
        best_idx = argmax([isfinite(c.lp) ? c.lp : -Inf for c in candidates])
        best_cand = candidates[best_idx]
        selected_cand = best_cand.name
        x_fp_start_pt = copy(best_cand.x)
        say(@sprintf("Rung %d selected Pass 1 candidate: [%s] (centered lp=%.3f)", r, selected_cand, best_cand.lp))
    end

    init_seeds = next_ref_seeds(N_REF_INIT)
    say("Rung $r Pass 1b (fp 1): simulating $N_REF_INIT native-engine cells at [$selected_cand] on $(Threads.nthreads()) threads...")
    t_ens0 = @elapsed runs0 = syn3a_reference_ensemble(s1, x_fp_start_pt, init_seeds; threaded = true)
    dsr_fp = syn3a_delta_S_R(s1, x_fp_start_pt, runs0; C = C_data)
    say(@sprintf("Rung %d Pass 1b (fp 1) done in %.1f s: n_ok=%d, δ∈[%.3f, %.3f], med|δ|=%.3f",
                 r, t_ens0, dsr_fp.n_ok, minimum(dsr_fp.delta), maximum(dsr_fp.delta), median(abs.(dsr_fp.delta))))

    x_cur = copy(x_fp_start_pt)
    x_start_fp = copy(x_fp_start_pt)
    r == 1 && (x_start_fp[end] = log(0.25))
    mp1 = mp1a
    fp_tol = 0.015
    max_fp = SMOKE ? 1 : 4
    fp_trace = NamedTuple[]
    t_map1 = @elapsed for fp_it in 1:max_fp
        s_fp = syn3a_with_reference(s1, dsr_fp.delta, dsr_fp.S;
                                    rate_ratio = eff_rate_ratio(dsr_fp.rate_ratio))
        say("Rung $r Pass 1c (fp $fp_it/$max_fp): running centered MAP...")
        mp1 = syn3a_map_optimize(s_fp; x0 = x_start_fp, maxiters = SMOKE ? 12 : 60,
                                 g_tol = 5e-2, f_reltol = 1e-11, verbose = true)
        dx = maximum(abs.(mp1.x[1:(end - 1)] .- x_cur[1:(end - 1)]))
        say(@sprintf("Rung %d Pass 1c (fp %d): %d iters, lp=%.3f, ||Δx_block||_∞=%.4f (tol %.3f)",
                     r, fp_it, mp1.iters, mp1.lp, dx, fp_tol))
        for i in eachindex(SHORT_NAMES)
            @printf("  %-11s: fp%d=%+.4f  truth=%+.4f  diff=%+.4f\n",
                    SHORT_NAMES[i], fp_it, mp1.x[i], d.x_true[i], mp1.x[i] - d.x_true[i])
        end
        flush(stdout)
        push!(fp_trace, (; fp_it, x = copy(mp1.x), dx, lp = mp1.lp, iters = mp1.iters))
        x_cur = copy(mp1.x)
        x_start_fp = copy(mp1.x)
        if dx <= fp_tol || fp_it == max_fp
            break
        end
        fp_seeds = next_ref_seeds(N_REF_INIT)
        say("Rung $r Pass 1b (fp $(fp_it + 1)): simulating $N_REF_INIT native-engine cells at fp$fp_it...")
        t_efp = @elapsed runs_fp = syn3a_reference_ensemble(s1, x_cur, fp_seeds; threaded = true)
        dsr_fp = syn3a_delta_S_R(s1, x_cur, runs_fp; C = C_data)
        say(@sprintf("Rung %d Pass 1b (fp %d) done in %.1f s: n_ok=%d, δ∈[%.3f, %.3f], med|δ|=%.3f",
                     r, fp_it + 1, t_efp, dsr_fp.n_ok, minimum(dsr_fp.delta), maximum(dsr_fp.delta),
                     median(abs.(dsr_fp.delta))))
    end

    ref_seeds = next_ref_seeds(N_REF)
    say("Rung $r: simulating $N_REF native-engine reference cells at converged θ_ref on $(Threads.nthreads()) threads...")
    t_ens = @elapsed runs = syn3a_reference_ensemble(s1, mp1.x, ref_seeds; threaded = true)
    say(@sprintf("Rung %d reference ensemble done in %.1f s", r, t_ens))

    say("Rung $r: computing final (δ, S, R) at θ_ref...")
    t_dsr = @elapsed dsr = syn3a_delta_S_R(s1, mp1.x, runs; C = C_data)
    R_final = eff_rate_ratio(dsr.rate_ratio)
    tx_seg_start = s1.tx_mode === :marginal ? 1 : s1.tx_start
    R_scored = R_final[:, tx_seg_start:end]
    Rdeg_scored = dsr.R_deg[:, tx_seg_start:end]

    say(@sprintf("Rung %d δ, S, R computed in %.1f s: n_ok=%d, n_failed=%d", r, t_dsr, dsr.n_ok, dsr.n_failed))
    say(@sprintf("Rung %d δ range: [%.4f, %.4f], median |δ|=%.4f", r, minimum(dsr.delta), maximum(dsr.delta), median(abs.(dsr.delta))))
    say(@sprintf("Rung %d S trace: %.4f, min/max eig: %.3e / %.3e", r, tr(dsr.S), minimum(eigvals(Symmetric(dsr.S))), maximum(eigvals(Symmetric(dsr.S)))))
    say(@sprintf("Rung %d R(θ_ref) (segs %d:%d): min=%.4f, q05=%.4f, med=%.4f, q95=%.4f, max=%.4f",
                 r, tx_seg_start, size(R_final, 2), minimum(R_scored), quantile(vec(R_scored), 0.05),
                 median(R_scored), quantile(vec(R_scored), 0.95), maximum(R_scored)))

    meta = env_meta()
    serialize(path, (; meta, rung = r, cfg, x_ref = mp1.x, mp1, mp1a, candidates, selected_cand,
                     fp_trace, ref_seeds, all_ref_seeds, delta = dsr.delta, S = dsr.S,
                     rate_ratio = R_final, rate_ratio_raw = dsr.rate_ratio,
                     R_deg = dsr.R_deg, m_ref = dsr.m_ref, xbar = dsr.xbar,
                     n_ok = dsr.n_ok, n_failed = dsr.n_failed,
                     t_lp, t_grad, t_map1a, t_map1, t_ens, t_dsr))

    open(joinpath(rdir, "pass1.md"), "w") do io
        println(io, "# M10 Rung $r (`$(cfg.name)`) Pass 1 MAP & Reference Ensemble\n")
        println(io, "- Label: $(cfg.label)")
        println(io, "- Commit: `$(meta.commit)` | Job: `$(meta.job)` on `$(meta.host)` ($(meta.threads) threads)")
        println(io, @sprintf("- Single eval timing: logdensity `%.2f s`, logdensity + grad `%.2f s`", t_lp, t_grad))
        println(io, @sprintf("- Pass 1a MAP: %d iters, %.1f s; selected start `[%s]`; fixed-point centering: %d step(s), %.1f s (final ||Δx_block||_∞ = %.4f)",
                             mp1a.iters, t_map1a, selected_cand, length(fp_trace), t_map1, last(fp_trace).dx))
        if !isempty(candidates)
            println(io, "\n## Candidate Basin Sweep\n")
            println(io, "| Candidate | Centered `lp` | `x` |")
            println(io, "|---|---:|---|")
            for cand in candidates
                xs_str = join([@sprintf("%+.3f", xi) for xi in cand.x], ", ")
                @printf(io, "| `%s` | %.3f | `[%s]` |\n", cand.name, cand.lp, xs_str)
            end
            println(io)
        end
        println(io, @sprintf("- Reference ensemble: %d/%d completed cells in %.1f s; (δ, S, R) in %.1f s",
                             dsr.n_ok, N_REF, t_ens, t_dsr))
        println(io, @sprintf("- `δ` (%d bulk obs): `[%.4f, %.4f]`, median `|δ| = %.4f`; `tr(S) = %.4f`",
                             length(dsr.delta), minimum(dsr.delta), maximum(dsr.delta), median(abs.(dsr.delta)), tr(dsr.S)))
        println(io, @sprintf("- `R(θ_ref)` (segs %d:%d): min `%.4f`, median `%.4f`, max `%.4f`\n",
                             tx_seg_start, size(R_final, 2), minimum(R_scored), median(R_scored), maximum(R_scored)))
        println(io, "| Parameter | `x_true` | `x_ref` | `x_ref - x_true` |")
        println(io, "|---|---:|---:|---:|")
        for i in eachindex(SHORT_NAMES)
            @printf(io, "| `%s` | %+.4f | %+.4f | %+.4f |\n",
                    SHORT_NAMES[i], d.x_true[i], mp1.x[i], mp1.x[i] - d.x_true[i])
        end
    end
    say("Saved rung_$r/pass1.jls and pass1.md")
end

# ---------------------------------------------------------------------------------------
# Stage: laplace <outdir> <r>

function stage_laplace(out::AbstractString, r::Int)
    rdir = rung_dir(out, r)
    path = joinpath(rdir, "laplace.jls")
    if isfile(path)
        say("rung_$r/laplace.jls already exists; skipping")
        return
    end
    d = deserialize(DATASET_PATH)
    p1 = deserialize(joinpath(rdir, "pass1.jls"))
    cfg = syn3a_ladder_rung_config(r)
    m = syn3a_model()
    mf = build_syn3a_mean_field(m; dntp_throttle_K = SYN3A_DNTP_THROTTLE_K)
    s_base = load_rung_setup(d, r, out; m, mf)
    s_p2 = syn3a_with_reference(s_base, p1.delta, p1.S; rate_ratio = p1.rate_ratio)

    say("Rung $r: running Pass 2 MAP...")
    t_map = @elapsed mp = syn3a_map_optimize(s_p2; x0 = p1.x_ref, maxiters = SMOKE ? 12 : 80,
                                             g_tol = 1e-2, f_reltol = 1e-11, verbose = true)
    say(@sprintf("Rung %d Pass 2 MAP done in %.1f s (%d iters, %d evals, lp=%.3f)",
                 r, t_map, mp.iters, mp.nevals, mp.lp))

    say("Rung $r: computing exact 7x7 Hessian via central differences of adjoint gradient...")
    t_hess = @elapsed lap = syn3a_laplace_hessian(s_p2, mp.x; h = 1e-4, threaded = true)
    sd = sqrt.(diag(lap.Σ))
    say(@sprintf("Rung %d Hessian done in %.1f s: nfloor=%d, eigvals=[%.2e .. %.2e], κ=%.2e",
                 r, t_hess, lap.nfloor, minimum(lap.eigenvalues), maximum(lap.eigenvalues),
                 maximum(lap.eigenvalues) / max(minimum(lap.eigenvalues), 1e-12)))

    # PSIS Laplace-IS
    D = length(mp.x)
    q = MvNormal(mp.x, Symmetric(lap.Σ))
    rng_is = Xoshiro(SEED_IS_BASE + r)
    X_is = rand(rng_is, q, N_IS)
    lq = [logpdf(q, @view X_is[:, i]) for i in 1:N_IS]
    lp = fill(-Inf, N_IS)
    say("Rung $r: evaluating $N_IS PSIS Laplace-IS log densities on $(Threads.nthreads()) threads...")
    t_is = @elapsed Threads.@threads :dynamic for i in 1:N_IS
        v = syn3a_mixed_logdensity(s_p2, @view X_is[:, i])
        lp[i] = isnan(v) ? -Inf : v
    end
    n_nonfin = count(!isfinite, lp)
    ps = psis(lp .- lq)
    w = exp.(ps.lw)
    m_is, sd_is = weighted_moments(permutedims(X_is), w)
    say(@sprintf("Rung %d PSIS done in %.1f s: k̂=%.3f (threshold %.3f), ESS=%.1f / %d, non-finite=%d",
                 r, t_is, ps.k, ps.threshold, ps.ess, N_IS, n_nonfin))
    is_res = (; X = X_is, lp, lq, ps, mean = m_is, sd = sd_is, n_nonfin, seconds = t_is)

    # Box-clamped Laplace posterior draws
    lap_draws = syn3a_laplace_draws(Xoshiro(SEED_LAP_BASE + r), mp.x, lap.Σ, N_LAP_DRAWS; s = s_p2)
    say(@sprintf("Rung %d Laplace draws: %d draws generated, n_clamped=%d", r, N_LAP_DRAWS, lap_draws.n_clamped))

    z_lap = (mp.x .- d.x_true) ./ sd
    meta = env_meta()
    serialize(path, (; meta, rung = r, cfg, mp, lap, sd, z_lap, x_map = mp.x,
                     Σ = lap.Σ, H = lap.H, is_res, lap_draws,
                     n_clamped = lap_draws.n_clamped, t_map, t_hess))

    open(joinpath(rdir, "laplace.md"), "w") do io
        println(io, "# M10 Rung $r (`$(cfg.name)`) Pass 2 Laplace & PSIS-IS\n")
        println(io, "- Label: $(cfg.label)")
        println(io, "- Commit: `$(meta.commit)` | Job: `$(meta.job)` on `$(meta.host)` ($(meta.threads) threads)")
        println(io, @sprintf("- Hessian: `nfloor = %d`, eigenvalues `[%.2e .. %.2e]`",
                             lap.nfloor, minimum(lap.eigenvalues), maximum(lap.eigenvalues)))
        println(io, @sprintf("- PSIS Laplace-IS (%d draws in %.1f s): **`k̂ = %.3f`** (threshold %.3f), **ESS = %.1f / %d**, non-finite = %d",
                             N_IS, t_is, ps.k, ps.threshold, ps.ess, N_IS, n_nonfin))
        println(io, "- Laplace draws (`N = $N_LAP_DRAWS`, seed `$(SEED_LAP_BASE + r)`): `n_clamped = $(lap_draws.n_clamped)`\n")
        println(io, "| Parameter | `x_true` | MAP ± SD (z) | PSIS-IS mean ± SD (z) |")
        println(io, "|---|---:|---|---|")
        for i in eachindex(SHORT_NAMES)
            z_is = (m_is[i] - d.x_true[i]) / sd_is[i]
            @printf(io, "| `%s` | %+.4f | %+.4f ± %.4f (%+.2f) | %+.4f ± %.4f (%+.2f) |\n",
                    SHORT_NAMES[i], d.x_true[i], mp.x[i], sd[i], z_lap[i], m_is[i], sd_is[i], z_is)
        end
    end
    say("Saved rung_$r/laplace.jls and laplace.md")
end

# ---------------------------------------------------------------------------------------
# Stage: chain <outdir> <r> <k>

function stage_chain(out::AbstractString, r::Int, k::Int)
    1 <= k <= N_CHAINS || error("chain index $k out of 1:$N_CHAINS")
    rdir = rung_dir(out, r)
    path = joinpath(rdir, "chain_$k.jls")
    if isfile(path)
        say("rung_$r/chain_$k.jls already exists; skipping")
        return
    end

    d = deserialize(DATASET_PATH)
    p1 = deserialize(joinpath(rdir, "pass1.jls"))
    lap = deserialize(joinpath(rdir, "laplace.jls"))
    m = syn3a_model()
    mf = build_syn3a_mean_field(m; dntp_throttle_K = SYN3A_DNTP_THROTTLE_K)
    s_base = load_rung_setup(d, r, out; m, mf)
    s_p2 = syn3a_with_reference(s_base, p1.delta, p1.S; rate_ratio = p1.rate_ratio)

    seed = SEED_CHAIN_BASE + 100 * r + k
    rng = Xoshiro(seed)
    lo, hi = syn3a_mixed_box(s_p2)
    q_start = MvNormal(lap.x_map, Symmetric(0.25 .* lap.Σ))
    x0 = copy(lap.x_map)
    for _ in 1:20
        cand = clamp.(rand(rng, q_start), lo, hi)
        if isfinite(syn3a_mixed_logdensity(s_p2, cand))
            x0 = cand
            break
        end
    end

    adapt_metric = (r >= 4 || lap.is_res.ps.k >= 0.4)
    n_adapt_default = SMOKE ? (adapt_metric ? 24 : 10) : (adapt_metric ? 200 : 50)
    n_adapt = envint("N_ADAPT", n_adapt_default)
    total = n_adapt + N_DRAW
    say(@sprintf("Rung %d Chain %d (seed=%d): %d warmup (adapt_metric=%s, k̂=%.3f) + %d draws = %d total",
                 r, k, seed, n_adapt, string(adapt_metric), lap.is_res.ps.k, N_DRAW, total))

    ckpt_path = joinpath(rdir, "chain_$(k)_ckpt.jls")
    t_start = time()
    θ_hist = Vector{Vector{Float64}}()
    st_hist = NamedTuple[]

    cb = function (i, θ, st, h, κ, adaptor)
        push!(θ_hist, copy(θ))
        push!(st_hist, st)
        if i <= 3 || i == 5 || i % CKPT_EVERY == 0 || i == total
            elapsed_h = (time() - t_start) / 3600
            say(@sprintf("r=%d ch=%d: iter %d/%d (%.2f h) | depth=%d steps=%d eps=%.3g acc=%.2f div=%s lp=%.2f",
                         r, k, i, total, elapsed_h, st.tree_depth, st.n_steps, st.step_size,
                         st.acceptance_rate, st.numerical_error, st.log_density))
        end
        if i % CKPT_EVERY == 0 || i == total
            serialize(ckpt_path, (; rung = r, k, iter = i, total, samples = θ_hist, stats = st_hist,
                                  step_size = κ.τ.integrator.ϵ, elapsed_s = time() - t_start))
        end
    end

    res = syn3a_sample_nuts(s_p2; rng = rng, x0 = x0, n_samples = total, n_adapts = n_adapt,
                            metric = lap.Σ, adapt_metric = adapt_metric, step_size = 0.5,
                            max_initial_step = 0.5, target_accept = 0.8,
                            max_depth = SMOKE ? 4 : 8, drop_warmup = true, callback = cb)

    n_div_adapt = count(st -> st.is_adapt && st.numerical_error, res.stats)
    n_div_draw = count(st -> !st.is_adapt && st.numerical_error, res.stats)
    steps_adapt = sum(st.n_steps for st in res.stats if st.is_adapt; init = 0)
    steps_draw = sum(st.n_steps for st in res.stats if !st.is_adapt; init = 0)
    say(@sprintf("Rung %d Chain %d finished in %.2f h: eps=%.4g, steps=%d+%d, divs=%d+%d",
                 r, k, res.seconds / 3600, res.final_step_size, steps_adapt, steps_draw,
                 n_div_adapt, n_div_draw))

    meta = env_meta()
    serialize(path, (; meta, rung = r, k, seed, x0, adapt_metric, n_adapt, n_draw = N_DRAW,
                     chain = res.chain, samples = res.samples, stats = res.stats,
                     final_metric = res.final_metric, final_step_size = res.final_step_size,
                     seconds = res.seconds, n_div_adapt, n_div_draw, steps_adapt, steps_draw))
    isfile(ckpt_path) && rm(ckpt_path)
    say("Saved rung_$r/chain_$k.jls")
end

# ---------------------------------------------------------------------------------------
# Shared draw & species helpers for pred_traj / pred_int

function load_method_draws(rdir::AbstractString, method::String, D::Int)
    method in ("laplace", "nuts") || error("method must be 'laplace' or 'nuts', got '$method'")
    if method == "laplace"
        lap = deserialize(joinpath(rdir, "laplace.jls"))
        samples = Float64.(lap.lap_draws.samples)
        size(samples, 2) == D || error("Laplace draw dim mismatch: $(size(samples, 2)) vs $D")
        n_pool = size(samples, 1)
        idx = round.(Int, range(1, n_pool; length = N_PRED_DRAWS))
        @assert allunique(idx)
        draws_log = samples[idx, :]
        return (; draws_log, idx_draw = idx, n_clamped = lap.n_clamped,
                chain_id = ones(Int, N_PRED_DRAWS), iter_id = idx)
    else
        chains = [deserialize(joinpath(rdir, "chain_$k.jls")) for k in 1:N_CHAINS]
        parts = [Float64.(Array(ch.chain)) for ch in chains]
        for (k, arr) in enumerate(parts)
            size(arr, 2) == D || error("Chain $k dim mismatch: $(size(arr, 2)) vs $D")
        end
        pooled = reduce(vcat, parts)
        chain_vec = reduce(vcat, [fill(k, size(parts[k], 1)) for k in 1:N_CHAINS])
        iter_vec = reduce(vcat, [collect(1:size(parts[k], 1)) for k in 1:N_CHAINS])
        n_pool = size(pooled, 1)
        idx = round.(Int, range(1, n_pool; length = N_PRED_DRAWS))
        @assert allunique(idx)
        draws_log = pooled[idx, :]
        return (; draws_log, idx_draw = idx, n_clamped = 0,
                chain_id = chain_vec[idx], iter_id = iter_vec[idx])
    end
end

function build_traj_species(m)
    panel_syms = Symbol.(SYN3A_M15_PANEL)
    morph_syms = [:CellSA, :CellV]
    genes_syms = syn3a_genes(m)
    mrna_syms  = Symbol.("M_RNA_", genes_syms, "_c")
    species    = vcat(panel_syms, morph_syms, mrna_syms)
    @assert length(species) == 474
    name_to_idx = Dict(s => i for (i, s) in enumerate(m.names))
    rows = Int[name_to_idx[String(s)] for s in species]
    return (; panel_syms, morph_syms, genes_syms, mrna_syms, species, rows)
end

function summarize_traj_runs(m, runs::AbstractVector, seeds::AbstractVector{Int},
                             traj_rows::Vector{Int}; minutes::Int = TRAJ_MINUTES)
    S = length(traj_rows)
    nc = length(runs)
    @assert nc == length(seeds)
    mu = fill(NaN, S, minutes)
    sd = fill(NaN, S, minutes)
    n_ok = zeros(Int, minutes)

    for t in 1:minutes
        ok_idx = Int[c for c in 1:nc if size(runs[c].record, 2) >= t &&
                     (runs[c].failure === nothing || runs[c].failure[1] >= t)]
        nok = length(ok_idx)
        n_ok[t] = nok
        nok == 0 && continue
        @inbounds for s in 1:S
            row = traj_rows[s]
            acc = 0.0
            for c in ok_idx
                acc += Float64(runs[c].record[row, t])
            end
            mean_val = acc / nok
            mu[s, t] = mean_val
            if nok >= 2
                ssq = 0.0
                for c in ok_idx
                    d = Float64(runs[c].record[row, t]) - mean_val
                    ssq += d * d
                end
                sd[s, t] = sqrt(ssq / (nok - 1))
            end
        end
    end

    outcomes = Vector{CellOutcome}(undef, nc)
    for c in 1:nc
        r = runs[c]
        db = syn3a_doubling(m, r)
        outcomes[c] = (; seed = seeds[c], q = db.time, failure = db.failure)
    end
    return (; mu, sd, n_ok, outcomes)
end

# ---------------------------------------------------------------------------------------
# Stage: pred_traj <outdir> <r> <method>

function stage_pred_traj(out::AbstractString, r::Int, method::String)
    rdir = rung_dir(out, r)
    out_jls = joinpath(rdir, "pred_traj_$(method).jls")
    if isfile(out_jls)
        say("rung_$r/pred_traj_$(method).jls already exists; skipping")
        return
    end

    d = deserialize(DATASET_PATH)
    D = length(d.x_true)
    B = D - 1
    md = load_method_draws(rdir, method, D)
    mid = method == "laplace" ? 1 : 2

    m = syn3a_model()
    spec = build_traj_species(m)
    syn3a_engine(m)  # compile once before threads
    blk = InferCell.syn3a_block(d.block_names; m)

    seeds_mat = Matrix{Int}(undef, N_CELLS, N_PRED_DRAWS)
    for di in 1:N_PRED_DRAWS, ci in 1:N_CELLS
        seeds_mat[ci, di] = SEED_TRAJ_BASE + (r - 1) * 10_000_000 + (mid - 1) * 1_000_000 + (di - 1) * 1000 + ci
    end
    @assert allunique(seeds_mat)

    S = length(spec.rows)
    traj_mean = Array{Float64, 3}(undef, N_PRED_DRAWS, S, TRAJ_MINUTES)
    traj_sd   = Array{Float64, 3}(undef, N_PRED_DRAWS, S, TRAJ_MINUTES)
    traj_n_ok = Matrix{Int}(undef, N_PRED_DRAWS, TRAJ_MINUTES)
    cell_outcomes = Vector{Vector{CellOutcome}}(undef, N_PRED_DRAWS)

    say("Rung $r pred_traj ($method): $N_PRED_DRAWS draws × $N_CELLS cells @ $HORIZON_TRAJ_MIN min on $(Threads.nthreads()) threads...")
    batch_sz = min(N_PRED_DRAWS, 4)
    t0 = time()
    t_elapsed = @elapsed for b0 in 1:batch_sz:N_PRED_DRAWS
        b1 = min(b0 + batch_sz - 1, N_PRED_DRAWS)
        tasks = [(di, ci) for di in b0:b1 for ci in 1:N_CELLS]
        runs = Vector{InferCell.Syn3ARun}(undef, length(tasks))
        Threads.@threads :dynamic for tid in eachindex(tasks)
            di, ci = tasks[tid]
            θ = ones(length(syn3a_param_names(m)))
            @inbounds for b in 1:B
                θ[blk[b]] = exp(md.draws_log[di, b])
            end
            sc = syn3a_cell(seeds_mat[ci, di])
            runs[tid] = simulate(m, θ; procid = sc.procid, seed = sc.seed, minutes = TRAJ_MINUTES)
        end
        for (bi, di) in enumerate(b0:b1)
            offs = (bi - 1) * N_CELLS
            res_d = summarize_traj_runs(m, view(runs, (offs + 1):(offs + N_CELLS)),
                                        view(seeds_mat, :, di), spec.rows)
            traj_mean[di, :, :] .= res_d.mu
            traj_sd[di, :, :]   .= res_d.sd
            traj_n_ok[di, :]    .= res_d.n_ok
            cell_outcomes[di]    = res_d.outcomes
        end
        runs = nothing
        GC.gc()
        say(@sprintf("r=%d pred_traj (%s): draws %d-%d / %d complete (%.1f min elapsed)",
                     r, method, b0, b1, N_PRED_DRAWS, (time() - t0) / 60))
    end

    n_ode_fail = sum(oc -> count(c -> c.failure === :ode_failure || c.failure === :engine_error, oc), cell_outcomes)
    say(@sprintf("Rung %d pred_traj (%s) finished %d cells in %.1f s (ODE failures: %d)",
                 r, method, N_PRED_DRAWS * N_CELLS, t_elapsed, n_ode_fail))

    serialize(out_jls, (;
        meta = env_meta(),
        rung = r,
        method = Symbol(method),
        n_draws = N_PRED_DRAWS,
        draw_indices = md.idx_draw,
        n_clamped = md.n_clamped,
        n_cells = N_CELLS,
        horizon_min = HORIZON_TRAJ_MIN,
        minutes = TRAJ_MINUTES,
        species = spec.species,
        param_names = Symbol.(d.block_names),
        draws_log = md.draws_log,
        values = exp.(md.draws_log[:, 1:B]),
        sigma_b = exp.(md.draws_log[:, D]),
        chain = md.chain_id,
        iteration = md.iter_id,
        seeds = seeds_mat,
        traj_mean = traj_mean,
        traj_sd = traj_sd,
        traj_n_ok = traj_n_ok,
        cell_outcomes = cell_outcomes,
        elapsed_s = t_elapsed,
    ))
    say("Saved $out_jls")
end

# ---------------------------------------------------------------------------------------
# Stage: pred_int <outdir> <r> <method>

function run_paired_int_batch(m, base_thetas::Vector{Vector{Pair{Symbol, Float64}}},
                              seeds_mat::Matrix{Int})
    M = length(base_thetas)
    nc = size(seeds_mat, 1)
    kd = Knockdown(Symbol(INTERVENTION_TARGET), INTERVENTION_DOSE)
    all_thetas = Vector{Vector{Pair{Symbol, Float64}}}(undef, 2 * M)
    all_seeds  = Array{Int, 3}(undef, nc, 1, 2 * M)
    for i in 1:M
        all_thetas[i]     = base_thetas[i]
        all_thetas[M + i] = intervene(kd, m, base_thetas[i])
        all_seeds[:, 1, i]     .= seeds_mat[:, i]
        all_seeds[:, 1, M + i] .= seeds_mat[:, i]
    end
    f = InferCell._forward_setup(m, :native; horizon = HORIZON_INT_S, every = 60.0, trajectory = Symbol[])
    syn3a_engine(m)
    res = InferCell._restoring_global_rng() do
        InferCell._run_matrix(f, reshape(all_thetas, 2 * M, 1), all_seeds, :doubling_time; threads = true)
    end
    base_cells = Vector{CellOutcome}[to_outcomes(res[i, 1]) for i in 1:M]
    int_cells  = Vector{CellOutcome}[to_outcomes(res[M + i, 1]) for i in 1:M]
    return base_cells, int_cells
end

function stage_pred_int(out::AbstractString, r::Int, method::String)
    rdir = rung_dir(out, r)
    d = deserialize(DATASET_PATH)
    D = length(d.x_true)
    B = D - 1
    md = load_method_draws(rdir, method, D)
    mid = method == "laplace" ? 1 : 2

    drange = draw_block_range(N_PRED_DRAWS)
    M = length(drange)
    tag = N_BLOCKS == 1 ? "pred_int_$(method)" : "pred_int_$(method)_b$(BLOCK_IDX)"
    out_jls = joinpath(rdir, "$(tag).jls")

    seeds_mat = Matrix{Int}(undef, N_CELLS, M)
    for (li, d_idx) in enumerate(drange)
        for ci in 1:N_CELLS
            seeds_mat[ci, li] = SEED_INT_BASE + (r - 1) * 10_000_000 + (mid - 1) * 1_000_000 + (d_idx - 1) * 1000 + ci
        end
    end
    @assert allunique(seeds_mat)

    vals_blk = exp.(md.draws_log[drange, 1:B])
    if isfile(out_jls)
        old = deserialize(out_jls)
        if old.rung == r && old.method === Symbol(method) && old.draw_range == collect(drange) &&
           old.seeds == seeds_mat && old.values == vals_blk
            say("$out_jls already complete; skipping")
            return
        end
    end

    m = syn3a_model()
    pnames = Symbol.(d.block_names)
    base_thetas = Vector{Vector{Pair{Symbol, Float64}}}(undef, M)
    for (li, d_idx) in enumerate(drange)
        base_thetas[li] = Pair{Symbol, Float64}[pnames[j] => vals_blk[li, j] for j in 1:B]
    end

    say("Rung $r pred_int ($method) block $BLOCK_IDX/$N_BLOCKS: draws $drange ($M of $N_PRED_DRAWS) × $N_CELLS paired cells ($INTERVENTION_TARGET@$INTERVENTION_DOSE) @ $HORIZON_INT_MIN min...")
    t_elapsed = @elapsed base_cells, int_cells = run_paired_int_batch(m, base_thetas, seeds_mat)
    say(@sprintf("Rung %d pred_int (%s) block %d/%d finished %d cell runs in %.1f s (%.2f s/cell)",
                 r, method, BLOCK_IDX, N_BLOCKS, 2 * M * N_CELLS, t_elapsed, t_elapsed / (2 * M * N_CELLS)))

    serialize(out_jls, (;
        meta = env_meta(),
        rung = r,
        method = Symbol(method),
        block_idx = BLOCK_IDX,
        n_blocks = N_BLOCKS,
        draw_range = collect(drange),
        n_total_draws = N_PRED_DRAWS,
        draw_indices = md.idx_draw[drange],
        n_clamped = md.n_clamped,
        n_cells = N_CELLS,
        horizon_min = HORIZON_INT_MIN,
        target = INTERVENTION_TARGET,
        dose = INTERVENTION_DOSE,
        param_names = pnames,
        draws_log = md.draws_log[drange, :],
        values = vals_blk,
        sigma_b = exp.(md.draws_log[drange, D]),
        chain = md.chain_id[drange],
        iteration = md.iter_id[drange],
        seeds = seeds_mat,
        base_cells = base_cells,
        int_cells = int_cells,
        elapsed_s = t_elapsed,
    ))
    say("Saved $out_jls")
end

# ---------------------------------------------------------------------------------------
# Main dispatch

function main()
    length(ARGS) >= 2 || error("Usage: pipeline.jl <prep|pass1|laplace|chain|pred_traj|pred_int> <outdir> [args...]")
    stage = ARGS[1]
    out = abspath(ARGS[2])
    say("M10 pipeline stage=$stage outdir=$out threads=$(Threads.nthreads()) SMOKE=$SMOKE")

    if stage == "prep"
        stage_prep(out)
    elseif stage == "pass1"
        length(ARGS) == 3 || error("pass1 requires rung index r in 1:5")
        stage_pass1(out, parse(Int, ARGS[3]))
    elseif stage == "laplace"
        length(ARGS) == 3 || error("laplace requires rung index r in 1:5")
        stage_laplace(out, parse(Int, ARGS[3]))
    elseif stage == "chain"
        length(ARGS) == 4 || error("chain requires rung r and chain index k")
        stage_chain(out, parse(Int, ARGS[3]), parse(Int, ARGS[4]))
    elseif stage == "pred_traj"
        length(ARGS) == 4 || error("pred_traj requires rung r and method (laplace|nuts)")
        stage_pred_traj(out, parse(Int, ARGS[3]), ARGS[4])
    elseif stage == "pred_int"
        length(ARGS) == 4 || error("pred_int requires rung r and method (laplace|nuts)")
        stage_pred_int(out, parse(Int, ARGS[3]), ARGS[4])
    else
        error("Unknown stage: $stage")
    end
    say("Stage $stage complete.")
end

main()

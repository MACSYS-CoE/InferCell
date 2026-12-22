#!/usr/bin/env julia
# M16 M2 (KIM-192): Exploratory target/dose scan & Prior/Posterior variance audit.
#
# Usage:
#   julia --project --threads=N dev/scripts/m16_forward_prediction/scan.jl <stage> <outdir> [args...]
#
# Stages:
#   m2a         <outdir>   Screen candidate Option A targets × doses at u_true_pub & nominal.
#   m2a_fine    <outdir>   Fine-dose screen at u_true_pub (out-of-block + 3 in-block comparators).
#   m2a_lipid   <outdir>   Lipid/membrane/uptake & kcat_cap screen at u_true_pub.
#   m2b_block   <outdir>   80 :block (6D) prior draws × 20 cells × (baseline + top targets).
#   m2b_full838 <outdir>   80 :full838 (838D) prior draws × 20 cells × (baseline + top targets).
#   m2b_post    <outdir>   80 thinned M15 posterior draws × 50 cells × (baseline + top targets).
#   m2_summarize <outdir>  Compute paired/unpaired ΔT, s², 6D/838D share, linear_indices, mc_share, VRF.
#   all         <outdir>   Run m2a → m2b_block → m2b_full838 → m2b_post → m2_summarize sequentially.
#
# Environment variables:
#   SMOKE=1                Tiny run (< 2 min) to verify everything end-to-end.
#   M2B_TARGETS="..."      Comma-separated target@dose list (e.g. "MinCell_restart.py:rrnaPolKcat@0.65,PFK.kcatF@0.85").
#   BLOCK_IDX=1            1-based block index when splitting m2b_* across Slurm jobs.
#   N_BLOCKS=1             Total number of draw blocks for m2b_*.
#
# Integrity: Does NOT deserialize or inspect M15's dataset.jls, ppc.jls, dataset.md, or summary.md.
# Uses only M15's published 6-block truth from result.md and chain_1..4.jls posterior draws, with
# fresh exploratory seeds disjoint from M15 and M4.

using InferCell
using InferCell: syn3a_model, syn3a_param_names, syn3a_m15_posterior_draws, syn3a_prior_draws,
                 doubling_variance_decomposition, variance_reduction_factor, linear_indices,
                 Knockdown, intervene, SYN3A_M15_BLOCK
using Dates
using Printf
using Random
using Serialization
using Statistics

const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const ARCHIVE_DIR = "/fred/oz022/tkimpson/infercell-m15-archive-2026-12-20"
const CHAIN_PATHS = [joinpath(ARCHIVE_DIR, "chain_$k.jls") for k in 1:4]

const SMOKE = get(ENV, "SMOKE", "0") == "1"
envint(k, d) = (v = strip(get(ENV, k, "")); isempty(v) ? d : parse(Int, v))

# Published 6-block truth from dev/scripts/m15_fullcell_inference/result.md (§2 table)
const U_TRUE_PUB = [-0.3782, 0.6177, 0.3024, 0.6493, 0.1590, -0.0298]
const THETA_TRUE_PAIRS = Pair{Symbol, Float64}[
    Symbol(SYN3A_M15_BLOCK[i]) => exp(U_TRUE_PUB[i]) for i in eachindex(SYN3A_M15_BLOCK)
]

const HORIZON_MIN = 180
const HORIZON_S = 60.0 * HORIZON_MIN

# Candidate Option A targets outside SYN3A_M15_BLOCK
const CANDIDATE_TARGETS = [
    "MinCell_restart.py:rrnaPolKcat",
    "MinCell_restart.py:trnaPolKcat",
    "MinCell_restart.py:769:transloc",
    "rep_restart.py:kcatrep",
    "GLCpts4.Const1",
    "PFK.kcatF",
    "PGK.kcatF",
    "ENO.kcatF",
    "PYK.kcatF",
    "PIabc.kcatF",
    "URIabc.kcatF",
]
const SCAN_DOSES = SMOKE ? [0.40, 0.85] : [0.40, 0.65, 0.85]

const N_CELLS_M2A = envint("N_CELLS_M2A", SMOKE ? 2 : 16)
const N_DRAWS_M2B = envint("N_DRAWS_M2B", SMOKE ? 4 : 80)
const N_CELLS_M2B_PRIOR = envint("N_CELLS_M2B_PRIOR", SMOKE ? 4 : 20)
const N_CELLS_M2B_POST = envint("N_CELLS_M2B_POST", SMOKE ? 4 : 50)
const N_TOP_TARGETS = envint("N_TOP_TARGETS", SMOKE ? 2 : 3)

const BLOCK_IDX = envint("BLOCK_IDX", 1)
const N_BLOCKS = envint("N_BLOCKS", 1)

# Disjoint M2 exploratory seed ranges (all inside 0:(1000 * 2^32 - 1), disjoint from M15 & M4)
const SEED_M2A_TRUTH_START = 16_100_000_001
const SEED_M2A_NOM_START   = 16_100_000_101
const SEED_M2A_FINE_START  = 16_100_000_201
const SEED_M2A_LIPID_START = 16_100_000_301
const SEED_M2B_BLOCK_BASE  = 16_200_000_000
const SEED_M2B_FULL_BASE   = 16_300_000_000
const SEED_M2B_POST_BASE   = 16_400_000_000

const RNG_PRIOR_BLOCK = 16_200_001
const RNG_PRIOR_FULL  = 16_300_001
const RNG_BOOTSTRAP   = 16_500_001

say(s...) = (println(Dates.format(now(), "HH:MM:SS"), "  ", s...); flush(stdout))

function env_meta()
    commit = try readchomp(`git -C $REPO rev-parse HEAD`) catch; "unknown" end
    return (; commit, job = get(ENV, "SLURM_JOB_ID", "local"),
            host = gethostname(), threads = Threads.nthreads(),
            julia = string(VERSION), smoke = SMOKE,
            timestamp = string(Dates.now()))
end

# Compact per-cell outcome record
const CellOutcome = NamedTuple{(:seed, :q, :failure), Tuple{Int, Float64, Symbol}}
to_outcomes(cs::AbstractVector) = CellOutcome[(; seed = c.seed, q = c.q, failure = c.failure) for c in cs]

function arm_stats(cells::AbstractVector{CellOutcome}; base_cells::Union{Nothing, AbstractVector{CellOutcome}} = nothing)
    n = length(cells)
    doubled_min = [c.q / 60.0 for c in cells if c.failure === :none]
    n_doubled = length(doubled_min)
    n_collapsed = count(c -> c.failure === :collapsed, cells)
    n_not_doubled = count(c -> c.failure === :not_doubled, cells)
    n_ode_fail = count(c -> c.failure === :ode_failure || c.failure === :engine_error, cells)
    healthy_rate = (n_doubled + n_not_doubled) / n
    collapse_rate = n_collapsed / n
    ode_fail_rate = n_ode_fail / n
    cens105 = count(c -> c.failure === :not_doubled || (c.failure === :none && c.q > 105.0 * 60.0), cells) / n
    cens120 = count(c -> c.failure === :not_doubled || (c.failure === :none && c.q > 120.0 * 60.0), cells) / n
    cens180 = n_not_doubled / n
    mean_min = isempty(doubled_min) ? NaN : mean(doubled_min)
    sd_min = length(doubled_min) >= 2 ? std(doubled_min) : NaN
    med_min = isempty(doubled_min) ? NaN : median(doubled_min)

    paired_mean_dt = NaN
    paired_med_dt = NaN
    n_paired = 0
    n_failed_intervened = 0
    if base_cells !== nothing
        @assert length(base_cells) == n
        dts = Float64[]
        for i in 1:n
            if base_cells[i].failure === :none && cells[i].failure === :none
                push!(dts, (cells[i].q - base_cells[i].q) / 60.0)
            elseif base_cells[i].failure === :none && cells[i].failure !== :none
                n_failed_intervened += 1
            end
        end
        n_paired = length(dts)
        if !isempty(dts)
            paired_mean_dt = mean(dts)
            paired_med_dt = median(dts)
        end
    end

    return (; n, n_doubled, n_collapsed, n_not_doubled, n_ode_fail,
            healthy_rate, collapse_rate, ode_fail_rate,
            cens105, cens120, cens180,
            mean_min, sd_min, med_min,
            n_paired, n_failed_intervened, paired_mean_dt, paired_med_dt)
end

function run_batch_cells(m, theta_draws::Vector{Vector{Pair{Symbol, Float64}}},
                         seeds_mat::Array{Int, 3}; threads::Bool = true)
    f = InferCell._forward_setup(m, :native; horizon = HORIZON_S, every = 60.0, trajectory = Symbol[])
    M = length(theta_draws)
    res = InferCell._restoring_global_rng() do
        InferCell._run_matrix(f, reshape(theta_draws, M, 1), seeds_mat, :doubling_time; threads)
    end
    return [to_outcomes(res[d, 1]) for d in 1:M]
end

# ---------------------------------------------------------------------------------------
# Stage: m2a (cheap target/dose screen)

function stage_m2a(out)
    mkpath(out)
    m = syn3a_model()
    pnames = Set(syn3a_param_names(m))
    targets = SMOKE ? ["PFK.kcatF", "MinCell_restart.py:769:transloc"] : CANDIDATE_TARGETS
    for t in targets
        t in pnames || error("Target $t not found in syn3a_param_names()")
        !(t in SYN3A_M15_BLOCK) || error("Target $t is inside SYN3A_M15_BLOCK")
    end

    seeds_true = collect(SEED_M2A_TRUTH_START:(SEED_M2A_TRUTH_START + N_CELLS_M2A - 1))
    seeds_nom  = collect(SEED_M2A_NOM_START:(SEED_M2A_NOM_START + N_CELLS_M2A - 1))
    @assert isdisjoint(seeds_true, seeds_nom)

    say("M2a target/dose screen: $(length(targets)) targets × $(length(SCAN_DOSES)) doses, " *
        "$N_CELLS_M2A cells/arm @ $HORIZON_MIN min (SMOKE=$SMOKE, threads=$(Threads.nthreads()))")

    # Build arm specifications:
    # 1) u_true_pub: baseline + all targets × all doses
    # 2) nominal (ones(838)): baseline + top dose of each target
    arms = NamedTuple[]
    push!(arms, (bg = :u_true_pub, target = "baseline", dose = 0.0,
                 theta = copy(THETA_TRUE_PAIRS), seeds = seeds_true))
    for t in targets, dose in SCAN_DOSES
        theta_i = intervene(Knockdown(Symbol(t), dose), m, THETA_TRUE_PAIRS)
        push!(arms, (bg = :u_true_pub, target = t, dose = dose, theta = theta_i, seeds = seeds_true))
    end

    nom_base = Pair{Symbol, Float64}[]
    top_dose = maximum(SCAN_DOSES)
    push!(arms, (bg = :nominal, target = "baseline", dose = 0.0, theta = nom_base, seeds = seeds_nom))
    for t in targets
        theta_i = intervene(Knockdown(Symbol(t), top_dose), m, nom_base)
        push!(arms, (bg = :nominal, target = t, dose = top_dose, theta = theta_i, seeds = seeds_nom))
    end

    # Group by background so seeds_mat is uniform per batch
    t0 = time()
    true_arms = filter(a -> a.bg === :u_true_pub, arms)
    nom_arms  = filter(a -> a.bg === :nominal, arms)

    seeds_true_mat = repeat(reshape(seeds_true, N_CELLS_M2A, 1, 1), 1, 1, length(true_arms))
    seeds_nom_mat  = repeat(reshape(seeds_nom, N_CELLS_M2A, 1, 1), 1, 1, length(nom_arms))
    all_arms = vcat(true_arms, nom_arms)
    all_seeds_mat = cat(seeds_true_mat, seeds_nom_mat; dims = 3)

    say("Running $(length(true_arms)) u_true_pub + $(length(nom_arms)) nominal arms ($N_CELLS_M2A cells each)...")
    res_all = run_batch_cells(m, Vector{Pair{Symbol, Float64}}[a.theta for a in all_arms], all_seeds_mat)
    res_true = res_all[1:length(true_arms)]
    res_nom  = res_all[(length(true_arms) + 1):end]
    elapsed = time() - t0
    say(@sprintf("M2a finished %d cells in %.1f s (%.2f s/cell)",
                 length(arms) * N_CELLS_M2A, elapsed, elapsed / (length(arms) * N_CELLS_M2A)))

    # Assemble summary rows
    rows = NamedTuple[]
    base_true_cells = res_true[1]
    base_true_st = arm_stats(base_true_cells)
    for (idx, a) in enumerate(true_arms)
        cells = res_true[idx]
        st = a.dose == 0.0 ? base_true_st : arm_stats(cells; base_cells = base_true_cells)
        pct_mean = 100.0 * (st.mean_min - base_true_st.mean_min) / base_true_st.mean_min
        pct_med  = 100.0 * (st.med_min - base_true_st.med_min) / base_true_st.med_min
        pct_pair = a.dose == 0.0 ? 0.0 : 100.0 * st.paired_mean_dt / base_true_st.mean_min
        push!(rows, (; a.bg, a.target, a.dose, st...,
                     unpaired_shift_min = st.mean_min - base_true_st.mean_min,
                     pct_shift_mean = pct_mean, pct_shift_med = pct_med,
                     pct_shift_paired = pct_pair, cells))
    end

    base_nom_cells = res_nom[1]
    base_nom_st = arm_stats(base_nom_cells)
    for (idx, a) in enumerate(nom_arms)
        cells = res_nom[idx]
        st = a.dose == 0.0 ? base_nom_st : arm_stats(cells; base_cells = base_nom_cells)
        pct_mean = 100.0 * (st.mean_min - base_nom_st.mean_min) / base_nom_st.mean_min
        pct_med  = 100.0 * (st.med_min - base_nom_st.med_min) / base_nom_st.med_min
        pct_pair = a.dose == 0.0 ? 0.0 : 100.0 * st.paired_mean_dt / base_nom_st.mean_min
        push!(rows, (; a.bg, a.target, a.dose, st...,
                     unpaired_shift_min = st.mean_min - base_nom_st.mean_min,
                     pct_shift_mean = pct_mean, pct_shift_med = pct_med,
                     pct_shift_paired = pct_pair, cells))
    end

    # Write m2a_summary.tsv
    tsv_path = joinpath(out, "m2a_summary.tsv")
    open(tsv_path, "w") do io
        println(io, join(["bg", "target", "dose", "n", "n_doubled", "n_collapsed",
                          "n_not_doubled", "n_ode_fail", "mean_min", "sd_min", "med_min",
                          "unpaired_shift_min", "paired_mean_dt_min", "paired_med_dt_min",
                          "pct_shift_mean", "pct_shift_med", "pct_shift_paired",
                          "collapse_rate", "cens105", "cens120", "cens180",
                          "ode_fail_rate", "n_failed_intervened"], '\t'))
        for r in rows
            println(io, join([
                string(r.bg), r.target, @sprintf("%.2f", r.dose),
                string(r.n), string(r.n_doubled), string(r.n_collapsed),
                string(r.n_not_doubled), string(r.n_ode_fail),
                @sprintf("%.3f", r.mean_min), @sprintf("%.3f", r.sd_min), @sprintf("%.3f", r.med_min),
                @sprintf("%+.3f", r.unpaired_shift_min),
                @sprintf("%+.3f", r.paired_mean_dt), @sprintf("%+.3f", r.paired_med_dt),
                @sprintf("%+.2f", r.pct_shift_mean), @sprintf("%+.2f", r.pct_shift_med),
                @sprintf("%+.2f", r.pct_shift_paired),
                @sprintf("%.3f", r.collapse_rate), @sprintf("%.3f", r.cens105),
                @sprintf("%.3f", r.cens120), @sprintf("%.3f", r.cens180),
                @sprintf("%.3f", r.ode_fail_rate), string(r.n_failed_intervened),
            ], '\t'))
        end
    end

    serialize(joinpath(out, "m2a.jls"), (; meta = env_meta(), horizon_min = HORIZON_MIN,
                                          n_cells = N_CELLS_M2A, targets, doses = SCAN_DOSES,
                                          u_true_pub = U_TRUE_PUB, seeds_true, seeds_nom,
                                          elapsed_s = elapsed, rows))
    say("Saved $tsv_path and $(joinpath(out, "m2a.jls"))")

    println("\n--- M2a Screen Summary (u_true_pub) ---")
    @printf("%-34s %5s %7s %7s %7s %7s %7s %7s\n",
            "Target", "Dose", "Mean", "Med", "%Shift", "%Pair", "Coll", "Cens180")
    for r in rows
        r.bg === :u_true_pub || continue
        @printf("%-34s %5.2f %7.2f %7.2f %+6.1f%% %+6.1f%% %6.1f%% %6.1f%%\n",
                r.target, r.dose, r.mean_min, r.med_min, r.pct_shift_mean,
                r.pct_shift_paired, 100 * r.collapse_rate, 100 * r.cens180)
    end
end

# ---------------------------------------------------------------------------------------
# Stage: m2a_fine (fine-dose screen at u_true_pub + 3 in-block comparators)

const FINE_SCHEDULE = [
    ("ENO.kcatF",                          [0.68, 0.72, 0.76, 0.80]),
    ("PYK.kcatF",                          [0.46, 0.50, 0.54, 0.58]),
    ("PFK.kcatF",                          [0.70, 0.74, 0.78, 0.82]),
    ("PGK.kcatF",                          [0.70, 0.75, 0.80]),
    ("rep_restart.py:kcatrep",             [0.90, 0.93, 0.96]),
    ("GLCpts4.Const1",                     [0.25, 0.35, 0.45, 0.50]),
    ("URIabc.kcatF",                       [0.45, 0.50, 0.55]),
    ("GAPD.kcatF",                         [0.50, 0.75, 0.90]),
    ("PGI.kcatF",                          [0.50, 0.75, 0.90]),
    ("TPI.kcatF",                          [0.50, 0.75, 0.90]),
    ("ATPase.kcatF",                       [0.50, 0.75, 0.90]),
    ("ADK1.kcatF",                         [0.50, 0.75, 0.90]),
    # In-block comparators
    ("translation_rate_restart.py:riboKcat", [0.25, 0.40, 0.55]),
    ("CHOLt.Const1",                         [0.50, 0.70, 0.85]),
    ("FBA.kcatF",                            [0.60, 0.75, 0.85]),
]

const LIPID_SCHEDULE = [
    ("SMuptake.Kcat_R",                      [0.50, 0.75, 0.90]),
    ("PCuptake.Kcat_R",                      [0.50, 0.75, 0.90]),
    ("TAGt.Kcat_R",                          [0.50, 0.75, 0.90]),
    ("PGSA.kcatF",                           [0.50, 0.75, 0.90]),
    ("DASYN.kcatF",                          [0.50, 0.75, 0.90]),
    ("PGPP.kcatF",                           [0.50, 0.75, 0.90]),
    ("CLPNS.kcatF",                          [0.50, 0.75, 0.90]),
    ("FAKr.kcatF",                           [0.50, 0.75, 0.90]),
    ("DAGGALT.kcatF",                        [0.50, 0.75, 0.90]),
    ("MinCell_restart.py:538:kcat_cap",      [0.50, 0.75, 0.90]),
    # In-block comparators
    ("CHOLt.Const1",                         [0.55]),
    ("translation_rate_restart.py:riboKcat", [0.50]),
]

function run_schedule_screen(out, tag::String, sched_in, seed_start::Int)
    mkpath(out)
    m = syn3a_model()
    pnames = Set(syn3a_param_names(m))
    sched = SMOKE ? sched_in[1:2] : sched_in
    for (t, _) in sched
        t in pnames || error("Target $t not found in syn3a_param_names()")
    end

    seeds = collect(seed_start:(seed_start + N_CELLS_M2A - 1))
    arms = NamedTuple[]
    push!(arms, (target = "baseline", dose = 0.0, in_m15_block = false,
                 theta = copy(THETA_TRUE_PAIRS)))
    for (t, doses) in sched
        in_blk = t in SYN3A_M15_BLOCK
        dlist = SMOKE ? doses[1:min(2, length(doses))] : doses
        for dose in dlist
            theta_i = intervene(Knockdown(Symbol(t), dose), m, THETA_TRUE_PAIRS)
            push!(arms, (target = t, dose = dose, in_m15_block = in_blk, theta = theta_i))
        end
    end

    say("$(tag) screen: $(length(arms)) arms (baseline + $(length(arms) - 1) target×dose), " *
        "$N_CELLS_M2A cells/arm @ $HORIZON_MIN min at u_true_pub (SMOKE=$SMOKE, threads=$(Threads.nthreads()))")
    seeds_mat = repeat(reshape(seeds, N_CELLS_M2A, 1, 1), 1, 1, length(arms))
    t0 = time()
    res_all = run_batch_cells(m, Vector{Pair{Symbol, Float64}}[a.theta for a in arms], seeds_mat)
    elapsed = time() - t0
    say(@sprintf("%s finished %d cells in %.1f s (%.2f s/cell)",
                 tag, length(arms) * N_CELLS_M2A, elapsed, elapsed / (length(arms) * N_CELLS_M2A)))

    base_cells = res_all[1]
    base_st = arm_stats(base_cells)
    rows = NamedTuple[]
    for (idx, a) in enumerate(arms)
        cells = res_all[idx]
        st = a.dose == 0.0 ? base_st : arm_stats(cells; base_cells = base_cells)
        pct_mean = 100.0 * (st.mean_min - base_st.mean_min) / base_st.mean_min
        pct_med  = 100.0 * (st.med_min - base_st.med_min) / base_st.med_min
        pct_pair = a.dose == 0.0 ? 0.0 : 100.0 * st.paired_mean_dt / base_st.mean_min
        push!(rows, (; bg = :u_true_pub, a.target, a.dose, a.in_m15_block, st...,
                     unpaired_shift_min = st.mean_min - base_st.mean_min,
                     pct_shift_mean = pct_mean, pct_shift_med = pct_med,
                     pct_shift_paired = pct_pair, cells))
    end

    tsv_path = joinpath(out, "$(tag)_summary.tsv")
    open(tsv_path, "w") do io
        println(io, join(["bg", "target", "dose", "in_m15_block", "n", "n_doubled", "n_collapsed",
                          "n_not_doubled", "n_ode_fail", "mean_min", "sd_min", "med_min",
                          "unpaired_shift_min", "paired_mean_dt_min", "paired_med_dt_min",
                          "pct_shift_mean", "pct_shift_med", "pct_shift_paired",
                          "collapse_rate", "cens105", "cens120", "cens180",
                          "ode_fail_rate", "n_failed_intervened"], '\t'))
        for r in rows
            println(io, join([
                string(r.bg), r.target, @sprintf("%.2f", r.dose), string(r.in_m15_block),
                string(r.n), string(r.n_doubled), string(r.n_collapsed),
                string(r.n_not_doubled), string(r.n_ode_fail),
                @sprintf("%.3f", r.mean_min), @sprintf("%.3f", r.sd_min), @sprintf("%.3f", r.med_min),
                @sprintf("%+.3f", r.unpaired_shift_min),
                @sprintf("%+.3f", r.paired_mean_dt), @sprintf("%+.3f", r.paired_med_dt),
                @sprintf("%+.2f", r.pct_shift_mean), @sprintf("%+.2f", r.pct_shift_med),
                @sprintf("%+.2f", r.pct_shift_paired),
                @sprintf("%.3f", r.collapse_rate), @sprintf("%.3f", r.cens105),
                @sprintf("%.3f", r.cens120), @sprintf("%.3f", r.cens180),
                @sprintf("%.3f", r.ode_fail_rate), string(r.n_failed_intervened),
            ], '\t'))
        end
    end

    serialize(joinpath(out, "$(tag).jls"), (; meta = env_meta(), horizon_min = HORIZON_MIN,
                                            n_cells = N_CELLS_M2A, schedule = sched,
                                            u_true_pub = U_TRUE_PUB, seeds, elapsed_s = elapsed, rows))
    say("Saved $tsv_path and $(joinpath(out, "$(tag).jls"))")

    println("\n--- $(tag) Screen Summary (u_true_pub) ---")
    @printf("%-38s %4s %5s %7s %7s %7s %7s %7s %7s\n",
            "Target", "Blk?", "Dose", "Mean", "Med", "%Shift", "%Pair", "Coll", "Cens180")
    for r in rows
        @printf("%-38s %4s %5.2f %7.2f %7.2f %+6.1f%% %+6.1f%% %6.1f%% %6.1f%%\n",
                r.target, r.in_m15_block ? "yes" : "no", r.dose, r.mean_min, r.med_min,
                r.pct_shift_mean, r.pct_shift_paired, 100 * r.collapse_rate, 100 * r.cens180)
    end
end

stage_m2a_fine(out)  = run_schedule_screen(out, "m2a_fine",  FINE_SCHEDULE,  SEED_M2A_FINE_START)
stage_m2a_lipid(out) = run_schedule_screen(out, "m2a_lipid", LIPID_SCHEDULE, SEED_M2A_LIPID_START)

# ---------------------------------------------------------------------------------------
# Target selection helper for m2b stages

function parse_target_specs(spec_str::AbstractString)
    specs = Tuple{String, Float64}[]
    for tok in split(strip(spec_str), r"[,;]")
        t = strip(tok)
        isempty(t) && continue
        parts = split(t, '@')
        length(parts) == 2 || error("Invalid M2B_TARGETS token '$t'; expected target@dose")
        push!(specs, (String(strip(parts[1])), parse(Float64, strip(parts[2]))))
    end
    isempty(specs) && error("No valid targets parsed from '$spec_str'")
    return specs
end

function select_m2b_targets(out, cli_spec::AbstractString = "")
    if !isempty(strip(cli_spec))
        return parse_target_specs(cli_spec)
    end
    env_spec = get(ENV, "M2B_TARGETS", "")
    if !isempty(strip(env_spec))
        return parse_target_specs(env_spec)
    end
    m2a_path = joinpath(out, "m2a.jls")
    isfile(m2a_path) || error("Neither M2B_TARGETS nor $m2a_path exists; run m2a first or pass M2B_TARGETS")
    m2a = deserialize(m2a_path)
    # Score each candidate target's doses on u_true_pub:
    # Prefer healthy (collapse_rate <= 0.15, cens180 <= 0.15, ode_fail_rate == 0)
    # and shift near target sweet spot [15%, 40%] (midpoint 27.5%).
    cands = filter(r -> r.bg === :u_true_pub && r.dose > 0.0 && isfinite(r.pct_shift_mean), m2a.rows)
    by_target = Dict{String, NamedTuple}()
    for r in cands
        in_band = 15.0 <= r.pct_shift_mean <= 40.0
        healthy = r.collapse_rate <= 0.15 && r.cens180 <= 0.15 && r.ode_fail_rate == 0.0
        penalty = (healthy ? 0.0 : 1000.0 + 500.0 * (r.collapse_rate + r.cens180)) +
                  (in_band ? abs(r.pct_shift_mean - 27.5) : 100.0 + min(abs(r.pct_shift_mean - 15.0), abs(r.pct_shift_mean - 40.0)))
        prev = get(by_target, r.target, nothing)
        if prev === nothing || penalty < prev.penalty
            by_target[r.target] = (; r.target, r.dose, r.pct_shift_mean, r.collapse_rate, r.cens180, penalty)
        end
    end
    ranked = sort(collect(values(by_target)); by = x -> x.penalty)
    chosen = ranked[1:min(N_TOP_TARGETS, length(ranked))]
    return Tuple{String, Float64}[(c.target, c.dose) for c in chosen]
end

# ---------------------------------------------------------------------------------------
# Stage: m2b (prior block, prior full838, posterior)

function draw_block_range(n_draws::Int)
    1 <= BLOCK_IDX <= N_BLOCKS || error("BLOCK_IDX=$BLOCK_IDX out of 1:$N_BLOCKS")
    per = cld(n_draws, N_BLOCKS)
    lo = (BLOCK_IDX - 1) * per + 1
    hi = min(n_draws, BLOCK_IDX * per)
    lo <= hi || error("Empty block range for BLOCK_IDX=$BLOCK_IDX, N_BLOCKS=$N_BLOCKS, n_draws=$n_draws")
    return lo:hi
end

function run_m2b_stage(stage_name::Symbol, out, cli_spec::AbstractString = "")
    mkpath(out)
    m = syn3a_model()
    target_specs = select_m2b_targets(out, cli_spec)
    say("M2b stage=:$stage_name block $BLOCK_IDX/$N_BLOCKS targets: " *
        join(["$(t)@$(@sprintf("%.2f", d))" for (t, d) in target_specs], ", "))

    pd, n_cells, seed_base = if stage_name === :m2b_block
        (syn3a_prior_draws(Xoshiro(RNG_PRIOR_BLOCK), N_DRAWS_M2B; scope = :block),
         N_CELLS_M2B_PRIOR, SEED_M2B_BLOCK_BASE)
    elseif stage_name === :m2b_full838
        (syn3a_prior_draws(Xoshiro(RNG_PRIOR_FULL), N_DRAWS_M2B; scope = :full838),
         N_CELLS_M2B_PRIOR, SEED_M2B_FULL_BASE)
    elseif stage_name === :m2b_post
        pd_all = syn3a_m15_posterior_draws(CHAIN_PATHS)
        idx = round.(Int, range(1, length(pd_all); length = N_DRAWS_M2B))
        @assert allunique(idx)
        pd_sub = InferCell.PosteriorDraws(
            pd_all.names, pd_all.values[idx, :], pd_all.sigma_b[idx],
            pd_all.chain[idx], pd_all.iteration[idx], nothing, pd_all.truth,
            (; kind = :m15_nuts_thinned, indices = idx, paths = CHAIN_PATHS))
        (pd_sub, N_CELLS_M2B_POST, SEED_M2B_POST_BASE)
    else
        error("Unknown m2b stage: $stage_name")
    end

    drange = draw_block_range(length(pd))
    M = length(drange)
    say("Running draws $drange ($M of $(length(pd))) × $n_cells cells × (baseline + $(length(target_specs)) targets) @ $HORIZON_MIN min")

    # Construct parameter pairs for each draw in drange, and deterministic disjoint seeds
    base_thetas = Vector{Vector{Pair{Symbol, Float64}}}(undef, M)
    seeds_mat = Array{Int, 3}(undef, n_cells, 1, M)
    for (local_i, d) in enumerate(drange)
        base_thetas[local_i] = Pair{Symbol, Float64}[pd.names[j] => pd.values[d, j] for j in eachindex(pd.names)]
        s0 = seed_base + (d - 1) * 1000
        for c in 1:n_cells
            seeds_mat[c, 1, local_i] = s0 + c
        end
    end
    @assert allunique(seeds_mat)

    tag = N_BLOCKS == 1 ? string(stage_name) : "$(stage_name)_b$(BLOCK_IDX)"
    out_jls = joinpath(out, "$(tag).jls")

    existing_base = nothing
    existing_int = Dict{Tuple{String, Float64}, Vector{Vector{CellOutcome}}}()
    if isfile(out_jls)
        old = deserialize(out_jls)
        if old.stage === stage_name && old.draw_range == collect(drange) &&
           old.seeds == seeds_mat[:, 1, :] && old.values == pd.values[drange, :]
            existing_base = old.base_cells
            for sp in target_specs
                if haskey(old.int_cells, sp)
                    existing_int[sp] = old.int_cells[sp]
                end
            end
            say("Resuming $tag: reusing baseline and $(length(existing_int))/$(length(target_specs)) targets from $out_jls")
        end
    end

    missing_specs = [sp for sp in target_specs if !haskey(existing_int, sp)]
    t0 = time()
    n_arms = (existing_base === nothing ? 1 : 0) + length(missing_specs)
    if n_arms == 0
        say("Stage $stage_name block $BLOCK_IDX/$N_BLOCKS already complete in $out_jls; skipping simulation")
        return
    end

    all_thetas = Vector{Vector{Pair{Symbol, Float64}}}(undef, M * n_arms)
    all_seeds  = Array{Int, 3}(undef, n_cells, 1, M * n_arms)
    arm_cursor = 0
    if existing_base === nothing
        all_thetas[1:M] .= base_thetas
        all_seeds[:, :, 1:M] .= seeds_mat
        arm_cursor = 1
    end
    for (tname, dose) in missing_specs
        kd = Knockdown(Symbol(tname), dose)
        off = arm_cursor * M
        for local_i in 1:M
            all_thetas[off + local_i] = intervene(kd, m, base_thetas[local_i])
            all_seeds[:, :, off + local_i] .= seeds_mat[:, :, local_i]
        end
        arm_cursor += 1
    end

    say("Simulating $(existing_base === nothing ? "baseline + " : "")$(length(missing_specs)) targets ($M × $n_cells × $n_arms = $(M * n_cells * n_arms) cells)...")
    all_res = run_batch_cells(m, all_thetas, all_seeds)
    base_cells = existing_base === nothing ? all_res[1:M] : existing_base
    int_cells = Dict{Tuple{String, Float64}, Vector{Vector{CellOutcome}}}()
    res_cursor = existing_base === nothing ? 1 : 0
    for sp in target_specs
        if haskey(existing_int, sp)
            int_cells[sp] = existing_int[sp]
        else
            off = res_cursor * M
            int_cells[sp] = all_res[(off + 1):(off + M)]
            res_cursor += 1
        end
    end
    elapsed = time() - t0
    say(@sprintf("Stage %s block %d/%d finished %d total cell runs in %.1f s (%.2f s/cell)",
                 string(stage_name), BLOCK_IDX, N_BLOCKS,
                 M * n_cells * n_arms,
                 elapsed, elapsed / (M * n_cells * n_arms)))

    serialize(out_jls, (;
        meta = env_meta(),
        stage = stage_name,
        block_idx = BLOCK_IDX,
        n_blocks = N_BLOCKS,
        draw_range = collect(drange),
        n_total_draws = length(pd),
        n_cells = n_cells,
        horizon_min = HORIZON_MIN,
        target_specs = target_specs,
        param_names = pd.names,
        values = pd.values[drange, :],
        sigma_b = pd.sigma_b[drange],
        seeds = seeds_mat[:, 1, :],
        base_cells = base_cells,
        int_cells = int_cells,
        elapsed_s = elapsed,
    ))
    say("Saved $out_jls")
end

# ---------------------------------------------------------------------------------------
# Stage: m2_summarize

function load_m2b_stage(out, stage_name::String)
    single = joinpath(out, "$(stage_name).jls")
    if isfile(single)
        return deserialize(single)
    end
    parts = sort(filter(f -> startswith(basename(f), "$(stage_name)_b") && endswith(f, ".jls"),
                        readdir(out; join = true)))
    isempty(parts) && error("Missing $(stage_name).jls (or $(stage_name)_b*.jls) in $out")
    objs = deserialize.(parts)
    sort!(objs; by = o -> first(o.draw_range))
    # Verify disjointness and completeness
    all_ranges = reduce(vcat, [o.draw_range for o in objs])
    allunique(all_ranges) || error("Duplicate draw indices in $stage_name blocks")
    expected_total = objs[1].n_total_draws
    length(all_ranges) == expected_total || error(
        "$stage_name has $(length(all_ranges)) draws across blocks, expected $expected_total")
    first_specs = objs[1].target_specs
    all(o -> o.target_specs == first_specs && o.param_names == objs[1].param_names &&
             o.n_cells == objs[1].n_cells, objs) || error("Incompatible block metadata in $stage_name")

    merged_int = Dict{Tuple{String, Float64}, Vector{Vector{CellOutcome}}}()
    for sp in first_specs
        merged_int[sp] = reduce(vcat, [o.int_cells[sp] for o in objs])
    end
    return (;
        meta = objs[1].meta,
        stage = objs[1].stage,
        draw_range = all_ranges,
        n_total_draws = expected_total,
        n_cells = objs[1].n_cells,
        horizon_min = objs[1].horizon_min,
        target_specs = first_specs,
        param_names = objs[1].param_names,
        values = reduce(vcat, [o.values for o in objs]),
        sigma_b = reduce(vcat, [o.sigma_b for o in objs]),
        seeds = reduce(hcat, [o.seeds for o in objs]),
        base_cells = reduce(vcat, [o.base_cells for o in objs]),
        int_cells = merged_int,
        elapsed_s = sum(o -> o.elapsed_s, objs),
    )
end

# prereg/kim-180 §1 / §3 capped median & §4.1 B=200 bootstrap
function capped_median_from_outcomes(outcomes::AbstractVector{Tuple{Bool, Float64}}, horizon_min::Float64)
    ts = sort!(Float64[t for (h, t) in outcomes if h])
    isempty(ts) && return horizon_min
    t = ts[cld(length(ts), 2)]
    return isinf(t) ? horizon_min : t
end

function cell_prereg_outcome(c::CellOutcome)
    healthy = (c.failure === :none || c.failure === :not_doubled)
    t = c.failure === :none ? (c.q / 60.0) : Inf
    return (healthy, t)
end

function kim180_bootstrap_stats(base_draws::Vector{Vector{CellOutcome}},
                                int_draws::Vector{Vector{CellOutcome}},
                                horizon_min::Float64; B::Int = 200, seed::Int = RNG_BOOTSTRAP)
    D = length(base_draws)
    rng = Xoshiro(seed)
    ranked = trues(D)
    w_base = fill(NaN, D)
    w_int  = fill(NaN, D)
    w_dt   = fill(NaN, D)
    v_base = fill(NaN, D)
    v_int  = fill(NaN, D)
    v_dt   = fill(NaN, D)

    for d in 1:D
        bc = base_draws[d]
        ic = int_draws[d]
        n = length(bc)
        bo = [cell_prereg_outcome(c) for c in bc]
        io = [cell_prereg_outcome(c) for c in ic]
        if !any(first, bo) || !any(first, io)
            ranked[d] = false
            continue
        end
        w_base[d] = capped_median_from_outcomes(bo, horizon_min)
        w_int[d]  = capped_median_from_outcomes(io, horizon_min)
        w_dt[d]   = w_int[d] - w_base[d]

        bb = Vector{Float64}(undef, B)
        bi = Vector{Float64}(undef, B)
        bd = Vector{Float64}(undef, B)
        for b in 1:B
            idx = rand(rng, 1:n, n)
            tb = capped_median_from_outcomes(bo[idx], horizon_min)
            ti = capped_median_from_outcomes(io[idx], horizon_min)
            bb[b] = tb
            bi[b] = ti
            bd[b] = ti - tb
        end
        v_base[d] = var(bb)
        v_int[d]  = var(bi)
        v_dt[d]   = var(bd)
    end

    rk = findall(ranked)
    function summarize_s2(w, v)
        length(rk) >= 2 || return (; n_ranked = length(rk), total_var = NaN, mean_vd = NaN,
                                   s2_raw = NaN, s2 = NaN)
        tv = var(w[rk])
        mv = mean(v[rk])
        raw = tv - mv
        return (; n_ranked = length(rk), total_var = tv, mean_vd = mv,
                s2_raw = raw, s2 = max(0.0, raw))
    end

    return (; ranked = rk,
            w_base, w_int, w_dt, v_base, v_int, v_dt,
            base = summarize_s2(w_base, v_base),
            int  = summarize_s2(w_int, v_int),
            dt   = summarize_s2(w_dt, v_dt))
end

function safe_decomp(cells_by_draw::Vector{Vector{Float64}})
    n_kept = count(c -> count(isfinite, c) >= 2, cells_by_draw)
    if n_kept < 2
        return (; n_total = length(cells_by_draw), n_kept, n_dropped = length(cells_by_draw) - n_kept,
                sigma2_int = NaN, mc = NaN, var_mu = NaN, v_theta_raw = NaN, v_theta = NaN,
                v_total = NaN, mc_share = NaN, flagged = false,
                se_v_theta = NaN, se_sigma2_int = NaN, se_v_total = NaN)
    end
    return doubling_variance_decomposition(cells_by_draw)
end

function safe_linear_indices(values::Matrix{Float64}, param_names::Vector{Symbol},
                             rk::Vector{Int}, w::Vector{Float64}, v::Vector{Float64})
    m15_idx = Int[findfirst(==(Symbol(nm)), param_names) for nm in SYN3A_M15_BLOCK]
    if length(rk) < 3
        return (; L = fill(NaN, length(param_names)), V = NaN, m15_sum = NaN,
                total_sum = NaN, top10 = Tuple{String, Float64}[])
    end
    U = log.(values[rk, :])
    T = w[rk]
    vv = v[rk]
    V_raw = var(T) - mean(vv)
    if !isfinite(V_raw) || V_raw <= 0.0 || any(j -> var(view(U, :, j)) == 0.0, axes(U, 2))
        return (; L = fill(NaN, length(param_names)), V = V_raw, m15_sum = NaN,
                total_sum = NaN, top10 = Tuple{String, Float64}[])
    end
    res = linear_indices(U, T, vv)
    m15_sum = sum(res.L[m15_idx])
    total_sum = sum(res.L)
    ord = sortperm(res.L; rev = true)
    top10 = Tuple{String, Float64}[(String(param_names[i]), res.L[i]) for i in ord[1:min(10, end)]]
    return (; L = res.L, V = res.V, m15_sum, total_sum, top10)
end

function arm_ensemble_metrics(base_draws::Vector{Vector{CellOutcome}},
                              int_draws::Vector{Vector{CellOutcome}},
                              horizon_min::Float64)
    flat_base = reduce(vcat, base_draws)
    flat_int  = reduce(vcat, int_draws)
    st_b = arm_stats(flat_base)
    st_i = arm_stats(flat_int; base_cells = flat_base)

    base_min = [Float64[c.q / 60.0 for c in cs if c.failure === :none] for cs in base_draws]
    int_min  = [Float64[c.q / 60.0 for c in cs if c.failure === :none] for cs in int_draws]
    dt_min   = [Float64[(ic[j].q - bc[j].q) / 60.0 for j in eachindex(bc)
                        if bc[j].failure === :none && ic[j].failure === :none]
                for (bc, ic) in zip(base_draws, int_draws)]

    dec_b = safe_decomp(base_min)
    dec_i = safe_decomp(int_min)
    dec_d = safe_decomp(dt_min)
    boot  = kim180_bootstrap_stats(base_draws, int_draws, horizon_min)

    return (; st_b, st_i, dec_b, dec_i, dec_d, boot,
            unpaired_diff_min = st_i.mean_min - st_b.mean_min,
            paired_diff_min = st_i.paired_mean_dt,
            pct_unpaired = 100.0 * (st_i.mean_min - st_b.mean_min) / st_b.mean_min,
            pct_paired = 100.0 * st_i.paired_mean_dt / st_b.mean_min)
end

function subset_cells(draws::Vector{Vector{CellOutcome}}, k::Int)
    return [cs[1:min(k, length(cs))] for cs in draws]
end

function stage_m2_summarize(out)
    b_data = load_m2b_stage(out, "m2b_block")
    f_data = load_m2b_stage(out, "m2b_full838")
    p_data = load_m2b_stage(out, "m2b_post")

    specs = b_data.target_specs
    f_data.target_specs == specs || error("m2b_full838 target_specs mismatch")
    p_data.target_specs == specs || error("m2b_post target_specs mismatch")

    # Verify strict seed disjointness across all loaded stages (and m2a if present)
    all_seeds = vcat(vec(b_data.seeds), vec(f_data.seeds), vec(p_data.seeds))
    if isfile(joinpath(out, "m2a.jls"))
        m2a = deserialize(joinpath(out, "m2a.jls"))
        append!(all_seeds, m2a.seeds_true)
        append!(all_seeds, m2a.seeds_nom)
    end
    if isfile(joinpath(out, "m2a_fine.jls"))
        m2af = deserialize(joinpath(out, "m2a_fine.jls"))
        append!(all_seeds, m2af.seeds)
    end
    if isfile(joinpath(out, "m2a_lipid.jls"))
        m2al = deserialize(joinpath(out, "m2a_lipid.jls"))
        append!(all_seeds, m2al.seeds)
    end
    allunique(all_seeds) || error("Seed collision detected across M2 stages!")
    say("Seed disjointness verified across $(length(all_seeds)) unique cell seeds.")

    tsv_rows = NamedTuple[]
    lin_rows = NamedTuple[]
    md_lines = String[
        "# M16 M2 Exploratory Target/Dose & Variance Audit",
        "",
        "- Generated: $(Dates.now()) | Commit: `$(b_data.meta.commit)` | SMOKE: `$(SMOKE)`",
        "- Prior `:block` (6D): $(b_data.n_total_draws) draws × $(b_data.n_cells) cells @ $(HORIZON_MIN) min",
        "- Prior `:full838` (838D): $(f_data.n_total_draws) draws × $(f_data.n_cells) cells @ $(HORIZON_MIN) min",
        "- M15 Posterior: $(p_data.n_total_draws) thinned draws × $(p_data.n_cells) cells @ $(HORIZON_MIN) min (evaluated at `n_cells = 25` & `50`)",
        "",
    ]

    for sp in specs
        tname, dose = sp
        label = "$(tname)@$(@sprintf("%.2f", dose))"
        say("Summarizing $label...")

        mb = arm_ensemble_metrics(b_data.base_cells, b_data.int_cells[sp], Float64(HORIZON_MIN))
        mf = arm_ensemble_metrics(f_data.base_cells, f_data.int_cells[sp], Float64(HORIZON_MIN))
        mp50 = arm_ensemble_metrics(p_data.base_cells, p_data.int_cells[sp], Float64(HORIZON_MIN))
        n25 = min(25, p_data.n_cells)
        mp25 = arm_ensemble_metrics(subset_cells(p_data.base_cells, n25),
                                    subset_cells(p_data.int_cells[sp], n25),
                                    Float64(HORIZON_MIN))

        # 6D-block share of 838D prior variance
        share_vtheta_base = mb.dec_b.v_theta / mf.dec_b.v_theta
        share_vtheta_int  = mb.dec_i.v_theta / mf.dec_i.v_theta
        share_vtheta_dt   = mb.dec_d.v_theta / mf.dec_d.v_theta
        share_s2_base = mb.boot.base.s2 / mf.boot.base.s2
        share_s2_int  = mb.boot.int.s2 / mf.boot.int.s2
        share_s2_dt   = mb.boot.dt.s2 / mf.boot.dt.s2

        # linear_indices on 838D draws over SYN3A_M15_BLOCK
        lin_base = safe_linear_indices(f_data.values, f_data.param_names,
                                       mf.boot.ranked, mf.boot.w_base, mf.boot.v_base)
        lin_int  = safe_linear_indices(f_data.values, f_data.param_names,
                                       mf.boot.ranked, mf.boot.w_int, mf.boot.v_int)
        lin_dt   = safe_linear_indices(f_data.values, f_data.param_names,
                                       mf.boot.ranked, mf.boot.w_dt, mf.boot.v_dt)

        # VRF previews (6D prior -> M15 posterior)
        vrf50_base = variance_reduction_factor(mb.dec_b, mp50.dec_b)
        vrf50_int  = variance_reduction_factor(mb.dec_i, mp50.dec_i)
        vrf50_dt   = variance_reduction_factor(mb.dec_d, mp50.dec_d)
        vrf25_int  = variance_reduction_factor(mb.dec_i, mp25.dec_i)
        vrf25_dt   = variance_reduction_factor(mb.dec_d, mp25.dec_d)

        push!(tsv_rows, (;
            target = tname, dose,
            # Block prior
            blk_base_mean = mb.st_b.mean_min, blk_int_mean = mb.st_i.mean_min,
            blk_unpaired_dt = mb.unpaired_diff_min, blk_paired_dt = mb.paired_diff_min,
            blk_pct_paired = mb.pct_paired, blk_coll_int = mb.st_i.collapse_rate,
            blk_cens180_int = mb.st_i.cens180, blk_failed_int = mb.st_i.n_failed_intervened,
            blk_vtheta_base = mb.dec_b.v_theta, blk_vtheta_int = mb.dec_i.v_theta, blk_vtheta_dt = mb.dec_d.v_theta,
            blk_s2_base = mb.boot.base.s2, blk_s2_int = mb.boot.int.s2, blk_s2_dt = mb.boot.dt.s2,
            # Full 838D prior
            f838_base_mean = mf.st_b.mean_min, f838_int_mean = mf.st_i.mean_min,
            f838_unpaired_dt = mf.unpaired_diff_min, f838_paired_dt = mf.paired_diff_min,
            f838_pct_paired = mf.pct_paired, f838_coll_int = mf.st_i.collapse_rate,
            f838_cens180_int = mf.st_i.cens180,
            f838_vtheta_base = mf.dec_b.v_theta, f838_vtheta_int = mf.dec_i.v_theta, f838_vtheta_dt = mf.dec_d.v_theta,
            f838_s2_base = mf.boot.base.s2, f838_s2_int = mf.boot.int.s2, f838_s2_dt = mf.boot.dt.s2,
            # 6D share of 838D & linear_indices
            share_vtheta_base, share_vtheta_int, share_vtheta_dt,
            share_s2_base, share_s2_int, share_s2_dt,
            lin_m15_base = lin_base.m15_sum, lin_m15_int = lin_int.m15_sum, lin_m15_dt = lin_dt.m15_sum,
            # Posterior (n=25 and n=50)
            post50_paired_dt = mp50.paired_diff_min, post50_unpaired_dt = mp50.unpaired_diff_min,
            post50_pct_paired = mp50.pct_paired, post50_coll_int = mp50.st_i.collapse_rate,
            post50_cens105_int = mp50.st_i.cens105, post50_cens120_int = mp50.st_i.cens120,
            post50_cens180_int = mp50.st_i.cens180,
            post25_mc_share_base = mp25.dec_b.mc_share, post25_mc_share_int = mp25.dec_i.mc_share,
            post25_mc_share_dt = mp25.dec_d.mc_share,
            post50_mc_share_base = mp50.dec_b.mc_share, post50_mc_share_int = mp50.dec_i.mc_share,
            post50_mc_share_dt = mp50.dec_d.mc_share,
            post50_vtheta_base = mp50.dec_b.v_theta, post50_vtheta_int = mp50.dec_i.v_theta,
            post50_vtheta_dt = mp50.dec_d.v_theta,
            post50_sig2_base = mp50.dec_b.sigma2_int, post50_sig2_int = mp50.dec_i.sigma2_int,
            vrf50_theta_base = vrf50_base.vrf_theta, vrf50_total_base = vrf50_base.vrf_total,
            vrf50_theta_int = vrf50_int.vrf_theta, vrf50_total_int = vrf50_int.vrf_total,
            vrf50_theta_dt = vrf50_dt.vrf_theta, vrf50_total_dt = vrf50_dt.vrf_total,
        ))

        for (outcome_name, lin) in (("T_base", lin_base), ("T_int", lin_int), ("Delta_T", lin_dt))
            for (rank, (cname, lval)) in enumerate(lin.top10)
                push!(lin_rows, (; target = tname, dose, outcome = outcome_name, rank,
                                   constant = cname, L = lval,
                                   in_m15_block = cname in SYN3A_M15_BLOCK))
            end
        end

        push!(md_lines, "## Target: `$label`")
        push!(md_lines, "")
        push!(md_lines, "| Ensemble | Base mean (min) | Int mean (min) | Unpaired ΔT | Paired ΔT (% shift) | Int collapse | Cens 105 / 120 / 180 | `V_θ` (base / int / ΔT) | `s²` (base / int / ΔT) |")
        push!(md_lines, "|---|---:|---:|---:|---:|---:|---:|---|---|")
        for (ename, em) in ((":block (6D)", mb), (":full838 (838D)", mf),
                            ("M15 post (n=25)", mp25), ("M15 post (n=50)", mp50))
            push!(md_lines, @sprintf(
                "| %s | %.2f | %.2f | %+.2f | %+.2f (%+.1f%%) | %.1f%% | %.1f%% / %.1f%% / %.1f%% | %.2f / %.2f / %.2f | %.2f / %.2f / %.2f |",
                ename, em.st_b.mean_min, em.st_i.mean_min, em.unpaired_diff_min,
                em.paired_diff_min, em.pct_paired, 100 * em.st_i.collapse_rate,
                100 * em.st_i.cens105, 100 * em.st_i.cens120, 100 * em.st_i.cens180,
                em.dec_b.v_theta, em.dec_i.v_theta, em.dec_d.v_theta,
                em.boot.base.s2, em.boot.int.s2, em.boot.dt.s2))
        end
        push!(md_lines, "")
        push!(md_lines, @sprintf("- **6D-block share of 838D prior variance:** `V_θ` ratio (base / int / ΔT) = %.3f / %.3f / %.3f; `s²` ratio = %.3f / %.3f / %.3f",
                                 share_vtheta_base, share_vtheta_int, share_vtheta_dt,
                                 share_s2_base, share_s2_int, share_s2_dt))
        push!(md_lines, @sprintf("- **`linear_indices` sum over `SYN3A_M15_BLOCK` on 838D:** base = %.3f, int = %.3f, ΔT = %.3f",
                                 lin_base.m15_sum, lin_int.m15_sum, lin_dt.m15_sum))
        push!(md_lines, @sprintf("- **Posterior `mc_share = MC / Var(μ̂_d)`:** at `n_cells = %d`: base=%.3f, int=%.3f, ΔT=%.3f | at `n_cells = %d`: base=%.3f, int=%.3f, ΔT=%.3f",
                                 n25, mp25.dec_b.mc_share, mp25.dec_i.mc_share, mp25.dec_d.mc_share,
                                 p_data.n_cells, mp50.dec_b.mc_share, mp50.dec_i.mc_share, mp50.dec_d.mc_share))
        push!(md_lines, @sprintf("- **VRF preview (6D prior → M15 post, n=%d):** base `(VRF_θ=%.3f, VRF_tot=%.3f)`, int `(VRF_θ=%.3f, VRF_tot=%.3f)`, ΔT `(VRF_θ=%.3f, VRF_tot=%.3f)`",
                                 p_data.n_cells, vrf50_base.vrf_theta, vrf50_base.vrf_total,
                                 vrf50_int.vrf_theta, vrf50_int.vrf_total,
                                 vrf50_dt.vrf_theta, vrf50_dt.vrf_total))
        push!(md_lines, "")
    end

    # Write TSVs & MD
    tsv_path = joinpath(out, "m2_summary.tsv")
    open(tsv_path, "w") do io
        cols = collect(keys(tsv_rows[1]))
        println(io, join(string.(cols), '\t'))
        for r in tsv_rows
            vals = [getfield(r, c) isa AbstractFloat ? @sprintf("%.6g", getfield(r, c)) : string(getfield(r, c))
                    for c in cols]
            println(io, join(vals, '\t'))
        end
    end

    lin_path = joinpath(out, "m2_linear_indices.tsv")
    open(lin_path, "w") do io
        println(io, "target\tdose\toutcome\trank\tconstant\tL\tin_m15_block")
        for r in lin_rows
            println(io, join([r.target, @sprintf("%.2f", r.dose), r.outcome, string(r.rank),
                              r.constant, @sprintf("%.6g", r.L), string(r.in_m15_block)], '\t'))
        end
    end

    md_path = joinpath(out, "m2_summary.md")
    write(md_path, join(md_lines, '\n'))
    say("Saved $tsv_path, $lin_path, and $md_path")
end

# ---------------------------------------------------------------------------------------
# Main dispatch

function main()
    length(ARGS) >= 2 || error("Usage: scan.jl <stage> <outdir> [target_specs]")
    stage = ARGS[1]
    out = abspath(ARGS[2])
    cli_spec = length(ARGS) >= 3 ? ARGS[3] : ""

    if stage == "m2a"
        stage_m2a(out)
    elseif stage == "m2a_fine"
        stage_m2a_fine(out)
    elseif stage == "m2a_lipid"
        stage_m2a_lipid(out)
    elseif stage == "m2b_block"
        run_m2b_stage(:m2b_block, out, cli_spec)
    elseif stage == "m2b_full838"
        run_m2b_stage(:m2b_full838, out, cli_spec)
    elseif stage == "m2b_post"
        run_m2b_stage(:m2b_post, out, cli_spec)
    elseif stage == "m2_summarize"
        stage_m2_summarize(out)
    elseif stage == "all"
        stage_m2a(out)
        run_m2b_stage(:m2b_block, out, cli_spec)
        run_m2b_stage(:m2b_full838, out, cli_spec)
        run_m2b_stage(:m2b_post, out, cli_spec)
        stage_m2_summarize(out)
    else
        error("Unknown stage: $stage (expected m2a, m2b_block, m2b_full838, m2b_post, m2_summarize, or all)")
    end
end

main()

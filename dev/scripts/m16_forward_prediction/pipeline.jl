#!/usr/bin/env julia
# M16 M4 (KIM-192): Confirmatory forward prediction (53–105 min trajectories & 180 min
# doubling time + CHOLt.Const1@0.55 intervention) on InferCell's native full-cell engine.
#
# Usage:
#   julia --project --threads=N dev/scripts/m16_forward_prediction/pipeline.jl <stage> <outdir>
#
# Stages:
#   oracle_traj <outdir>   Replay 50 ds.seeds (0–52 min bitwise check + 53–105 min) +
#                          B_ORACLE × 50 fresh oracle trajectory cells @ 105 min.
#   oracle_int  <outdir>   B_ORACLE × 50 paired oracle cells (baseline + CHOLt@0.55) @ 180 min.
#   prior_traj  <outdir>   N_PRIOR × 50 prior trajectory cells @ 105 min (supports BLOCK_IDX/N_BLOCKS).
#   post_traj   <outdir>   N_POST × 50 posterior trajectory cells @ 105 min (supports BLOCK_IDX/N_BLOCKS).
#   prior_int   <outdir>   N_PRIOR × 50 paired prior cells @ 180 min (supports BLOCK_IDX/N_BLOCKS).
#   post_int    <outdir>   N_POST × 50 paired posterior cells @ 180 min (supports BLOCK_IDX/N_BLOCKS).
#
# Environment variables:
#   SMOKE=1                Tiny end-to-end check (6 draws × 6 cells; full 50 ds.seeds replay).
#   BLOCK_IDX=1            1-based block index when splitting draws across Slurm jobs.
#   N_BLOCKS=1             Total number of draw blocks for the stage.
#
# Locked by: dev/scripts/m16_forward_prediction/freeze.md

using InferCell
using InferCell: syn3a_model, syn3a_param_names, syn3a_genes, syn3a_engine,
                 syn3a_cell, syn3a_doubling, syn3a_multipliers, simulate_cells, simulate,
                 syn3a_m15_posterior_draws, syn3a_prior_draws,
                 Knockdown, intervene, SYN3A_M15_BLOCK, SYN3A_M15_PANEL
using Dates
using Printf
using Random
using Serialization
using Statistics

const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const ARCHIVE_DIR = "/fred/oz022/tkimpson/infercell-m15-archive-2026-12-20"
const DATASET_PATH = joinpath(ARCHIVE_DIR, "dataset.jls")
const CHAIN_PATHS = [joinpath(ARCHIVE_DIR, "chain_$k.jls") for k in 1:4]

const SMOKE = get(ENV, "SMOKE", "0") == "1"
envint(k, d) = (v = strip(get(ENV, k, "")); isempty(v) ? d : parse(Int, v))

# Frozen ensemble sizes (freeze.md §4)
const N_PRIOR  = envint("N_PRIOR",  SMOKE ? 6 : 100)
const N_POST   = envint("N_POST",   SMOKE ? 6 : 200)
const B_ORACLE = envint("B_ORACLE", SMOKE ? 6 : 50)
const N_CELLS  = envint("N_CELLS",  SMOKE ? 6 : 50)

# Frozen horizons & intervention (freeze.md §§1–2)
const HORIZON_TRAJ_MIN = 105
const TRAJ_MINUTES     = HORIZON_TRAJ_MIN + 1    # 106 (minutes 0..105)
const HORIZON_INT_MIN  = 180
const HORIZON_INT_S    = 60.0 * HORIZON_INT_MIN  # 10800.0 s

const INTERVENTION_TARGET = "CHOLt.Const1"
const INTERVENTION_DOSE   = 0.55

const BLOCK_IDX = envint("BLOCK_IDX", 1)
const N_BLOCKS  = envint("N_BLOCKS", 1)

# Frozen disjoint seeds (freeze.md §4)
const RNG_PRIOR              = 16_600_001
const SEED_PRIOR_TRAJ_BASE   = 16_610_000_000
const SEED_POST_TRAJ_BASE    = 16_620_000_000
const SEED_PRIOR_INT_BASE    = 16_630_000_000
const SEED_POST_INT_BASE     = 16_640_000_000
const SEED_ORACLE_TRAJ_BASE  = 16_650_000_000
const SEED_ORACLE_INT_BASE   = 16_660_000_000

say(s...) = (println(Dates.format(now(), "HH:MM:SS"), "  ", s...); flush(stdout))

function env_meta()
    commit = try readchomp(`git -C $REPO rev-parse HEAD`) catch; "unknown" end
    return (; commit, job = get(ENV, "SLURM_JOB_ID", "local"),
            host = gethostname(), threads = Threads.nthreads(),
            julia = string(VERSION), smoke = SMOKE,
            timestamp = string(Dates.now()))
end

const CellOutcome = NamedTuple{(:seed, :q, :failure), Tuple{Int, Float64, Symbol}}
to_outcomes(cs::AbstractVector) = CellOutcome[(; seed = c.seed, q = c.q, failure = c.failure) for c in cs]

function draw_block_range(n_draws::Int)
    1 <= BLOCK_IDX <= N_BLOCKS || error("BLOCK_IDX=$BLOCK_IDX out of 1:$N_BLOCKS")
    per = cld(n_draws, N_BLOCKS)
    lo = (BLOCK_IDX - 1) * per + 1
    hi = min(n_draws, BLOCK_IDX * per)
    lo <= hi || error("Empty block range for BLOCK_IDX=$BLOCK_IDX, N_BLOCKS=$N_BLOCKS, n_draws=$n_draws")
    return lo:hi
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

function load_prior_ensemble()
    return syn3a_prior_draws(Xoshiro(RNG_PRIOR), N_PRIOR; scope = :block)
end

function load_posterior_ensemble()
    pd_all = syn3a_m15_posterior_draws(CHAIN_PATHS)
    idx = if SMOKE
        round.(Int, range(1, length(pd_all); length = N_POST))
    else
        @assert length(pd_all) == 1200
        draws_1200 = collect(1:6:1200)
        @assert length(draws_1200) == N_POST
        draws_1200
    end
    @assert allunique(idx)
    pd_sub = InferCell.PosteriorDraws(
        pd_all.names, pd_all.values[idx, :], pd_all.sigma_b[idx],
        pd_all.chain[idx], pd_all.iteration[idx], nothing, pd_all.truth,
        (; kind = :m15_nuts_thinned, indices = idx, paths = CHAIN_PATHS))
    return (; pd = pd_sub, indices = idx)
end

# Extract per-draw 50-cell means (S × T), SDs (S × T), n_ok (T), and 105-min CellOutcomes
# from a vector of `n_cells` Syn3ARun objects without retaining raw 2661 × 106 matrices.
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
# Stage: oracle_traj

function stage_oracle_traj(out)
    mkpath(out)
    out_jls = joinpath(out, "oracle_traj.jls")
    if isfile(out_jls)
        say("$out_jls already exists; skipping oracle_traj")
        return
    end

    d = deserialize(DATASET_PATH)
    m = syn3a_model()
    spec = build_traj_species(m)
    @assert d.ds.species == vcat(spec.panel_syms, spec.morph_syms)
    @assert d.ds.genes == spec.genes_syms
    @assert d.block_names == SYN3A_M15_BLOCK

    θ_true_vec = syn3a_multipliers(m; multipliers = d.θ_pairs)
    syn3a_engine(m)  # compile once before threads

    # 1. Replay all 50 ds.seeds cells via simulate_cells (NOT simulate(..., cells=...),
    #    which throws on any post-52-min ODE failure) and verify 0–52 min bitwise equality.
    n_ds = length(d.ds.seeds)
    ds_jobs = [(c.procid, c.seed) for c in syn3a_cell.(d.ds.seeds)]
    say("Replaying $n_ds M15 ds.seeds cells @ $HORIZON_TRAJ_MIN min via simulate_cells...")
    t_ds = @elapsed ds_runs = simulate_cells(m, θ_true_vec, ds_jobs; minutes = TRAJ_MINUTES, threaded = true)
    say(@sprintf("ds.seeds replay done in %.1f s (ODE failures 0–105 min: %d/%d)",
                 t_ds, count(r -> r.failure !== nothing, ds_runs), n_ds))

    for c in 1:n_ds
        r = ds_runs[c]
        (r.failure === nothing || r.failure[1] > 52) || error(
            "ds.seeds cell $c (seed $(d.ds.seeds[c])) failed at minute $(r.failure[1]) <= 52")
        size(r.record, 2) >= 53 || error("ds.seeds cell $c has < 53 recorded columns")

        lat_replay = Float64[r.record[spec.rows[s], t + 1] for s in 1:19, t in 1:52]
        lat_replay == d.ds.latent[c, :, :] || error(
            "0–52 min latent mismatch (not bitwise ==) on ds.seeds cell $c (seed $(d.ds.seeds[c]))")

        tx_replay = Int[r.record[spec.rows[19 + g], t + 1] for g in 1:length(spec.genes_syms), t in 1:52]
        tx_replay == d.ds.transcripts[c, :, :] || error(
            "0–52 min transcript mismatch (not bitwise ==) on ds.seeds cell $c (seed $(d.ds.seeds[c]))")
    end
    say("VERIFIED: 0–52 min ds.latent and ds.transcripts match dataset.jls BITWISE (==) on all $n_ds cells!")

    ds_sum = summarize_traj_runs(m, ds_runs, collect(Int, d.ds.seeds), spec.rows)
    ds_runs = nothing
    GC.gc()

    # Verify Z[:, 1:52] from Xoshiro(ds.bulk_seed) reproduces ds.bulk before extending 53–105 min
    P = length(spec.panel_syms)
    rng_b = Xoshiro(d.ds.bulk_seed)
    Z_1_52 = randn(rng_b, P, 52)
    Z_53_105 = randn(rng_b, P, HORIZON_TRAJ_MIN - 52)
    Z_ds = hcat(Z_1_52, Z_53_105)
    ds_bulk_full = max.(view(ds_sum.mu, 1:P, 2:TRAJ_MINUTES), 1.0) .* exp.(d.sigma_b_true .* Z_ds)
    ds_bulk_full[:, 1:52] == d.ds.bulk || error(
        "Bulk noise check failed: Z[:, 1:52] from Xoshiro($(d.ds.bulk_seed)) did not match ds.bulk bitwise!")
    say("VERIFIED: Z[:, 1:52] from Xoshiro(ds.bulk_seed=$(d.ds.bulk_seed)) reproduces ds.bulk BITWISE (==)!")

    # 2. Simulate B_ORACLE independent 50-cell oracle batches at θ_true_vec (minutes = 106)
    S = length(spec.rows)
    batch_mean = Array{Float64, 3}(undef, B_ORACLE, S, TRAJ_MINUTES)
    batch_sd   = Array{Float64, 3}(undef, B_ORACLE, S, TRAJ_MINUTES)
    batch_n_ok = Matrix{Int}(undef, B_ORACLE, TRAJ_MINUTES)
    batch_outcomes = Vector{Vector{CellOutcome}}(undef, B_ORACLE)
    batch_seeds = Matrix{Int}(undef, N_CELLS, B_ORACLE)
    for b in 1:B_ORACLE
        s0 = SEED_ORACLE_TRAJ_BASE + (b - 1) * 1000
        for c in 1:N_CELLS
            batch_seeds[c, b] = s0 + c
        end
    end
    @assert allunique(batch_seeds)

    say("Simulating $B_ORACLE oracle trajectory batches × $N_CELLS cells = $(B_ORACLE * N_CELLS) cells @ $HORIZON_TRAJ_MIN min...")
    batch_sz = min(B_ORACLE, 8)
    t_or0 = time()
    t_or = @elapsed for b0 in 1:batch_sz:B_ORACLE
        b1 = min(b0 + batch_sz - 1, B_ORACLE)
        jobs = Tuple{Int, Int}[]
        for b in b0:b1, c in 1:N_CELLS
            sc = syn3a_cell(batch_seeds[c, b])
            push!(jobs, (sc.procid, sc.seed))
        end
        runs = simulate_cells(m, θ_true_vec, jobs; minutes = TRAJ_MINUTES, threaded = true)
        for (bi, b) in enumerate(b0:b1)
            offs = (bi - 1) * N_CELLS
            res_b = summarize_traj_runs(m, view(runs, (offs + 1):(offs + N_CELLS)),
                                        view(batch_seeds, :, b), spec.rows)
            batch_mean[b, :, :] .= res_b.mu
            batch_sd[b, :, :]   .= res_b.sd
            batch_n_ok[b, :]    .= res_b.n_ok
            batch_outcomes[b]    = res_b.outcomes
        end
        runs = nothing
        GC.gc()
        say(@sprintf("oracle_traj batches %d-%d / %d complete (%.1f min elapsed)",
                     b0, b1, B_ORACLE, (time() - t_or0) / 60))
    end
    n_fail_batches = sum(b -> sum(c -> c.failure === :ode_failure || c.failure === :engine_error, b), batch_outcomes)
    say(@sprintf("oracle_traj completed in %.1f s (ODE failures across %d batch cells: %d)",
                 t_or, B_ORACLE * N_CELLS, n_fail_batches))

    serialize(out_jls, (;
        meta = env_meta(),
        stage = :oracle_traj,
        horizon_min = HORIZON_TRAJ_MIN,
        minutes = TRAJ_MINUTES,
        n_cells = N_CELLS,
        b_oracle = B_ORACLE,
        species = spec.species,
        panel_syms = spec.panel_syms,
        morph_syms = spec.morph_syms,
        genes_syms = spec.genes_syms,
        u_true = d.u_true,
        theta_pairs = d.θ_pairs,
        sigma_b_true = d.sigma_b_true,
        ds_seeds = collect(Int, d.ds.seeds),
        ds_bulk_seed = d.ds.bulk_seed,
        ds_bitwise_ok = true,
        bulk_bitwise_ok = true,
        ds_traj_mean = ds_sum.mu,
        ds_traj_sd = ds_sum.sd,
        ds_n_ok = ds_sum.n_ok,
        ds_outcomes = ds_sum.outcomes,
        ds_bulk_full = ds_bulk_full,
        batch_seeds = batch_seeds,
        batch_traj_mean = batch_mean,
        batch_traj_sd = batch_sd,
        batch_n_ok = batch_n_ok,
        batch_outcomes = batch_outcomes,
        elapsed_ds_s = t_ds,
        elapsed_batches_s = t_or,
    ))
    say("Saved $out_jls")
end

# ---------------------------------------------------------------------------------------
# Stage: prior_traj / post_traj (105 min, 474 species)

function run_traj_stage(stage_name::Symbol, out)
    mkpath(out)
    m = syn3a_model()
    spec = build_traj_species(m)
    syn3a_engine(m)  # compile once before threads

    pd, idx_selected, seed_base = if stage_name === :prior_traj
        (load_prior_ensemble(), collect(1:N_PRIOR), SEED_PRIOR_TRAJ_BASE)
    elseif stage_name === :post_traj
        pe = load_posterior_ensemble()
        (pe.pd, pe.indices, SEED_POST_TRAJ_BASE)
    else
        error("Unknown trajectory stage: $stage_name")
    end

    drange = draw_block_range(length(pd))
    M = length(drange)
    tag = N_BLOCKS == 1 ? string(stage_name) : "$(stage_name)_b$(BLOCK_IDX)"
    out_jls = joinpath(out, "$(tag).jls")

    seeds_mat = Matrix{Int}(undef, N_CELLS, M)
    for (li, d_idx) in enumerate(drange)
        s0 = seed_base + (d_idx - 1) * 1000
        for c in 1:N_CELLS
            seeds_mat[c, li] = s0 + c
        end
    end
    @assert allunique(seeds_mat)

    if isfile(out_jls)
        old = deserialize(out_jls)
        if old.stage === stage_name && old.draw_range == collect(drange) &&
           old.seeds == seeds_mat && old.values == pd.values[drange, :]
            say("$out_jls already complete; skipping $stage_name block $BLOCK_IDX/$N_BLOCKS")
            return
        end
    end

    say("Stage $stage_name block $BLOCK_IDX/$N_BLOCKS: draws $drange ($M of $(length(pd))) × $N_CELLS cells @ $HORIZON_TRAJ_MIN min (threads=$(Threads.nthreads()))")
    S = length(spec.rows)
    traj_mean = Array{Float64, 3}(undef, M, S, TRAJ_MINUTES)
    traj_sd   = Array{Float64, 3}(undef, M, S, TRAJ_MINUTES)
    traj_n_ok = Matrix{Int}(undef, M, TRAJ_MINUTES)
    cell_outcomes = Vector{Vector{CellOutcome}}(undef, M)

    blk = InferCell.syn3a_block(String.(pd.names); m)
    batch_sz = min(M, 4)
    t0 = time()
    t_elapsed = @elapsed for b0 in 1:batch_sz:M
        b1 = min(b0 + batch_sz - 1, M)
        nb = b1 - b0 + 1
        tasks = [(li, ci) for li in b0:b1 for ci in 1:N_CELLS]
        runs = Vector{InferCell.Syn3ARun}(undef, length(tasks))
        Threads.@threads :dynamic for tid in eachindex(tasks)
            li, ci = tasks[tid]
            d_idx = drange[li]
            θ = ones(length(syn3a_param_names(m)))
            @inbounds for j in eachindex(blk)
                θ[blk[j]] = pd.values[d_idx, j]
            end
            sc = syn3a_cell(seeds_mat[ci, li])
            runs[tid] = simulate(m, θ; procid = sc.procid, seed = sc.seed, minutes = TRAJ_MINUTES)
        end
        for (bi, li) in enumerate(b0:b1)
            offs = (bi - 1) * N_CELLS
            res_d = summarize_traj_runs(m, view(runs, (offs + 1):(offs + N_CELLS)),
                                        view(seeds_mat, :, li), spec.rows)
            traj_mean[li, :, :] .= res_d.mu
            traj_sd[li, :, :]   .= res_d.sd
            traj_n_ok[li, :]    .= res_d.n_ok
            cell_outcomes[li]    = res_d.outcomes
        end
        runs = nothing
        GC.gc()
        say(@sprintf("%s block %d/%d: draws %d-%d / %d complete (%.1f min elapsed)",
                     string(stage_name), BLOCK_IDX, N_BLOCKS, b0, b1, M, (time() - t0) / 60))
    end

    n_ode_fail = sum(oc -> count(c -> c.failure === :ode_failure || c.failure === :engine_error, oc), cell_outcomes)
    say(@sprintf("Stage %s block %d/%d finished %d cells in %.1f s (ODE failures: %d)",
                 string(stage_name), BLOCK_IDX, N_BLOCKS, M * N_CELLS, t_elapsed, n_ode_fail))

    serialize(out_jls, (;
        meta = env_meta(),
        stage = stage_name,
        block_idx = BLOCK_IDX,
        n_blocks = N_BLOCKS,
        draw_range = collect(drange),
        n_total_draws = length(pd),
        draw_indices = idx_selected[drange],
        n_cells = N_CELLS,
        horizon_min = HORIZON_TRAJ_MIN,
        minutes = TRAJ_MINUTES,
        species = spec.species,
        param_names = pd.names,
        values = pd.values[drange, :],
        sigma_b = pd.sigma_b[drange],
        chain = pd.chain[drange],
        iteration = pd.iteration[drange],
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
# Stage: oracle_int, prior_int, post_int (180 min paired baseline + CHOLt.Const1@0.55)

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

function stage_oracle_int(out)
    mkpath(out)
    out_jls = joinpath(out, "oracle_int.jls")
    if isfile(out_jls)
        say("$out_jls already exists; skipping oracle_int")
        return
    end
    d = deserialize(DATASET_PATH)
    m = syn3a_model()
    theta_true_pairs = Pair{Symbol, Float64}[Symbol(k) => Float64(v) for (k, v) in d.θ_pairs]
    base_thetas = [copy(theta_true_pairs) for _ in 1:B_ORACLE]
    seeds_mat = Matrix{Int}(undef, N_CELLS, B_ORACLE)
    for b in 1:B_ORACLE
        s0 = SEED_ORACLE_INT_BASE + (b - 1) * 1000
        for c in 1:N_CELLS
            seeds_mat[c, b] = s0 + c
        end
    end
    @assert allunique(seeds_mat)

    say("Stage oracle_int: $B_ORACLE batches × $N_CELLS paired cells (baseline + $INTERVENTION_TARGET@$INTERVENTION_DOSE) @ $HORIZON_INT_MIN min...")
    t_elapsed = @elapsed base_cells, int_cells = run_paired_int_batch(m, base_thetas, seeds_mat)
    say(@sprintf("oracle_int finished %d cell runs in %.1f s (%.2f s/cell)",
                 2 * B_ORACLE * N_CELLS, t_elapsed, t_elapsed / (2 * B_ORACLE * N_CELLS)))

    serialize(out_jls, (;
        meta = env_meta(),
        stage = :oracle_int,
        b_oracle = B_ORACLE,
        n_cells = N_CELLS,
        horizon_min = HORIZON_INT_MIN,
        target = INTERVENTION_TARGET,
        dose = INTERVENTION_DOSE,
        u_true = d.u_true,
        theta_pairs = d.θ_pairs,
        seeds = seeds_mat,
        base_cells = base_cells,
        int_cells = int_cells,
        elapsed_s = t_elapsed,
    ))
    say("Saved $out_jls")
end

function run_int_stage(stage_name::Symbol, out)
    mkpath(out)
    m = syn3a_model()
    pd, idx_selected, seed_base = if stage_name === :prior_int
        (load_prior_ensemble(), collect(1:N_PRIOR), SEED_PRIOR_INT_BASE)
    elseif stage_name === :post_int
        pe = load_posterior_ensemble()
        (pe.pd, pe.indices, SEED_POST_INT_BASE)
    else
        error("Unknown int stage: $stage_name")
    end

    drange = draw_block_range(length(pd))
    M = length(drange)
    tag = N_BLOCKS == 1 ? string(stage_name) : "$(stage_name)_b$(BLOCK_IDX)"
    out_jls = joinpath(out, "$(tag).jls")

    seeds_mat = Matrix{Int}(undef, N_CELLS, M)
    for (li, d_idx) in enumerate(drange)
        s0 = seed_base + (d_idx - 1) * 1000
        for c in 1:N_CELLS
            seeds_mat[c, li] = s0 + c
        end
    end
    @assert allunique(seeds_mat)

    if isfile(out_jls)
        old = deserialize(out_jls)
        if old.stage === stage_name && old.draw_range == collect(drange) &&
           old.seeds == seeds_mat && old.values == pd.values[drange, :]
            say("$out_jls already complete; skipping $stage_name block $BLOCK_IDX/$N_BLOCKS")
            return
        end
    end

    base_thetas = Vector{Vector{Pair{Symbol, Float64}}}(undef, M)
    for (li, d_idx) in enumerate(drange)
        base_thetas[li] = Pair{Symbol, Float64}[pd.names[j] => pd.values[d_idx, j] for j in eachindex(pd.names)]
    end

    say("Stage $stage_name block $BLOCK_IDX/$N_BLOCKS: draws $drange ($M of $(length(pd))) × $N_CELLS paired cells ($INTERVENTION_TARGET@$INTERVENTION_DOSE) @ $HORIZON_INT_MIN min...")
    t_elapsed = @elapsed base_cells, int_cells = run_paired_int_batch(m, base_thetas, seeds_mat)
    say(@sprintf("Stage %s block %d/%d finished %d cell runs in %.1f s (%.2f s/cell)",
                 string(stage_name), BLOCK_IDX, N_BLOCKS, 2 * M * N_CELLS, t_elapsed, t_elapsed / (2 * M * N_CELLS)))

    serialize(out_jls, (;
        meta = env_meta(),
        stage = stage_name,
        block_idx = BLOCK_IDX,
        n_blocks = N_BLOCKS,
        draw_range = collect(drange),
        n_total_draws = length(pd),
        draw_indices = idx_selected[drange],
        n_cells = N_CELLS,
        horizon_min = HORIZON_INT_MIN,
        target = INTERVENTION_TARGET,
        dose = INTERVENTION_DOSE,
        param_names = pd.names,
        values = pd.values[drange, :],
        sigma_b = pd.sigma_b[drange],
        chain = pd.chain[drange],
        iteration = pd.iteration[drange],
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
    length(ARGS) >= 2 || error("Usage: pipeline.jl <stage> <outdir>")
    stage = ARGS[1]
    out = abspath(ARGS[2])

    if stage == "oracle_traj"
        stage_oracle_traj(out)
    elseif stage == "oracle_int"
        stage_oracle_int(out)
    elseif stage == "prior_traj"
        run_traj_stage(:prior_traj, out)
    elseif stage == "post_traj"
        run_traj_stage(:post_traj, out)
    elseif stage == "prior_int"
        run_int_stage(:prior_int, out)
    elseif stage == "post_int"
        run_int_stage(:post_int, out)
    elseif stage == "all"
        stage_oracle_traj(out)
        stage_oracle_int(out)
        run_traj_stage(:prior_traj, out)
        run_traj_stage(:post_traj, out)
        run_int_stage(:prior_int, out)
        run_int_stage(:post_int, out)
    else
        error("Unknown stage: $stage")
    end
end

main()

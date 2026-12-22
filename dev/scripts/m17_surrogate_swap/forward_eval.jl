#!/usr/bin/env julia
# M17 (KIM-190): Stage 3 native-engine forward evaluation of the surrogate posterior
# (0–52 min PPC + 53–105 min held-out trajectories + 180 min CHOLt@0.55 intervention)
# and the misspecified surrogate arm's native-engine PPC.
#
# Usage:
#   julia --project --threads=N dev/scripts/m17_surrogate_swap/forward_eval.jl <stage> <outdir>
#
# Stages:
#   surr_traj   <outdir>   200 surrogate posterior draws × 50 cells @ 105 min (BLOCK_IDX/N_BLOCKS)
#   surr_int    <outdir>   200 surrogate posterior draws × 50 paired cells @ 180 min (BLOCK_IDX/N_BLOCKS)
#   misspec_ppc <outdir>   50 misspecified surrogate draws × 50 cells @ 52 min

using InferCell
using InferCell: syn3a_model, syn3a_param_names, syn3a_genes, syn3a_engine,
                 syn3a_cell, syn3a_doubling, simulate,
                 Knockdown, intervene, SYN3A_M15_BLOCK, SYN3A_M15_PANEL
using Dates
using Printf
using Random
using Serialization
using Statistics

const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const SMOKE = get(ENV, "SMOKE", "0") == "1"
envint(k, d) = (v = strip(get(ENV, k, "")); isempty(v) ? d : parse(Int, v))

const N_POST = envint("N_POST", SMOKE ? 6 : 200)
const N_MISSPEC = envint("N_MISSPEC", SMOKE ? 6 : 50)
const N_CELLS = envint("N_CELLS", SMOKE ? 6 : 50)
const BLOCK_IDX = envint("BLOCK_IDX", 1)
const N_BLOCKS = envint("N_BLOCKS", 1)

const HORIZON_TRAJ_MIN = 105
const TRAJ_MINUTES = HORIZON_TRAJ_MIN + 1
const HORIZON_PPC_MIN = 52
const PPC_MINUTES = HORIZON_PPC_MIN + 1
const HORIZON_INT_MIN = 180
const HORIZON_INT_S = 60.0 * HORIZON_INT_MIN

const INTERVENTION_TARGET = "CHOLt.Const1"
const INTERVENTION_DOSE = 0.55

# Paired with M16's mechanistic post_traj / post_int seeds for zero seed-variance noise
const SEED_POST_TRAJ_BASE = 16_620_000_000
const SEED_POST_INT_BASE = 16_640_000_000
const SEED_MISSPEC_PPC_BASE = 17_650_000_000

const PRIMARY_ARM_ENV = get(ENV, "PRIMARY_ARM", "auto")
const MISSPEC_ARM_ENV = get(ENV, "MISSPEC_ARM", "misspec_narrow")

const CellOutcome = NamedTuple{(:seed, :q, :failure), Tuple{Int, Float64, Symbol}}
to_outcomes(cs::AbstractVector) = CellOutcome[(; seed = c.seed, q = c.q, failure = c.failure) for c in cs]
say(s...) = (println(Dates.format(now(), "HH:MM:SS"), "  ", s...); flush(stdout))

function env_meta()
    commit = try readchomp(`git -C $REPO rev-parse HEAD`) catch; "unknown" end
    return (; commit, job = get(ENV, "SLURM_JOB_ID", "local"),
            host = gethostname(), threads = Threads.nthreads(),
            julia = string(VERSION), smoke = SMOKE,
            timestamp = string(Dates.now()))
end

function draw_block_range(n_draws::Int)
    1 <= BLOCK_IDX <= N_BLOCKS || error("BLOCK_IDX=$BLOCK_IDX out of 1:$N_BLOCKS")
    per = cld(n_draws, N_BLOCKS)
    lo = (BLOCK_IDX - 1) * per + 1
    hi = min(n_draws, BLOCK_IDX * per)
    lo <= hi || error("Empty block range")
    return lo:hi
end

function build_traj_species(m)
    panel_syms = Symbol.(SYN3A_M15_PANEL)
    morph_syms = [:CellSA, :CellV]
    genes_syms = syn3a_genes(m)
    mrna_syms = Symbol.("M_RNA_", genes_syms, "_c")
    species = vcat(panel_syms, morph_syms, mrna_syms)
    @assert length(species) == 474
    name_to_idx = Dict(s => i for (i, s) in enumerate(m.names))
    rows = Int[name_to_idx[String(s)] for s in species]
    return (; panel_syms, morph_syms, genes_syms, mrna_syms, species, rows)
end

function pick_arm_name(arms::Dict, requested::String)
    if requested != "auto"
        haskey(arms, requested) || error("Requested arm '$requested' not found in $(keys(arms))")
        return requested
    end
    # Prefer kernel_global if max|shift_sd| <= 0.35 (pure amortized), else kernel_refined
    if haskey(arms, "kernel_global") && maximum(abs, arms["kernel_global"].shift_sd) <= 0.35
        return "kernel_global"
    elseif haskey(arms, "kernel_refined")
        return "kernel_refined"
    end
    return "kernel_global"
end

function load_arm_draws(out, arm_name::String, n_draws::Int)
    inf = deserialize(joinpath(out, "inference_arms.jls"))
    nm = pick_arm_name(inf.arms, arm_name)
    a = inf.arms[nm]
    N_all = size(a.draws, 1)
    idx = if n_draws == 200 && N_all == 1200
        collect(1:6:1200)
    else
        round.(Int, range(1, N_all; length = n_draws))
    end
    @assert length(idx) == n_draws && allunique(idx)
    pnames = Symbol.(SYN3A_M15_BLOCK)
    values = exp.(a.draws[idx, 1:6])
    sigma_b = exp.(a.draws[idx, 7])
    return (; arm_name = nm, param_names = pnames, values, sigma_b, draw_indices = idx,
            n_total_draws = n_draws)
end

function summarize_traj_runs(m, runs::AbstractVector, seeds::AbstractVector{Int},
                             traj_rows::Vector{Int}; minutes::Int)
    S = length(traj_rows)
    nc = length(runs)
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
            mv = acc / nok
            mu[s, t] = mv
            if nok >= 2
                ssq = 0.0
                for c in ok_idx
                    d = Float64(runs[c].record[row, t]) - mv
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

function run_traj_eval(stage_name::Symbol, arm_req::String, n_draws::Int,
                       horizon_min::Int, seed_base::Int, out)
    m = syn3a_model()
    spec = build_traj_species(m)
    syn3a_engine(m)
    ens = load_arm_draws(out, arm_req, n_draws)
    drange = draw_block_range(ens.n_total_draws)
    M = length(drange)
    minutes = horizon_min + 1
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
        if old.stage === stage_name && old.arm_name == ens.arm_name &&
           old.draw_range == collect(drange) && old.seeds == seeds_mat
            say("$out_jls already complete; skipping")
            return
        end
    end

    say("Stage $stage_name [$(ens.arm_name)] block $BLOCK_IDX/$N_BLOCKS: draws $drange × $N_CELLS cells @ $horizon_min min")
    S = length(spec.rows)
    traj_mean = Array{Float64, 3}(undef, M, S, minutes)
    traj_sd = Array{Float64, 3}(undef, M, S, minutes)
    traj_n_ok = Matrix{Int}(undef, M, minutes)
    cell_outcomes = Vector{Vector{CellOutcome}}(undef, M)
    blk = InferCell.syn3a_block(String.(ens.param_names); m)

    batch_sz = min(M, 4)
    t0 = time()
    t_elapsed = @elapsed for b0 in 1:batch_sz:M
        b1 = min(b0 + batch_sz - 1, M)
        tasks = [(li, ci) for li in b0:b1 for ci in 1:N_CELLS]
        runs = Vector{InferCell.Syn3ARun}(undef, length(tasks))
        Threads.@threads :dynamic for tid in eachindex(tasks)
            li, ci = tasks[tid]
            d_idx = drange[li]
            θ = ones(length(syn3a_param_names(m)))
            @inbounds for j in eachindex(blk)
                θ[blk[j]] = ens.values[d_idx, j]
            end
            sc = syn3a_cell(seeds_mat[ci, li])
            runs[tid] = simulate(m, θ; procid = sc.procid, seed = sc.seed, minutes = minutes)
        end
        for (bi, li) in enumerate(b0:b1)
            offs = (bi - 1) * N_CELLS
            res_d = summarize_traj_runs(m, view(runs, (offs + 1):(offs + N_CELLS)),
                                        view(seeds_mat, :, li), spec.rows; minutes = minutes)
            traj_mean[li, :, :] .= res_d.mu
            traj_sd[li, :, :] .= res_d.sd
            traj_n_ok[li, :] .= res_d.n_ok
            cell_outcomes[li] = res_d.outcomes
        end
        runs = nothing
        GC.gc()
        say(@sprintf("%s block %d/%d: draws %d-%d / %d complete (%.1f min elapsed)",
                     string(stage_name), BLOCK_IDX, N_BLOCKS, b0, b1, M, (time() - t0) / 60))
    end

    n_ode_fail = sum(oc -> count(c -> c.failure === :ode_failure || c.failure === :engine_error, oc), cell_outcomes)
    say(@sprintf("Finished %s block %d/%d (%d cells) in %.1f s (ODE failures: %d)",
                 string(stage_name), BLOCK_IDX, N_BLOCKS, M * N_CELLS, t_elapsed, n_ode_fail))

    serialize(out_jls, (;
        meta = env_meta(), stage = stage_name, arm_name = ens.arm_name,
        block_idx = BLOCK_IDX, n_blocks = N_BLOCKS,
        draw_range = collect(drange), n_total_draws = ens.n_total_draws,
        draw_indices = ens.draw_indices[drange], n_cells = N_CELLS,
        horizon_min = horizon_min, minutes = minutes,
        species = spec.species, param_names = ens.param_names,
        values = ens.values[drange, :], sigma_b = ens.sigma_b[drange],
        seeds = seeds_mat, traj_mean, traj_sd, traj_n_ok, cell_outcomes,
        elapsed_s = t_elapsed,
    ))
    say("Saved $out_jls")
end

function run_int_eval(out)
    m = syn3a_model()
    ens = load_arm_draws(out, PRIMARY_ARM_ENV, N_POST)
    drange = draw_block_range(ens.n_total_draws)
    M = length(drange)
    tag = N_BLOCKS == 1 ? "surr_int" : "surr_int_b$(BLOCK_IDX)"
    out_jls = joinpath(out, "$(tag).jls")

    seeds_mat = Matrix{Int}(undef, N_CELLS, M)
    for (li, d_idx) in enumerate(drange)
        s0 = SEED_POST_INT_BASE + (d_idx - 1) * 1000
        for c in 1:N_CELLS
            seeds_mat[c, li] = s0 + c
        end
    end
    @assert allunique(seeds_mat)

    if isfile(out_jls)
        old = deserialize(out_jls)
        if old.stage === :surr_int && old.arm_name == ens.arm_name &&
           old.draw_range == collect(drange) && old.seeds == seeds_mat
            say("$out_jls already complete; skipping")
            return
        end
    end

    kd = Knockdown(Symbol(INTERVENTION_TARGET), INTERVENTION_DOSE)
    all_thetas = Vector{Vector{Pair{Symbol, Float64}}}(undef, 2 * M)
    all_seeds = Array{Int, 3}(undef, N_CELLS, 1, 2 * M)
    for (li, d_idx) in enumerate(drange)
        base_th = Pair{Symbol, Float64}[ens.param_names[j] => ens.values[d_idx, j] for j in eachindex(ens.param_names)]
        all_thetas[li] = base_th
        all_thetas[M + li] = intervene(kd, m, base_th)
        all_seeds[:, 1, li] .= seeds_mat[:, li]
        all_seeds[:, 1, M + li] .= seeds_mat[:, li]
    end

    say("Stage surr_int [$(ens.arm_name)] block $BLOCK_IDX/$N_BLOCKS: draws $drange × $N_CELLS paired cells @ $HORIZON_INT_MIN min")
    f = InferCell._forward_setup(m, :native; horizon = HORIZON_INT_S, every = 60.0, trajectory = Symbol[])
    syn3a_engine(m)
    t_elapsed = @elapsed res = InferCell._restoring_global_rng() do
        InferCell._run_matrix(f, reshape(all_thetas, 2 * M, 1), all_seeds, :doubling_time; threads = true)
    end
    base_cells = Vector{CellOutcome}[to_outcomes(res[li, 1]) for li in 1:M]
    int_cells = Vector{CellOutcome}[to_outcomes(res[M + li, 1]) for li in 1:M]
    say(@sprintf("Finished surr_int block %d/%d (%d runs) in %.1f s",
                 BLOCK_IDX, N_BLOCKS, 2 * M * N_CELLS, t_elapsed))

    serialize(out_jls, (;
        meta = env_meta(), stage = :surr_int, arm_name = ens.arm_name,
        block_idx = BLOCK_IDX, n_blocks = N_BLOCKS,
        draw_range = collect(drange), n_total_draws = ens.n_total_draws,
        draw_indices = ens.draw_indices[drange], n_cells = N_CELLS,
        horizon_min = HORIZON_INT_MIN, target = INTERVENTION_TARGET, dose = INTERVENTION_DOSE,
        param_names = ens.param_names, values = ens.values[drange, :], sigma_b = ens.sigma_b[drange],
        seeds = seeds_mat, base_cells, int_cells, elapsed_s = t_elapsed,
    ))
    say("Saved $out_jls")
end

function main()
    length(ARGS) >= 2 || error("Usage: forward_eval.jl <surr_traj|surr_int|misspec_ppc> <outdir>")
    stage, out = ARGS[1], abspath(ARGS[2])
    mkpath(out)
    if stage == "surr_traj"
        run_traj_eval(:surr_traj, PRIMARY_ARM_ENV, N_POST, HORIZON_TRAJ_MIN, SEED_POST_TRAJ_BASE, out)
    elseif stage == "surr_int"
        run_int_eval(out)
    elseif stage == "misspec_ppc"
        run_traj_eval(:misspec_ppc, MISSPEC_ARM_ENV, N_MISSPEC, HORIZON_PPC_MIN, SEED_MISSPEC_PPC_BASE, out)
    else
        error("Unknown stage: $stage")
    end
end

main()

#!/usr/bin/env julia
# M16 M4 (KIM-192): Confirmatory scoring for F4C (53–105 min trajectories) and F4D
# (180 min doubling time + CHOLt.Const1@0.55 intervention) per freeze.md §5.
#
# Usage:
#   julia --project dev/scripts/m16_forward_prediction/score.jl <outdir>

using InferCell
using InferCell: crps_fair, crps_skill, interval_coverage,
                 doubling_variance_decomposition, variance_reduction_factor,
                 SYN3A_M15_BLOCK, SYN3A_M15_PANEL
using Dates
using Printf
using Random
using Serialization
using Statistics

const ARCHIVE_DIR = "/fred/oz022/tkimpson/infercell-m15-archive-2026-12-20"
const DATASET_PATH = joinpath(ARCHIVE_DIR, "dataset.jls")

# Frozen bulk observation noise RNG seeds (53–105 min, freeze.md §4)
const RNG_BULK_PRIOR  = 16_670_001
const RNG_BULK_POST   = 16_670_002
const RNG_BULK_ORACLE = 16_670_003
const RNG_BOOT_F4D    = 16_680_001

const CellOutcome = NamedTuple{(:seed, :q, :failure), Tuple{Int, Float64, Symbol}}
say(s...) = (println(Dates.format(now(), "HH:MM:SS"), "  ", s...); flush(stdout))

function load_traj_blocks(out, stage_name::String)
    single = joinpath(out, "$(stage_name).jls")
    if isfile(single)
        return deserialize(single)
    end
    parts = sort(filter(f -> startswith(basename(f), "$(stage_name)_b") && endswith(f, ".jls"),
                        readdir(out; join = true)))
    isempty(parts) && error("Missing $(stage_name).jls (or $(stage_name)_b*.jls) in $out")
    objs = deserialize.(parts)
    sort!(objs; by = o -> first(o.draw_range))
    all_ranges = reduce(vcat, [o.draw_range for o in objs])
    allunique(all_ranges) || error("Duplicate draw indices in $stage_name blocks")
    expected_total = objs[1].n_total_draws
    length(all_ranges) == expected_total || error(
        "$stage_name has $(length(all_ranges)) draws across blocks, expected $expected_total")
    all(o -> o.species == objs[1].species && o.param_names == objs[1].param_names &&
             o.n_cells == objs[1].n_cells && o.horizon_min == objs[1].horizon_min, objs) ||
        error("Incompatible block metadata in $stage_name")
    return (;
        meta = objs[1].meta,
        stage = objs[1].stage,
        draw_range = all_ranges,
        n_total_draws = expected_total,
        draw_indices = reduce(vcat, [o.draw_indices for o in objs]),
        n_cells = objs[1].n_cells,
        horizon_min = objs[1].horizon_min,
        minutes = objs[1].minutes,
        species = objs[1].species,
        param_names = objs[1].param_names,
        values = reduce(vcat, [o.values for o in objs]),
        sigma_b = reduce(vcat, [o.sigma_b for o in objs]),
        chain = reduce(vcat, [o.chain for o in objs]),
        iteration = reduce(vcat, [o.iteration for o in objs]),
        seeds = reduce(hcat, [o.seeds for o in objs]),
        traj_mean = cat((o.traj_mean for o in objs)...; dims = 1),
        traj_sd = cat((o.traj_sd for o in objs)...; dims = 1),
        traj_n_ok = reduce(vcat, [o.traj_n_ok for o in objs]),
        cell_outcomes = reduce(vcat, [o.cell_outcomes for o in objs]),
        elapsed_s = sum(o -> o.elapsed_s, objs),
    )
end

function load_int_blocks(out, stage_name::String)
    single = joinpath(out, "$(stage_name).jls")
    if isfile(single)
        return deserialize(single)
    end
    parts = sort(filter(f -> startswith(basename(f), "$(stage_name)_b") && endswith(f, ".jls"),
                        readdir(out; join = true)))
    isempty(parts) && error("Missing $(stage_name).jls (or $(stage_name)_b*.jls) in $out")
    objs = deserialize.(parts)
    sort!(objs; by = o -> first(o.draw_range))
    all_ranges = reduce(vcat, [o.draw_range for o in objs])
    allunique(all_ranges) || error("Duplicate draw indices in $stage_name blocks")
    expected_total = objs[1].n_total_draws
    length(all_ranges) == expected_total || error(
        "$stage_name has $(length(all_ranges)) draws across blocks, expected $expected_total")
    all(o -> o.target == objs[1].target && o.dose == objs[1].dose &&
             o.param_names == objs[1].param_names && o.n_cells == objs[1].n_cells &&
             o.horizon_min == objs[1].horizon_min, objs) ||
        error("Incompatible block metadata in $stage_name")
    return (;
        meta = objs[1].meta,
        stage = objs[1].stage,
        draw_range = all_ranges,
        n_total_draws = expected_total,
        draw_indices = reduce(vcat, [o.draw_indices for o in objs]),
        n_cells = objs[1].n_cells,
        horizon_min = objs[1].horizon_min,
        target = objs[1].target,
        dose = objs[1].dose,
        param_names = objs[1].param_names,
        values = reduce(vcat, [o.values for o in objs]),
        sigma_b = reduce(vcat, [o.sigma_b for o in objs]),
        chain = reduce(vcat, [o.chain for o in objs]),
        iteration = reduce(vcat, [o.iteration for o in objs]),
        seeds = reduce(hcat, [o.seeds for o in objs]),
        base_cells = reduce(vcat, [o.base_cells for o in objs]),
        int_cells = reduce(vcat, [o.int_cells for o in objs]),
        elapsed_s = sum(o -> o.elapsed_s, objs),
    )
end

# ---------------------------------------------------------------------------------------
# F4C helpers

function apply_bulk_noise(traj_mean::Array{Float64, 3}, sigma_b::AbstractVector{Float64},
                          P::Int, t_cols::UnitRange{Int}, rng_seed::Int)
    D = size(traj_mean, 1)
    T = length(t_cols)
    rng = Xoshiro(rng_seed)
    Y = Array{Float64, 3}(undef, D, P, T)
    for d in 1:D
        Z = randn(rng, P, T)
        σ = sigma_b[d]
        @inbounds for ti in 1:T, q in 1:P
            mval = traj_mean[d, q, t_cols[ti]]
            Y[d, q, ti] = isfinite(mval) ? max(mval, 1.0) * exp(σ * Z[q, ti]) : NaN
        end
    end
    return Y
end

function score_f4c(out, ds_data, ot, prt, pot)
    species = ot.species
    S = length(species)
    P = length(ot.panel_syms)
    @assert S == 474 && P == 17
    @assert prt.species == species && pot.species == species

    # Time indices: columns 2:106 correspond to minutes 1..105; held-out is minutes 53..105 (cols 54:106)
    scored_cols = 54:106
    all_cols    = 2:106
    T_scored    = length(scored_cols)

    # Noisy bulk observations for 53..105 min (and 1..52 min uses ds.bulk for dataset)
    Y_prior_53_105  = apply_bulk_noise(prt.traj_mean, prt.sigma_b, P, scored_cols, RNG_BULK_PRIOR)
    Y_post_53_105   = apply_bulk_noise(pot.traj_mean, pot.sigma_b, P, scored_cols, RNG_BULK_POST)
    Y_oracle_53_105 = apply_bulk_noise(ot.batch_traj_mean, fill(ot.sigma_b_true, ot.b_oracle),
                                       P, scored_cols, RNG_BULK_ORACLE)
    Y_ds_53_105     = view(ot.ds_bulk_full, :, 53:105)

    # Population mean μ(θ_true) across B_ORACLE 50-cell batches
    mu_pop_all = Array{Float64, 2}(undef, S, 105)
    se_pop_all = Array{Float64, 2}(undef, S, 105)
    for ti in 1:105, s in 1:S
        col = ti + 1
        vals = Float64[v for v in view(ot.batch_traj_mean, :, s, col) if isfinite(v)]
        mu_pop_all[s, ti] = isempty(vals) ? NaN : mean(vals)
        se_pop_all[s, ti] = length(vals) >= 2 ? std(vals) / sqrt(length(vals)) : NaN
    end

    # Trajectory TSV for 19 macro species (17 pools + CellSA + CellV) across 1..105 min
    # For 1..52 min, noisy bulk draws use separate RNG just for plotting bands (scored=false);
    # scored=true rows (53..105) use exact frozen RNG_BULK_* arrays above!
    Y_prior_1_52 = apply_bulk_noise(prt.traj_mean, prt.sigma_b, P, 2:53, RNG_BULK_PRIOR + 10)
    Y_post_1_52  = apply_bulk_noise(pot.traj_mean, pot.sigma_b, P, 2:53, RNG_BULK_POST + 10)

    traj_tsv = joinpath(out, "f4c_trajectories.tsv")
    open(traj_tsv, "w") do io
        println(io, join([
            "species", "family", "stream", "minute", "scored",
            "y_ds", "mu_pop", "se_pop",
            "prior_q05", "prior_q25", "prior_q50", "prior_q75", "prior_q95",
            "post_q025", "post_q05", "post_q25", "post_q50", "post_q75", "post_q95", "post_q975",
            "crps_prior_ds", "crps_post_ds", "crps_oracle_ds", "skill_ds",
            "crps_prior_pop", "crps_post_pop", "skill_pop",
            "prior_hit50_ds", "prior_hit90_ds", "prior_hit95_ds",
            "post_hit50_ds", "post_hit90_ds", "post_hit95_ds", "post_pit_ds", "post_z_ds",
            "post_hit50_pop", "post_hit90_pop", "post_hit95_pop", "post_pit_pop", "post_z_pop",
        ], '\t'))

        for s in 1:19
            sp_name = String(species[s])
            fam = s <= P ? "pool" : "morphology"
            # Stream 1: latent 50-cell mean
            for min_t in 1:105
                col = min_t + 1
                is_sc = min_t >= 53
                xp = filter(isfinite, view(prt.traj_mean, :, s, col))
                xq = filter(isfinite, view(pot.traj_mean, :, s, col))
                xo = filter(isfinite, view(ot.batch_traj_mean, :, s, col))
                yds = ot.ds_traj_mean[s, col]
                mpop = mu_pop_all[s, min_t]
                spop = se_pop_all[s, min_t]

                pr_q = quantile(xp, (0.05, 0.25, 0.50, 0.75, 0.95))
                po_q = quantile(xq, (0.025, 0.05, 0.25, 0.50, 0.75, 0.95, 0.975))

                c_pr_ds  = crps_fair(xp, yds)
                c_po_ds  = crps_fair(xq, yds)
                c_or_ds  = crps_fair(xo, yds)
                sk_ds    = crps_skill(c_po_ds, c_pr_ds, c_or_ds)
                c_pr_pop = crps_fair(xp, mpop)
                c_po_pop = crps_fair(xq, mpop)
                sk_pop   = crps_skill(c_po_pop, c_pr_pop, 0.0)

                cov_pr_ds  = interval_coverage(xp, yds)
                cov_po_ds  = interval_coverage(xq, yds)
                cov_po_pop = interval_coverage(xq, mpop)

                println(io, join([
                    sp_name, fam, "latent", string(min_t), string(is_sc),
                    @sprintf("%.6e", yds), @sprintf("%.6e", mpop), @sprintf("%.6e", spop),
                    @sprintf("%.6e", pr_q[1]), @sprintf("%.6e", pr_q[2]), @sprintf("%.6e", pr_q[3]),
                    @sprintf("%.6e", pr_q[4]), @sprintf("%.6e", pr_q[5]),
                    @sprintf("%.6e", po_q[1]), @sprintf("%.6e", po_q[2]), @sprintf("%.6e", po_q[3]),
                    @sprintf("%.6e", po_q[4]), @sprintf("%.6e", po_q[5]), @sprintf("%.6e", po_q[6]), @sprintf("%.6e", po_q[7]),
                    @sprintf("%.6e", c_pr_ds), @sprintf("%.6e", c_po_ds), @sprintf("%.6e", c_or_ds), @sprintf("%.5f", sk_ds),
                    @sprintf("%.6e", c_pr_pop), @sprintf("%.6e", c_po_pop), @sprintf("%.5f", sk_pop),
                    string(cov_pr_ds.hits[1]), string(cov_pr_ds.hits[2]), string(cov_pr_ds.hits[3]),
                    string(cov_po_ds.hits[1]), string(cov_po_ds.hits[2]), string(cov_po_ds.hits[3]),
                    @sprintf("%.5f", cov_po_ds.pit), @sprintf("%.4f", cov_po_ds.z),
                    string(cov_po_pop.hits[1]), string(cov_po_pop.hits[2]), string(cov_po_pop.hits[3]),
                    @sprintf("%.5f", cov_po_pop.pit), @sprintf("%.4f", cov_po_pop.z),
                ], '\t'))
            end

            # Stream 2: noisy bulk (for the 17 pools)
            if s <= P
                for min_t in 1:105
                    is_sc = min_t >= 53
                    xp = is_sc ? filter(isfinite, view(Y_prior_53_105, :, s, min_t - 52)) :
                                 filter(isfinite, view(Y_prior_1_52, :, s, min_t))
                    xq = is_sc ? filter(isfinite, view(Y_post_53_105, :, s, min_t - 52)) :
                                 filter(isfinite, view(Y_post_1_52, :, s, min_t))
                    xo = is_sc ? filter(isfinite, view(Y_oracle_53_105, :, s, min_t - 52)) : Float64[]
                    yds = ot.ds_bulk_full[s, min_t]
                    mpop = mu_pop_all[s, min_t]
                    spop = se_pop_all[s, min_t]

                    pr_q = quantile(xp, (0.05, 0.25, 0.50, 0.75, 0.95))
                    po_q = quantile(xq, (0.025, 0.05, 0.25, 0.50, 0.75, 0.95, 0.975))

                    c_pr_ds = crps_fair(xp, yds)
                    c_po_ds = crps_fair(xq, yds)
                    c_or_ds = is_sc ? crps_fair(xo, yds) : NaN
                    sk_ds   = is_sc ? crps_skill(c_po_ds, c_pr_ds, c_or_ds) : NaN

                    cov_pr_ds = interval_coverage(xp, yds)
                    cov_po_ds = interval_coverage(xq, yds)

                    println(io, join([
                        sp_name, fam, "noisy_bulk", string(min_t), string(is_sc),
                        @sprintf("%.6e", yds), @sprintf("%.6e", mpop), @sprintf("%.6e", spop),
                        @sprintf("%.6e", pr_q[1]), @sprintf("%.6e", pr_q[2]), @sprintf("%.6e", pr_q[3]),
                        @sprintf("%.6e", pr_q[4]), @sprintf("%.6e", pr_q[5]),
                        @sprintf("%.6e", po_q[1]), @sprintf("%.6e", po_q[2]), @sprintf("%.6e", po_q[3]),
                        @sprintf("%.6e", po_q[4]), @sprintf("%.6e", po_q[5]), @sprintf("%.6e", po_q[6]), @sprintf("%.6e", po_q[7]),
                        @sprintf("%.6e", c_pr_ds), @sprintf("%.6e", c_po_ds), @sprintf("%.6e", c_or_ds), @sprintf("%.5f", sk_ds),
                        "NaN", "NaN", "NaN",
                        string(cov_pr_ds.hits[1]), string(cov_pr_ds.hits[2]), string(cov_pr_ds.hits[3]),
                        string(cov_po_ds.hits[1]), string(cov_po_ds.hits[2]), string(cov_po_ds.hits[3]),
                        @sprintf("%.5f", cov_po_ds.pit), @sprintf("%.4f", cov_po_ds.z),
                        "false", "false", "false", "NaN", "NaN",
                    ], '\t'))
                end
            end
        end
    end

    # Helper to compute per-species aggregated metrics over 53..105 min
    function species_agg(xp_mat, xq_mat, xo_mat, yds_vec, mpop_vec; log_scale::Bool = false)
        T = length(yds_vec)
        sum_pr_ds = 0.0; sum_po_ds = 0.0; sum_or_ds = 0.0
        sum_pr_pop = 0.0; sum_po_pop = 0.0
        pr_hits = zeros(Int, 3); po_hits_ds = zeros(Int, 3); po_hits_pop = zeros(Int, 3)
        pr_hits_pop = zeros(Int, 3)
        po_pits_ds = Float64[]; po_pits_pop = Float64[]
        w_ratios = Float64[]

        tr_fn(v) = log_scale ? log(max(v, 1.0)) : v

        for ti in 1:T
            xp = tr_fn.(filter(isfinite, view(xp_mat, :, ti)))
            xq = tr_fn.(filter(isfinite, view(xq_mat, :, ti)))
            xo = xo_mat === nothing ? Float64[] : tr_fn.(filter(isfinite, view(xo_mat, :, ti)))
            y = tr_fn(yds_vec[ti])

            sum_pr_ds += crps_fair(xp, y)
            sum_po_ds += crps_fair(xq, y)
            if xo_mat !== nothing
                sum_or_ds += crps_fair(xo, y)
            end

            cpr_ds = interval_coverage(xp, y)
            cpo_ds = interval_coverage(xq, y)
            for l in 1:3
                pr_hits[l] += cpr_ds.hits[l]
                po_hits_ds[l] += cpo_ds.hits[l]
            end
            push!(po_pits_ds, cpo_ds.pit)
            if isfinite(cpr_ds.widths[2]) && cpr_ds.widths[2] > 0 && isfinite(cpo_ds.widths[2])
                push!(w_ratios, cpo_ds.widths[2] / cpr_ds.widths[2])
            end

            if mpop_vec !== nothing
                mp = tr_fn(mpop_vec[ti])
                sum_pr_pop += crps_fair(xp, mp)
                sum_po_pop += crps_fair(xq, mp)
                cpr_pop = interval_coverage(xp, mp)
                cpo_pop = interval_coverage(xq, mp)
                for l in 1:3
                    pr_hits_pop[l] += cpr_pop.hits[l]
                    po_hits_pop[l] += cpo_pop.hits[l]
                end
                push!(po_pits_pop, cpo_pop.pit)
            end
        end

        skill_ds  = xo_mat !== nothing ? crps_skill(sum_po_ds, sum_pr_ds, sum_or_ds) : NaN
        skill_pop = mpop_vec !== nothing ? crps_skill(sum_po_pop, sum_pr_pop, 0.0) : NaN
        return (; sum_pr_ds, sum_po_ds, sum_or_ds, skill_ds,
                  sum_pr_pop, sum_po_pop, skill_pop,
                  pr_hit50_ds = pr_hits[1] / T, pr_hit90_ds = pr_hits[2] / T, pr_hit95_ds = pr_hits[3] / T,
                  po_hit50_ds = po_hits_ds[1] / T, po_hit90_ds = po_hits_ds[2] / T, po_hit95_ds = po_hits_ds[3] / T,
                  po_pit_ds = mean(po_pits_ds),
                  pr_hit50_pop = pr_hits_pop[1] / T, pr_hit90_pop = pr_hits_pop[2] / T, pr_hit95_pop = pr_hits_pop[3] / T,
                  po_hit50_pop = po_hits_pop[1] / T, po_hit90_pop = po_hits_pop[2] / T, po_hit95_pop = po_hits_pop[3] / T,
                  po_pit_pop = isempty(po_pits_pop) ? NaN : mean(po_pits_pop),
                  width90_ratio = isempty(w_ratios) ? NaN : median(w_ratios))
    end

    # Summarize all 17 pools + 2 morphology species in f4c_pools_summary.tsv
    pool_rows = NamedTuple[]
    pools_tsv = joinpath(out, "f4c_pools_summary.tsv")
    open(pools_tsv, "w") do io
        cols = ["species", "family", "stream", "scale",
                "sum_crps_prior_ds", "sum_crps_post_ds", "sum_crps_oracle_ds", "skill_ds",
                "sum_crps_prior_pop", "sum_crps_post_pop", "skill_pop",
                "prior_hit50_ds", "prior_hit90_ds", "prior_hit95_ds",
                "post_hit50_ds", "post_hit90_ds", "post_hit95_ds", "post_pit_ds",
                "prior_hit50_pop", "prior_hit90_pop", "prior_hit95_pop",
                "post_hit50_pop", "post_hit90_pop", "post_hit95_pop", "post_pit_pop",
                "width90_ratio"]
        println(io, join(cols, '\t'))
        write_agg_row(sp, fam, strm, sc_name, ag) = println(io, join([
            sp, fam, strm, sc_name,
            @sprintf("%.6e", ag.sum_pr_ds), @sprintf("%.6e", ag.sum_po_ds), @sprintf("%.6e", ag.sum_or_ds), @sprintf("%.5f", ag.skill_ds),
            @sprintf("%.6e", ag.sum_pr_pop), @sprintf("%.6e", ag.sum_po_pop), @sprintf("%.5f", ag.skill_pop),
            @sprintf("%.4f", ag.pr_hit50_ds), @sprintf("%.4f", ag.pr_hit90_ds), @sprintf("%.4f", ag.pr_hit95_ds),
            @sprintf("%.4f", ag.po_hit50_ds), @sprintf("%.4f", ag.po_hit90_ds), @sprintf("%.4f", ag.po_hit95_ds), @sprintf("%.4f", ag.po_pit_ds),
            @sprintf("%.4f", ag.pr_hit50_pop), @sprintf("%.4f", ag.pr_hit90_pop), @sprintf("%.4f", ag.pr_hit95_pop),
            @sprintf("%.4f", ag.po_hit50_pop), @sprintf("%.4f", ag.po_hit90_pop), @sprintf("%.4f", ag.po_hit95_pop), @sprintf("%.4f", ag.po_pit_pop),
            @sprintf("%.4f", ag.width90_ratio),
        ], '\t'))

        for s in 1:19
            sp = String(species[s])
            fam = s <= P ? "pool" : "morphology"
            # Latent linear
            ag_lat = species_agg(view(prt.traj_mean, :, s, scored_cols),
                                 view(pot.traj_mean, :, s, scored_cols),
                                 view(ot.batch_traj_mean, :, s, scored_cols),
                                 view(ot.ds_traj_mean, s, scored_cols),
                                 view(mu_pop_all, s, 53:105); log_scale = false)
            write_agg_row(sp, fam, "latent", "linear", ag_lat)
            push!(pool_rows, (; sp, fam, stream = "latent", scale = "linear", ag_lat...))

            # Latent log-scale (pools)
            if s <= P
                ag_llog = species_agg(view(prt.traj_mean, :, s, scored_cols),
                                      view(pot.traj_mean, :, s, scored_cols),
                                      view(ot.batch_traj_mean, :, s, scored_cols),
                                      view(ot.ds_traj_mean, s, scored_cols),
                                      view(mu_pop_all, s, 53:105); log_scale = true)
                write_agg_row(sp, fam, "latent", "log", ag_llog)
                push!(pool_rows, (; sp, fam, stream = "latent", scale = "log", ag_llog...))

                # Noisy bulk linear
                ag_nlin = species_agg(view(Y_prior_53_105, :, s, :),
                                      view(Y_post_53_105, :, s, :),
                                      view(Y_oracle_53_105, :, s, :),
                                      view(Y_ds_53_105, s, :),
                                      nothing; log_scale = false)
                write_agg_row(sp, fam, "noisy_bulk", "linear", ag_nlin)
                push!(pool_rows, (; sp, fam, stream = "noisy_bulk", scale = "linear", ag_nlin...))

                # Noisy bulk log-scale
                ag_nlog = species_agg(view(Y_prior_53_105, :, s, :),
                                      view(Y_post_53_105, :, s, :),
                                      view(Y_oracle_53_105, :, s, :),
                                      view(Y_ds_53_105, s, :),
                                      nothing; log_scale = true)
                write_agg_row(sp, fam, "noisy_bulk", "log", ag_nlog)
                push!(pool_rows, (; sp, fam, stream = "noisy_bulk", scale = "log", ag_nlog...))
            end
        end
    end

    # Summarize all 455 mRNAs in f4c_mrna_summary.tsv
    mrna_rows = NamedTuple[]
    mrna_tsv = joinpath(out, "f4c_mrna_summary.tsv")
    open(mrna_tsv, "w") do io
        println(io, join([
            "gene", "species", "sum_crps_prior_ds", "sum_crps_post_ds", "sum_crps_oracle_ds", "skill_ds",
            "sum_crps_prior_pop", "sum_crps_post_pop", "skill_pop",
            "prior_hit50_ds", "prior_hit90_ds", "prior_hit95_ds",
            "post_hit50_ds", "post_hit90_ds", "post_hit95_ds", "post_pit_ds",
            "prior_hit50_pop", "prior_hit90_pop", "prior_hit95_pop",
            "post_hit50_pop", "post_hit90_pop", "post_hit95_pop", "post_pit_pop",
            "width90_ratio",
        ], '\t'))
        for g in 1:length(ot.genes_syms)
            s = 19 + g
            gene = String(ot.genes_syms[g])
            sp = String(species[s])
            ag = species_agg(view(prt.traj_mean, :, s, scored_cols),
                             view(pot.traj_mean, :, s, scored_cols),
                             view(ot.batch_traj_mean, :, s, scored_cols),
                             view(ot.ds_traj_mean, s, scored_cols),
                             view(mu_pop_all, s, 53:105); log_scale = false)
            push!(mrna_rows, (; gene, sp, fam = "mrna", stream = "latent", scale = "linear", ag...))
            println(io, join([
                gene, sp,
                @sprintf("%.6e", ag.sum_pr_ds), @sprintf("%.6e", ag.sum_po_ds), @sprintf("%.6e", ag.sum_or_ds), @sprintf("%.5f", ag.skill_ds),
                @sprintf("%.6e", ag.sum_pr_pop), @sprintf("%.6e", ag.sum_po_pop), @sprintf("%.5f", ag.skill_pop),
                @sprintf("%.4f", ag.pr_hit50_ds), @sprintf("%.4f", ag.pr_hit90_ds), @sprintf("%.4f", ag.pr_hit95_ds),
                @sprintf("%.4f", ag.po_hit50_ds), @sprintf("%.4f", ag.po_hit90_ds), @sprintf("%.4f", ag.po_hit95_ds), @sprintf("%.4f", ag.po_pit_ds),
                @sprintf("%.4f", ag.pr_hit50_pop), @sprintf("%.4f", ag.pr_hit90_pop), @sprintf("%.4f", ag.pr_hit95_pop),
                @sprintf("%.4f", ag.po_hit50_pop), @sprintf("%.4f", ag.po_hit90_pop), @sprintf("%.4f", ag.po_hit95_pop), @sprintf("%.4f", ag.po_pit_pop),
                @sprintf("%.4f", ag.width90_ratio),
            ], '\t'))
        end
    end

    # Overall family-level summary (median & IQR across species)
    function summarize_family(name, rows, target_kind::Symbol)
        sk_vals = target_kind === :ds ?
            Float64[r.skill_ds for r in rows if isfinite(r.skill_ds)] :
            Float64[r.skill_pop for r in rows if isfinite(r.skill_pop)]
        q25, q50, q75 = isempty(sk_vals) ? (NaN, NaN, NaN) : quantile(sk_vals, (0.25, 0.50, 0.75))
        pr50 = mean(r -> target_kind === :ds ? r.pr_hit50_ds : r.pr_hit50_pop, rows)
        pr90 = mean(r -> target_kind === :ds ? r.pr_hit90_ds : r.pr_hit90_pop, rows)
        pr95 = mean(r -> target_kind === :ds ? r.pr_hit95_ds : r.pr_hit95_pop, rows)
        po50 = mean(r -> target_kind === :ds ? r.po_hit50_ds : r.po_hit50_pop, rows)
        po90 = mean(r -> target_kind === :ds ? r.po_hit90_ds : r.po_hit90_pop, rows)
        po95 = mean(r -> target_kind === :ds ? r.po_hit95_ds : r.po_hit95_pop, rows)
        pit  = mean(r -> target_kind === :ds ? r.po_pit_ds : r.po_pit_pop, rows)
        wrat = median(Float64[r.width90_ratio for r in rows if isfinite(r.width90_ratio)])
        return (; name, n_species = length(rows), n_finite_skill = length(sk_vals),
                  target = String(target_kind), skill_q25 = q25, skill_med = q50, skill_q75 = q75,
                  pr50, pr90, pr95, po50, po90, po95, pit, width90_ratio_med = wrat)
    end

    overall_rows = [
        summarize_family("pools_latent_linear",   filter(r -> r.fam == "pool" && r.stream == "latent" && r.scale == "linear", pool_rows), :ds),
        summarize_family("pools_latent_linear",   filter(r -> r.fam == "pool" && r.stream == "latent" && r.scale == "linear", pool_rows), :pop),
        summarize_family("pools_latent_log",      filter(r -> r.fam == "pool" && r.stream == "latent" && r.scale == "log", pool_rows), :ds),
        summarize_family("pools_latent_log",      filter(r -> r.fam == "pool" && r.stream == "latent" && r.scale == "log", pool_rows), :pop),
        summarize_family("pools_noisy_linear",    filter(r -> r.fam == "pool" && r.stream == "noisy_bulk" && r.scale == "linear", pool_rows), :ds),
        summarize_family("pools_noisy_log",       filter(r -> r.fam == "pool" && r.stream == "noisy_bulk" && r.scale == "log", pool_rows), :ds),
        summarize_family("CellSA_latent",         filter(r -> r.sp == "CellSA", pool_rows), :ds),
        summarize_family("CellSA_latent",         filter(r -> r.sp == "CellSA", pool_rows), :pop),
        summarize_family("CellV_latent",          filter(r -> r.sp == "CellV", pool_rows), :ds),
        summarize_family("CellV_latent",          filter(r -> r.sp == "CellV", pool_rows), :pop),
        summarize_family("mrnas_latent_linear",   mrna_rows, :ds),
        summarize_family("mrnas_latent_linear",   mrna_rows, :pop),
    ]

    overall_tsv = joinpath(out, "f4c_overall.tsv")
    open(overall_tsv, "w") do io
        println(io, join([
            "family", "target", "n_species", "n_finite_skill",
            "skill_q25", "skill_median", "skill_q75",
            "prior_cov50", "prior_cov90", "prior_cov95",
            "post_cov50", "post_cov90", "post_cov95", "post_mean_pit", "width90_ratio_med",
        ], '\t'))
        for r in overall_rows
            println(io, join([
                r.name, r.target, string(r.n_species), string(r.n_finite_skill),
                @sprintf("%.5f", r.skill_q25), @sprintf("%.5f", r.skill_med), @sprintf("%.5f", r.skill_q75),
                @sprintf("%.4f", r.pr50), @sprintf("%.4f", r.pr90), @sprintf("%.4f", r.pr95),
                @sprintf("%.4f", r.po50), @sprintf("%.4f", r.po90), @sprintf("%.4f", r.po95),
                @sprintf("%.4f", r.pit), @sprintf("%.4f", r.width90_ratio_med),
            ], '\t'))
        end
    end

    say("Saved F4C TSVs: $traj_tsv, $pools_tsv, $mrna_tsv, $overall_tsv")
    return (; overall_rows, pool_rows, mrna_rows)
end

# ---------------------------------------------------------------------------------------
# F4D helpers (180 min doubling time + CHOLt.Const1@0.55)

function arm_stats(cells::AbstractVector{CellOutcome}; base_cells::Union{Nothing, AbstractVector{CellOutcome}} = nothing)
    n = length(cells)
    doubled_min = [c.q / 60.0 for c in cells if c.failure === :none]
    n_doubled = length(doubled_min)
    n_collapsed = count(c -> c.failure === :collapsed, cells)
    n_not_doubled = count(c -> c.failure === :not_doubled, cells)
    n_ode_fail = count(c -> c.failure === :ode_failure || c.failure === :engine_error, cells)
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
            collapse_rate, ode_fail_rate, cens105, cens120, cens180,
            mean_min, sd_min, med_min,
            n_paired, n_failed_intervened, paired_mean_dt, paired_med_dt)
end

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
                                horizon_min::Float64; B::Int = 200, seed::Int = RNG_BOOT_F4D)
    D = length(base_draws)
    rng = Xoshiro(seed)
    ranked = trues(D)
    w_base = fill(NaN, D); w_int = fill(NaN, D); w_dt = fill(NaN, D)
    v_base = fill(NaN, D); v_int = fill(NaN, D); v_dt = fill(NaN, D)

    for d in 1:D
        bc = base_draws[d]; ic = int_draws[d]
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

        bb = Vector{Float64}(undef, B); bi = Vector{Float64}(undef, B); bd = Vector{Float64}(undef, B)
        for b in 1:B
            idx = rand(rng, 1:n, n)
            tb = capped_median_from_outcomes(bo[idx], horizon_min)
            ti = capped_median_from_outcomes(io[idx], horizon_min)
            bb[b] = tb; bi[b] = ti; bd[b] = ti - tb
        end
        v_base[d] = var(bb); v_int[d] = var(bi); v_dt[d] = var(bd)
    end

    rk = findall(ranked)
    function summarize_s2(w, v)
        length(rk) >= 2 || return (; n_ranked = length(rk), total_var = NaN, mean_vd = NaN, s2_raw = NaN, s2 = NaN)
        tv = var(w[rk]); mv = mean(v[rk]); raw = tv - mv
        return (; n_ranked = length(rk), total_var = tv, mean_vd = mv, s2_raw = raw, s2 = max(0.0, raw))
    end
    return (; ranked = rk, w_base, w_int, w_dt, v_base, v_int, v_dt,
            base = summarize_s2(w_base, v_base),
            int  = summarize_s2(w_int, v_int),
            dt   = summarize_s2(w_dt, v_dt))
end

function extract_f4d_ensemble(name::String, base_draws::Vector{Vector{CellOutcome}},
                              int_draws::Vector{Vector{CellOutcome}}, horizon_min::Float64;
                              boot_seed::Int = RNG_BOOT_F4D)
    flat_base = reduce(vcat, base_draws)
    flat_int  = reduce(vcat, int_draws)
    st_b = arm_stats(flat_base)
    st_i = arm_stats(flat_int; base_cells = flat_base)

    base_min = [Float64[c.q / 60.0 for c in cs if c.failure === :none] for cs in base_draws]
    int_min  = [Float64[c.q / 60.0 for c in cs if c.failure === :none] for cs in int_draws]
    dt_min   = [Float64[(ic[j].q - bc[j].q) / 60.0 for j in eachindex(bc)
                        if bc[j].failure === :none && ic[j].failure === :none]
                for (bc, ic) in zip(base_draws, int_draws)]

    dec_b = doubling_variance_decomposition(base_min)
    dec_i = doubling_variance_decomposition(int_min)
    dec_d = doubling_variance_decomposition(dt_min)
    boot  = kim180_bootstrap_stats(base_draws, int_draws, horizon_min; seed = boot_seed)

    mu_b = Float64[isempty(x) ? NaN : mean(x) for x in base_min]
    mu_i = Float64[isempty(x) ? NaN : mean(x) for x in int_min]
    mu_d = Float64[isempty(x) ? NaN : mean(x) for x in dt_min]
    s2_b = Float64[length(x) >= 2 ? var(x) : NaN for x in base_min]
    s2_i = Float64[length(x) >= 2 ? var(x) : NaN for x in int_min]
    s2_d = Float64[length(x) >= 2 ? var(x) : NaN for x in dt_min]
    n_b  = Int[length(x) for x in base_min]
    n_i  = Int[length(x) for x in int_min]
    n_d  = Int[length(x) for x in dt_min]

    return (; name, st_b, st_i, dec_b, dec_i, dec_d, boot,
            mu_b, mu_i, mu_d, s2_b, s2_i, s2_d, n_b, n_i, n_d,
            unpaired_dt = st_i.mean_min - st_b.mean_min,
            paired_dt = st_i.paired_mean_dt)
end

function score_f4d(out, oi, pri, poi)
    horizon_min = Float64(oi.horizon_min)
    em_pr = extract_f4d_ensemble("prior",  pri.base_cells, pri.int_cells, horizon_min; boot_seed = RNG_BOOT_F4D)
    em_po = extract_f4d_ensemble("post",   poi.base_cells, poi.int_cells, horizon_min; boot_seed = RNG_BOOT_F4D + 1)
    em_or = extract_f4d_ensemble("oracle", oi.base_cells,  oi.int_cells,  horizon_min; boot_seed = RNG_BOOT_F4D + 2)

    # Save per-draw F4D TSV (for plotting distributions cleanly)
    draws_tsv = joinpath(out, "f4d_draws.tsv")
    open(draws_tsv, "w") do io
        println(io, join([
            "ensemble", "draw", "mu_base", "s2_base", "n_base", "tmed_base", "v_base",
            "mu_int", "s2_int", "n_int", "tmed_int", "v_int",
            "mu_dt", "s2_dt", "n_dt", "tmed_dt", "v_dt",
        ], '\t'))
        for em in (em_pr, em_po, em_or)
            for d in eachindex(em.mu_b)
                println(io, join([
                    em.name, string(d),
                    @sprintf("%.6f", em.mu_b[d]), @sprintf("%.6f", em.s2_b[d]), string(em.n_b[d]),
                    @sprintf("%.6f", em.boot.w_base[d]), @sprintf("%.6f", em.boot.v_base[d]),
                    @sprintf("%.6f", em.mu_i[d]), @sprintf("%.6f", em.s2_i[d]), string(em.n_i[d]),
                    @sprintf("%.6f", em.boot.w_int[d]), @sprintf("%.6f", em.boot.v_int[d]),
                    @sprintf("%.6f", em.mu_d[d]), @sprintf("%.6f", em.s2_d[d]), string(em.n_d[d]),
                    @sprintf("%.6f", em.boot.w_dt[d]), @sprintf("%.6f", em.boot.v_dt[d]),
                ], '\t'))
            end
        end
    end

    # Compute VRF + CRPS + coverage for each outcome (T_base, T_int, Delta_T)
    outcomes_spec = [
        ("T_base",  em_pr.dec_b, em_po.dec_b, em_or.dec_b, em_pr.boot.base, em_po.boot.base, em_or.boot.base,
         em_pr.mu_b, em_po.mu_b, em_or.mu_b, em_or.st_b.mean_min),
        ("T_int",   em_pr.dec_i, em_po.dec_i, em_or.dec_i, em_pr.boot.int,  em_po.boot.int,  em_or.boot.int,
         em_pr.mu_i, em_po.mu_i, em_or.mu_i, em_or.st_i.mean_min),
        ("Delta_T", em_pr.dec_d, em_po.dec_d, em_or.dec_d, em_pr.boot.dt,   em_po.boot.dt,   em_or.boot.dt,
         em_pr.mu_d, em_po.mu_d, em_or.mu_d, em_or.st_i.paired_mean_dt),
    ]

    summary_tsv = joinpath(out, "f4d_summary.tsv")
    f4d_rows = NamedTuple[]
    open(summary_tsv, "w") do io
        println(io, join([
            "outcome", "oracle_pop_mean", "oracle_pop_se",
            "prior_mean", "prior_q05", "prior_q50", "prior_q95",
            "post_mean", "post_q05", "post_q50", "post_q95",
            "prior_n_kept", "prior_v_theta", "prior_se_v_theta", "prior_sigma2_int", "prior_se_sigma2_int", "prior_v_total", "prior_mc_share", "prior_s2",
            "post_n_kept", "post_v_theta", "post_se_v_theta", "post_sigma2_int", "post_se_sigma2_int", "post_v_total", "post_mc_share", "post_s2",
            "oracle_n_kept", "oracle_v_theta", "oracle_sigma2_int", "oracle_se_sigma2_int", "oracle_v_total", "oracle_s2",
            "vrf_theta", "vrf_total", "ratio_v",
            "crps_prior_pop", "crps_post_pop", "skill_pop",
            "crps_prior_batch", "crps_post_batch", "crps_oracle_batch", "skill_batch",
            "prior_hit50_pop", "prior_hit90_pop", "prior_hit95_pop", "prior_pit_pop",
            "post_hit50_pop", "post_hit90_pop", "post_hit95_pop", "post_pit_pop", "post_z_pop",
            "post_hit50_batch", "post_hit90_batch", "post_hit95_batch", "post_pit_batch",
        ], '\t'))

        for (oname, dp, dq, dor, bp, bq, bor, mup, muq, muo, pop_truth) in outcomes_spec
            vrf = variance_reduction_factor(dp, dq)
            mup_f = filter(isfinite, mup)
            muq_f = filter(isfinite, muq)
            muo_f = filter(isfinite, muo)
            oracle_se = length(muo_f) >= 2 ? std(muo_f) / sqrt(length(muo_f)) : NaN

            # Population mean CRPS & coverage (CRPS_oracle = 0.0)
            c_pr_pop = crps_fair(mup_f, pop_truth)
            c_po_pop = crps_fair(muq_f, pop_truth)
            sk_pop   = crps_skill(c_po_pop, c_pr_pop, 0.0)
            cov_pr_pop = interval_coverage(mup_f, pop_truth)
            cov_po_pop = interval_coverage(muq_f, pop_truth)

            # Expected 50-cell batch CRPS & coverage across B_oracle batches (CRPS_oracle > 0)
            c_pr_b = mean(crps_fair(mup_f, y) for y in muo_f)
            c_po_b = mean(crps_fair(muq_f, y) for y in muo_f)
            c_or_b = length(muo_f) >= 3 ?
                mean(crps_fair(muo_f[setdiff(1:length(muo_f), b)], muo_f[b]) for b in eachindex(muo_f)) : NaN
            sk_b = crps_skill(c_po_b, c_pr_b, c_or_b)
            covs_po_b = [interval_coverage(muq_f, y) for y in muo_f]
            hit50_b = mean(c -> c.hits[1], covs_po_b)
            hit90_b = mean(c -> c.hits[2], covs_po_b)
            hit95_b = mean(c -> c.hits[3], covs_po_b)
            pit_b   = mean(c -> c.pit, covs_po_b)

            pr_qs = quantile(mup_f, (0.05, 0.50, 0.95))
            po_qs = quantile(muq_f, (0.05, 0.50, 0.95))

            row = (; oname, pop_truth, oracle_se,
                   pr_mean = mean(mup_f), pr_q05 = pr_qs[1], pr_q50 = pr_qs[2], pr_q95 = pr_qs[3],
                   po_mean = mean(muq_f), po_q05 = po_qs[1], po_q50 = po_qs[2], po_q95 = po_qs[3],
                   dp, dq, dor, bp, bq, bor, vrf,
                   c_pr_pop, c_po_pop, sk_pop, c_pr_b, c_po_b, c_or_b, sk_b,
                   cov_pr_pop, cov_po_pop, hit50_b, hit90_b, hit95_b, pit_b)
            push!(f4d_rows, row)

            println(io, join([
                oname, @sprintf("%.5f", pop_truth), @sprintf("%.5f", oracle_se),
                @sprintf("%.5f", mean(mup_f)), @sprintf("%.5f", pr_qs[1]), @sprintf("%.5f", pr_qs[2]), @sprintf("%.5f", pr_qs[3]),
                @sprintf("%.5f", mean(muq_f)), @sprintf("%.5f", po_qs[1]), @sprintf("%.5f", po_qs[2]), @sprintf("%.5f", po_qs[3]),
                string(dp.n_kept), @sprintf("%.5f", dp.v_theta), @sprintf("%.5f", dp.se_v_theta),
                @sprintf("%.5f", dp.sigma2_int), @sprintf("%.5f", dp.se_sigma2_int),
                @sprintf("%.5f", dp.v_total), @sprintf("%.5f", dp.mc_share), @sprintf("%.5f", bp.s2),
                string(dq.n_kept), @sprintf("%.5f", dq.v_theta), @sprintf("%.5f", dq.se_v_theta),
                @sprintf("%.5f", dq.sigma2_int), @sprintf("%.5f", dq.se_sigma2_int),
                @sprintf("%.5f", dq.v_total), @sprintf("%.5f", dq.mc_share), @sprintf("%.5f", bq.s2),
                string(dor.n_kept), @sprintf("%.5f", dor.v_theta), @sprintf("%.5f", dor.sigma2_int),
                @sprintf("%.5f", dor.se_sigma2_int), @sprintf("%.5f", dor.v_total), @sprintf("%.5f", bor.s2),
                @sprintf("%.5f", vrf.vrf_theta), @sprintf("%.5f", vrf.vrf_total), @sprintf("%.4f", vrf.ratio_v),
                @sprintf("%.5f", c_pr_pop), @sprintf("%.5f", c_po_pop), @sprintf("%.5f", sk_pop),
                @sprintf("%.5f", c_pr_b), @sprintf("%.5f", c_po_b), @sprintf("%.5f", c_or_b), @sprintf("%.5f", sk_b),
                string(cov_pr_pop.hits[1]), string(cov_pr_pop.hits[2]), string(cov_pr_pop.hits[3]), @sprintf("%.4f", cov_pr_pop.pit),
                string(cov_po_pop.hits[1]), string(cov_po_pop.hits[2]), string(cov_po_pop.hits[3]), @sprintf("%.4f", cov_po_pop.pit), @sprintf("%.4f", cov_po_pop.z),
                @sprintf("%.4f", hit50_b), @sprintf("%.4f", hit90_b), @sprintf("%.4f", hit95_b), @sprintf("%.4f", pit_b),
            ], '\t'))
        end
    end

    say("Saved F4D TSVs: $draws_tsv, $summary_tsv")
    return (; em_pr, em_po, em_or, f4d_rows)
end

# ---------------------------------------------------------------------------------------
# Main scoring driver

function main()
    length(ARGS) >= 1 || error("Usage: score.jl <outdir>")
    out = abspath(ARGS[1])

    say("Loading M15 dataset and all M16 M4 outputs from $out...")
    ds_data = deserialize(DATASET_PATH)
    ot  = deserialize(joinpath(out, "oracle_traj.jls"))
    oi  = deserialize(joinpath(out, "oracle_int.jls"))
    prt = load_traj_blocks(out, "prior_traj")
    pot = load_traj_blocks(out, "post_traj")
    pri = load_int_blocks(out, "prior_int")
    poi = load_int_blocks(out, "post_int")

    # 1. Verify replay integrity checks
    ot.ds_bitwise_ok == true  || error("oracle_traj ds_bitwise_ok is false!")
    ot.bulk_bitwise_ok == true || error("oracle_traj bulk_bitwise_ok is false!")

    # 2. Verify parameter & draw alignment
    prt.values == pri.values || error("prior_traj and prior_int parameter draws differ!")
    pot.draw_indices == poi.draw_indices || error("post_traj and post_int draw_indices differ!")
    pot.values == poi.values || error("post_traj and post_int parameter values differ!")

    # 3. Verify strict seed disjointness (allunique across M15 ds.seeds & all M4 seed pools)
    all_seeds = vcat(
        collect(Int, ds_data.ds.seeds),
        vec(prt.seeds),
        vec(pot.seeds),
        vec(pri.seeds),
        vec(poi.seeds),
        vec(ot.batch_seeds),
        vec(oi.seeds),
    )
    allunique(all_seeds) || error("Seed collision detected across ds.seeds and M4 seed pools!")
    say("VERIFIED: allunique across $(length(all_seeds)) cell seeds (M15 ds.seeds + all 6 M4 pools).")

    f4c = score_f4c(out, ds_data, ot, prt, pot)
    f4d = score_f4d(out, oi, pri, poi)

    # Write concise score_summary.md in outdir
    md_path = joinpath(out, "score_summary.md")
    open(md_path, "w") do io
        println(io, "# M16 M4 Scoring Summary (`score.jl`)\n")
        println(io, "- Scored at: $(Dates.now())")
        println(io, "- Seed disjointness: **PASS** (`$(length(all_seeds))` unique cell seeds)")
        println(io, "- `0–52 min` bitwise replay (`ds.latent`, `ds.transcripts`, `ds.bulk`): **PASS**")
        println(io, "- Ensembles: Prior `$(prt.n_total_draws) × $(prt.n_cells)`, Posterior `$(pot.n_total_draws) × $(pot.n_cells)`, Oracle `$(ot.b_oracle) × $(ot.n_cells)` + `50` `ds.seeds`\n")

        println(io, "## F4C Summary (`53–105 min`)\n")
        println(io, "| Family | Target | N | Skill Median (IQR) | Prior 50/90/95% | Post 50/90/95% | Mean PIT | Width90 Ratio |")
        println(io, "|---|---|---:|---|---|---|---|---:|")
        for r in f4c.overall_rows
            @printf(io, "| `%s` | `%s` | %d | `%.3f` (`[%.3f, %.3f]`) | `%.0f/%.0f/%.0f%%` | `%.0f/%.0f/%.0f%%` | `%.3f` | `%.3f` |\n",
                    r.name, r.target, r.n_species,
                    r.skill_med, r.skill_q25, r.skill_q75,
                    100*r.pr50, 100*r.pr90, 100*r.pr95,
                    100*r.po50, 100*r.po90, 100*r.po95,
                    r.pit, r.width90_ratio_med)
        end

        println(io, "\n## F4D Summary (`180 min` Doubling Time & `CHOLt.Const1@0.55`)\n")
        println(io, "| Ensemble | Base mean (min) | Int mean (min) | Unpaired ΔT | Paired ΔT | Base Coll | Int Coll | `n_failed_int` | Cens180 (B / I) | ODE fails |")
        println(io, "|---|---:|---:|---:|---:|---:|---:|---:|---|---:|")
        for em in (f4d.em_pr, f4d.em_po, f4d.em_or)
            @printf(io, "| `%s` | %.2f | %.2f | %+.2f | %+.2f | %.1f%% | %.1f%% | %d | %.1f%% / %.1f%% | %d / %d |\n",
                    em.name, em.st_b.mean_min, em.st_i.mean_min, em.unpaired_dt, em.paired_dt,
                    100*em.st_b.collapse_rate, 100*em.st_i.collapse_rate, em.st_i.n_failed_intervened,
                    100*em.st_b.cens180, 100*em.st_i.cens180, em.st_b.n_ode_fail, em.st_i.n_ode_fail)
        end

        println(io, "\n### Variance Decomposition & VRF (`min²`)\n")
        println(io, "| Outcome | Oracle `μ_pop ± SE` | Prior `V_θ` / `σ²_int` | Post `V_θ` / `σ²_int` | Oracle `σ²_int` | `VRF_θ` | `VRF_total` | `R_V` | `Skill_pop` | `Skill_batch` |")
        println(io, "|---|---|---|---|---|---:|---:|---:|---:|---:|")
        for r in f4d.f4d_rows
            @printf(io, "| `%s` | `%.2f ± %.2f` | `%.2f ± %.2f` / `%.2f` | `%.2f ± %.2f` / `%.2f` | `%.2f ± %.2f` | `%.3f` | `%.3f` | `%.1f×` | `%.3f` | `%.3f` |\n",
                    r.oname, r.pop_truth, r.oracle_se,
                    r.dp.v_theta, r.dp.se_v_theta, r.dp.sigma2_int,
                    r.dq.v_theta, r.dq.se_v_theta, r.dq.sigma2_int,
                    r.dor.sigma2_int, r.dor.se_sigma2_int,
                    r.vrf.vrf_theta, r.vrf.vrf_total, r.vrf.ratio_v,
                    r.sk_pop, r.sk_b)
        end
    end
    say("Saved $md_path")
end

main()

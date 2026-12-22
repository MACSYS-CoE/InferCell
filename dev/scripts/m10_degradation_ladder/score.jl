#!/usr/bin/env julia
# M10 (KIM-97): Unified scoring across all 5 degradation rungs x 2 inference methods
# (Laplace vs NUTS) against M15 dataset.jls and M16 archived oracle/prior ensembles.
#
# Usage:
#   julia --project dev/scripts/m10_degradation_ladder/score.jl <outdir>

using InferCell
using InferCell: crps_fair, crps_skill, interval_coverage,
                 doubling_variance_decomposition, variance_reduction_factor,
                 syn3a_ladder_rung_config, syn3a_thin_transcripts,
                 syn3a_compare_posteriors,
                 SYN3A_M15_BLOCK, SYN3A_M15_PANEL, SYN3A_M10_PCAP, SYN3A_DEFAULT_PRIOR_GSD
using Dates
using Distributions: Binomial
using LinearAlgebra
using MCMCChains
using MCMCChains: MCMCDiagnosticTools
const MDT = MCMCDiagnosticTools
using Printf
using Random
using Serialization
using Statistics

const M15_ARCHIVE_DIR = "/fred/oz022/tkimpson/infercell-m15-archive-2026-12-20"
const M16_ARCHIVE_DIR = "/fred/oz022/tkimpson/infercell-m16-2026-12-21"
const DATASET_PATH    = joinpath(M15_ARCHIVE_DIR, "dataset.jls")

const SHORT_NAMES = ["riboKcat", "mRNA_deg", "rnaPolKcat", "CHOLt", "FAt", "FBA", "sigma_b"]
const METHODS = ("laplace", "nuts")

# Frozen M16 bulk / bootstrap seeds for prior & oracle comparison
const RNG_BULK_PRIOR_M16  = 16_670_001
const RNG_BULK_ORACLE_M16 = 16_670_003
const RNG_BOOT_M16        = 16_680_001

# M10 disjoint RNG seeds (distinct between 0-52 PPC and 53-105 F4C)
ppc_bulk_seed(r::Int, mid::Int)  = 10_300_000 + 10 * r + mid
f4c_bulk_seed(r::Int, mid::Int)  = 10_400_000 + 10 * r + mid
boot_int_seed(r::Int, mid::Int)  = 10_500_000 + 10 * r + mid
ppc_tx_seed(r::Int, mid::Int)    = 10_600_000 + 10 * r + mid

const CellOutcome = NamedTuple{(:seed, :q, :failure), Tuple{Int, Float64, Symbol}}
say(s...) = (println(Dates.format(now(), "HH:MM:SS"), "  ", s...); flush(stdout))

function parse_rungs()
    raw = strip(get(ENV, "RUNGS", ""))
    isempty(raw) && return collect(1:5)
    rs = parse.(Int, split(raw, ","))
    all(r -> 1 <= r <= 5, rs) || error("RUNGS must be in 1:5, got $rs")
    return rs
end

function load_chains_in_dir(rdir::AbstractString)
    files = filter(f -> occursin(r"^chain_\d+\.jls$", basename(f)), readdir(rdir; join = true))
    isempty(files) && error("No chain_*.jls files found in $rdir")
    objs = deserialize.(files)
    sort!(objs; by = o -> o.k)
    return objs
end

function load_int_blocks(dir::AbstractString, prefix::String)
    single = joinpath(dir, "$(prefix).jls")
    if isfile(single)
        return deserialize(single)
    end
    parts = sort(filter(f -> startswith(basename(f), "$(prefix)_b") && endswith(f, ".jls"),
                        readdir(dir; join = true)))
    isempty(parts) && error("Missing $(prefix).jls (or $(prefix)_b*.jls) in $dir")
    objs = deserialize.(parts)
    sort!(objs; by = o -> first(o.draw_range))
    all_ranges = reduce(vcat, [o.draw_range for o in objs])
    allunique(all_ranges) || error("Duplicate draw indices in $prefix blocks in $dir")
    expected_total = objs[1].n_total_draws
    length(all_ranges) == expected_total || error(
        "$prefix in $dir has $(length(all_ranges)) draws across blocks, expected $expected_total")
    all(o -> o.target == objs[1].target && o.dose == objs[1].dose &&
             o.param_names == objs[1].param_names && o.n_cells == objs[1].n_cells &&
             o.horizon_min == objs[1].horizon_min, objs) ||
        error("Incompatible block metadata in $prefix in $dir")
    return (;
        meta = objs[1].meta,
        draw_range = all_ranges,
        n_total_draws = expected_total,
        draw_indices = reduce(vcat, [o.draw_indices for o in objs]),
        n_clamped = hasproperty(objs[1], :n_clamped) ? objs[1].n_clamped : 0,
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
# Bulk noise & safe quantile helpers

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

safe_quantiles(v, probs) = isempty(v) ? ntuple(_ -> NaN, length(probs)) : quantile(v, probs)

# ---------------------------------------------------------------------------------------
# PPC scoring (0-52 min native-engine PPC)

function score_ppc_one(r::Int, cfg, method::String, pt, ds_data, thinned_tr)
    mid = method == "laplace" ? 1 : 2
    P = length(ds_data.ds.panel)
    M = length(ds_data.ds.times)   # 52
    G = length(ds_data.ds.genes)   # 455
    @assert M == 52 && P == 17 && G == 455

    n_draws = pt.n_draws
    n_ode_fail = sum(oc -> count(c -> c.failure === :ode_failure || c.failure === :engine_error, oc),
                     pt.cell_outcomes)

    # Columns 2:53 correspond to minutes 1..52
    Y_ppc = apply_bulk_noise(pt.traj_mean, pt.sigma_b, P, 2:53, ppc_bulk_seed(r, mid))
    obs_bulk = ds_data.ds.bulk

    out99 = falses(P, M)
    out95 = falses(P, M)
    out90 = falses(P, M)
    for q in 1:P, t in 1:M
        v = filter(isfinite, view(Y_ppc, :, q, t))
        isempty(v) && continue
        q005, q025, q05, q95, q975, q995 = quantile(v, (0.005, 0.025, 0.05, 0.95, 0.975, 0.995))
        y = obs_bulk[q, t]
        out99[q, t] = y < q005 || y > q995
        out95[q, t] = y < q025 || y > q975
        out90[q, t] = y < q05  || y > q95
    end

    panel_idx_map = Dict(Symbol(p) => q for (q, p) in enumerate(ds_data.ds.panel))
    obs_pool_idx = [panel_idx_map[p] for p in cfg.panel]
    obs_mins = cfg.bulk_obs_minutes

    # Single-cell mRNA 50-cell means (species rows 20:474, minutes 1:52 -> cols 2:53)
    obs_tx_true = dropdims(mean(Float64.(ds_data.ds.transcripts); dims = 1); dims = 1)
    obs_tx_eff = cfg.p_cap < 1.0 ?
        dropdims(mean(Float64.(thinned_tr); dims = 1); dims = 1) : obs_tx_true

    tx_out99_true = falses(G, M)
    tx_out90_true = falses(G, M)
    tx_out99_obs = falses(G, M)
    tx_out90_obs = falses(G, M)
    rng_tx = Xoshiro(ppc_tx_seed(r, mid))
    nc = pt.n_cells
    for g in 1:G, t in 1:M
        v_raw = filter(v -> isfinite(v) && v >= 0.0, view(pt.traj_mean, :, 19 + g, t + 1))
        isempty(v_raw) && continue
        lo99, lo90, hi90, hi99 = quantile(v_raw, (0.005, 0.05, 0.95, 0.995))
        yt = obs_tx_true[g, t]
        tx_out99_true[g, t] = yt < lo99 || yt > hi99
        tx_out90_true[g, t] = yt < lo90 || yt > hi90
        ye = obs_tx_eff[g, t]
        if cfg.p_cap < 1.0
            v_thinned = Vector{Float64}(undef, length(v_raw))
            @inbounds for i in eachindex(v_raw)
                ntot = round(Int, nc * v_raw[i])
                v_thinned[i] = ntot <= 0 ? 0.0 : Float64(rand(rng_tx, Binomial(ntot, cfg.p_cap))) / nc
            end
            lo99e, lo90e, hi90e, hi99e = quantile(v_thinned, (0.005, 0.05, 0.95, 0.995))
        else
            lo99e, lo90e, hi90e, hi99e = lo99, lo90, hi90, hi99
        end
        tx_out99_obs[g, t] = ye < lo99e || ye > hi99e
        tx_out90_obs[g, t] = ye < lo90e || ye > hi90e
    end

    tx_obs_mins = cfg.tx_obs_minutes === nothing ? collect(1:M) : cfg.tx_obs_minutes
    return (;
        rung = r,
        rung_name = String(cfg.name),
        rung_label = cfg.label,
        method,
        n_draws,
        n_cells = pt.n_cells,
        n_ode_fail,
        bulk_out99_all17 = mean(out99),
        bulk_out95_all17 = mean(out95),
        bulk_out90_all17 = mean(out90),
        bulk_out99_obs = mean(out99[obs_pool_idx, obs_mins]),
        bulk_out95_obs = mean(out95[obs_pool_idx, obs_mins]),
        bulk_out90_obs = mean(out90[obs_pool_idx, obs_mins]),
        n_obs_bulk_pts = length(obs_pool_idx) * length(obs_mins),
        tx_out99_true = mean(tx_out99_true),
        tx_out90_true = mean(tx_out90_true),
        tx_out99_obs = mean(tx_out99_obs[:, tx_obs_mins]),
        tx_out90_obs = mean(tx_out90_obs[:, tx_obs_mins]),
        expected_99_finite_sample = 2.0 / (n_draws + 1),
    )
end

# ---------------------------------------------------------------------------------------
# Forward Prediction (53-105 min F4C) scoring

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
        isfinite(cpo_ds.pit) && push!(po_pits_ds, cpo_ds.pit)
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
            isfinite(cpo_pop.pit) && push!(po_pits_pop, cpo_pop.pit)
        end
    end

    skill_ds  = xo_mat !== nothing ? crps_skill(sum_po_ds, sum_pr_ds, sum_or_ds) : NaN
    skill_pop = mpop_vec !== nothing ? crps_skill(sum_po_pop, sum_pr_pop, 0.0) : NaN
    return (; sum_pr_ds, sum_po_ds, sum_or_ds, skill_ds,
              sum_pr_pop, sum_po_pop, skill_pop,
              pr_hit50_ds = pr_hits[1] / T, pr_hit90_ds = pr_hits[2] / T, pr_hit95_ds = pr_hits[3] / T,
              po_hit50_ds = po_hits_ds[1] / T, po_hit90_ds = po_hits_ds[2] / T, po_hit95_ds = po_hits_ds[3] / T,
              po_pit_ds = isempty(po_pits_ds) ? NaN : mean(po_pits_ds),
              pr_hit50_pop = pr_hits_pop[1] / T, pr_hit90_pop = pr_hits_pop[2] / T, pr_hit95_pop = pr_hits_pop[3] / T,
              po_hit50_pop = po_hits_pop[1] / T, po_hit90_pop = po_hits_pop[2] / T, po_hit95_pop = po_hits_pop[3] / T,
              po_pit_pop = isempty(po_pits_pop) ? NaN : mean(po_pits_pop),
              width90_ratio = isempty(w_ratios) ? NaN : median(w_ratios))
end

function summarize_family(name::String, rows, target_kind::Symbol)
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
    pits = Float64[target_kind === :ds ? r.po_pit_ds : r.po_pit_pop for r in rows if isfinite(target_kind === :ds ? r.po_pit_ds : r.po_pit_pop)]
    pit = isempty(pits) ? NaN : mean(pits)
    wrats = Float64[r.width90_ratio for r in rows if isfinite(r.width90_ratio)]
    wrat = isempty(wrats) ? NaN : median(wrats)
    return (; name, n_species = length(rows), n_finite_skill = length(sk_vals),
              target = String(target_kind), skill_q25 = q25, skill_med = q50, skill_q75 = q75,
              pr50, pr90, pr95, po50, po90, po95, pit, width90_ratio_med = wrat)
end

function score_f4c_one(r::Int, cfg, method::String, pt, ot, prt, mu_pop_all,
                       Y_prior_53_105, Y_oracle_53_105)
    mid = method == "laplace" ? 1 : 2
    species = ot.species
    S = length(species)
    P = length(ot.panel_syms)
    @assert pt.species == species
    scored_cols = 54:106

    Y_post_53_105 = apply_bulk_noise(pt.traj_mean, pt.sigma_b, P, scored_cols, f4c_bulk_seed(r, mid))
    Y_ds_53_105 = view(ot.ds_bulk_full, :, 53:105)

    obs_set = Set(InferCell.SYN3A_M10_SUBSET_PANEL)
    pool_rows = NamedTuple[]
    for s in 1:19
        sp = species[s]
        sp_str = String(sp)
        fam = s <= P ? "pool" : "morphology"
        in_r5_panel = sp in obs_set
        ag_lat = species_agg(view(prt.traj_mean, :, s, scored_cols),
                             view(pt.traj_mean, :, s, scored_cols),
                             view(ot.batch_traj_mean, :, s, scored_cols),
                             view(ot.ds_traj_mean, s, scored_cols),
                             view(mu_pop_all, s, 53:105); log_scale = false)
        push!(pool_rows, (; sp = sp_str, fam, in_r5_panel, stream = "latent", scale = "linear", ag_lat...))
        if s <= P
            ag_llog = species_agg(view(prt.traj_mean, :, s, scored_cols),
                                  view(pt.traj_mean, :, s, scored_cols),
                                  view(ot.batch_traj_mean, :, s, scored_cols),
                                  view(ot.ds_traj_mean, s, scored_cols),
                                  view(mu_pop_all, s, 53:105); log_scale = true)
            push!(pool_rows, (; sp = sp_str, fam, in_r5_panel, stream = "latent", scale = "log", ag_llog...))

            ag_nlin = species_agg(view(Y_prior_53_105, :, s, :),
                                  view(Y_post_53_105, :, s, :),
                                  view(Y_oracle_53_105, :, s, :),
                                  view(Y_ds_53_105, s, :),
                                  nothing; log_scale = false)
            push!(pool_rows, (; sp = sp_str, fam, in_r5_panel, stream = "noisy_bulk", scale = "linear", ag_nlin...))

            ag_nlog = species_agg(view(Y_prior_53_105, :, s, :),
                                  view(Y_post_53_105, :, s, :),
                                  view(Y_oracle_53_105, :, s, :),
                                  view(Y_ds_53_105, s, :),
                                  nothing; log_scale = true)
            push!(pool_rows, (; sp = sp_str, fam, in_r5_panel, stream = "noisy_bulk", scale = "log", ag_nlog...))
        end
    end

    mrna_rows = NamedTuple[]
    for g in 1:length(ot.genes_syms)
        s = 19 + g
        ag = species_agg(view(prt.traj_mean, :, s, scored_cols),
                         view(pt.traj_mean, :, s, scored_cols),
                         view(ot.batch_traj_mean, :, s, scored_cols),
                         view(ot.ds_traj_mean, s, scored_cols),
                         view(mu_pop_all, s, 53:105); log_scale = false)
        push!(mrna_rows, (; sp = String(species[s]), fam = "mrna", in_r5_panel = false,
                          stream = "latent", scale = "linear", ag...))
    end

    overall = [
        summarize_family("pools_latent_linear",      filter(x -> x.fam == "pool" && x.stream == "latent" && x.scale == "linear", pool_rows), :ds),
        summarize_family("pools_latent_linear",      filter(x -> x.fam == "pool" && x.stream == "latent" && x.scale == "linear", pool_rows), :pop),
        summarize_family("pools_latent_log",         filter(x -> x.fam == "pool" && x.stream == "latent" && x.scale == "log", pool_rows), :ds),
        summarize_family("pools_latent_log",         filter(x -> x.fam == "pool" && x.stream == "latent" && x.scale == "log", pool_rows), :pop),
        summarize_family("pools_noisy_linear",       filter(x -> x.fam == "pool" && x.stream == "noisy_bulk" && x.scale == "linear", pool_rows), :ds),
        summarize_family("pools_noisy_log",          filter(x -> x.fam == "pool" && x.stream == "noisy_bulk" && x.scale == "log", pool_rows), :ds),
        summarize_family("pools_11obs_latent_linear",  filter(x -> x.fam == "pool" && x.in_r5_panel && x.stream == "latent" && x.scale == "linear", pool_rows), :ds),
        summarize_family("pools_6unobs_latent_linear", filter(x -> x.fam == "pool" && !x.in_r5_panel && x.stream == "latent" && x.scale == "linear", pool_rows), :ds),
        summarize_family("CellSA_latent",            filter(x -> x.sp == "CellSA", pool_rows), :ds),
        summarize_family("CellSA_latent",            filter(x -> x.sp == "CellSA", pool_rows), :pop),
        summarize_family("CellV_latent",             filter(x -> x.sp == "CellV", pool_rows), :ds),
        summarize_family("CellV_latent",             filter(x -> x.sp == "CellV", pool_rows), :pop),
        summarize_family("mrnas_latent_linear",      mrna_rows, :ds),
        summarize_family("mrnas_latent_linear",      mrna_rows, :pop),
    ]
    return [merge((; rung = r, rung_name = String(cfg.name), rung_label = cfg.label, method), row) for row in overall]
end

# ---------------------------------------------------------------------------------------
# Intervention (180 min CHOLt.Const1@0.55) scoring with n_kept < 2 guard

function arm_stats(cells::AbstractVector{CellOutcome}; base_cells::Union{Nothing, AbstractVector{CellOutcome}} = nothing)
    n = length(cells)
    doubled_min = [c.q / 60.0 for c in cells if c.failure === :none]
    n_doubled = length(doubled_min)
    n_collapsed = count(c -> c.failure === :collapsed, cells)
    n_not_doubled = count(c -> c.failure === :not_doubled, cells)
    n_ode_fail = count(c -> c.failure === :ode_failure || c.failure === :engine_error, cells)
    collapse_rate = n_collapsed / n
    ode_fail_rate = n_ode_fail / n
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
            collapse_rate, ode_fail_rate, cens180, mean_min, sd_min, med_min,
            n_paired, n_failed_intervened, paired_mean_dt, paired_med_dt)
end

function safe_doubling_decomp(cells_by_draw::AbstractVector{<:AbstractVector{<:Real}})
    n_total = length(cells_by_draw)
    n_kept_est = count(dc -> count(isfinite, dc) >= 2, cells_by_draw)
    if n_kept_est < 2
        return (n_total = n_total, n_kept = n_kept_est, n_dropped = n_total - n_kept_est,
                sigma2_int = NaN, mc = NaN, var_mu = NaN, v_theta_raw = NaN,
                v_theta = NaN, v_total = NaN, mc_share = NaN, flagged = false,
                se_v_theta = NaN, se_sigma2_int = NaN, se_v_total = NaN)
    end
    return doubling_variance_decomposition(cells_by_draw)
end

function safe_vrf(dp, dq)
    if !isfinite(dp.v_theta) || !isfinite(dq.v_theta) || dp.v_theta <= 0
        return (vrf_theta = NaN, vrf_total = NaN, ratio_v = NaN)
    end
    return variance_reduction_factor(dp, dq)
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
                                horizon_min::Float64; B::Int = 200, seed::Int = RNG_BOOT_M16)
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

function extract_int_ensemble(name::String, base_draws::Vector{Vector{CellOutcome}},
                              int_draws::Vector{Vector{CellOutcome}}, horizon_min::Float64;
                              boot_seed::Int)
    flat_base = reduce(vcat, base_draws)
    flat_int  = reduce(vcat, int_draws)
    st_b = arm_stats(flat_base)
    st_i = arm_stats(flat_int; base_cells = flat_base)

    base_min = [Float64[c.q / 60.0 for c in cs if c.failure === :none] for cs in base_draws]
    int_min  = [Float64[c.q / 60.0 for c in cs if c.failure === :none] for cs in int_draws]
    dt_min   = [Float64[(ic[j].q - bc[j].q) / 60.0 for j in eachindex(bc)
                        if bc[j].failure === :none && ic[j].failure === :none]
                for (bc, ic) in zip(base_draws, int_draws)]

    dec_b = safe_doubling_decomp(base_min)
    dec_i = safe_doubling_decomp(int_min)
    dec_d = safe_doubling_decomp(dt_min)
    boot  = kim180_bootstrap_stats(base_draws, int_draws, horizon_min; seed = boot_seed)

    mu_b = Float64[isempty(x) ? NaN : mean(x) for x in base_min]
    mu_i = Float64[isempty(x) ? NaN : mean(x) for x in int_min]
    mu_d = Float64[isempty(x) ? NaN : mean(x) for x in dt_min]
    return (; name, st_b, st_i, dec_b, dec_i, dec_d, boot, mu_b, mu_i, mu_d,
            unpaired_dt = st_i.mean_min - st_b.mean_min, paired_dt = st_i.paired_mean_dt)
end

function score_int_one(r::Int, cfg, method::String, pi_obj, em_pr, em_or, horizon_min::Float64)
    mid = method == "laplace" ? 1 : 2
    em_po = extract_int_ensemble("r$(r)_$method", pi_obj.base_cells, pi_obj.int_cells,
                                 horizon_min; boot_seed = boot_int_seed(r, mid))
    n_clamped = hasproperty(pi_obj, :n_clamped) ? pi_obj.n_clamped : 0

    outcomes_spec = [
        ("T_base",  em_pr.dec_b, em_po.dec_b, em_po.boot.base, em_pr.mu_b, em_po.mu_b, em_or.mu_b, em_or.st_b.mean_min),
        ("T_int",   em_pr.dec_i, em_po.dec_i, em_po.boot.int,  em_pr.mu_i, em_po.mu_i, em_or.mu_i, em_or.st_i.mean_min),
        ("Delta_T", em_pr.dec_d, em_po.dec_d, em_po.boot.dt,   em_pr.mu_d, em_po.mu_d, em_or.mu_d, em_or.st_i.paired_mean_dt),
    ]

    rows = NamedTuple[]
    for (oname, dp, dq, bq, mup, muq, muo, pop_truth) in outcomes_spec
        vrf = safe_vrf(dp, dq)
        mup_f = filter(isfinite, mup)
        muq_f = filter(isfinite, muq)
        muo_f = filter(isfinite, muo)
        oracle_se = length(muo_f) >= 2 ? std(muo_f) / sqrt(length(muo_f)) : NaN

        po_mean = isempty(muq_f) ? NaN : mean(muq_f)
        po_q05, po_q50, po_q95 = safe_quantiles(muq_f, (0.05, 0.50, 0.95))

        c_pr_pop = crps_fair(mup_f, pop_truth)
        c_po_pop = crps_fair(muq_f, pop_truth)
        sk_pop   = crps_skill(c_po_pop, c_pr_pop, 0.0)
        cov_po_pop = interval_coverage(muq_f, pop_truth)

        c_pr_b = isempty(muo_f) ? NaN : mean(crps_fair(mup_f, y) for y in muo_f)
        c_po_b = isempty(muo_f) ? NaN : mean(crps_fair(muq_f, y) for y in muo_f)
        c_or_b = length(muo_f) >= 3 ?
            mean(crps_fair(muo_f[setdiff(1:length(muo_f), b)], muo_f[b]) for b in eachindex(muo_f)) : NaN
        sk_b = crps_skill(c_po_b, c_pr_b, c_or_b)
        covs_po_b = [interval_coverage(muq_f, y) for y in muo_f]
        hit50_b = isempty(covs_po_b) ? NaN : mean(c -> c.hits[1], covs_po_b)
        hit90_b = isempty(covs_po_b) ? NaN : mean(c -> c.hits[2], covs_po_b)
        hit95_b = isempty(covs_po_b) ? NaN : mean(c -> c.hits[3], covs_po_b)
        pits_b = Float64[c.pit for c in covs_po_b if isfinite(c.pit)]
        pit_b = isempty(pits_b) ? NaN : mean(pits_b)

        push!(rows, (;
            rung = r,
            rung_name = String(cfg.name),
            rung_label = cfg.label,
            method,
            outcome = oname,
            oracle_pop_mean = pop_truth,
            oracle_pop_se = oracle_se,
            post_mean = po_mean,
            post_q05 = po_q05,
            post_q50 = po_q50,
            post_q95 = po_q95,
            base_collapse_rate = em_po.st_b.collapse_rate,
            int_collapse_rate = em_po.st_i.collapse_rate,
            base_ode_fail_rate = em_po.st_b.ode_fail_rate,
            int_ode_fail_rate = em_po.st_i.ode_fail_rate,
            cens180_base = em_po.st_b.cens180,
            cens180_int = em_po.st_i.cens180,
            n_clamped,
            n_kept = dq.n_kept,
            n_dropped = dq.n_dropped,
            v_theta = dq.v_theta,
            se_v_theta = dq.se_v_theta,
            sigma2_int = dq.sigma2_int,
            se_sigma2_int = dq.se_sigma2_int,
            v_total = dq.v_total,
            mc_share = dq.mc_share,
            boot_s2 = bq.s2,
            vrf_theta = vrf.vrf_theta,
            vrf_total = vrf.vrf_total,
            ratio_v = vrf.ratio_v,
            crps_prior_pop = c_pr_pop,
            crps_post_pop = c_po_pop,
            skill_pop = sk_pop,
            crps_prior_batch = c_pr_b,
            crps_post_batch = c_po_b,
            crps_oracle_batch = c_or_b,
            skill_batch = sk_b,
            post_hit50_pop = cov_po_pop.hits[1],
            post_hit90_pop = cov_po_pop.hits[2],
            post_hit95_pop = cov_po_pop.hits[3],
            post_pit_pop = cov_po_pop.pit,
            post_z_pop = cov_po_pop.z,
            post_hit50_batch = hit50_b,
            post_hit90_batch = hit90_b,
            post_hit95_batch = hit95_b,
            post_pit_batch = pit_b,
        ))
    end
    return rows
end

# ---------------------------------------------------------------------------------------
# Main scoring driver

function main()
    length(ARGS) >= 1 || error("Usage: score.jl <outdir>")
    out = abspath(ARGS[1])
    rungs = parse_rungs()

    say("Loading M15 dataset and M16 archived oracle/prior ensembles...")
    ds_data = deserialize(DATASET_PATH)
    ot  = deserialize(joinpath(M16_ARCHIVE_DIR, "oracle_traj.jls"))
    oi  = deserialize(joinpath(M16_ARCHIVE_DIR, "oracle_int.jls"))
    prt = deserialize(joinpath(M16_ARCHIVE_DIR, "prior_traj.jls"))
    pri = load_int_blocks(M16_ARCHIVE_DIR, "prior_int")

    tt_path = joinpath(out, "thinned_transcripts.jls")
    thinned_tr = isfile(tt_path) ? deserialize(tt_path).transcripts :
                 syn3a_thin_transcripts(Xoshiro(10_20261222), Array{Int, 3}(ds_data.ds.transcripts), SYN3A_M10_PCAP)

    D = length(ds_data.x_true)
    prior_sds = vcat(fill(ds_data.prior_sd, D - 1), 1.0)
    prior_mus = vcat(zeros(D - 1), log(0.2))

    # Precompute oracle population trajectory mean and M16 prior/oracle 53-105 bulk arrays
    S = length(ot.species)
    P = length(ot.panel_syms)
    scored_cols = 54:106
    mu_pop_all = Array{Float64, 2}(undef, S, 105)
    for ti in 1:105, s in 1:S
        vals = Float64[v for v in view(ot.batch_traj_mean, :, s, ti + 1) if isfinite(v)]
        mu_pop_all[s, ti] = isempty(vals) ? NaN : mean(vals)
    end
    Y_prior_53_105  = apply_bulk_noise(prt.traj_mean, prt.sigma_b, P, scored_cols, RNG_BULK_PRIOR_M16)
    Y_oracle_53_105 = apply_bulk_noise(ot.batch_traj_mean, fill(ot.sigma_b_true, ot.b_oracle),
                                       P, scored_cols, RNG_BULK_ORACLE_M16)

    horizon_min = Float64(oi.horizon_min)
    em_pr = extract_int_ensemble("prior",  pri.base_cells, pri.int_cells, horizon_min; boot_seed = RNG_BOOT_M16)
    em_or = extract_int_ensemble("oracle", oi.base_cells,  oi.int_cells,  horizon_min; boot_seed = RNG_BOOT_M16 + 2)

    all_seeds = vcat(
        collect(Int, ds_data.ds.seeds),
        vec(ot.batch_seeds),
        vec(oi.seeds),
        vec(prt.seeds),
        vec(pri.seeds),
    )

    rec_rows = NamedTuple[]
    lvn_rows = NamedTuple[]
    ppc_rows = NamedTuple[]
    f4c_rows = NamedTuple[]
    int_rows = NamedTuple[]
    rung_meta = NamedTuple[]

    for r in rungs
        cfg = syn3a_ladder_rung_config(r)
        rdir = joinpath(out, "rung_$r")
        say("Scoring Rung $r ($(cfg.name): $(cfg.label))...")
        p1 = deserialize(joinpath(rdir, "pass1.jls"))
        lap = deserialize(joinpath(rdir, "laplace.jls"))
        chains = load_chains_in_dir(rdir)

        ref_seeds_r = hasproperty(p1, :all_ref_seeds) ? Int.(p1.all_ref_seeds) : Int.(p1.ref_seeds)
        append!(all_seeds, ref_seeds_r)

        # NUTS convergence diagnostics
        n_chains = length(chains)
        n_draw = size(Array(chains[1].chain), 1)
        A = Array{Float64, 3}(undef, n_draw, n_chains, D)
        for (k, ch) in enumerate(chains)
            A[:, k, :] .= Float64.(Array(ch.chain))
        end
        rhat = MDT.rhat(A)
        ess_bulk = MDT.ess(A; kind = :bulk)
        ess_tail = MDT.ess(A; kind = :tail)
        total_div = sum(ch.n_div_draw for ch in chains)
        X_nuts = reshape(permutedims(A, (1, 2, 3)), n_draw * n_chains, D)
        X_lap = Float64.(lap.lap_draws.samples)

        cmp = syn3a_compare_posteriors(X_lap, X_nuts, ds_data.x_true; prior_sd = prior_sds)

        # Parameter recovery rows for both Laplace & NUTS
        for (method, Xm) in (("laplace", X_lap), ("nuts", X_nuts))
            is_nuts = method == "nuts"
            d2_val = is_nuts ? cmp.d2_nuts : cmp.d2_lap
            n_clamp_m = is_nuts ? 0 : lap.n_clamped
            for j in 1:D
                u = view(Xm, :, j)
                mu_j = mean(u)
                sd_j = std(u)
                q025, q05, q25, q50, q75, q95, q975 = quantile(u, (0.025, 0.05, 0.25, 0.50, 0.75, 0.95, 0.975))
                xt = ds_data.x_true[j]
                pname = j < D ? ds_data.block_names[j] : "log_sigma_b"
                push!(rec_rows, (;
                    rung = r, rung_name = String(cfg.name), rung_label = cfg.label,
                    method, param_idx = j, param = pname, short = SHORT_NAMES[j],
                    prior_mu = prior_mus[j], prior_sd = prior_sds[j], x_true = xt,
                    post_mean = mu_j, post_sd = sd_j, q025, q05, q50, q95, q975,
                    z_truth = sd_j > 0 ? (mu_j - xt) / sd_j : NaN,
                    cov50 = (q25 <= xt <= q75), cov90 = (q05 <= xt <= q95), cov95 = (q025 <= xt <= q975),
                    contraction = 1.0 - (sd_j * sd_j) / (prior_sds[j] * prior_sds[j]),
                    rhat = is_nuts ? rhat[j] : NaN,
                    ess_bulk = is_nuts ? ess_bulk[j] : NaN,
                    ess_tail = is_nuts ? ess_tail[j] : NaN,
                    n_div = is_nuts ? total_div : 0,
                    psis_k = lap.is_res.ps.k,
                    psis_ess = lap.is_res.ps.ess,
                    n_clamped = n_clamp_m,
                    d2 = d2_val,
                ))
            end
        end

        # Laplace vs NUTS rows
        for j in 1:D
            pname = j < D ? ds_data.block_names[j] : "log_sigma_b"
            push!(lvn_rows, (;
                rung = r, rung_name = String(cfg.name), rung_label = cfg.label,
                param_idx = j, param = pname, short = SHORT_NAMES[j],
                mean_lap = cmp.mean_lap[j], sd_lap = cmp.sd_lap[j],
                mean_nuts = cmp.mean_nuts[j], sd_nuts = cmp.sd_nuts[j],
                shift_sd = cmp.shift_sd[j], sd_ratio = cmp.sd_ratio[j],
                w1 = cmp.w1[j], z_lap = cmp.z_lap[j], z_nuts = cmp.z_nuts[j],
                cov50_nuts = cmp.cov50[j], cov90_nuts = cmp.cov90[j], cov95_nuts = cmp.cov95[j],
                contraction_lap = cmp.contraction_lap[j], contraction_nuts = cmp.contraction_nuts[j],
                skew_nuts = cmp.skew_nuts[j], kurt_nuts = cmp.kurt_nuts[j],
                kl_lap_nuts = cmp.kl_lap_nuts, kl_nuts_lap = cmp.kl_nuts_lap,
                d2_lap = cmp.d2_lap, d2_nuts = cmp.d2_nuts,
                psis_k = lap.is_res.ps.k, psis_ess = lap.is_res.ps.ess, n_clamped = lap.n_clamped,
                max_rhat = maximum(rhat), min_ess_bulk = minimum(ess_bulk), min_ess_tail = minimum(ess_tail),
                total_div,
            ))
        end

        push!(rung_meta, (;
            r, cfg, max_rhat = maximum(rhat), min_ess_bulk = minimum(ess_bulk), min_ess_tail = minimum(ess_tail),
            total_div, psis_k = lap.is_res.ps.k, psis_ess = lap.is_res.ps.ess,
            n_clamped = lap.n_clamped, kl_lap_nuts = cmp.kl_lap_nuts, kl_nuts_lap = cmp.kl_nuts_lap,
            d2_lap = cmp.d2_lap, d2_nuts = cmp.d2_nuts,
            med_w1 = median(cmp.w1[1:(D - 1)]), max_w1 = maximum(cmp.w1[1:(D - 1)]),
            med_contr_nuts = median(cmp.contraction_nuts[1:(D - 1)]),
            med_contr_lap  = median(cmp.contraction_lap[1:(D - 1)]),
        ))

        for method in METHODS
            pt = deserialize(joinpath(rdir, "pred_traj_$(method).jls"))
            pi_obj = load_int_blocks(rdir, "pred_int_$(method)")
            append!(all_seeds, vec(Int.(pt.seeds)))
            append!(all_seeds, vec(Int.(pi_obj.seeds)))

            push!(ppc_rows, score_ppc_one(r, cfg, method, pt, ds_data, thinned_tr))
            append!(f4c_rows, score_f4c_one(r, cfg, method, pt, ot, prt, mu_pop_all,
                                            Y_prior_53_105, Y_oracle_53_105))
            append!(int_rows, score_int_one(r, cfg, method, pi_obj, em_pr, em_or, horizon_min))
        end
    end

    # Strict seed disjointness check across all M15, M16, and M10 seed pools
    all(s -> 0 <= s < 1000 * 2^32, all_seeds) || error("Seed out of Syn3A range [0, 1000*2^32)")
    allunique(all_seeds) || error("Seed collision detected across M15/M16/M10 seed pools!")
    say("VERIFIED: allunique across $(length(all_seeds)) seeds (M15 ds.seeds + M16 oracle/prior + M10 pass1/traj/int).")

    # Write TSV outputs
    open(joinpath(out, "f5_parameter_recovery.tsv"), "w") do io
        println(io, join([
            "rung", "rung_name", "rung_label", "method", "param_idx", "param", "short",
            "prior_mu", "prior_sd", "x_true", "post_mean", "post_sd",
            "q025", "q05", "q50", "q95", "q975", "z_truth",
            "cov50", "cov90", "cov95", "contraction",
            "rhat", "ess_bulk", "ess_tail", "n_div", "psis_k", "psis_ess", "n_clamped", "d2",
        ], '\t'))
        for x in rec_rows
            println(io, join([
                string(x.rung), x.rung_name, x.rung_label, x.method, string(x.param_idx), x.param, x.short,
                @sprintf("%.6f", x.prior_mu), @sprintf("%.6f", x.prior_sd), @sprintf("%.6f", x.x_true),
                @sprintf("%.6f", x.post_mean), @sprintf("%.6f", x.post_sd),
                @sprintf("%.6f", x.q025), @sprintf("%.6f", x.q05), @sprintf("%.6f", x.q50),
                @sprintf("%.6f", x.q95), @sprintf("%.6f", x.q975), @sprintf("%.4f", x.z_truth),
                string(x.cov50), string(x.cov90), string(x.cov95), @sprintf("%.6f", x.contraction),
                @sprintf("%.5f", x.rhat), @sprintf("%.1f", x.ess_bulk), @sprintf("%.1f", x.ess_tail),
                string(x.n_div), @sprintf("%.4f", x.psis_k), @sprintf("%.1f", x.psis_ess),
                string(x.n_clamped), @sprintf("%.4f", x.d2),
            ], '\t'))
        end
    end

    open(joinpath(out, "f5_laplace_vs_nuts.tsv"), "w") do io
        println(io, join([
            "rung", "rung_name", "rung_label", "param_idx", "param", "short",
            "mean_lap", "sd_lap", "mean_nuts", "sd_nuts", "shift_sd", "sd_ratio",
            "w1", "z_lap", "z_nuts", "cov50_nuts", "cov90_nuts", "cov95_nuts",
            "contraction_lap", "contraction_nuts", "skew_nuts", "kurt_nuts",
            "kl_lap_nuts", "kl_nuts_lap", "d2_lap", "d2_nuts",
            "psis_k", "psis_ess", "n_clamped", "max_rhat", "min_ess_bulk", "min_ess_tail", "total_div",
        ], '\t'))
        for x in lvn_rows
            println(io, join([
                string(x.rung), x.rung_name, x.rung_label, string(x.param_idx), x.param, x.short,
                @sprintf("%.6f", x.mean_lap), @sprintf("%.6f", x.sd_lap),
                @sprintf("%.6f", x.mean_nuts), @sprintf("%.6f", x.sd_nuts),
                @sprintf("%.4f", x.shift_sd), @sprintf("%.4f", x.sd_ratio),
                @sprintf("%.6f", x.w1), @sprintf("%.4f", x.z_lap), @sprintf("%.4f", x.z_nuts),
                string(x.cov50_nuts), string(x.cov90_nuts), string(x.cov95_nuts),
                @sprintf("%.6f", x.contraction_lap), @sprintf("%.6f", x.contraction_nuts),
                @sprintf("%.4f", x.skew_nuts), @sprintf("%.4f", x.kurt_nuts),
                @sprintf("%.5f", x.kl_lap_nuts), @sprintf("%.5f", x.kl_nuts_lap),
                @sprintf("%.4f", x.d2_lap), @sprintf("%.4f", x.d2_nuts),
                @sprintf("%.4f", x.psis_k), @sprintf("%.1f", x.psis_ess), string(x.n_clamped),
                @sprintf("%.5f", x.max_rhat), @sprintf("%.1f", x.min_ess_bulk), @sprintf("%.1f", x.min_ess_tail),
                string(x.total_div),
            ], '\t'))
        end
    end

    open(joinpath(out, "f5_ppc_summary.tsv"), "w") do io
        println(io, join([
            "rung", "rung_name", "rung_label", "method", "n_draws", "n_cells", "n_ode_fail",
            "bulk_out99_all17", "bulk_out95_all17", "bulk_out90_all17",
            "bulk_out99_obs", "bulk_out95_obs", "bulk_out90_obs", "n_obs_bulk_pts",
            "tx_out99_true", "tx_out90_true", "tx_out99_obs", "tx_out90_obs",
            "expected_99_finite_sample",
        ], '\t'))
        for x in ppc_rows
            println(io, join([
                string(x.rung), x.rung_name, x.rung_label, x.method,
                string(x.n_draws), string(x.n_cells), string(x.n_ode_fail),
                @sprintf("%.5f", x.bulk_out99_all17), @sprintf("%.5f", x.bulk_out95_all17), @sprintf("%.5f", x.bulk_out90_all17),
                @sprintf("%.5f", x.bulk_out99_obs), @sprintf("%.5f", x.bulk_out95_obs), @sprintf("%.5f", x.bulk_out90_obs),
                string(x.n_obs_bulk_pts),
                @sprintf("%.5f", x.tx_out99_true), @sprintf("%.5f", x.tx_out90_true),
                @sprintf("%.5f", x.tx_out99_obs), @sprintf("%.5f", x.tx_out90_obs),
                @sprintf("%.5f", x.expected_99_finite_sample),
            ], '\t'))
        end
    end

    open(joinpath(out, "f5_forward_prediction.tsv"), "w") do io
        println(io, join([
            "rung", "rung_name", "rung_label", "method", "family", "target", "n_species", "n_finite_skill",
            "skill_q25", "skill_median", "skill_q75",
            "prior_cov50", "prior_cov90", "prior_cov95",
            "post_cov50", "post_cov90", "post_cov95", "post_mean_pit", "width90_ratio_med",
        ], '\t'))
        for x in f4c_rows
            println(io, join([
                string(x.rung), x.rung_name, x.rung_label, x.method,
                x.name, x.target, string(x.n_species), string(x.n_finite_skill),
                @sprintf("%.5f", x.skill_q25), @sprintf("%.5f", x.skill_med), @sprintf("%.5f", x.skill_q75),
                @sprintf("%.4f", x.pr50), @sprintf("%.4f", x.pr90), @sprintf("%.4f", x.pr95),
                @sprintf("%.4f", x.po50), @sprintf("%.4f", x.po90), @sprintf("%.4f", x.po95),
                @sprintf("%.4f", x.pit), @sprintf("%.4f", x.width90_ratio_med),
            ], '\t'))
        end
    end

    open(joinpath(out, "f5_intervention_summary.tsv"), "w") do io
        println(io, join([
            "rung", "rung_name", "rung_label", "method", "outcome",
            "oracle_pop_mean", "oracle_pop_se",
            "post_mean", "post_q05", "post_q50", "post_q95",
            "base_collapse_rate", "int_collapse_rate", "base_ode_fail_rate", "int_ode_fail_rate",
            "cens180_base", "cens180_int", "n_clamped", "n_kept", "n_dropped",
            "v_theta", "se_v_theta", "sigma2_int", "se_sigma2_int", "v_total", "mc_share", "boot_s2",
            "vrf_theta", "vrf_total", "ratio_v",
            "crps_prior_pop", "crps_post_pop", "skill_pop",
            "crps_prior_batch", "crps_post_batch", "crps_oracle_batch", "skill_batch",
            "post_hit50_pop", "post_hit90_pop", "post_hit95_pop", "post_pit_pop", "post_z_pop",
            "post_hit50_batch", "post_hit90_batch", "post_hit95_batch", "post_pit_batch",
        ], '\t'))
        for x in int_rows
            println(io, join([
                string(x.rung), x.rung_name, x.rung_label, x.method, x.outcome,
                @sprintf("%.5f", x.oracle_pop_mean), @sprintf("%.5f", x.oracle_pop_se),
                @sprintf("%.5f", x.post_mean), @sprintf("%.5f", x.post_q05), @sprintf("%.5f", x.post_q50), @sprintf("%.5f", x.post_q95),
                @sprintf("%.4f", x.base_collapse_rate), @sprintf("%.4f", x.int_collapse_rate),
                @sprintf("%.4f", x.base_ode_fail_rate), @sprintf("%.4f", x.int_ode_fail_rate),
                @sprintf("%.4f", x.cens180_base), @sprintf("%.4f", x.cens180_int),
                string(x.n_clamped), string(x.n_kept), string(x.n_dropped),
                @sprintf("%.5f", x.v_theta), @sprintf("%.5f", x.se_v_theta),
                @sprintf("%.5f", x.sigma2_int), @sprintf("%.5f", x.se_sigma2_int),
                @sprintf("%.5f", x.v_total), @sprintf("%.5f", x.mc_share), @sprintf("%.5f", x.boot_s2),
                @sprintf("%.5f", x.vrf_theta), @sprintf("%.5f", x.vrf_total), @sprintf("%.4f", x.ratio_v),
                @sprintf("%.5f", x.crps_prior_pop), @sprintf("%.5f", x.crps_post_pop), @sprintf("%.5f", x.skill_pop),
                @sprintf("%.5f", x.crps_prior_batch), @sprintf("%.5f", x.crps_post_batch),
                @sprintf("%.5f", x.crps_oracle_batch), @sprintf("%.5f", x.skill_batch),
                string(x.post_hit50_pop), string(x.post_hit90_pop), string(x.post_hit95_pop),
                @sprintf("%.4f", x.post_pit_pop), @sprintf("%.4f", x.post_z_pop),
                @sprintf("%.4f", x.post_hit50_batch), @sprintf("%.4f", x.post_hit90_batch),
                @sprintf("%.4f", x.post_hit95_batch), @sprintf("%.4f", x.post_pit_batch),
            ], '\t'))
        end
    end

    # Write human-readable ladder_summary.md
    open(joinpath(out, "ladder_summary.md"), "w") do io
        println(io, "# M10 Degradation Ladder — Summary (`score.jl`)\n")
        println(io, "- Scored at: $(Dates.now())")
        println(io, "- Seed disjointness: **PASS** (`$(length(all_seeds))` unique seeds across M15 `ds.seeds`, M16 oracle/prior, and M10 `pass1`/`pred_traj`/`pred_int`)")
        if !isempty(ppc_rows)
            exp99 = ppc_rows[1].expected_99_finite_sample
            println(io, @sprintf("- Note on finite-sample 99%% PPC bands: at `N_PRED_DRAWS = %d`, quantile clipping near the 1st/last order statistic gives an expected baseline exceedance of `~%.1f%%` (`2 / (N + 1)`).",
                                 ppc_rows[1].n_draws, 100 * exp99))
        end

        println(io, "\n## 1. Inference Convergence & Laplace vs NUTS Divergence\n")
        println(io, "| Rung | Regime | Max R̂ | Min Bulk ESS | Div | PSIS `k̂` | `n_clamped` | `D_KL(Lap‖NUTS)` | Med `W₁` | Med Contr (NUTS / Lap) | `D²` (NUTS / Lap) |")
        println(io, "|---:|---|---:|---:|---:|---:|---:|---:|---:|---|---|")
        for m in rung_meta
            @printf(io, "| %d | %s | %.4f | %.0f | %d | %.3f | %d | %.4f | %.4f | %.1f%% / %.1f%% | %.2f / %.2f |\n",
                    m.r, m.cfg.label, m.max_rhat, m.min_ess_bulk, m.total_div,
                    m.psis_k, m.n_clamped, m.kl_lap_nuts, m.med_w1,
                    100 * m.med_contr_nuts, 100 * m.med_contr_lap, m.d2_nuts, m.d2_lap)
        end

        println(io, "\n## 2. Native-Engine 0–52 min PPC Exceedance\n")
        println(io, "| Rung | Method | Bulk >99% (all 17) | Bulk >99% (obs) | mRNA >99% (true) | mRNA >99% (obs) | ODE fails |")
        println(io, "|---:|---|---:|---:|---:|---:|---:|")
        for p in ppc_rows
            @printf(io, "| %d | `%s` | %.2f%% | %.2f%% | %.2f%% | %.2f%% | %d |\n",
                    p.rung, p.method, 100 * p.bulk_out99_all17, 100 * p.bulk_out99_obs,
                    100 * p.tx_out99_true, 100 * p.tx_out99_obs, p.n_ode_fail)
        end

        println(io, "\n## 3. Held-Out 53–105 min CRPS Skill (`Skill_ds` Median)\n")
        println(io, "| Rung | Method | Pools lat (17) | Pools 11-obs | Pools 6-unobs | 455 mRNAs | `CellSA` | `CellV` |")
        println(io, "|---:|---|---:|---:|---:|---:|---:|---:|")
        for r in rungs, method in METHODS
            sub = filter(x -> x.rung == r && x.method == method && x.target == "ds", f4c_rows)
            get_sk(fam) = begin
                idx = findfirst(x -> x.name == fam, sub)
                idx === nothing ? NaN : sub[idx].skill_med
            end
            @printf(io, "| %d | `%s` | %.3f | %.3f | %.3f | %.3f | %.3f | %.3f |\n",
                    r, method,
                    get_sk("pools_latent_linear"), get_sk("pools_11obs_latent_linear"),
                    get_sk("pools_6unobs_latent_linear"), get_sk("mrnas_latent_linear"),
                    get_sk("CellSA_latent"), get_sk("CellV_latent"))
        end

        println(io, "\n## 4. 180 min `CHOLt.Const1@0.55` Intervention (`Delta_T`)\n")
        println(io, "| Rung | Method | Oracle `ΔT` | Post `ΔT` [90% PI] | `VRF_θ` | `VRF_tot` | `Skill_pop` | `n_kept` | Base/Int Coll | ODE fail |")
        println(io, "|---:|---|---:|---|---:|---:|---:|---:|---|---:|")
        for x in filter(y -> y.outcome == "Delta_T", int_rows)
            @printf(io, "| %d | `%s` | %+.2f | %+.2f [%+.2f, %+.2f] | %.1f%% | %.1f%% | %.3f | %d/%d | %.1f%% / %.1f%% | %.2f%% |\n",
                    x.rung, x.method, x.oracle_pop_mean, x.post_mean, x.post_q05, x.post_q95,
                    100 * x.vrf_theta, 100 * x.vrf_total, x.skill_pop,
                    x.n_kept, x.n_kept + x.n_dropped,
                    100 * x.base_collapse_rate, 100 * x.int_collapse_rate,
                    100 * max(x.base_ode_fail_rate, x.int_ode_fail_rate))
        end
    end

    say("Saved all f5_*.tsv files and ladder_summary.md to $out")
end

main()

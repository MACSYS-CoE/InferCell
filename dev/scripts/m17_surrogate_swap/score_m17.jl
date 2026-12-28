#!/usr/bin/env julia
# M17 (KIM-190): Comprehensive scoring of the full-cell surrogate module swap against
# archived M15 (mechanistic NUTS posterior + 0–52 min PPC) and M16 (held-out 53–105 min
# trajectories + 180 min doubling time & CHOLt.Const1@0.55 intervention), plus the
# Structural Misspecification Audit (misspec_ppc).
#
# Usage:
#   julia --project --threads=4 dev/scripts/m17_surrogate_swap/score_m17.jl <outdir>

using InferCell
using InferCell: crps_fair, crps_skill, interval_coverage,
                 doubling_variance_decomposition, variance_reduction_factor,
                 SYN3A_M15_BLOCK, SYN3A_M15_PANEL
using Dates
using Printf
using Random
using Serialization
using Statistics

const M15_ARCHIVE = "/fred/oz022/tkimpson/infercell-m15-archive-2026-12-20"
const M16_ARCHIVE = "/fred/oz022/tkimpson/infercell-m16-2026-12-21"

# Same frozen bulk noise seeds as M16 for paired comparison
const RNG_BULK_PRIOR  = 16_670_001
const RNG_BULK_POST   = 16_670_002
const RNG_BULK_ORACLE = 16_670_003
const RNG_PPC_NOISE   = 17_700_001

const CellOutcome = NamedTuple{(:seed, :q, :failure), Tuple{Int, Float64, Symbol}}
say(s...) = (println(Dates.format(now(), "HH:MM:SS"), "  ", s...); flush(stdout))

function load_traj_blocks(dir, stage_name::String)
    single = joinpath(dir, "$(stage_name).jls")
    isfile(single) && return deserialize(single)
    parts = sort(filter(f -> startswith(basename(f), "$(stage_name)_b") && endswith(f, ".jls"),
                        readdir(dir; join = true)))
    isempty(parts) && error("Missing $stage_name in $dir")
    objs = deserialize.(parts)
    sort!(objs; by = o -> first(o.draw_range))
    return (;
        meta = objs[1].meta,
        stage = objs[1].stage,
        arm_name = hasproperty(objs[1], :arm_name) ? objs[1].arm_name : stage_name,
        draw_range = reduce(vcat, [o.draw_range for o in objs]),
        n_total_draws = objs[1].n_total_draws,
        n_cells = objs[1].n_cells,
        horizon_min = objs[1].horizon_min,
        minutes = objs[1].minutes,
        species = objs[1].species,
        param_names = objs[1].param_names,
        values = reduce(vcat, [o.values for o in objs]),
        sigma_b = reduce(vcat, [o.sigma_b for o in objs]),
        seeds = reduce(hcat, [o.seeds for o in objs]),
        traj_mean = cat((o.traj_mean for o in objs)...; dims = 1),
        traj_sd = cat((o.traj_sd for o in objs)...; dims = 1),
        traj_n_ok = reduce(vcat, [o.traj_n_ok for o in objs]),
        cell_outcomes = reduce(vcat, [o.cell_outcomes for o in objs]),
        elapsed_s = sum(o -> o.elapsed_s, objs),
    )
end

function load_int_blocks(dir, stage_name::String)
    single = joinpath(dir, "$(stage_name).jls")
    isfile(single) && return deserialize(single)
    parts = sort(filter(f -> startswith(basename(f), "$(stage_name)_b") && endswith(f, ".jls"),
                        readdir(dir; join = true)))
    isempty(parts) && error("Missing $stage_name in $dir")
    objs = deserialize.(parts)
    sort!(objs; by = o -> first(o.draw_range))
    return (;
        meta = objs[1].meta,
        stage = objs[1].stage,
        arm_name = hasproperty(objs[1], :arm_name) ? objs[1].arm_name : stage_name,
        draw_range = reduce(vcat, [o.draw_range for o in objs]),
        n_total_draws = objs[1].n_total_draws,
        n_cells = objs[1].n_cells,
        horizon_min = objs[1].horizon_min,
        target = objs[1].target,
        dose = objs[1].dose,
        param_names = objs[1].param_names,
        values = reduce(vcat, [o.values for o in objs]),
        sigma_b = reduce(vcat, [o.sigma_b for o in objs]),
        seeds = reduce(hcat, [o.seeds for o in objs]),
        base_cells = reduce(vcat, [o.base_cells for o in objs]),
        int_cells = reduce(vcat, [o.int_cells for o in objs]),
        elapsed_s = sum(o -> o.elapsed_s, objs),
    )
end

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

# 0–52 min native-engine PPC against M15 dataset ds.bulk (17×52) and ds.transcripts (50×455×52)
function compute_ppc_metrics(label::String, traj_obj, ds_data, rng_seed::Int)
    P = 17
    T = 52
    cols = 2:53
    Y_noisy = apply_bulk_noise(traj_obj.traj_mean, traj_obj.sigma_b, P, cols, rng_seed)
    obs_bulk = ds_data.ds.bulk # 17 × 52
    out99_b = 0; out95_b = 0; out90_b = 0
    lre_b = Float64[]
    out99_per_pool = zeros(Int, P)
    for q in 1:P, ti in 1:T
        draws = filter(isfinite, view(Y_noisy, :, q, ti))
        y = obs_bulk[q, ti]
        q005, q025, q05, q50, q95, q975, q995 = quantile(draws, (0.005, 0.025, 0.05, 0.50, 0.95, 0.975, 0.995))
        if y < q005 || y > q995
            out99_b += 1
            out99_per_pool[q] += 1
        end
        (y < q025 || y > q975) && (out95_b += 1)
        (y < q05 || y > q95) && (out90_b += 1)
        push!(lre_b, abs(log(max(y, 1.0)) - log(max(q50, 1.0))))
    end
    n_bulk = P * T

    # Also check latent bulk mean against ds.latent 50-cell mean (no σ_b masking!)
    obs_lat = dropdims(mean(ds_data.ds.latent[:, 1:P, :]; dims = 1); dims = 1) # 17 × 52
    out99_lat = 0; out90_lat = 0
    for q in 1:P, ti in 1:T
        draws = filter(isfinite, view(traj_obj.traj_mean, :, q, ti + 1))
        y = obs_lat[q, ti]
        q005, q05, q95, q995 = quantile(draws, (0.005, 0.05, 0.95, 0.995))
        (y < q005 || y > q995) && (out99_lat += 1)
        (y < q05 || y > q95) && (out90_lat += 1)
    end

    # Single-cell mRNA population means (455 × 52)
    G = length(ds_data.ds.genes)
    obs_mrna = dropdims(mean(Float64.(ds_data.ds.transcripts); dims = 1); dims = 1) # 455 × 52
    out99_m = 0; out90_m = 0
    mrna_lre = Float64[]
    for g in 1:G, ti in 1:T
        draws = filter(isfinite, view(traj_obj.traj_mean, :, 19 + g, ti + 1))
        y = obs_mrna[g, ti]
        q005, q05, q50, q95, q995 = quantile(draws, (0.005, 0.05, 0.50, 0.95, 0.995))
        (y < q005 || y > q995) && (out99_m += 1)
        (y < q05 || y > q95) && (out90_m += 1)
        push!(mrna_lre, abs(y - q50) / max(y, 0.1))
    end
    n_mrna = G * T
    return (;
        label, n_draws = size(traj_obj.traj_mean, 1),
        bulk_out99_n = out99_b, bulk_out99_pct = 100.0 * out99_b / n_bulk,
        bulk_out95_pct = 100.0 * out95_b / n_bulk,
        bulk_out90_pct = 100.0 * out90_b / n_bulk,
        bulk_med_lre = median(lre_b),
        bulk_out99_per_pool = out99_per_pool,
        lat_out99_pct = 100.0 * out99_lat / n_bulk,
        lat_out90_pct = 100.0 * out90_lat / n_bulk,
        mrna_out99_pct = 100.0 * out99_m / n_mrna,
        mrna_out90_pct = 100.0 * out90_m / n_mrna,
        mrna_med_rel_err = median(mrna_lre),
    )
end

function score_heldout_traj(ot, prt, mod_t, label::String)
    species = ot.species
    P = 17
    scored_cols = 54:106
    Y_prior = apply_bulk_noise(prt.traj_mean, prt.sigma_b, P, scored_cols, RNG_BULK_PRIOR)
    Y_mod   = apply_bulk_noise(mod_t.traj_mean, mod_t.sigma_b, P, scored_cols, RNG_BULK_POST)
    Y_orac  = apply_bulk_noise(ot.batch_traj_mean, fill(ot.sigma_b_true, ot.b_oracle),
                               P, scored_cols, RNG_BULK_ORACLE)
    Y_ds    = view(ot.ds_bulk_full, :, 53:105)

    mu_pop = Array{Float64, 2}(undef, length(species), 53)
    for ti in 1:53, s in 1:length(species)
        vals = filter(isfinite, view(ot.batch_traj_mean, :, s, 53 + ti))
        mu_pop[s, ti] = mean(vals)
    end

    function agg_species(xp_m, xq_m, xo_m, yds_v, mpop_v; log_scale::Bool = false)
        T = length(yds_v)
        trf(v) = log_scale ? log(max(v, 1.0)) : v
        spr_ds = 0.0; spo_ds = 0.0; sor_ds = 0.0
        spr_pop = 0.0; spo_pop = 0.0
        h50_ds = 0; h90_ds = 0; h95_ds = 0
        h50_pop = 0; h90_pop = 0; h95_pop = 0
        pits_ds = Float64[]; wrats = Float64[]
        for ti in 1:T
            xp = trf.(filter(isfinite, view(xp_m, :, ti)))
            xq = trf.(filter(isfinite, view(xq_m, :, ti)))
            xo = xo_m === nothing ? Float64[] : trf.(filter(isfinite, view(xo_m, :, ti)))
            y = trf(yds_v[ti])
            spr_ds += crps_fair(xp, y); spo_ds += crps_fair(xq, y)
            xo_m !== nothing && (sor_ds += crps_fair(xo, y))
            cpr = interval_coverage(xp, y); cpo = interval_coverage(xq, y)
            h50_ds += cpo.hits[1]; h90_ds += cpo.hits[2]; h95_ds += cpo.hits[3]
            push!(pits_ds, cpo.pit)
            (isfinite(cpr.widths[2]) && cpr.widths[2] > 0 && isfinite(cpo.widths[2])) &&
                push!(wrats, cpo.widths[2] / cpr.widths[2])
            if mpop_v !== nothing
                mp = trf(mpop_v[ti])
                spr_pop += crps_fair(xp, mp); spo_pop += crps_fair(xq, mp)
                cpop = interval_coverage(xq, mp)
                h50_pop += cpop.hits[1]; h90_pop += cpop.hits[2]; h95_pop += cpop.hits[3]
            end
        end
        return (;
            skill_ds = xo_m !== nothing ? crps_skill(spo_ds, spr_ds, sor_ds) : NaN,
            skill_pop = mpop_v !== nothing ? crps_skill(spo_pop, spr_pop, 0.0) : NaN,
            cov50_ds = h50_ds / T, cov90_ds = h90_ds / T, cov95_ds = h95_ds / T,
            cov50_pop = h50_pop / T, cov90_pop = h90_pop / T, cov95_pop = h95_pop / T,
            pit_ds = mean(pits_ds),
            w90_ratio = isempty(wrats) ? NaN : median(wrats),
        )
    end

    rows = NamedTuple[]
    # 17 pools latent linear
    r_plat = [agg_species(view(prt.traj_mean, :, s, scored_cols), view(mod_t.traj_mean, :, s, scored_cols),
                          view(ot.batch_traj_mean, :, s, scored_cols), view(ot.ds_traj_mean, s, scored_cols),
                          view(mu_pop, s, :)) for s in 1:P]
    # 17 pools noisy linear
    r_pnoi = [agg_species(view(Y_prior, :, s, :), view(Y_mod, :, s, :), view(Y_orac, :, s, :),
                          view(Y_ds, s, :), nothing) for s in 1:P]
    # CellSA & CellV
    r_sa = [agg_species(view(prt.traj_mean, :, 18, scored_cols), view(mod_t.traj_mean, :, 18, scored_cols),
                        view(ot.batch_traj_mean, :, 18, scored_cols), view(ot.ds_traj_mean, 18, scored_cols),
                        view(mu_pop, 18, :))]
    r_cv = [agg_species(view(prt.traj_mean, :, 19, scored_cols), view(mod_t.traj_mean, :, 19, scored_cols),
                        view(ot.batch_traj_mean, :, 19, scored_cols), view(ot.ds_traj_mean, 19, scored_cols),
                        view(mu_pop, 19, :))]
    # 455 mRNAs
    r_mrna = [agg_species(view(prt.traj_mean, :, 19 + g, scored_cols), view(mod_t.traj_mean, :, 19 + g, scored_cols),
                          view(ot.batch_traj_mean, :, 19 + g, scored_cols), view(ot.ds_traj_mean, 19 + g, scored_cols),
                          view(mu_pop, 19 + g, :)) for g in 1:length(ot.genes_syms)]

    function summ(fam, rs, tgt::Symbol)
        sk = tgt === :ds ? filter(isfinite, [r.skill_ds for r in rs]) : filter(isfinite, [r.skill_pop for r in rs])
        q25, q50, q75 = quantile(sk, (0.25, 0.50, 0.75))
        c50 = mean(r -> tgt === :ds ? r.cov50_ds : r.cov50_pop, rs)
        c90 = mean(r -> tgt === :ds ? r.cov90_ds : r.cov90_pop, rs)
        c95 = mean(r -> tgt === :ds ? r.cov95_ds : r.cov95_pop, rs)
        pit = mean(r -> r.pit_ds, rs)
        wr = median(filter(isfinite, [r.w90_ratio for r in rs]))
        return (; model = label, family = fam, target = String(tgt),
                skill_q25 = q25, skill_med = q50, skill_q75 = q75,
                cov50 = c50, cov90 = c90, cov95 = c95, pit, w90_ratio = wr)
    end
    return [
        summ("pools_latent", r_plat, :ds),
        summ("pools_noisy",  r_pnoi, :ds),
        summ("CellSA",       r_sa,   :ds),
        summ("CellV",        r_cv,   :ds),
        summ("mrnas_latent", r_mrna, :ds),
        summ("mrnas_latent", r_mrna, :pop),
    ]
end

function score_intervention(oi, pri, mod_i, label::String)
    function extract_em(base_draws, int_draws)
        b_min = [Float64[c.q / 60.0 for c in cs if c.failure === :none] for cs in base_draws]
        i_min = [Float64[c.q / 60.0 for c in cs if c.failure === :none] for cs in int_draws]
        d_min = [Float64[(ic[j].q - bc[j].q) / 60.0 for j in eachindex(bc)
                         if bc[j].failure === :none && ic[j].failure === :none]
                 for (bc, ic) in zip(base_draws, int_draws)]
        dec_b = doubling_variance_decomposition(b_min)
        dec_i = doubling_variance_decomposition(i_min)
        dec_d = doubling_variance_decomposition(d_min)
        mu_b = Float64[mean(x) for x in b_min if !isempty(x)]
        mu_i = Float64[mean(x) for x in i_min if !isempty(x)]
        mu_d = Float64[mean(x) for x in d_min if !isempty(x)]
        n_ode = sum(cs -> count(c -> c.failure === :ode_failure || c.failure === :engine_error, cs), base_draws) +
                sum(cs -> count(c -> c.failure === :ode_failure || c.failure === :engine_error, cs), int_draws)
        coll_b = mean(cs -> count(c -> c.failure === :collapsed, cs) / length(cs), base_draws)
        coll_i = mean(cs -> count(c -> c.failure === :collapsed, cs) / length(cs), int_draws)
        return (; dec_b, dec_i, dec_d, mu_b, mu_i, mu_d, n_ode, coll_b, coll_i)
    end
    e_pr = extract_em(pri.base_cells, pri.int_cells)
    e_or = extract_em(oi.base_cells, oi.int_cells)
    e_md = extract_em(mod_i.base_cells, mod_i.int_cells)

    rows = NamedTuple[]
    for (out_nm, pr_d, md_d, or_d, pr_m, md_m, or_m) in (
        ("T_base", e_pr.dec_b, e_md.dec_b, e_or.dec_b, e_pr.mu_b, e_md.mu_b, e_or.mu_b),
        ("T_int",  e_pr.dec_i, e_md.dec_i, e_or.dec_i, e_pr.mu_i, e_md.mu_i, e_or.mu_i),
        ("DeltaT", e_pr.dec_d, e_md.dec_d, e_or.dec_d, e_pr.mu_d, e_md.mu_d, e_or.mu_d),
    )
        vrf = variance_reduction_factor(pr_d, md_d)
        or_pop = mean(or_m)
        c_pr_pop = crps_fair(pr_m, or_pop)
        c_md_pop = crps_fair(md_m, or_pop)
        sk_pop = crps_skill(c_md_pop, c_pr_pop, 0.0)
        # Batch-level skill against the 50 oracle 50-cell batch means
        c_pr_b = mean(crps_fair(pr_m, y) for y in or_m)
        c_md_b = mean(crps_fair(md_m, y) for y in or_m)
        c_or_b = mean(crps_fair(or_m, y) for y in or_m)
        sk_b = crps_skill(c_md_b, c_pr_b, c_or_b)
        cov_pop = interval_coverage(md_m, or_pop)
        cov_b90 = mean(interval_coverage(md_m, y).hits[2] for y in or_m)
        push!(rows, (;
            model = label, outcome = out_nm,
            oracle_mean = or_pop, pred_mean = mean(md_m),
            q05 = cov_pop.lowers[2], q95 = cov_pop.uppers[2],
            v_theta = md_d.v_theta, sigma2_int = md_d.sigma2_int,
            vrf_theta = vrf.vrf_theta, ratio_v = vrf.ratio_v,
            skill_pop = sk_pop, skill_batch = sk_b,
            in90_pop = cov_pop.hits[2], in95_pop = cov_pop.hits[3],
            cov90_batch = cov_b90, n_ode = e_md.n_ode,
            coll_b = e_md.coll_b, coll_i = e_md.coll_i,
        ))
    end
    return rows
end

function main()
    length(ARGS) >= 1 || error("Usage: score_m17.jl <outdir>")
    out = abspath(ARGS[1])
    ds_data = deserialize(joinpath(M15_ARCHIVE, "dataset.jls"))
    ot  = deserialize(joinpath(M16_ARCHIVE, "oracle_traj.jls"))
    oi  = deserialize(joinpath(M16_ARCHIVE, "oracle_int.jls"))
    prt = load_traj_blocks(M16_ARCHIVE, "prior_traj")
    pri = load_int_blocks(M16_ARCHIVE, "prior_int")
    pot = load_traj_blocks(M16_ARCHIVE, "post_traj")
    poi = load_int_blocks(M16_ARCHIVE, "post_int")

    sut = load_traj_blocks(out, "surr_traj")
    sui = load_int_blocks(out, "surr_int")
    mis = load_traj_blocks(out, "misspec_ppc")

    say("Scoring 0–52 min native-engine PPC (mechanistic vs primary surrogate vs misspecified surrogate)...")
    ppc_mech = compute_ppc_metrics("mechanistic_m15", pot, ds_data, RNG_PPC_NOISE)
    ppc_surr = compute_ppc_metrics("surrogate_$(sut.arm_name)", sut, ds_data, RNG_PPC_NOISE)
    ppc_mis  = compute_ppc_metrics("misspec_$(mis.arm_name)", mis, ds_data, RNG_PPC_NOISE + 1)

    open(joinpath(out, "ppc_audit.tsv"), "w") do io
        println(io, "arm\tn_draws\tbulk_out99_n\tbulk_out99_pct\tbulk_out95_pct\tbulk_out90_pct\t" *
                    "bulk_med_lre\tlat_out99_pct\tlat_out90_pct\tmrna_out99_pct\tmrna_out90_pct\tmrna_med_rel_err")
        for r in (ppc_mech, ppc_surr, ppc_mis)
            @printf(io, "%s\t%d\t%d\t%.3f\t%.3f\t%.3f\t%.4f\t%.3f\t%.3f\t%.3f\t%.3f\t%.4f\n",
                    r.label, r.n_draws, r.bulk_out99_n, r.bulk_out99_pct, r.bulk_out95_pct,
                    r.bulk_out90_pct, r.bulk_med_lre, r.lat_out99_pct, r.lat_out90_pct,
                    r.mrna_out99_pct, r.mrna_out90_pct, r.mrna_med_rel_err)
        end
    end

    say("Scoring held-out 53–105 min forward trajectories (mechanistic vs primary surrogate)...")
    f4c_mech = score_heldout_traj(ot, prt, pot, "mechanistic_m15")
    f4c_surr = score_heldout_traj(ot, prt, sut, "surrogate_$(sut.arm_name)")
    open(joinpath(out, "f6_traj_comparison.tsv"), "w") do io
        println(io, "model\tfamily\ttarget\tskill_q25\tskill_median\tskill_q75\tcov50\tcov90\tcov95\tpit\tw90_ratio")
        for r in vcat(f4c_mech, f4c_surr)
            @printf(io, "%s\t%s\t%s\t%.5f\t%.5f\t%.5f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\n",
                    r.model, r.family, r.target, r.skill_q25, r.skill_med, r.skill_q75,
                    r.cov50, r.cov90, r.cov95, r.pit, r.w90_ratio)
        end
    end

    say("Scoring 180 min doubling time & CHOLt@0.55 intervention (mechanistic vs primary surrogate)...")
    f4d_mech = score_intervention(oi, pri, poi, "mechanistic_m15")
    f4d_surr = score_intervention(oi, pri, sui, "surrogate_$(sui.arm_name)")
    open(joinpath(out, "f6_int_comparison.tsv"), "w") do io
        println(io, "model\toutcome\toracle_mean\tpred_mean\tq05\tq95\tv_theta\tsigma2_int\t" *
                    "vrf_theta\tratio_v\tskill_pop\tskill_batch\tin90_pop\tin95_pop\tcov90_batch\tn_ode\tcoll_b\tcoll_i")
        for r in vcat(f4d_mech, f4d_surr)
            @printf(io, "%s\t%s\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.5f\t%.2f\t%.5f\t%.5f\t%s\t%s\t%.4f\t%d\t%.4f\t%.4f\n",
                    r.model, r.outcome, r.oracle_mean, r.pred_mean, r.q05, r.q95,
                    r.v_theta, r.sigma2_int, r.vrf_theta, r.ratio_v, r.skill_pop, r.skill_batch,
                    r.in90_pop, r.in95_pop, r.cov90_batch, r.n_ode, r.coll_b, r.coll_i)
        end
    end

    open(joinpath(out, "score_m17.md"), "w") do io
        println(io, "# M17 Stage 3: Surrogate vs Mechanistic Forward Prediction & Misspecification Audit\n")
        println(io, "## 1. Native-Engine 0–52 min PPC & Structural Misspecification Audit\n")
        println(io, "| Arm | Draws | Bulk >99% (n/884) | Bulk >95% | Bulk >90% | Latent >99% | mRNA >99% | mRNA >90% |")
        println(io, "|---|---:|---:|---:|---:|---:|---:|---:|")
        for r in (ppc_mech, ppc_surr, ppc_mis)
            @printf(io, "| `%s` | %d | **`%.2f%%`** (%d) | %.2f%% | %.2f%% | **`%.2f%%`** | **`%.2f%%`** | %.2f%% |\n",
                    r.label, r.n_draws, r.bulk_out99_pct, r.bulk_out99_n,
                    r.bulk_out95_pct, r.bulk_out90_pct, r.lat_out99_pct,
                    r.mrna_out99_pct, r.mrna_out90_pct)
        end
        println(io, "\n## 2. Held-Out 53–105 min Forward Prediction (F4C Metric)\n")
        println(io, "| Family | Target | Mech Skill | Surr Skill | Δ Skill | Mech Cov90 | Surr Cov90 |")
        println(io, "|---|---|---:|---:|---:|---:|---:|")
        for (rm, rs) in zip(f4c_mech, f4c_surr)
            @printf(io, "| `%s` | `%s` | %.4f | %.4f | %+.4f | %.1f%% | %.1f%% |\n",
                    rm.family, rm.target, rm.skill_med, rs.skill_med,
                    rs.skill_med - rm.skill_med, 100 * rm.cov90, 100 * rs.cov90)
        end
        println(io, "\n## 3. 180 min Doubling Time & `CHOLt.Const1@0.55` Intervention (F4D Metric)\n")
        println(io, "| Outcome | Oracle | Mech Mean [90% PI] | Surr Mean [90% PI] | Mech `VRF_θ` | Surr `VRF_θ` | Mech `Skill_batch` | Surr `Skill_batch` |")
        println(io, "|---|---:|---|---|---:|---:|---:|---:|")
        for (rm, rs) in zip(f4d_mech, f4d_surr)
            @printf(io, "| `%s` | %.2f | %.2f `[%.2f, %.2f]` | %.2f `[%.2f, %.2f]` | %.4f | %.4f | %.4f | %.4f |\n",
                    rm.outcome, rm.oracle_mean,
                    rm.pred_mean, rm.q05, rm.q95,
                    rs.pred_mean, rs.q05, rs.q95,
                    rm.vrf_theta, rs.vrf_theta, rm.skill_batch, rs.skill_batch)
        end
    end
    say("Saved ppc_audit.tsv, f6_traj_comparison.tsv, f6_int_comparison.tsv, score_m17.md")
end

main()

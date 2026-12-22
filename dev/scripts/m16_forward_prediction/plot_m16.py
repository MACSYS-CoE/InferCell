#!/usr/bin/env python3
"""Generate publication-quality M16 figures F4C (held-out trajectory prediction) and
F4D (doubling-time & intervention uncertainty decomposition)."""
import csv
import math
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def load_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _f(val):
    try:
        x = float(val)
        return x
    except (TypeError, ValueError):
        return float("nan")


def plot_f4c(outdir, figdir):
    traj_rows = load_tsv(os.path.join(outdir, "f4c_trajectories.tsv"))
    pool_rows = load_tsv(os.path.join(outdir, "f4c_pools_summary.tsv"))
    mrna_rows = load_tsv(os.path.join(outdir, "f4c_mrna_summary.tsv"))
    overall_rows = load_tsv(os.path.join(outdir, "f4c_overall.tsv"))

    # Index latent trajectories by species
    lat_by_sp = {}
    noisy_by_sp = {}
    for r in traj_rows:
        sp = r["species"]
        target = lat_by_sp if r["stream"] == "latent" else noisy_by_sp
        target.setdefault(sp, []).append(r)

    pool_lat_map = {r["species"]: r for r in pool_rows if r["stream"] == "latent" and r["scale"] == "linear"}
    pool_noisy_map = {r["species"]: r for r in pool_rows if r["stream"] == "noisy_bulk" and r["scale"] == "linear"}

    # Representative 6 species for F4C top grid
    rep_species = ["CellSA", "CellV", "M_atp_c", "M_fdp_c", "M_chsterol_c", "M_fa_c"]
    rep_titles = {
        "CellSA": "Surface area (CellSA)",
        "CellV": "Cell volume (CellV)",
        "M_atp_c": "ATP (M_atp_c)",
        "M_fdp_c": "FBP (M_fdp_c)",
        "M_chsterol_c": "Cholesterol (M_chsterol_c)",
        "M_fa_c": "Fatty acid (M_fa_c)",
    }
    rep_units = {
        "CellSA": "nm²",
        "CellV": "10⁻¹⁹ L",
    }

    fig = plt.figure(figsize=(14.5, 9.2), constrained_layout=True)
    gs = fig.add_gridspec(3, 3, height_ratios=[1.0, 1.0, 1.08])

    for idx, sp in enumerate(rep_species):
        ax = fig.add_subplot(gs[idx // 3, idx % 3])
        rows = lat_by_sp[sp]
        t = np.array([int(r["minute"]) for r in rows])
        yds = np.array([_f(r["y_ds"]) for r in rows])
        mpop = np.array([_f(r["mu_pop"]) for r in rows])
        pr05 = np.array([_f(r["prior_q05"]) for r in rows])
        pr95 = np.array([_f(r["prior_q95"]) for r in rows])
        po05 = np.array([_f(r["post_q05"]) for r in rows])
        po50 = np.array([_f(r["post_q50"]) for r in rows])
        po95 = np.array([_f(r["post_q95"]) for r in rows])

        ax.axvspan(0, 52, color="#edf2f7", alpha=0.75, zorder=0)
        ax.axvline(52, color="#4a5568", linestyle="--", linewidth=1.1, zorder=2)

        ax.fill_between(t, pr05, pr95, color="#cbd5e0", alpha=0.55, label="Prior 90% PI")
        ax.fill_between(t, po05, po95, color="#63b3ed", alpha=0.50, label="Posterior 90% PI")
        ax.plot(t, po50, color="#2b6cb0", linewidth=1.6, label="Posterior median")
        ax.plot(t, mpop, color="#1a202c", linewidth=1.3, linestyle="-.", label="Oracle pop. mean μ(θ*)")
        ax.plot(t[t <= 52], yds[t <= 52], color="#718096", linewidth=1.2, label="ds.seeds (0–52 min)")
        ax.plot(t[t >= 52], yds[t >= 52], color="#c53030", linewidth=1.6, label="Held-out ds.seeds (53–105)")

        pinfo = pool_lat_map[sp]
        sk_ds = _f(pinfo["skill_ds"])
        sk_pop = _f(pinfo["skill_pop"])
        ax.set_title(f"{rep_titles.get(sp, sp)}", fontsize=10, fontweight="bold")
        ax.text(0.03, 0.96,
                f"Skill(ds) = {sk_ds:.2f}\nSkill(pop) = {sk_pop:.2f}",
                transform=ax.transAxes, va="top", ha="left", fontsize=8,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cbd5e0", alpha=0.9))
        ax.set_xlim(0, 105)
        ax.set_ylabel(rep_units.get(sp, "50-cell mean (counts)"), fontsize=8.5)
        ax.set_xlabel("Time (min)", fontsize=8.5)
        ax.tick_params(labelsize=8)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        if idx == 0:
            ax.legend(loc="lower right", fontsize=7.0, frameon=True)

    # Bottom Panel 1: Per-species time-aggregated Skill_species distributions
    ax_sk = fig.add_subplot(gs[2, 0])
    skill_groups = [
        ("Pools\nlatent\n(vs ds)", [ _f(r["skill_ds"]) for r in pool_rows if r["family"] == "pool" and r["stream"] == "latent" and r["scale"] == "linear" ], "#2b6cb0"),
        ("Pools\nlatent\n(vs pop)", [ _f(r["skill_pop"]) for r in pool_rows if r["family"] == "pool" and r["stream"] == "latent" and r["scale"] == "linear" ], "#3182ce"),
        ("Pools\nlog-lat\n(vs ds)", [ _f(r["skill_ds"]) for r in pool_rows if r["family"] == "pool" and r["stream"] == "latent" and r["scale"] == "log" ], "#4299e1"),
        ("Pools\nnoisy\n(vs ds)", [ _f(r["skill_ds"]) for r in pool_rows if r["family"] == "pool" and r["stream"] == "noisy_bulk" and r["scale"] == "linear" ], "#718096"),
        ("455 mRNAs\nlatent\n(vs ds)", [ _f(r["skill_ds"]) for r in mrna_rows ], "#38a169"),
        ("455 mRNAs\nlatent\n(vs pop)", [ _f(r["skill_pop"]) for r in mrna_rows ], "#2f855a"),
    ]
    labels_sk = []
    for pos, (lbl, vals, col) in enumerate(skill_groups, start=1):
        arr = np.array([v for v in vals if math.isfinite(v)])
        labels_sk.append(lbl)
        if len(arr) == 0:
            continue
        q25, q50, q75 = np.percentile(arr, [25, 50, 75])
        ax_sk.boxplot([arr], positions=[pos], widths=0.45, showfliers=False,
                      patch_artist=True,
                      boxprops=dict(facecolor=col, alpha=0.45, edgecolor=col),
                      medianprops=dict(color="#1a202c", linewidth=2.0),
                      whiskerprops=dict(color=col), capprops=dict(color=col))
        if len(arr) <= 25:
            rng = np.random.default_rng(1600 + pos)
            ax_sk.scatter(pos + rng.uniform(-0.12, 0.12, len(arr)), arr,
                          s=14, color=col, alpha=0.85, zorder=4)
        ax_sk.text(pos, min(1.07, max(0.05, q75 + 0.03)), f"{q50:.2f}", ha="center", va="bottom",
                   fontsize=7.5, fontweight="bold",
                   bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.75))
    ax_sk.axhline(0.0, color="#a0aec0", linestyle=":", linewidth=1.0)
    ax_sk.set_xticks(range(1, len(skill_groups) + 1))
    ax_sk.set_xticklabels(labels_sk, fontsize=7.5)
    ax_sk.set_ylim(-0.30, 1.18)
    ax_sk.set_ylabel(r"Time-aggregated $\mathrm{Skill}_{\mathrm{species}}$ (53–105 min)", fontsize=8.5)
    ax_sk.set_title("Per-Species CRPS Skill (Median & IQR)", fontsize=10, fontweight="bold")
    ax_sk.spines["top"].set_visible(False)
    ax_sk.spines["right"].set_visible(False)

    # Bottom Panel 2: Empirical Coverage Calibration (50% / 90% / 95%)
    ax_cov = fig.add_subplot(gs[2, 1])
    nom = np.array([0.50, 0.90, 0.95])
    ax_cov.plot([0.4, 1.0], [0.4, 1.0], color="#4a5568", linestyle="--", linewidth=1.1, label="Ideal")
    ov_map = {(r["family"], r["target"]): r for r in overall_rows}
    cov_specs = [
        ("pools_latent_linear", "ds", "Pools latent (ds)", "#2b6cb0", "o"),
        ("pools_noisy_linear", "ds", "Pools noisy bulk (ds)", "#718096", "s"),
        ("mrnas_latent_linear", "ds", "455 mRNAs latent (ds)", "#38a169", "^"),
        ("mrnas_latent_linear", "pop", "455 mRNAs latent (pop)", "#2f855a", "D"),
    ]
    for fam, tgt, lbl, col, mk in cov_specs:
        if (fam, tgt) not in ov_map:
            continue
        r = ov_map[(fam, tgt)]
        po_cov = np.array([_f(r["post_cov50"]), _f(r["post_cov90"]), _f(r["post_cov95"])])
        ax_cov.plot(nom, po_cov, marker=mk, color=col, linewidth=1.6, markersize=6, label=f"Post: {lbl}")
    # Also plot prior pools latent for contrast
    if ("pools_latent_linear", "ds") in ov_map:
        r = ov_map[("pools_latent_linear", "ds")]
        pr_cov = np.array([_f(r["prior_cov50"]), _f(r["prior_cov90"]), _f(r["prior_cov95"])])
        ax_cov.plot(nom, pr_cov, marker="o", linestyle=":", color="#a0aec0", linewidth=1.4, label="Prior: Pools latent (ds)")

    ax_cov.set_xlim(0.45, 0.98)
    ax_cov.set_ylim(0.25, 1.02)
    ax_cov.set_xlabel("Nominal Interval Level", fontsize=8.5)
    ax_cov.set_ylabel("Empirical Coverage (53–105 min)", fontsize=8.5)
    ax_cov.set_title("Held-Out Predictive Interval Calibration", fontsize=10, fontweight="bold")
    ax_cov.legend(loc="lower right", fontsize=7.0, frameon=True)
    ax_cov.spines["top"].set_visible(False)
    ax_cov.spines["right"].set_visible(False)

    # Bottom Panel 3: Held-out PIT Histogram
    ax_pit = fig.add_subplot(gs[2, 2])
    pit_lat = [_f(r["post_pit_ds"]) for r in traj_rows if r["stream"] == "latent" and r["scored"] == "true" and math.isfinite(_f(r["post_pit_ds"]))]
    pit_noisy = [_f(r["post_pit_ds"]) for r in traj_rows if r["stream"] == "noisy_bulk" and r["scored"] == "true" and math.isfinite(_f(r["post_pit_ds"]))]
    bins = np.linspace(0.0, 1.0, 11)
    ax_pit.hist(pit_lat, bins=bins, density=True, color="#2b6cb0", alpha=0.55, edgecolor="white", label=f"Latent 19 species (n={len(pit_lat)})")
    ax_pit.hist(pit_noisy, bins=bins, density=True, color="#718096", alpha=0.45, edgecolor="white", histtype="stepfilled", label=f"Noisy 17 pools (n={len(pit_noisy)})")
    ax_pit.axhline(1.0, color="#1a202c", linestyle="--", linewidth=1.1, label="Uniform(0,1)")
    ax_pit.set_xlim(0.0, 1.0)
    ax_pit.set_xlabel("Empirical PIT (53–105 min vs ds.seeds)", fontsize=8.5)
    ax_pit.set_ylabel("Density", fontsize=8.5)
    ax_pit.set_title("Held-Out PIT Calibration", fontsize=10, fontweight="bold")
    ax_pit.legend(loc="upper center", fontsize=7.2, frameon=True)
    ax_pit.spines["top"].set_visible(False)
    ax_pit.spines["right"].set_visible(False)

    fig.suptitle("F4C: Out-of-Sample Full-Cell Trajectory Prediction (53–105 min Held-Out Window)",
                 fontsize=12.5, fontweight="bold")
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(figdir, f"f4c_forward_prediction.{ext}"), dpi=200)
    plt.close(fig)

    # Supplementary: All 17 pools + CellSA + CellV on 0–105 min (latent)
    all_sp = ["CellSA", "CellV"] + [sp for sp in lat_by_sp if sp not in ("CellSA", "CellV")]
    ncols = 4
    nrows = math.ceil(len(all_sp) / ncols)
    fig2, axes2 = plt.subplots(nrows, ncols, figsize=(14.5, 2.35 * nrows), constrained_layout=True)
    axes_flat = axes2.ravel()
    for idx, sp in enumerate(all_sp):
        ax = axes_flat[idx]
        rows = lat_by_sp[sp]
        t = np.array([int(r["minute"]) for r in rows])
        yds = np.array([_f(r["y_ds"]) for r in rows])
        mpop = np.array([_f(r["mu_pop"]) for r in rows])
        pr05 = np.array([_f(r["prior_q05"]) for r in rows])
        pr95 = np.array([_f(r["prior_q95"]) for r in rows])
        po05 = np.array([_f(r["post_q05"]) for r in rows])
        po50 = np.array([_f(r["post_q50"]) for r in rows])
        po95 = np.array([_f(r["post_q95"]) for r in rows])
        ax.axvspan(0, 52, color="#edf2f7", alpha=0.7)
        ax.axvline(52, color="#4a5568", linestyle="--", linewidth=0.9)
        ax.fill_between(t, pr05, pr95, color="#cbd5e0", alpha=0.5, label="Prior 90% PI")
        ax.fill_between(t, po05, po95, color="#63b3ed", alpha=0.5, label="Post 90% PI")
        ax.plot(t, po50, color="#2b6cb0", linewidth=1.2, label="Post median")
        ax.plot(t, mpop, color="#1a202c", linewidth=1.0, linestyle="-.", label="Oracle μ(θ*)")
        ax.plot(t[t >= 52], yds[t >= 52], color="#c53030", linewidth=1.2, label="ds.seeds (53–105)")
        ax.plot(t[t <= 52], yds[t <= 52], color="#718096", linewidth=1.0)
        sk_ds = _f(pool_lat_map[sp]["skill_ds"])
        ax.set_title(f"{sp} (Skill={sk_ds:.2f})", fontsize=8.5, fontweight="bold")
        ax.tick_params(labelsize=7.5)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        if idx + ncols >= len(all_sp):
            ax.set_xlabel("Time (min)", fontsize=8)
    for idx in range(len(all_sp), len(axes_flat)):
        ax = axes_flat[idx]
        ax.axis("off")
        if idx == len(all_sp):
            h, l = axes_flat[0].get_legend_handles_labels()
            ax.legend(h, l, loc="center left", fontsize=8.5, frameon=True)
    fig2.suptitle("Supplementary: All 19 Macro Species (17 Bulk Pools + CellSA/CellV, 0–105 min Latent)",
                  fontsize=11.5, fontweight="bold")
    for ext in ("pdf", "png"):
        fig2.savefig(os.path.join(figdir, f"f4c_all_pools.{ext}"), dpi=200)
    plt.close(fig2)


def plot_f4d(outdir, figdir):
    sum_rows = load_tsv(os.path.join(outdir, "f4d_summary.tsv"))
    draw_rows = load_tsv(os.path.join(outdir, "f4d_draws.tsv"))

    by_out = {r["outcome"]: r for r in sum_rows}
    by_ens = {"prior": [], "post": [], "oracle": []}
    for r in draw_rows:
        by_ens[r["ensemble"]].append(r)

    def col_arr(ens, key):
        arr = np.array([_f(r[key]) for r in by_ens[ens]])
        return arr[np.isfinite(arr)]

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.8), constrained_layout=True)

    # Panel A: T_base and T_int predictive distributions (Prior vs Posterior vs Oracle)
    ax = axes[0]
    pr_b = col_arr("prior", "mu_base"); po_b = col_arr("post", "mu_base"); or_b = col_arr("oracle", "mu_base")
    pr_i = col_arr("prior", "mu_int");  po_i = col_arr("post", "mu_int");  or_i = col_arr("oracle", "mu_int")

    lo_a = min(pr_b.min(), po_b.min(), pr_i.min(), po_i.min()) - 3.0
    hi_a = max(pr_b.max(), po_b.max(), pr_i.max(), po_i.max()) + 3.0
    bins_a = np.linspace(lo_a, hi_a, 34)

    ax.hist(pr_b, bins=bins_a, density=True, color="#a0aec0", alpha=0.45, edgecolor="white", label="Prior: Baseline")
    ax.hist(pr_i, bins=bins_a, density=True, color="#cbd5e0", alpha=0.45, edgecolor="#4a5568", hatch="//", label="Prior: CHOLt@0.55")
    ax.hist(po_b, bins=bins_a, density=True, color="#2b6cb0", alpha=0.65, edgecolor="white", label="Posterior: Baseline")
    ax.hist(po_i, bins=bins_a, density=True, color="#dd6b20", alpha=0.65, edgecolor="white", label="Posterior: CHOLt@0.55")

    t_b_pop = _f(by_out["T_base"]["oracle_pop_mean"])
    t_i_pop = _f(by_out["T_int"]["oracle_pop_mean"])
    ax.axvline(t_b_pop, color="#1a365d", linestyle="--", linewidth=1.8, label=f"Oracle Base = {t_b_pop:.1f} min")
    ax.axvline(t_i_pop, color="#9c4221", linestyle="--", linewidth=1.8, label=f"Oracle Int = {t_i_pop:.1f} min")
    ax.annotate("", xy=(t_i_pop, ax.get_ylim()[1] * 0.85 if ax.get_ylim()[1] > 0 else 0.15),
                xytext=(t_b_pop, ax.get_ylim()[1] * 0.85 if ax.get_ylim()[1] > 0 else 0.15),
                arrowprops=dict(arrowstyle="->", color="#1a202c", lw=1.6))
    ax.set_xlabel("50-Cell Mean Doubling Time (min)", fontsize=9.5)
    ax.set_ylabel("Predictive Density", fontsize=9.5)
    ax.set_title("A. Baseline vs. CHOLt.Const1@0.55", fontsize=10.5, fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.0, frameon=True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Panel B: Paired intervention effect ΔT = T_int - T_base
    ax = axes[1]
    pr_d = col_arr("prior", "mu_dt"); po_d = col_arr("post", "mu_dt"); or_d = col_arr("oracle", "mu_dt")
    lo_b = min(pr_d.min(), po_d.min(), or_d.min()) - 2.0
    hi_b = max(pr_d.max(), po_d.max(), or_d.max()) + 2.0
    bins_b = np.linspace(lo_b, hi_b, 28)

    ax.hist(pr_d, bins=bins_b, density=True, color="#a0aec0", alpha=0.50, edgecolor="white", label="Prior ΔT")
    ax.hist(po_d, bins=bins_b, density=True, color="#38a169", alpha=0.65, edgecolor="white", label="Posterior ΔT")
    ax.hist(or_d, bins=bins_b, density=True, color="#e53e3e", alpha=0.25, edgecolor="#c53030", linewidth=1.0, label="Oracle 50-cell batches")
    dt_pop = _f(by_out["Delta_T"]["oracle_pop_mean"])
    dt_q05 = _f(by_out["Delta_T"]["post_q05"])
    dt_q95 = _f(by_out["Delta_T"]["post_q95"])
    ax.axvline(dt_pop, color="#c53030", linewidth=2.0, label=f"Oracle ΔT = {dt_pop:+.2f} min")
    ax.axvspan(dt_q05, dt_q95, color="#38a169", alpha=0.14)
    sk_pop = _f(by_out["Delta_T"]["skill_pop"])
    sk_bat = _f(by_out["Delta_T"]["skill_batch"])
    ax.text(0.04, 0.96,
            f"Post ΔT: {_f(by_out['Delta_T']['post_mean']):+.2f} min\n"
            f"90% PI: [{dt_q05:+.2f}, {dt_q95:+.2f}]\n"
            f"Skill(pop) = {sk_pop:.3f}\n"
            f"Skill(50-cell) = {sk_bat:.3f}",
            transform=ax.transAxes, va="top", ha="left", fontsize=8,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cbd5e0", alpha=0.92))
    ax.set_xlabel(r"Paired Shift $\Delta T = T_{\mathrm{int}} - T_{\mathrm{base}}$ (min)", fontsize=9.5)
    ax.set_ylabel("Predictive Density", fontsize=9.5)
    ax.set_title("B. Paired Intervention Effect (ΔT)", fontsize=10.5, fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.2, frameon=True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Panel C: Stacked Variance Decomposition (V_θ + σ²_int) across Prior -> Posterior -> Intrinsic
    ax = axes[2]
    outcomes = [("T_base", r"$T_{\mathrm{base}}$"), ("T_int", r"$T_{\mathrm{int}}$"), ("Delta_T", r"$\Delta T$")]
    x_positions = []
    x_labels = []
    v_theta_vals = []
    sig2_vals = []
    vtot_errs = []

    group_gap = 0.8
    cursor = 0.0
    vrf_annotations = []
    for oname, otex in outcomes:
        row = by_out[oname]
        xs = [cursor, cursor + 1.0, cursor + 2.0]
        x_positions.extend(xs)
        x_labels.extend([f"{otex}\nPrior", f"{otex}\nPost", f"{otex}\nIntrinsic"])

        vt_pr, s2_pr = _f(row["prior_v_theta"]), _f(row["prior_sigma2_int"])
        vt_po, s2_po = _f(row["post_v_theta"]),  _f(row["post_sigma2_int"])
        vt_or, s2_or = 0.0, _f(row["oracle_sigma2_int"])
        v_theta_vals.extend([vt_pr, vt_po, vt_or])
        sig2_vals.extend([s2_pr, s2_po, s2_or])

        se_pr = math.hypot(_f(row["prior_se_v_theta"]), _f(row["prior_se_sigma2_int"]))
        se_po = math.hypot(_f(row["post_se_v_theta"]),  _f(row["post_se_sigma2_int"]))
        se_or = _f(row["oracle_se_sigma2_int"])
        vtot_errs.extend([se_pr, se_po, se_or])

        vrf_t = _f(row["vrf_theta"])
        vrf_tot = _f(row["vrf_total"])
        vrf_annotations.append((cursor + 1.35, max(vt_po + s2_po + se_po, s2_or + se_or), vrf_t, vrf_tot))
        cursor += 3.0 + group_gap

    xs_arr = np.array(x_positions)
    vt_arr = np.array(v_theta_vals)
    s2_arr = np.array(sig2_vals)
    err_arr = np.array(vtot_errs)

    ax.bar(xs_arr, s2_arr, width=0.72, color="#90cdf4", edgecolor="#2b6cb0", linewidth=0.8,
           label=r"Intrinsic cell noise ($\hat{\sigma}^2_{\mathrm{int}}$)")
    ax.bar(xs_arr, vt_arr, bottom=s2_arr, width=0.72, color="#2b6cb0", edgecolor="#1a365d", linewidth=0.8,
           label=r"Parameter uncertainty ($\hat{V}_\theta$)")
    ax.errorbar(xs_arr, s2_arr + vt_arr, yerr=err_arr, fmt="none", ecolor="#1a202c", elinewidth=1.0, capsize=3)

    ymax = max(s2_arr + vt_arr + err_arr)
    for xmid, ytop, vrf_t, vrf_tot in vrf_annotations:
        ax.text(xmid, ytop + 0.04 * ymax,
                f"VRF$_\\theta$={100*vrf_t:.1f}%\nVRF$_{{\\mathrm{{tot}}}}$={100*vrf_tot:.1f}%",
                ha="center", va="bottom", fontsize=7.5, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#cbd5e0", alpha=0.88))

    ax.set_xticks(xs_arr)
    ax.set_xticklabels(x_labels, fontsize=7.5)
    ax.set_ylim(0, ymax * 1.24)
    ax.set_ylabel(r"Variance ($\mathrm{min}^2$)", fontsize=9.5)
    ax.set_title("C. Total Variance Budget & Reduction", fontsize=10.5, fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.5, frameon=True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.suptitle(r"F4D: Doubling-Time & Intervention Uncertainty Decomposition (180 min Horizon, $n_{\mathrm{cells}}=50$)",
                 fontsize=12.5, fontweight="bold")
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(figdir, f"f4d_uncertainty_budget.{ext}"), dpi=200)
    plt.close(fig)


def main():
    if len(sys.argv) < 2:
        print("Usage: plot_m16.py <outdir> [figdir]", file=sys.stderr)
        sys.exit(1)
    outdir = sys.argv[1]
    figdir = sys.argv[2] if len(sys.argv) >= 3 else os.path.join(outdir, "figures")
    os.makedirs(figdir, exist_ok=True)
    plot_f4c(outdir, figdir)
    plot_f4d(outdir, figdir)
    print(f"Saved M16 figures to {figdir}")


if __name__ == "__main__":
    main()

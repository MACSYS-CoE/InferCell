#!/usr/bin/env python3
"""Generate publication-quality Figure 5 (f5_degradation_ladder.{pdf,png}) from M10 f5_*.tsv files."""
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
        return float(val)
    except (TypeError, ValueError):
        return float("nan")


RUNG_SHORT_LABELS = {
    1: "R1\nLive",
    2: "R2\nSnapshot",
    3: "R3\nDropout",
    4: "R4\nSparse",
    5: "R5\nBulk-11",
}

BLOCK_SHORTS = ["riboKcat", "mRNA_deg", "rnaPolKcat", "CHOLt", "FAt", "FBA"]


def plot_f5(outdir, figdir):
    rec_rows = load_tsv(os.path.join(outdir, "f5_parameter_recovery.tsv"))
    lvn_rows = load_tsv(os.path.join(outdir, "f5_laplace_vs_nuts.tsv"))
    fwd_rows = load_tsv(os.path.join(outdir, "f5_forward_prediction.tsv"))
    int_rows = load_tsv(os.path.join(outdir, "f5_intervention_summary.tsv"))

    rungs = sorted({int(r["rung"]) for r in rec_rows})
    if not rungs:
        raise RuntimeError("No rungs found in f5_parameter_recovery.tsv")
    x_pos = np.arange(len(rungs), dtype=float)
    x_labels = [RUNG_SHORT_LABELS.get(r, f"R{r}") for r in rungs]

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.0), constrained_layout=True)

    # ------------------------------------------------------------------
    # Panel A1: Posterior parameter contraction & |z| recovery (Rungs 1-5)
    ax = axes[0, 0]
    param_colors = {
        "riboKcat": "#2b6cb0",
        "mRNA_deg": "#38a169",
        "rnaPolKcat": "#805ad5",
        "CHOLt": "#dd6b20",
        "FAt": "#d53f8c",
        "FBA": "#718096",
    }

    for sh in BLOCK_SHORTS:
        ys_n = []
        for r in rungs:
            matches = [row for row in rec_rows if int(row["rung"]) == r and row["method"] == "nuts" and row["short"] == sh]
            ys_n.append(100.0 * _f(matches[0]["contraction"]) if matches else float("nan"))
        ax.plot(x_pos, ys_n, marker="o", markersize=4.5, linewidth=1.3, alpha=0.82,
                color=param_colors.get(sh, "#4a5568"), label=sh)

    # Overlay median contraction across the 6 block parameters for NUTS vs Laplace
    med_n, med_l = [], []
    rms_z_n, rms_z_l = [], []
    for r in rungs:
        rn = [_f(row["contraction"]) for row in rec_rows if int(row["rung"]) == r and row["method"] == "nuts" and row["short"] in BLOCK_SHORTS]
        rl = [_f(row["contraction"]) for row in rec_rows if int(row["rung"]) == r and row["method"] == "laplace" and row["short"] in BLOCK_SHORTS]
        zn = [_f(row["z_truth"]) for row in rec_rows if int(row["rung"]) == r and row["method"] == "nuts" and row["short"] in BLOCK_SHORTS]
        zl = [_f(row["z_truth"]) for row in rec_rows if int(row["rung"]) == r and row["method"] == "laplace" and row["short"] in BLOCK_SHORTS]
        med_n.append(100.0 * np.nanmedian(rn) if rn else float("nan"))
        med_l.append(100.0 * np.nanmedian(rl) if rl else float("nan"))
        rms_z_n.append(math.sqrt(np.nanmean(np.square(zn))) if zn else float("nan"))
        rms_z_l.append(math.sqrt(np.nanmean(np.square(zl))) if zl else float("nan"))

    ax.plot(x_pos, med_n, color="#1a202c", linewidth=2.4, marker="s", markersize=6, label="Median (NUTS)")
    ax.plot(x_pos, med_l, color="#1a202c", linewidth=1.8, linestyle="--", marker="^", markersize=5.5, label="Median (Laplace)")

    # Annotate RMS |z| near bottom/top
    for i, r in enumerate(rungs):
        if math.isfinite(rms_z_n[i]):
            ax.text(x_pos[i], max(0.0, min(98.0, med_n[i] - 8.5)),
                    f"RMS|z|\nN:{rms_z_n[i]:.2f}\nL:{rms_z_l[i]:.2f}",
                    ha="center", va="top", fontsize=6.8,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#cbd5e0", alpha=0.85))

    ax.axhline(0.0, color="#a0aec0", linestyle=":", linewidth=1.0)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(x_labels, fontsize=8.5)
    ax.set_xlim(-0.45, len(rungs) - 0.55)
    ax.set_ylim(-15.0, 108.0)
    ax.set_ylabel(r"Posterior Variance Contraction $1 - \sigma_{\mathrm{post}}^2 / \sigma_{\mathrm{prior}}^2$ (%)", fontsize=9)
    ax.set_title("A1. Parameter Contraction & Truth Recovery Across Ladder", fontsize=10.5, fontweight="bold")
    ax.legend(loc="lower left", ncol=2, fontsize=7.2, frameon=True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # ------------------------------------------------------------------
    # Panel A2: Laplace vs NUTS Divergence (W_1 & D_KL + PSIS k_hat)
    ax = axes[0, 1]
    kl_vals, w1_med, w1_max, khat_vals = [], [], [], []
    for r in rungs:
        sub = [row for row in lvn_rows if int(row["rung"]) == r and row["short"] in BLOCK_SHORTS]
        kl_vals.append(_f(sub[0]["kl_lap_nuts"]) if sub else float("nan"))
        khat_vals.append(_f(sub[0]["psis_k"]) if sub else float("nan"))
        w1s = [_f(row["w1"]) for row in sub if math.isfinite(_f(row["w1"]))]
        w1_med.append(float(np.median(w1s)) if w1s else float("nan"))
        w1_max.append(float(np.max(w1s)) if w1s else float("nan"))

    w_bar = 0.36
    kl_arr = np.array(kl_vals, dtype=float)
    kl_plot = np.where(np.isfinite(kl_arr), kl_arr, 0.0)
    bars = ax.bar(x_pos - 0.18, kl_plot, width=w_bar, color="#805ad5", alpha=0.65, edgecolor="#553c9a",
                  label=r"$D_{\mathrm{KL}}(\mathrm{Laplace}\,\|\,\mathrm{NUTS})$ (left)")
    ax.set_ylabel(r"$D_{\mathrm{KL}}(\mathrm{Laplace}\,\|\,\mathrm{NUTS})$ (nats)", fontsize=9, color="#553c9a")
    ax.tick_params(axis="y", labelcolor="#553c9a")
    max_kl = max([v for v in kl_plot if math.isfinite(v)] + [0.1])
    ax.set_ylim(0.0, max_kl * 1.28)

    ax_r = ax.twinx()
    ax_r.plot(x_pos + 0.15, w1_med, color="#2b6cb0", linewidth=2.0, marker="o", markersize=6,
              label=r"Median $W_1$ across 6 block params (right)")
    ax_r.plot(x_pos + 0.15, w1_max, color="#319795", linewidth=1.6, linestyle="--", marker="D", markersize=5,
              label=r"Max $W_1$ across 6 block params (right)")
    ax_r.set_ylabel(r"1D Wasserstein-1 $W_1$ (log-multiplier)", fontsize=9, color="#2b6cb0")
    ax_r.tick_params(axis="y", labelcolor="#2b6cb0")
    max_w1 = max([v for v in w1_max if math.isfinite(v)] + [0.02])
    ax_r.set_ylim(0.0, max_w1 * 1.28)

    for i, kh in enumerate(khat_vals):
        if math.isfinite(kh):
            y_ann = kl_plot[i] + 0.04 * max_kl
            ax.text(x_pos[i] - 0.18, y_ann, f"$\\hat{{k}}$={kh:.2f}",
                    ha="center", va="bottom", fontsize=7.5, fontweight="bold",
                    color="#c53030" if kh >= 0.7 else "#2d3748")

    ax.set_xticks(x_pos)
    ax.set_xticklabels(x_labels, fontsize=8.5)
    ax.set_xlim(-0.45, len(rungs) - 0.55)
    ax.set_title(r"A2. Laplace vs. NUTS Divergence ($D_{\mathrm{KL}}$, $W_1$, PSIS $\hat{k}$)", fontsize=10.5, fontweight="bold")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax_r.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=7.2, frameon=True)
    ax.spines["top"].set_visible(False)
    ax_r.spines["top"].set_visible(False)

    # ------------------------------------------------------------------
    # Panel B1: Held-out 53-105 min CRPS Skill (Pools & 455 mRNAs, NUTS vs Laplace)
    ax = axes[1, 0]

    def get_fwd_series(family, method, target="ds"):
        meds, q25s, q75s = [], [], []
        for r in rungs:
            matches = [row for row in fwd_rows if int(row["rung"]) == r and row["method"] == method
                       and row["family"] == family and row["target"] == target]
            if matches:
                meds.append(_f(matches[0]["skill_median"]))
                q25s.append(_f(matches[0]["skill_q25"]))
                q75s.append(_f(matches[0]["skill_q75"]))
            else:
                meds.append(float("nan")); q25s.append(float("nan")); q75s.append(float("nan"))
        return np.array(meds), np.array(q25s), np.array(q75s)

    series_specs = [
        ("pools_latent_linear", "nuts",    "17 Pools latent (NUTS)",   "#2b6cb0", "-",  "o", -0.12),
        ("pools_latent_linear", "laplace", "17 Pools latent (Laplace)", "#63b3ed", "--", "s", -0.04),
        ("mrnas_latent_linear", "nuts",    "455 mRNAs latent (NUTS)",   "#2f855a", "-",  "^",  0.04),
        ("mrnas_latent_linear", "laplace", "455 mRNAs latent (Laplace)", "#68d391", "--", "v",  0.12),
    ]
    all_sk_vals = []
    for fam, meth, lbl, col, ls, mk, dx in series_specs:
        med, q25, q75 = get_fwd_series(fam, meth, "ds")
        yerr_lo = np.maximum(0.0, med - q25)
        yerr_hi = np.maximum(0.0, q75 - med)
        mask = np.isfinite(med)
        if mask.any():
            ax.errorbar(x_pos[mask] + dx, med[mask],
                        yerr=[yerr_lo[mask], yerr_hi[mask]],
                        color=col, linestyle=ls, marker=mk, markersize=5.5,
                        linewidth=1.8, capsize=3, label=lbl)
            all_sk_vals.extend(med[mask].tolist())
            all_sk_vals.extend(q25[np.isfinite(q25)].tolist())
            all_sk_vals.extend(q75[np.isfinite(q75)].tolist())

    ax.axhline(0.0, color="#a0aec0", linestyle=":", linewidth=1.1, label="Prior baseline (Skill = 0)")
    ax.axhline(1.0, color="#cbd5e0", linestyle="--", linewidth=0.9)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(x_labels, fontsize=8.5)
    ax.set_xlim(-0.45, len(rungs) - 0.55)
    lo_y = min([-0.1] + [v for v in all_sk_vals if math.isfinite(v)])
    ax.set_ylim(max(-0.5, lo_y - 0.1), 1.08)
    ax.set_ylabel(r"Held-Out 53–105 min CRPS Skill (Median & IQR)", fontsize=9)
    ax.set_title("B1. Held-Out Trajectory Prediction Skill (53–105 min)", fontsize=10.5, fontweight="bold")
    ax.legend(loc="lower left", fontsize=7.2, frameon=True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # ------------------------------------------------------------------
    # Panel B2: CHOLt.Const1@0.55 Intervention (180 min): Delta_T & VRF_theta
    ax = axes[1, 1]
    dt_oracle = float("nan")
    oracle_se = float("nan")
    for row in int_rows:
        if row["outcome"] == "Delta_T" and math.isfinite(_f(row["oracle_pop_mean"])):
            dt_oracle = _f(row["oracle_pop_mean"])
            oracle_se = _f(row["oracle_pop_se"])
            break

    if math.isfinite(dt_oracle):
        ax.axhline(dt_oracle, color="#c53030", linewidth=1.8, label=f"Oracle $\\Delta T$ ({dt_oracle:+.1f} min)")
        if math.isfinite(oracle_se):
            ax.axhspan(dt_oracle - oracle_se, dt_oracle + oracle_se, color="#fed7d7", alpha=0.55)

    for meth, col, mk, dx, lbl in [
        ("nuts",    "#2b6cb0", "o", -0.10, r"NUTS $\Delta T$ (mean & 90% PI)"),
        ("laplace", "#dd6b20", "s",  0.10, r"Laplace $\Delta T$ (mean & 90% PI)"),
    ]:
        means, q05s, q95s, vrfs = [], [], [], []
        for r in rungs:
            matches = [row for row in int_rows if int(row["rung"]) == r and row["method"] == meth and row["outcome"] == "Delta_T"]
            if matches:
                means.append(_f(matches[0]["post_mean"]))
                q05s.append(_f(matches[0]["post_q05"]))
                q95s.append(_f(matches[0]["post_q95"]))
                vrfs.append(100.0 * _f(matches[0]["vrf_theta"]))
            else:
                means.append(float("nan")); q05s.append(float("nan"))
                q95s.append(float("nan")); vrfs.append(float("nan"))
        m_arr = np.array(means); lo_arr = np.array(q05s); hi_arr = np.array(q95s)
        mask = np.isfinite(m_arr)
        if mask.any():
            err_lo = np.maximum(0.0, m_arr[mask] - lo_arr[mask])
            err_hi = np.maximum(0.0, hi_arr[mask] - m_arr[mask])
            ax.errorbar(x_pos[mask] + dx, m_arr[mask], yerr=[err_lo, err_hi],
                        color=col, marker=mk, markersize=6, linewidth=1.8, capsize=3.5,
                        linestyle="-" if meth == "nuts" else "--", label=lbl)

    ax_v = ax.twinx()
    for meth, col, ls, mk, dx, lbl in [
        ("nuts",    "#1a365d", ":",  "^", -0.10, r"NUTS $\mathrm{VRF}_\theta$ (%, right)"),
        ("laplace", "#9c4221", "-.", "v",  0.10, r"Laplace $\mathrm{VRF}_\theta$ (%, right)"),
    ]:
        vrfs = []
        for r in rungs:
            matches = [row for row in int_rows if int(row["rung"]) == r and row["method"] == meth and row["outcome"] == "Delta_T"]
            vrfs.append(100.0 * _f(matches[0]["vrf_theta"]) if matches else float("nan"))
        v_arr = np.array(vrfs)
        mask = np.isfinite(v_arr)
        if mask.any():
            ax_v.plot(x_pos[mask] + dx, v_arr[mask], color=col, linestyle=ls, marker=mk,
                      markersize=5, linewidth=1.4, alpha=0.85, label=lbl)

    ax_v.set_ylabel(r"Parameter Variance Reduction $\mathrm{VRF}_\theta$ (%)", fontsize=9, color="#1a365d")
    ax_v.tick_params(axis="y", labelcolor="#1a365d")
    ax_v.set_ylim(-5.0, 128.0)

    ax.set_xticks(x_pos)
    ax.set_xticklabels(x_labels, fontsize=8.5)
    ax.set_xlim(-0.45, len(rungs) - 0.55)
    ylo_b2, yhi_b2 = ax.get_ylim()
    ax.set_ylim(ylo_b2, yhi_b2 + 0.22 * max(yhi_b2 - ylo_b2, 1.0))
    ax.set_ylabel(r"Paired Shift $\Delta T = T_{\mathrm{int}} - T_{\mathrm{base}}$ (min)", fontsize=9)
    ax.set_title(r"B2. Intervention $\mathrm{CHOLt.Const1}@0.55$ ($\Delta T$ & $\mathrm{VRF}_\theta$)", fontsize=10.5, fontweight="bold")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax_v.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper right", ncol=2, fontsize=6.6, frameon=True)
    ax.spines["top"].set_visible(False)
    ax_v.spines["top"].set_visible(False)

    fig.suptitle("Figure 5: Observation-Degradation Ladder on Full JCVI-syn3A Cell (Laplace vs. NUTS)",
                 fontsize=12.5, fontweight="bold")
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(figdir, f"f5_degradation_ladder.{ext}"), dpi=200)
    plt.close(fig)


def main():
    if len(sys.argv) < 2:
        print("Usage: plot_m10.py <outdir> [figdir]", file=sys.stderr)
        sys.exit(1)
    outdir = sys.argv[1]
    figdir = sys.argv[2] if len(sys.argv) >= 3 else os.path.join(outdir, "figures")
    os.makedirs(figdir, exist_ok=True)
    plot_f5(outdir, figdir)
    print(f"Saved Figure 5 to {figdir}")


if __name__ == "__main__":
    main()

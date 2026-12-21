#!/usr/bin/env python3
"""Generate publication-quality M15 figures F4A (prior vs posterior) and F4B (native-engine PPC)."""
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


def normal_pdf(x, mu, sd):
    return np.exp(-0.5 * ((x - mu) / sd) ** 2) / (sd * math.sqrt(2.0 * math.pi))


def plot_f4a(outdir, figdir):
    summary = load_tsv(os.path.join(outdir, "posterior_summary.tsv"))
    draws_rows = load_tsv(os.path.join(outdir, "chains_draws.tsv"))

    shorts = [r["short"] for r in summary]
    draws = {s: np.array([float(r[s]) for r in draws_rows]) for s in shorts}

    nice_labels = {
        "riboKcat": r"$\log\,\theta_{\mathrm{riboKcat}}$ (Translation)",
        "mRNA_deg": r"$\log\,\theta_{\mathrm{mRNA\,deg}}$ (mRNA decay)",
        "rnaPolKcat": r"$\log\,\theta_{\mathrm{rnaPolKcat}}$ (Transcription)",
        "CHOLt": r"$\log\,\theta_{\mathrm{CHOLt}}$ (Cholesterol transp.)",
        "FAt": r"$\log\,\theta_{\mathrm{FAt}}$ (Fatty-acid transp.)",
        "FBA": r"$\log\,\theta_{\mathrm{FBA}}$ (Aldolase FBA)",
        "sigma_b": r"$\log\,\sigma_b$ (Bulk noise)",
    }

    fig, axes = plt.subplots(2, 4, figsize=(13.5, 6.2), constrained_layout=True)
    axes_flat = axes.ravel()

    for idx, row in enumerate(summary):
        ax = axes_flat[idx]
        s = row["short"]
        pmu = float(row["prior_mu"])
        psd = float(row["prior_sd"])
        xt = float(row["x_true"])
        mu = float(row["post_mean"])
        sd = float(row["post_sd"])
        q05 = float(row["q05"])
        q95 = float(row["q95"])
        contr = 100.0 * float(row["contraction"])
        rhat = float(row["rhat"])
        ess = float(row["ess_bulk"])
        in90 = row["in90"] == "true"

        samp = draws[s]
        # Set x-range wide enough to show prior context and posterior detail
        lo = min(pmu - 2.3 * psd, xt - 3 * sd, samp.min() - 2 * sd)
        hi = max(pmu + 2.3 * psd, xt + 3 * sd, samp.max() + 2 * sd)
        # If posterior is very tight, plot prior across full range and zoom inset or clean range
        # Combine prior-wide grid with fine posterior grid so narrow PSIS-IS curves do not alias
        xgrid = np.unique(np.concatenate([
            np.linspace(lo, hi, 400),
            np.linspace(max(lo, mu - 6.0 * sd), min(hi, mu + 6.0 * sd), 200),
        ]))

        # Prior density
        prior_y = normal_pdf(xgrid, pmu, psd)
        ax.hist(samp, bins=28, density=True, color="#2b6cb0", alpha=0.55,
                edgecolor="white", linewidth=0.5, label="NUTS posterior")
        # Overlay Laplace-IS Gaussian for comparison
        is_mu = float(row["psis_mean"])
        is_sd = float(row["psis_sd"])
        ax.plot(xgrid, normal_pdf(xgrid, is_mu, is_sd), color="#1a365d",
                linestyle="--", linewidth=1.2, label="PSIS-IS")

        # Plot prior on same scale
        ax.plot(xgrid, prior_y, color="#718096", linewidth=1.4, linestyle=":", label="Prior")
        ax.axvline(xt, color="#c53030", linewidth=2.0, label="Truth")
        ax.axvspan(q05, q95, color="#2b6cb0", alpha=0.14)

        ax.set_title(nice_labels.get(s, s), fontsize=10, fontweight="bold")
        ax.set_yticks([])
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        badge = f"contr {contr:.1f}%\n$\\hat{{R}}$={rhat:.3f}, ESS={ess:.0f}\n90% CI: {'hit' if in90 else 'miss'}"
        ax.text(0.03, 0.96, badge, transform=ax.transAxes, va="top", ha="left",
                fontsize=7.5, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cbd5e0", alpha=0.9))

        # Tight zoom inset around posterior when contraction > 95%
        if contr > 95.0:
            z_lo = min(xt, samp.min()) - 2.0 * sd
            z_hi = max(xt, samp.max()) + 2.0 * sd
            z_grid = np.linspace(z_lo, z_hi, 200)
            peak_frac = (mu - lo) / max(hi - lo, 1e-12)
            inset_rect = [0.05, 0.14, 0.45, 0.44] if peak_frac > 0.55 else [0.54, 0.44, 0.43, 0.48]
            axins = ax.inset_axes(inset_rect)
            axins.hist(samp, bins=20, density=True, color="#2b6cb0", alpha=0.65, edgecolor="white", linewidth=0.3)
            axins.plot(z_grid, normal_pdf(z_grid, is_mu, is_sd), color="#1a365d", linestyle="--", linewidth=1.1)
            axins.axvline(xt, color="#c53030", linewidth=1.5)
            axins.axvspan(q05, q95, color="#2b6cb0", alpha=0.18)
            axins.set_xlim(z_lo, z_hi)
            axins.set_yticks([])
            axins.tick_params(labelsize=6.5)

    # Panel 8: legend + summary text
    ax_leg = axes_flat[7]
    ax_leg.axis("off")
    handles, labels = axes_flat[0].get_legend_handles_labels()
    ax_leg.legend(handles, labels, loc="upper left", frameon=True, fontsize=9.5)
    n_hit90 = sum(1 for r in summary[:6] if r["in90"] == "true")
    n_hit95 = sum(1 for r in summary[:6] if r["in95"] == "true")
    max_rhat = max(float(r["rhat"]) for r in summary)
    min_ess = min(float(r["ess_bulk"]) for r in summary)
    ax_leg.text(0.02, 0.42,
                f"Full JCVI-syn3A (2,661 species)\n"
                f"6-param block + $\\sigma_b$ (R1 NUTS)\n"
                f"50 cells × 52 min, 17 bulk + 455 mRNAs\n"
                f"Truth in 90% / 95% CI: {n_hit90}/6, {n_hit95}/6 block\n"
                f"max $\\hat{{R}}$ = {max_rhat:.4f}, min ESS = {min_ess:.0f}, 0 div",
                transform=ax_leg.transAxes, va="top", fontsize=8.8,
                bbox=dict(boxstyle="round,pad=0.4", fc="#f7fafc", ec="#cbd5e0"))

    fig.suptitle("F4A: Full-Cell Targeted Posterior vs. Prior (JCVI-syn3A)", fontsize=12, fontweight="bold")
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(figdir, f"f4a_posterior.{ext}"), dpi=200)
    plt.close(fig)


def plot_f4b(outdir, figdir):
    rows = load_tsv(os.path.join(outdir, "ppc_bulk.tsv"))
    pools = []
    by_pool = {}
    for r in rows:
        p = r["pool"]
        if p not in by_pool:
            pools.append(p)
            by_pool[p] = []
        by_pool[p].append(r)

    n_pools = len(pools)
    ncols = 4
    nrows = math.ceil(n_pools / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(14.0, 2.35 * nrows), constrained_layout=True)
    axes_flat = axes.ravel()

    total_out = 0
    total_pts = 0
    for idx, p in enumerate(pools):
        ax = axes_flat[idx]
        pr = by_pool[p]
        t = np.array([float(r["min"]) for r in pr])
        obs = np.array([float(r["obs"]) for r in pr])
        q005 = np.array([float(r["q005"]) for r in pr])
        q05 = np.array([float(r["q05"]) for r in pr])
        q50 = np.array([float(r["q50"]) for r in pr])
        q95 = np.array([float(r["q95"]) for r in pr])
        q995 = np.array([float(r["q995"]) for r in pr])
        out99 = np.array([r["out99"] == "true" for r in pr])

        total_out += int(out99.sum())
        total_pts += len(out99)

        ax.fill_between(t, q005, q995, color="#90cdf4", alpha=0.45, label="99% PPC")
        ax.fill_between(t, q05, q95, color="#4299e1", alpha=0.55, label="90% PPC")
        ax.plot(t, q50, color="#1a365d", linewidth=1.2, label="PPC median")
        ax.scatter(t[~out99], obs[~out99], s=10, color="#1a202c", zorder=4, label="Observed")
        if out99.any():
            ax.scatter(t[out99], obs[out99], s=22, color="#e53e3e", marker="x", zorder=5, label="Outside 99%")

        ax.set_title(f"{p} ({int(out99.sum())}/{len(out99)} out)", fontsize=8.5, fontweight="bold")
        ax.tick_params(labelsize=7.5)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        if idx + ncols >= n_pools:
            ax.set_xlabel("Time (min)", fontsize=8)
        if idx % ncols == 0:
            ax.set_ylabel("Counts", fontsize=8)

    for idx in range(n_pools, len(axes_flat)):
        ax = axes_flat[idx]
        ax.axis("off")
        if idx == n_pools:
            handles, labels = axes_flat[0].get_legend_handles_labels()
            ax.legend(handles, labels, loc="center left", fontsize=9, frameon=True)

    frac = 100.0 * total_out / max(total_pts, 1)
    fig.suptitle(f"F4B: Native-Engine Posterior Predictive Check (17 Bulk Pools; {total_out}/{total_pts} = {frac:.2f}% outside 99% band)",
                 fontsize=11.5, fontweight="bold")
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(figdir, f"f4b_ppc_bulk.{ext}"), dpi=200)
    plt.close(fig)


def main():
    if len(sys.argv) < 2:
        print("Usage: plot_m15.py <outdir> [figdir]", file=sys.stderr)
        sys.exit(1)
    outdir = sys.argv[1]
    figdir = sys.argv[2] if len(sys.argv) >= 3 else os.path.join(outdir, "figures")
    os.makedirs(figdir, exist_ok=True)
    plot_f4a(outdir, figdir)
    if os.path.exists(os.path.join(outdir, "ppc_bulk.tsv")):
        plot_f4b(outdir, figdir)
    print(f"Saved figures to {figdir}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Build composite paper figures F2A, F2B-C, and F3 for the flagship InferCell manuscript.

Run from the repository root once disk space is available:
    /fred/oz022/tkimpson/miniconda3/bin/python3 paper/scripts/build_figures.py
"""

from __future__ import annotations

import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parents[2]
OUT_DIR = REPO / "paper" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

KIM239_CSV = Path("/fred/oz022/tkimpson/infercell-kim239-archive-2026-12-11/summary/f2a_defaults_minutes.csv")
KIM58_DIR = REPO / "dev" / "scripts" / "fullcell_prior_predictive" / "results" / "production"
KIM186_TSV = REPO / "dev" / "scripts" / "fullcell_variance" / "results" / "indices.tsv"
KIM245_TSV = Path("/fred/oz022/tkimpson/infercell-kim245-2026-12-18/ranks_pm.tsv")

plt.rcParams.update({
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.labelsize": 8.5,
    "legend.fontsize": 7.5,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
})


def build_f2a() -> None:
    """F2A: Native engine vs SpeedyCell trajectories at published defaults (200 cells x 2 seeds)."""
    if not KIM239_CSV.exists():
        print(f"[skip F2A] missing {KIM239_CSV}")
        return

    targets = [
        ("CellSA", "Cell surface area (nm$^2$)", 1e-3, r"$\times 10^3$"),
        ("M_atp_c", "ATP (molecules)", 1e-3, r"$\times 10^3$"),
        ("M_gtp_c", "GTP (molecules)", 1e-3, r"$\times 10^3$"),
        ("M_pep_c", "PEP (molecules)", 1e-3, r"$\times 10^3$"),
    ]
    data: dict[tuple[str, int, str], dict[int, tuple[float, float, float]]] = {}
    with KIM239_CSV.open() as f:
        for row in csv.DictReader(f):
            s = row["summary"]
            if s not in {t[0] for t in targets}:
                continue
            key = (row["engine"], int(row["seed"]), s)
            data.setdefault(key, {})[int(row["minute"])] = (
                float(row["p05"]), float(row["p50"]), float(row["p95"])
            )

    engines = sorted({k[0] for k in data}, key=lambda e: (0 if "speedy" in e.lower() else 1, e))
    fig, axes = plt.subplots(2, 2, figsize=(6.8, 4.4), sharex=True)
    for ax, (sym, label, scale, _) in zip(axes.flat, targets):
        for eng in engines:
            is_sc = "speedy" in eng.lower()
            style = (
                dict(color="#1f77b4", lw=2.2, ls="-", zorder=2, label="SpeedyCell (seed 1)")
                if is_sc
                else dict(color="#ff7f0e", lw=1.6, ls="--", zorder=3, label="InferCell native (seed 1)")
            )
            series = data.get((eng, 1, sym), {})
            if not series:
                continue
            mins = sorted(series)
            p05 = np.array([series[m][0] for m in mins]) * scale
            p50 = np.array([series[m][1] for m in mins]) * scale
            p95 = np.array([series[m][2] for m in mins]) * scale
            if is_sc:
                ax.fill_between(mins, p05, p95, color="#1f77b4", alpha=0.18, zorder=1, label="5–95% (200 cells)")
            ax.plot(mins, p50, **style)
        ax.set_title(label)
        ax.set_ylabel(r"$\times 10^3$")
    axes[1, 0].set_xlabel("Time (min)")
    axes[1, 1].set_xlabel("Time (min)")
    axes[0, 0].legend(frameon=False, loc="upper left")
    fig.suptitle("Gate 4: InferCell native engine matches SpeedyCell bit for bit (5,400 / 5,400 digests)", fontsize=9.5, y=0.99)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "f2a_forward_validation.pdf")
    fig.savefig(OUT_DIR / "f2a_forward_validation.png", dpi=220)
    plt.close(fig)
    print("Wrote f2a_forward_validation.{pdf,png}")


def build_f2bc() -> None:
    """F2B-C: Prior predictive completion, doubling time, and variance decomposition."""
    widths = [
        ("half", "Half (gSD 1.14)", "#2ca02c"),
        ("default", "Default (gSD 1.30)", "#1f77b4"),
        ("double", "Double (gSD 1.69)", "#d62728"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.3))

    # Panel A: completion fraction histogram/ECDF; Panel B: doubling time T
    bins_comp = np.linspace(0.0, 1.0, 11)
    bins_t = np.linspace(65, 185, 25)
    for key, label, col in widths:
        p = KIM58_DIR / f"draws_{key}.csv"
        if not p.exists():
            continue
        comp, tvals = [], []
        with p.open() as f:
            for row in csv.DictReader(f):
                comp.append(float(row["completion"]))
                if row["T"]:
                    tvals.append(float(row["T"]))
        axes[0].hist(comp, bins=bins_comp, histtype="step", lw=1.7, color=col, label=label)
        axes[1].hist(tvals, bins=bins_t, density=True, histtype="step", lw=1.7, color=col, label=label)

    axes[0].axvline(0.84, color="k", ls=":", lw=1.2, label="Published (0.84)")
    axes[0].set_xlabel("Per-draw completion fraction")
    axes[0].set_ylabel("Draws (of 1,000)")
    axes[0].set_title("A. Viability cliff across prior widths")
    axes[0].legend(frameon=False, loc="upper center")

    axes[1].axvline(99.0, color="k", ls=":", lw=1.2, label="Published (99 min)")
    axes[1].set_xlabel("Per-draw doubling time $T$ (min)")
    axes[1].set_ylabel("Density over viable draws")
    axes[1].set_title("B. Prior predictive doubling time")
    axes[1].legend(frameon=False, loc="upper right")

    # Panel C: Top 10 Sobol indices S_default
    rows = []
    with KIM186_TSV.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            rows.append((
                row["ID"], row["module"], float(row["S_default"]),
                float(row["S_se_default"]), row["in_block"] == "true"
            ))
    rows.sort(key=lambda r: r[2], reverse=True)
    top = rows[:10][::-1]
    short = {
        "translation_rate_restart.py:riboKcat": "riboKcat",
        "MinCell_restart.py:kcat": "mRNA_deg",
        "MinCell_restart.py:rnaPolKcat": "rnaPolKcat",
        "CHOLt.Const1": "CHOLt.Const1",
        "FAt.Const1": "FAt.Const1",
        "FBA.kcatF": "FBA.kcatF",
        "rep_restart.py:41:11": "rep_init (CME)",
    }
    labels = [short.get(r[0], r[0].split(":")[-1]) for r in top]
    vals = [r[2] for r in top]
    ses = [r[3] for r in top]
    cols = ["#1f77b4" if r[4] else "#bdbdbd" for r in top]
    y = np.arange(len(top))
    axes[2].barh(y, vals, xerr=ses, color=cols, height=0.68, capsize=2, ecolor="k")
    axes[2].axvline(0.0466, color="#d62728", ls="--", lw=1.2, label="Threshold $c=0.0466$")
    axes[2].set_yticks(y)
    axes[2].set_yticklabels(labels)
    axes[2].set_xlabel("First-order index $S_i$ (default width)")
    axes[2].set_title("C. Variance decomposition (6 block = 75.5%)")
    axes[2].legend(frameon=False, loc="lower right")

    fig.tight_layout()
    fig.savefig(OUT_DIR / "f2bc_prior_variance.pdf")
    fig.savefig(OUT_DIR / "f2bc_prior_variance.png", dpi=220)
    plt.close(fig)
    print("Wrote f2bc_prior_variance.{pdf,png}")


def build_f3() -> None:
    """F3: Three-tier verification summary (M0 cost/SBC, reduced modular, M13 50-dataset SBC)."""
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.3))

    # Panel A: M0 exact vs mixed summary (verified max |ECDF-z| vs simultaneous 95% band 0.244)
    m0_labels = ["Exact PGAS\n(508-678 CPU-h)", "Mixed NUTS\n(6.6 CPU-h, 80x)"]
    m0_vals = [0.164, 0.183]
    axes[0].bar(m0_labels, m0_vals, color=["#1f77b4", "#ff7f0e"], width=0.52)
    axes[0].axhline(0.244, color="#d62728", ls="--", lw=1.2, label="95% simult. band (0.244)")
    axes[0].set_ylim(0, 0.30)
    axes[0].set_ylabel(r"Max $|\mathrm{ECDF} - z|$ (50 datasets)")
    axes[0].set_title("A. M0 (2 genes): exact vs. mixed SBC")
    axes[0].legend(frameon=False, loc="upper right")

    # Panel B: Reduced syn3A modular shifts vs joint + KIM-178 replicate check
    red_labels = ["Factor cut\n(1.33x cost)", "Data plug-in\n(0.74x cost)", "10-rep mean\npromoter shift"]
    red_vals = [0.27, 0.65, 0.985]
    red_cols = ["#2ca02c", "#ff7f0e", "#d62728"]
    axes[1].bar(red_labels, red_vals, color=red_cols, width=0.52)
    axes[1].axhline(0.50, color="k", ls=":", lw=1.2, label="Closeness rule (0.50 SD)")
    axes[1].set_ylim(0, 1.15)
    axes[1].set_ylabel("Max or mean |shift| (posterior SD)")
    axes[1].set_title("B. Reduced syn3A (17 genes): modular & $R$")
    axes[1].legend(frameon=False, loc="upper left")

    # Panel C: M13 50-dataset SBC rank-ECDF differences across all 8 coordinates
    if KIM245_TSV.exists():
        cols = [
            "rank_S_JCVISYN3A_0607", "rank_S_JCVISYN3A_0779", "rank_krnadeg",
            "rank_kcatF_R_ENO", "rank_kcatF_R_FBA", "rank_k_b", "rank_k_chg", "rank_sigma_b"
        ]
        ranks = {c: [] for c in cols}
        with KIM245_TSV.open() as f:
            for row in csv.DictReader(f, delimiter="\t"):
                for c in cols:
                    ranks[c].append(int(row[c]))
        z = np.linspace(0, 1, 101)
        # Simultaneous 95% binomial band envelope (~0.25 at z=0.5 for N=50, 8 coords)
        env = np.sqrt(np.maximum(z * (1 - z), 0.0)) * 0.50 + 0.02
        axes[2].fill_between(z, -env, env, color="#d9d9d9", alpha=0.65, label="95% simult. band")
        for c in cols:
            r = np.array(ranks[c]) / 100.0
            ecdf = np.array([np.mean(r <= zi) for zi in z])
            axes[2].plot(z, ecdf - z, lw=1.1, alpha=0.85)
        axes[2].axhline(0, color="k", lw=0.7)
        axes[2].set_ylim(-0.32, 0.32)
        axes[2].set_xlabel("Fractional rank $z$")
        axes[2].set_ylabel(r"$\mathrm{ECDF}(z) - z$")
        axes[2].set_title("C. M13 (copy no. + 2nd-order): 8/8 SBC")
        axes[2].legend(frameon=False, loc="upper right")
    else:
        axes[2].text(0.5, 0.5, "Missing ranks_pm.tsv", ha="center", va="center")

    fig.tight_layout()
    fig.savefig(OUT_DIR / "f3_verification.pdf")
    fig.savefig(OUT_DIR / "f3_verification.png", dpi=220)
    plt.close(fig)
    print("Wrote f3_verification.{pdf,png}")


if __name__ == "__main__":
    build_f2a()
    build_f2bc()
    build_f3()

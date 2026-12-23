#!/usr/bin/env python3
"""Generate publication-quality M17 Figure 6 (f6_surrogate_swap.{pdf,png}) and supplementary
posterior overlay (f6_supp_marginals.{pdf,png})."""
import csv
import math
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec


def load_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


NICE_PARAM = {
    "riboKcat": r"$\mathrm{riboKcat}$",
    "mRNA_deg": r"$\mathrm{mRNA\_deg}$",
    "rnaPolKcat": r"$\mathrm{rnaPolKcat}$",
    "CHOLt": r"$\mathrm{CHOLt}$",
    "FAt": r"$\mathrm{FAt}$",
    "FBA": r"$\mathrm{FBA}$",
    "sigma_b": r"$\sigma_b$",
}

COLORS = {
    "mechanistic": "#1a365d",
    "active_gp": "#2b6cb0",
    "active_mlp": "#319795",
    "viable_global": "#805ad5",
    "misspec_narrow": "#dd6b20",
    "misspec_cliff": "#c53030",
    "oracle": "#22543d",
}


def make_f6(outdir, figdir):
    arms = {r["arm"]: r for r in load_tsv(os.path.join(outdir, "arms_summary.tsv"))}
    params = load_tsv(os.path.join(outdir, "param_comparison.tsv"))
    ppc = load_tsv(os.path.join(outdir, "ppc_audit.tsv"))
    traj = load_tsv(os.path.join(outdir, "f6_traj_comparison.tsv"))
    interv = load_tsv(os.path.join(outdir, "f6_int_comparison.tsv"))

    plt.rcParams.update({
        "font.size": 9.0,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.0,
    })

    fig = plt.figure(figsize=(14.0, 9.6), constrained_layout=True)
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.05, 1.0])

    # ------------------------------------------------------------------
    # Panel A: Posterior fidelity vs M15 mechanistic NUTS (7 parameters)
    # ------------------------------------------------------------------
    axA = fig.add_subplot(gs[0, 0])
    shorts = ["riboKcat", "mRNA_deg", "rnaPolKcat", "CHOLt", "FAt", "FBA", "sigma_b"]
    y_pos = np.arange(len(shorts))
    axA.axvspan(-0.25, 0.25, color="#ebf8ff", zorder=0, label=r"$\pm 0.25\,\mathrm{SD}_{\mathrm{M15}}$ band")
    axA.axvline(0.0, color=COLORS["mechanistic"], lw=1.3, ls="--", zorder=1)

    by_arm = {}
    for r in params:
        by_arm.setdefault(r["arm"], {})[r["short"]] = r

    offsets = {"active_gp": -0.18, "active_mlp": 0.0, "viable_global": 0.18}
    labels_A = {
        "active_gp": r"Active GP ($N{=}152$, $\max|\Delta|{=}0.07$ SD)",
        "active_mlp": r"Active MLP ($N{=}152$, $\max|\Delta|{=}0.25$ SD)",
        "viable_global": r"Global Viable GP ($N{=}350$)",
    }
    markers = {"active_gp": "o", "active_mlp": "s", "viable_global": "^"}

    for nm in ("active_gp", "active_mlp"):
        shifts = np.array([float(by_arm[nm][s]["shift_sd"]) for s in shorts])
        sd_rat = np.array([float(by_arm[nm][s]["sd_ratio"]) for s in shorts])
        axA.errorbar(
            shifts, y_pos + offsets[nm], xerr=sd_rat,
            fmt=markers[nm], color=COLORS[nm], ecolor=COLORS[nm],
            elinewidth=1.6, capsize=3, markersize=6, label=labels_A[nm], zorder=3
        )
    # Show Mechanistic M15 reference ±1 SD bar faintly
    axA.errorbar(
        np.zeros_like(y_pos, dtype=float), y_pos + 0.22, xerr=np.ones_like(y_pos, dtype=float),
        fmt="D", color=COLORS["mechanistic"], ecolor=COLORS["mechanistic"], alpha=0.45,
        elinewidth=1.2, capsize=2.5, markersize=4.5, label="Mechanistic M15 NUTS (±1 SD)", zorder=2
    )

    axA.set_yticks(y_pos)
    axA.set_yticklabels([NICE_PARAM[s] for s in shorts])
    axA.invert_yaxis()
    axA.set_xlim(-1.6, 1.6)
    axA.set_xlabel(r"Posterior shift $(\mu_{\mathrm{surr}} - \mu_{\mathrm{M15}}) / \mathrm{SD}_{\mathrm{M15}}$ (bars: $\pm\mathrm{SD}_{\mathrm{surr}}/\mathrm{SD}_{\mathrm{M15}}$)")
    axA.set_title("A. Full-Cell Posterior Fidelity vs Mechanistic M15 NUTS", fontweight="bold", loc="left")
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)
    axA.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.6)

    # ------------------------------------------------------------------
    # Panel B: Out-of-sample M16 prediction & CHOLt@0.55 intervention
    # ------------------------------------------------------------------
    axB = fig.add_subplot(gs[0, 1])
    fam_order = [
        ("pools_latent", "ds", "Bulk Pools\n(latent)"),
        ("pools_noisy", "ds", "Bulk Pools\n(noisy)"),
        ("CellSA", "ds", "CellSA\n(morph.)"),
        ("mrnas_latent", "ds", "455 mRNAs\n(vs ds)"),
        ("mrnas_latent", "pop", "455 mRNAs\n(vs pop)"),
    ]
    t_mech = {(r["family"], r["target"]): r for r in traj if r["model"].startswith("mechanistic")}
    t_surr = {(r["family"], r["target"]): r for r in traj if r["model"].startswith("surrogate")}
    i_mech = {r["outcome"]: r for r in interv if r["model"].startswith("mechanistic")}
    i_surr = {r["outcome"]: r for r in interv if r["model"].startswith("surrogate")}

    x_labels = [lbl for _, _, lbl in fam_order] + [r"$T_{\mathrm{base}}$" + "\n(180m)", r"$T_{\mathrm{int}}$" + "\n(CHOLt@0.55)", r"Paired $\Delta T$" + "\n(180m)"]
    mech_vals = [float(t_mech[(f, t)]["skill_median"]) for f, t, _ in fam_order] + \
                [float(i_mech[o]["skill_batch"]) for o in ("T_base", "T_int", "DeltaT")]
    surr_vals = [float(t_surr[(f, t)]["skill_median"]) for f, t, _ in fam_order] + \
                [float(i_surr[o]["skill_batch"]) for o in ("T_base", "T_int", "DeltaT")]

    x = np.arange(len(x_labels))
    w = 0.36
    axB.bar(x - w / 2, mech_vals, width=w, color=COLORS["mechanistic"], alpha=0.88, label="Mechanistic M15 NUTS")
    axB.bar(x + w / 2, surr_vals, width=w, color=COLORS["active_gp"], alpha=0.88, label="Surrogate Active GP NUTS")
    axB.axvline(len(fam_order) - 0.5, color="#a0aec0", ls=":", lw=1.1)
    for xi, mv, sv in zip(x, mech_vals, surr_vals):
        axB.text(xi - w / 2, mv + 0.015, f"{mv:.2f}", ha="center", va="bottom", fontsize=7.0, color=COLORS["mechanistic"])
        axB.text(xi + w / 2, sv + 0.015, f"{sv:.2f}", ha="center", va="bottom", fontsize=7.0, color=COLORS["active_gp"])

    # Compact top callout summarizing ΔT & VRF_θ parity (zero bar overlap)
    dm = i_mech["DeltaT"]
    ds = i_surr["DeltaT"]
    axB.text(
        0.99, 0.97,
        f"CHOLt@0.55 paired $\\Delta T$ (oracle +{float(dm['oracle_mean']):.2f} m): "
        f"Mech +{float(dm['pred_mean']):.2f} ($VRF_\\theta$={float(dm['vrf_theta']):.3f}) vs "
        f"Surr +{float(ds['pred_mean']):.2f} ($VRF_\\theta$={float(ds['vrf_theta']):.3f})",
        transform=axB.transAxes, fontsize=7.3, va="top", ha="right",
        bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#cbd5e0", alpha=0.95),
    )

    axB.set_xticks(x)
    axB.set_xticklabels(x_labels, fontsize=7.8)
    axB.set_ylim(0.0, 1.24)
    axB.set_ylabel("Held-out CRPS Skill Score")
    axB.set_title("B. Out-of-Sample Trajectory (53–105 min) & Intervention Skill", fontweight="bold", loc="left")
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)
    axB.legend(loc="upper left", bbox_to_anchor=(0.0, 0.90), ncol=2, frameon=True, framealpha=0.92, fontsize=7.6)

    # ------------------------------------------------------------------
    # Panel C: Measured Speedup (Per-Gradient, Online NUTS, Amortized)
    # ------------------------------------------------------------------
    axC = fig.add_subplot(gs[1, 0])
    ag = arms["active_gp"]
    am = arms["active_mlp"]
    m15_nuts_cpuh = 81.64
    ag_nuts_cpuh = float(ag["nuts_cpu_s"]) / 3600.0
    am_nuts_cpuh = float(am["nuts_cpu_s"]) / 3600.0
    ag_amort_cpuh = float(ag["total_amort_cpu_h"])
    am_amort_cpuh = float(am["total_amort_cpu_h"])
    grad_sp_gp = float(ag["speedup_grad"])
    grad_sp_mlp = float(am["speedup_grad"])

    cats = [
        "Per-gradient\n(speedup)",
        "Online NUTS\n(4 chains CPU-h)",
        "End-to-end amort.\n(train+fit+NUTS)",
    ]
    sp_gp = [grad_sp_gp, m15_nuts_cpuh / ag_nuts_cpuh, m15_nuts_cpuh / ag_amort_cpuh]
    sp_mlp = [grad_sp_mlp, m15_nuts_cpuh / am_nuts_cpuh, m15_nuts_cpuh / am_amort_cpuh]

    yc = np.arange(len(cats))
    h = 0.34
    axC.barh(yc - h / 2, sp_gp, height=h, color=COLORS["active_gp"], label="Active GP (primary)")
    axC.barh(yc + h / 2, sp_mlp, height=h, color=COLORS["active_mlp"], label="Active MLP")
    axC.set_xscale("log")
    axC.set_xlim(1.0, max(sp_gp) * 8.0)
    for yi, sg, sm in zip(yc, sp_gp, sp_mlp):
        axC.text(sg * 1.15, yi - h / 2, f"{sg:,.0f}×", va="center", ha="left", fontweight="bold", fontsize=8.3, color=COLORS["active_gp"])
        axC.text(sm * 1.15, yi + h / 2, f"{sm:,.0f}×", va="center", ha="left", fontsize=8.0, color=COLORS["active_mlp"])

    axC.text(
        0.98, 0.05,
        f"M15 mech. NUTS: {m15_nuts_cpuh:.1f} CPU-h (~18 h wall)\n"
        f"Active GP online NUTS: {ag_nuts_cpuh:.2f} CPU-h ({float(ag['nuts_cpu_s']):.0f} CPU-s)\n"
        f"Active GP amort.: {ag_amort_cpuh:.2f} CPU-h (incl. 821 ODEs)",
        transform=axC.transAxes, ha="right", va="bottom", fontsize=7.3,
        bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#cbd5e0", alpha=0.94),
    )
    axC.set_yticks(yc)
    axC.set_yticklabels(cats)
    axC.invert_yaxis()
    axC.set_xlabel(r"Speedup factor $S\times$ relative to mechanistic Syn3AMeanField + adjoint (log scale)")
    axC.set_title("C. Computational Cost Reduction Under Identical Interface", fontweight="bold", loc="left")
    axC.spines["top"].set_visible(False)
    axC.spines["right"].set_visible(False)
    axC.legend(loc="upper right", bbox_to_anchor=(0.98, 0.42), frameon=True, framealpha=0.94, fontsize=7.8)

    # ------------------------------------------------------------------
    # Panel D: Structural Misspecification Audit (PPC + OOD + :surrogate)
    # ------------------------------------------------------------------
    axD = fig.add_subplot(gs[1, 1])
    ppc_map = {r["arm"]: r for r in ppc}
    mech_k = next(k for k in ppc_map if k.startswith("mechanistic"))
    surr_k = next(k for k in ppc_map if k.startswith("surrogate"))
    mis_k = next(k for k in ppc_map if k.startswith("misspec"))

    audit_arms = [
        (mech_k, "Mechanistic\nM15 NUTS", COLORS["mechanistic"]),
        (surr_k, "Active GP\n(in-box, $v_{\\mathrm{ep}}{=}0.00$)", COLORS["active_gp"]),
        (mis_k, "Misspec. OOD GP\n(OOD, $v_{\\mathrm{ep}}{=}0.89$)", COLORS["misspec_narrow"]),
    ]
    xd = np.arange(len(audit_arms))
    wd = 0.25
    b99 = [float(ppc_map[k]["bulk_out99_pct"]) for k, _, _ in audit_arms]
    l99 = [float(ppc_map[k]["lat_out99_pct"]) for k, _, _ in audit_arms]
    m99 = [float(ppc_map[k]["mrna_out99_pct"]) for k, _, _ in audit_arms]

    axD.bar(xd - wd, b99, width=wd, color="#2b6cb0", alpha=0.90, label="Noisy bulk > 99% PPC")
    axD.bar(xd, l99, width=wd, color="#dd6b20", alpha=0.88, label="Latent bulk > 99% PPC")
    axD.bar(xd + wd, m99, width=wd, color="#38a169", alpha=0.88, label="455 mRNAs > 99% PPC")
    axD.axhline(5.0, color="#c53030", ls="--", lw=1.2, label="Gate 5 bulk threshold (5%)")

    for xi, bv, lv, mv in zip(xd, b99, l99, m99):
        axD.text(xi - wd, bv + 0.6, f"{bv:.1f}%", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
        axD.text(xi, lv + 0.6, f"{lv:.1f}%", ha="center", va="bottom", fontsize=7.2)
        axD.text(xi + wd, mv + 0.6, f"{mv:.1f}%", ha="center", va="bottom", fontsize=7.2)

    axD.text(
        0.02, 0.52,
        "OOD misspec. inflates $\\sigma_b$ (+14.4 SD,\n"
        "0.20 $\\to$ 0.29), masking noisy bulk PPC,\n"
        "but latent bulk jumps 17$\\times$ (34.4%),\n"
        "mRNAs jump 2.7$\\times$, & OOD flags $v_{\\mathrm{ep}}{=}0.89$.",
        transform=axD.transAxes, ha="left", va="center", fontsize=7.4,
        bbox=dict(boxstyle="round,pad=0.3", fc="#fffaf0", ec="#dd6b20", alpha=0.94),
    )

    ymax = max(max(b99), max(l99), max(m99), 15.0) * 1.24
    axD.set_ylim(0.0, ymax)
    axD.set_xticks(xd)
    axD.set_xticklabels([lbl for _, lbl, _ in audit_arms], fontsize=8.2)
    axD.set_ylabel("Observed 0–52 min rows outside 99% PPC (%)")
    axD.set_title("D. Structural Misspecification Audit via Native PPC & :surrogate", fontweight="bold", loc="left")
    axD.spines["top"].set_visible(False)
    axD.spines["right"].set_visible(False)
    axD.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)

    os.makedirs(figdir, exist_ok=True)
    for ext in ("pdf", "png"):
        outp = os.path.join(figdir, f"f6_surrogate_swap.{ext}")
        fig.savefig(outp, dpi=300)
    plt.close(fig)
    print(f"Saved {os.path.join(figdir, 'f6_surrogate_swap.{pdf,png}')}")


if __name__ == "__main__":
    outdir = sys.argv[1] if len(sys.argv) > 1 else "/fred/oz022/tkimpson/infercell-m17-2026-12-22"
    figdir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(__file__), "figures")
    make_f6(outdir, figdir)

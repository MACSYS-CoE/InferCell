#!/usr/bin/env python3
"""KIM-59: viability under the priors. Which draws complete a cell cycle, at each width.

    python3 -I dev/scripts/fullcell_viability/viability.py <KIM-58 outdir> <results dir>

It recounts KIM-58's cells from the archive, with the definitions in KIM-59 (Decision log
2026-11-30), which are spec/prereg/kim-180.md's own:

- a cell is healthy (§1, with Amendment 1 item 4) unless it threw, or it collapsed
  (t_short, the first minute with fewer than 59 hooks) or ended in a recorded ODE failure at
  or before its t_SA2, or anywhere in the 180-minute window if it never reaches t_SA2;
- a cell completes a cycle if it is healthy and reaches t_SA2 inside the window;
- a draw is viable if it keeps at least one healthy cell, which makes it ranked under §3
  (every draw here returned all 100 cells, so the 90-cell drop never applies; it is checked).

Before reading a file it checks the file's SHA-256 against the archive's SHA256SUMS, and it
stops on any file that is missing from the list or does not match. The recount is made from
the cell rows. It is then compared, draw by draw, with KIM-58's summary/draws_<width>.csv
(aggregate.py at 2601ffd), and any disagreement stops the script. The health rule here is
transcribed from §1, as aggregate.py's is, so the comparison catches errors in reading the
rows and assembling the counts, not a misreading of §1 that both share.

Per width it reports:
- the share of cells that complete, with a 95% percentile interval from a bootstrap that
  resamples whole draws (B = 10,000, seed 59), since a draw's cells share its constants;
- the share of draws that are viable, with a 95% Wilson interval;
- the distribution of the per-draw completion fraction.

It computes nothing per constant: no constant is related to any outcome here. That is
KIM-231's, after KIM-186 (Decision log 2026-11-30).

Outputs in <results dir>: draws_viability.csv (one row per width and draw), summary.tsv,
summary.md, and viability.pdf / viability.png (a diagnostic figure, not F2B).
"""
import csv
import glob
import hashlib
import math
import os
import platform
import sys

import numpy as np

WIDTHS = [("half", 1.140), ("default", 1.3), ("double", 1.690)]
WINDOW = 180
B, SEED = 10_000, 59
# The published-value baseline: KIM-180's 100 cells at ones(838) to minute 180 (job
# 21839731, dev/scripts/fullcell_doubling_kim180/doubling_result.md): 84 healthy, and all 84
# reach t_SA2, with a doubling time of 99 min. Thornburg et al. 2022 give a mean of 97 min.
PUBLISHED = dict(cells=100, healthy=84, completing=84, T=99, job="21839731")
THORNBURG_T = 97


def load_sums(outdir):
    sums = {}
    with open(os.path.join(outdir, "SHA256SUMS")) as f:
        for line in f:
            h, p = line.rstrip("\n").split("  ", 1)
            sums[p] = h
    return sums


class Checked:
    """Reads files under outdir only after their SHA-256 matches SHA256SUMS."""

    def __init__(self, outdir):
        self.outdir, self.sums, self.n = outdir, load_sums(outdir), 0

    def open(self, rel):
        if rel not in self.sums:
            sys.exit(f"not in SHA256SUMS: {rel}")
        path = os.path.join(self.outdir, rel)
        with open(path, "rb") as g:
            data = g.read()
        if hashlib.sha256(data).hexdigest() != self.sums[rel]:
            sys.exit(f"SHA-256 mismatch: {rel}")
        self.n += 1
        return data.decode().splitlines()


def cell_status(r):
    """(healthy, completes) for one cell row, by prereg §1."""
    if r["status"] == "error":
        return False, False
    tsa = int(r["t_SA2"])
    reached = 0 <= tsa <= WINDOW
    limit = tsa if reached else WINDOW
    tsh = int(r["t_short"])
    collapsed = 1 <= tsh <= limit
    failed = r["failure_minute"] != "" and int(r["failure_minute"]) <= limit
    healthy = not (collapsed or failed)
    return healthy, healthy and reached


def recount(chk, width):
    expected = {}
    for r in csv.DictReader(chk.open(f"draws/{width}/cells.csv")):
        expected.setdefault(int(r["draw"]), set()).add(int(r["j"]))
    draws = {d: dict(returned=0, healthy=0, completing=0, t=[]) for d in expected}
    seen = set()
    for path in sorted(glob.glob(os.path.join(chk.outdir, "cells", width, "cells_d*.csv"))):
        for r in csv.DictReader(chk.open(os.path.relpath(path, chk.outdir))):
            d, j = int(r["draw"]), int(r["j"])
            if (d, j) in seen or j not in expected.get(d, ()):
                sys.exit(f"{width}: unexpected or duplicate cell row draw {d} j {j}")
            seen.add((d, j))
            h, c = cell_status(r)
            s = draws[d]
            s["returned"] += 1
            s["healthy"] += h
            s["completing"] += c
            if h:
                s["t"].append(int(r["t_SA2"]) if c else math.inf)
    out = []
    for d in sorted(draws):
        s = draws[d]
        if s["returned"] < math.ceil(0.9 * len(expected[d])):
            sys.exit(f"{width}: draw {d} returned {s['returned']} of {len(expected[d])} cells")
        ts = sorted(s["t"])
        T = ts[math.ceil(len(ts) / 2) - 1] if ts else None
        out.append(dict(width=width, draw=d, expected=len(expected[d]), returned=s["returned"],
                        healthy=s["healthy"], completing=s["completing"],
                        completion=s["completing"] / s["returned"], viable=s["healthy"] >= 1,
                        T=None if T is None else (WINDOW if T == math.inf else T),
                        censored=None if T is None else T == math.inf))
    return out


def crosscheck(chk, width, rows):
    """Draw by draw against KIM-58's aggregate.py output. Returns the number of draws compared."""
    ref = {int(r["draw"]): r for r in csv.DictReader(chk.open(f"summary/draws_{width}.csv"))}
    if set(ref) != {r["draw"] for r in rows}:
        sys.exit(f"{width}: draw sets differ from summary/draws_{width}.csv")
    for r in rows:
        q = ref[r["draw"]]
        mine = (r["returned"], r["healthy"], r["completing"], r["viable"],
                "" if r["T"] is None else str(r["T"]), "" if r["T"] is None else str(r["censored"]))
        theirs = (int(q["returned"]), int(q["healthy"]), int(q["completing"]), q["dropped"] == "",
                  q["T"], q["censored"])
        if mine != theirs:
            sys.exit(f"{width}: draw {r['draw']} recount {mine} != KIM-58 {theirs}")
    return len(rows)


def wilson(k, n, z=1.959963984540054):
    p = k / n
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return mid - half, mid + half


def cluster_boot(num, den, rng):
    """95% percentile interval of sum(num)/sum(den), resampling draws with replacement."""
    num, den = np.asarray(num, float), np.asarray(den, float)
    idx = rng.integers(0, len(num), size=(B, len(num)))
    stats = num[idx].sum(axis=1) / den[idx].sum(axis=1)
    return tuple(np.quantile(stats, [0.025, 0.975]))


def summarise(rows, rng):
    n = len(rows)
    comp = [r["completing"] for r in rows]
    ret = [r["returned"] for r in rows]
    heal = [r["healthy"] for r in rows]
    viable = sum(r["viable"] for r in rows)
    half_plus = sum(r["completion"] >= 0.5 for r in rows)
    fr = np.array([r["completion"] for r in rows])
    return dict(
        draws=n, cells=sum(ret),
        completing=sum(comp), completing_share=sum(comp) / sum(ret),
        completing_ci=cluster_boot(comp, ret, rng),
        healthy=sum(heal), healthy_share=sum(heal) / sum(ret),
        healthy_ci=cluster_boot(heal, ret, rng),
        viable=viable, viable_share=viable / n, viable_ci=wilson(viable, n),
        half_plus=half_plus, half_plus_share=half_plus / n, half_plus_ci=wilson(half_plus, n),
        zero=int((fr == 0).sum()), all_cells=int((fr == 1).sum()),
        frac_q=tuple(np.quantile(fr, [0.05, 0.25, 0.5, 0.75, 0.95])),
        # Bin k holds draws with k/10 <= completing/returned < (k+1)/10, the last bin also 1.0.
        # Integer arithmetic: float edges from np.linspace sit above 0.3, 0.6 and 0.7.
        frac_hist=tuple(np.bincount([min(10 * c // n_, 9) for c, n_ in zip(comp, ret)],
                                    minlength=10)),
    )


def pct(x, nd=1):
    return f"{100 * x:.{nd}f}%"


def ci(t, nd=1):
    return f"{100 * t[0]:.{nd}f}–{100 * t[1]:.{nd}f}%"


def figure(all_rows, path_stem):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42})
    colours = {"half": "#4c78a8", "default": "#222222", "double": "#e45756"}
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.8, 2.6), constrained_layout=True)
    for w, g in WIDTHS:
        rows = [r for r in all_rows if r["width"] == w]
        fr = np.sort([r["completion"] for r in rows])
        a.step(fr, np.arange(1, len(fr) + 1) / len(fr), where="post", color=colours[w],
               label=f"gSD {g:.3g}")
        T = np.sort([r["T"] for r in rows if r["viable"]])
        b.step(T, np.arange(1, len(T) + 1) / len(T), where="post", color=colours[w],
               label=f"gSD {g:.3g} ({len(T)} viable draws)")
    a.axvline(PUBLISHED["completing"] / PUBLISHED["cells"], ls="--", lw=0.8, color="grey")
    a.text(0.83, 0.05, "published\nvalues", ha="right", va="bottom", color="grey", fontsize=7)
    a.set(xlabel="per-draw share of cells that complete a cycle", ylabel="share of draws (ECDF)",
          xlim=(0, 1), ylim=(0, 1))
    a.legend(frameon=False, loc="upper left")
    b.axvline(PUBLISHED["T"], ls="--", lw=0.8, color="grey")
    b.axvline(THORNBURG_T, ls=":", lw=0.8, color="grey")
    b.text(PUBLISHED["T"] + 2, 0.05, "published values (99)\nThornburg et al. (97, dotted)",
           color="grey", fontsize=7)
    b.set(xlabel="per-draw doubling time T (min; 180 is censored)",
          ylabel="share of viable draws (ECDF)", xlim=(60, 182), ylim=(0, 1))
    b.legend(frameon=False, loc="upper left", fontsize=7)
    fig.savefig(path_stem + ".pdf", metadata={"CreationDate": None})
    fig.savefig(path_stem + ".png", dpi=200)


def main():
    outdir, resdir = os.path.realpath(sys.argv[1]), sys.argv[2]
    os.makedirs(resdir, exist_ok=True)
    chk = Checked(outdir)
    rng = np.random.default_rng(SEED)
    all_rows, summ, compared = [], {}, 0
    for w, _ in WIDTHS:
        rows = recount(chk, w)
        compared += crosscheck(chk, w, rows)
        all_rows += rows
        summ[w] = summarise(rows, rng)

    with open(os.path.join(resdir, "draws_viability.csv"), "w", newline="") as f:
        keys = ["width", "draw", "expected", "returned", "healthy", "completing", "completion",
                "viable", "T", "censored"]
        wr = csv.DictWriter(f, fieldnames=keys)
        wr.writeheader()
        for r in all_rows:
            wr.writerow({k: (f"{r[k]:.4f}" if k == "completion" else ("" if r[k] is None else r[k]))
                         for k in keys})

    with open(os.path.join(resdir, "summary.tsv"), "w") as f:
        cols = ["width", "gsd", "draws", "cells", "completing", "completing_share", "completing_lo",
                "completing_hi", "healthy", "healthy_share", "healthy_lo", "healthy_hi", "viable",
                "viable_share", "viable_lo", "viable_hi", "half_plus", "half_plus_lo", "half_plus_hi",
                "frac_q05", "frac_q25", "frac_q50", "frac_q75", "frac_q95", "zero", "all_cells"]
        f.write("\t".join(cols) + "\n")
        for w, g in WIDTHS:
            s = summ[w]
            vals = [w, g, s["draws"], s["cells"], s["completing"], s["completing_share"],
                    *s["completing_ci"], s["healthy"], s["healthy_share"], *s["healthy_ci"],
                    s["viable"], s["viable_share"], *s["viable_ci"], s["half_plus"],
                    *s["half_plus_ci"], *s["frac_q"], s["zero"], s["all_cells"]]
            f.write("\t".join(f"{v:.4f}" if isinstance(v, float) else str(v) for v in vals) + "\n")

    p = PUBLISHED
    lo, hi = wilson(p["completing"], p["cells"])
    md = ["# KIM-59 viability summary (generated by viability.py)", "",
          f"Archive `{outdir}`. Files read, each checked against its SHA256SUMS: {chk.n}. "
          f"Draws compared with KIM-58's `summary/draws_<width>.csv`: {compared}, disagreements 0.",
          f"Bootstrap B = {B}, seed {SEED}. numpy {np.__version__}, Python {platform.python_version()}.",
          "", "| | published values | " + " | ".join(f"gSD {g:.3g} ({w})" for w, g in WIDTHS) + " |",
          "|---|---|" + "---|" * len(WIDTHS),
          f"| cells that complete a cycle | {p['completing']} of {p['cells']} ({pct(p['completing'] / p['cells'])}; "
          f"Wilson {ci((lo, hi))}) | "
          + " | ".join(f"{summ[w]['completing']:,} of {summ[w]['cells']:,} ({pct(summ[w]['completing_share'])}; "
                       f"{ci(summ[w]['completing_ci'])})" for w, _ in WIDTHS) + " |",
          f"| healthy cells | {p['healthy']} of {p['cells']} | "
          + " | ".join(f"{summ[w]['healthy']:,} ({pct(summ[w]['healthy_share'])}; {ci(summ[w]['healthy_ci'])})"
                       for w, _ in WIDTHS) + " |",
          "| viable draws (at least one healthy cell) | — | "
          + " | ".join(f"{summ[w]['viable']} of {summ[w]['draws']} ({pct(summ[w]['viable_share'])}; "
                       f"Wilson {ci(summ[w]['viable_ci'])})" for w, _ in WIDTHS) + " |",
          "| draws with at least half their cells completing | — | "
          + " | ".join(f"{summ[w]['half_plus']} ({pct(summ[w]['half_plus_share'])}; Wilson {ci(summ[w]['half_plus_ci'])})"
                       for w, _ in WIDTHS) + " |",
          "| draws in which no cell completes / every cell completes | — | "
          + " | ".join(f"{summ[w]['zero']} / {summ[w]['all_cells']}" for w, _ in WIDTHS) + " |",
          "| per-draw completion fraction: 5%, 25%, 50%, 75%, 95% | — | "
          + " | ".join(", ".join(f"{x:.2f}" for x in summ[w]["frac_q"]) for w, _ in WIDTHS) + " |",
          "", "Per-draw completion fraction, draws per bin of 0.1 (0–0.1, …, 0.9–1.0):", ""]
    md += [f"- {w}: " + ", ".join(str(int(x)) for x in summ[w]["frac_hist"]) for w, _ in WIDTHS]
    with open(os.path.join(resdir, "summary.md"), "w") as f:
        f.write("\n".join(md) + "\n")
    figure(all_rows, os.path.join(resdir, "viability"))
    print("\n".join(md))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""KIM-58: the width rule's two tests, read post-hoc on the production run, and the
collapse-then-double counts quoted in result.md §3 and §4.

    python3 -I dev/scripts/fullcell_prior_predictive/width_check.py <production outdir>

Standard library only; read-only. It reads:
- the committed per-draw summaries in results/{pilot,production}/;
- the archive's cell rows, <outdir>/cells/<width>/cells_d*.csv;
- KIM-180's published-value cells.
It prints the numbers result.md quotes. results/production/width_check.txt holds its output
for the run of record.

The width rule (Decision log 2026-11-29) was frozen as two tests on 20 draws × 5 cells per
gSD step:
1. at least 80% of draws keep a healthy cell;
2. at least half of the cells are healthy.
"Like-for-like" here means production read at 5 cells per draw. That is done two ways:
cells j = 1–5 of each draw (the j order is the draws' cell order, independent of outcome),
and the exact expectation over all 5-cell subsets of each draw's 100 cells.
"""
import csv
import glob
import os
import random
import statistics as st
import sys
from math import comb, sqrt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from aggregate import cell_outcome  # noqa: E402  (prereg §1, the same code as the summaries)

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
KIM180 = os.path.join(HERE, "..", "fullcell_doubling_kim180", "results", "ensemble", "ensemble_cells.csv")
SEED, NRESAMPLE = 20261129, 20000


def draws(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def cells(outdir, w):
    by = {}
    for p in glob.glob(os.path.join(outdir, "cells", w, "cells_d*.csv")):
        with open(p) as f:
            for r in csv.DictReader(f):
                by.setdefault(int(r["draw"]), []).append(r)
    return by


def clustered_se(fracs):
    return st.stdev(fracs) / sqrt(len(fracs))


def main():
    outdir = os.path.realpath(sys.argv[1])
    print(f"# width_check.py on {outdir}\n")
    pil = draws(os.path.join(RES, "pilot", "draws_g1.3.csv"))
    pf = [int(r["healthy"]) / int(r["expected"]) for r in pil]
    print(f"pilot gSD 1.3: draws keeping a healthy cell {sum(int(r['healthy']) >= 1 for r in pil)} of {len(pil)}; "
          f"healthy cells {sum(int(r['healthy']) for r in pil)} of {sum(int(r['expected']) for r in pil)}, "
          f"clustered SE {100 * clustered_se(pf):.1f} points")
    for w in ("half", "default"):
        rows = draws(os.path.join(RES, "production", f"draws_{w}.csv"))
        h = [int(r["healthy"]) for r in rows]
        by = cells(outdir, w)
        kept5 = cells5 = 0
        for d, rs in by.items():
            first5 = [r for r in rs if int(r["j"]) <= 5]
            hs = [cell_outcome(r, 180)[0] for r in first5]
            kept5 += any(hs)
            cells5 += sum(hs)
        exp_kept = sum(1 - comb(100 - x, 5) / comb(100, 5) for x in h)
        # Resample the pilot's design from this width: 20 draws with replacement, 5 of each
        # draw's 100 cells without replacement; pass = both tests.
        rng = random.Random(SEED)
        passes = 0
        for _ in range(NRESAMPLE):
            kept = healthy = 0
            for d in (rng.randrange(len(h)) for _ in range(20)):
                k = sum(1 for c in rng.sample(range(100), 5) if c < h[d])
                kept += k >= 1
                healthy += k
            passes += kept >= 16 and healthy >= 50
        print(f"\nproduction {w}:")
        print(f"  test 1, draws keeping a healthy cell at 5 cells per draw: {kept5} of {len(by)} (cells j = 1-5); "
              f"{exp_kept:.1f} expected over all 5-cell subsets")
        print(f"  test 2, healthy cells: {cells5} of {5 * len(by)} = {100 * cells5 / (5 * len(by)):.1f}% (cells j = 1-5); "
              f"{100 * sum(h) / (100 * len(h)):.1f}% over all cells, clustered SE {100 * clustered_se([x / 100 for x in h]):.1f} points")
        print(f"  20 x 5 resamples passing both tests: {passes / NRESAMPLE:.3f} ({NRESAMPLE} resamples, seed {SEED})")
        n_cd = sum(1 for rs in by.values() for r in rs if r["status"] != "error" and int(r["t_SA2"]) >= 0
                   and 1 <= int(r["t_short"]) <= int(r["t_SA2"]) and not r["failure_minute"])
        n_unh = sum(1 for rs in by.values() for r in rs if not cell_outcome(r, 180)[0])
        print(f"  collapse-flagged cells that still reach t_SA2: {n_cd} of {100 * len(by)} cells; "
              f"{n_unh} unhealthy cells in all")
        t120 = sum(1 for r in rows if r["T120"] != "")
        print(f"  draws ranked at the 120-min cut: {t120}")
    with open(KIM180) as f:
        k = list(csv.DictReader(f))
    reach = sum(int(r["t_SA2"]) >= 0 for r in k)
    cd = sum(int(r["t_SA2"]) >= 0 and 1 <= int(r["t_short"]) <= int(r["t_SA2"]) for r in k)
    print(f"\nKIM-180 published values (job 21839731): {reach} of {len(k)} reach t_SA2; "
          f"{cd} of them collapse first (so are unhealthy)")


if __name__ == "__main__":
    main()

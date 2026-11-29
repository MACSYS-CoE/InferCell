#!/usr/bin/env python3
"""KIM-186 stage 1: each draw's doubling time T and its Monte Carlo variance v_d.

    python3 -I dev/scripts/fullcell_variance/vd.py <KIM-58 outdir> <results dir>

Draw-level only: it reads KIM-58's cell rows and never its constants (u.csv), so no
constant is related to any outcome here (prereg/kim-180 §5).

- T, health and the drops are KIM-58's aggregate.py (prereg §1 and §3 with Amendment 1),
  imported, not re-implemented. Each draw's T must equal KIM-58's committed
  results/production/draws_<width>.csv, or the stage stops.
- v_d (prereg §4.1, Amendment 1 item 1): B = 200 resamples of the draw's returned cells,
  with replacement, health judged again per resampled cell. Each resample's median (the
  ceil(n/2)-th smallest t_SA2 over its n healthy cells) is capped at 180, and a resample
  with no healthy cell counts as 180. v_d is the variance of the 200 capped medians, with
  divisor B - 1. One random.Random(20261128) per width, used over the ranked draws in
  draw order, and over each draw's cells in order of j.

Writes <results dir>/vd_<width>.csv: draw, ranked, T, v_d, healthy, returned.
"""
import csv
import glob
import math
import os
import random
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PP = os.path.join(HERE, "..", "fullcell_prior_predictive")
sys.path.insert(0, PP)
import aggregate  # noqa: E402  (KIM-58's §1/§3 logic)

WINDOW, B, SEED = 180, 200, 20261128
WIDTHS = ("default", "half", "double")


def capped_median(outcomes):
    ts = sorted(t for h, t in outcomes if h)
    if not ts:
        return WINDOW
    t = ts[math.ceil(len(ts) / 2) - 1]
    return WINDOW if t == math.inf else t


def main():
    outdir, resdir = sys.argv[1], sys.argv[2]
    os.makedirs(resdir, exist_ok=True)
    for w in WIDTHS:
        expected = {}
        with open(os.path.join(outdir, "draws", w, "cells.csv")) as f:
            for r in csv.DictReader(f):
                expected.setdefault(int(r["draw"]), set()).add(int(r["j"]))
        rows = {}
        for path in sorted(glob.glob(os.path.join(outdir, "cells", w, "cells_d*.csv"))):
            with open(path) as f:
                for r in csv.DictReader(f):
                    rows.setdefault(int(r["draw"]), {}).setdefault(int(r["j"]), r)
        ref = {}
        with open(os.path.join(PP, "results", "production", f"draws_{w}.csv")) as f:
            for r in csv.DictReader(f):
                ref[int(r["draw"])] = r
        rng = random.Random(SEED)
        out, mismatches = [], 0
        for d in sorted(expected):
            cells = [rows.get(d, {})[j] for j in sorted(rows.get(d, {}))]
            s = aggregate.draw_summary(cells, len(expected[d]), WINDOW)
            ranked = not s["dropped"]
            want = ref[d]["T"]
            got = "" if not ranked else str(int(s["T"]))
            if got != want or str(ranked) != str(not ref[d]["dropped"]):
                mismatches += 1
            vd = ""
            if ranked:
                outc = [aggregate.cell_outcome(r, WINDOW) for r in cells]
                n = len(outc)
                meds = [capped_median([outc[rng.randrange(n)] for _ in range(n)]) for _ in range(B)]
                vd = statistics.variance(meds)
            out.append(dict(draw=d, ranked=ranked, T=got, v_d=vd, healthy=s["healthy"],
                            returned=s["returned"]))
        if mismatches:
            sys.exit(f"{w}: {mismatches} draws differ from KIM-58's draws_{w}.csv")
        with open(os.path.join(resdir, f"vd_{w}.csv"), "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(out[0].keys()))
            wr.writeheader()
            for r in out:
                wr.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in r.items()})
        rk = [r for r in out if r["ranked"]]
        vds = [r["v_d"] for r in rk]
        Ts = [float(r["T"]) for r in rk]
        print(f"{w}: draws {len(out)}, ranked {len(rk)}, T matches KIM-58 on all; "
              f"Var(T) (divisor N) {statistics.pvariance(Ts):.3f}, mean v_d {statistics.mean(vds):.3f}, "
              f"median v_d {statistics.median(vds):.3f}, max v_d {max(vds):.1f}; "
              f"ranked with <= 3 healthy: {sum(1 for r in rk if r['healthy'] <= 3)}")


if __name__ == "__main__":
    main()

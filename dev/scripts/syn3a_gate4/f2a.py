#!/usr/bin/env python3
"""KIM-239: F2A's data. Reported, not gated (spec/prereg/kim-239.md, section 5).

  python3 f2a.py <outdir>

Writes into <outdir>/summary/:
  f2a_defaults_minutes.csv  engine, seed, minute, summary: the 5th, 50th and 95th percentiles
                            and the mean over the cells that have the minute
  f2a_defaults_cells.csv    engine, procid, seed: completion, collapse, doubling time
  f2a_draws.csv             per prior draw: the fractions, the median doubling time and the
                            medians at minute 60 (InferCell's records)
  f2a_spread.csv            at the defaults, each summary's two-sample statistic: InferCell
                            against SpeedyCell at the same seed, and SpeedyCell's seed 1
                            against its seed 2 with the 99th percentile over random splits"""
import os
import sys

import numpy as np

from common import cells, minutes, outcome
from fallback import MINUTE, N_FRACTIONS, N_SPLITS, SEED, SUMMARIES, statistics, upper


def row_of(r, ms):
    done, coll, t = outcome(r)
    m = [x for x in ms if x["minute"] == MINUTE]
    return [float(done), float(coll), np.nan if t is None else float(t)] + \
        ([float(m[0][s]) for s in SUMMARIES[3:]] if m else [np.nan] * len(SUMMARIES[3:]))


def main():
    outdir = sys.argv[1]
    out = os.path.join(outdir, "summary")
    os.makedirs(out, exist_ok=True)
    table = {}
    with open(os.path.join(out, "f2a_defaults_minutes.csv"), "w") as fm, open(os.path.join(out, "f2a_defaults_cells.csv"), "w") as fc:
        fm.write("engine,seed,minute,summary,n,p05,p50,p95,mean\n")
        fc.write("engine,procid,seed,completes,collapses,doubling_time\n")
        for e in ("speedycell", "infercell"):
            rows, mins = cells(outdir, e, "defaults"), minutes(outdir, e, "defaults")
            for seed in (1, 2):
                sel = sorted((r for r in rows if int(r["seed"]) == seed), key=lambda r: int(r["procid"]))
                ms = [mins.get((int(r["task"]), int(r["j"])), []) for r in sel]
                for r in sel:
                    d, c, t = outcome(r)
                    fc.write("%s,%s,%d,%d,%d,%s\n" % (e, r["procid"], seed, d, c, "" if t is None else t))
                table[e, seed] = np.array([row_of(r, m) for r, m in zip(sel, ms)])
                by = {}
                for m in ms:
                    for x in m:
                        by.setdefault(x["minute"], []).append(x)
                for k in sorted(by):
                    for s in by[k][0]:
                        if s in ("j", "minute"):
                            continue
                        v = np.array([x[s] for x in by[k]], float)
                        fm.write("%s,%d,%d,%s,%d,%.6g,%.6g,%.6g,%.6g\n" % ((e, seed, k, s, len(v)) + tuple(np.percentile(v, [5, 50, 95])) + (v.mean(),)))
    rng = np.random.default_rng(SEED)
    with open(os.path.join(out, "f2a_spread.csv"), "w") as f:
        f.write("summary,infercell_vs_speedycell_seed1,infercell_vs_speedycell_seed2,speedycell_seed1_vs_seed2,p99_random_splits\n")
        n = len(table["speedycell", 1])
        one = (np.arange(2 * n) < n)[None, :]
        splits = rng.permuted(np.tile(one, (N_SPLITS, 1)), axis=1)
        for s, name in enumerate(SUMMARIES):
            def stat(a, b, lab=one):
                return statistics(np.concatenate([table[a][:, s], table[b][:, s]]), s < N_FRACTIONS, lab)
            f.write("%s,%.6g,%.6g,%.6g,%.6g\n" % (name, stat(("infercell", 1), ("speedycell", 1))[0], stat(("infercell", 2), ("speedycell", 2))[0],
                                                 stat(("speedycell", 1), ("speedycell", 2))[0],
                                                 upper(stat(("speedycell", 1), ("speedycell", 2), splits))))
    rows, mins = cells(outdir, "infercell", "draws"), minutes(outdir, "infercell", "draws")
    with open(os.path.join(out, "f2a_draws.csv"), "w") as f:
        f.write("draw,n_minute%d," % MINUTE + ",".join(SUMMARIES) + "\n")
        for d in sorted({int(r["task"]) for r in rows}):
            x = np.array([row_of(r, mins.get((d, int(r["j"])), [])) for r in rows if int(r["task"]) == d])
            v = [x[:, s].mean() if s < N_FRACTIONS else (np.nanmedian(x[:, s]) if (~np.isnan(x[:, s])).any() else np.nan) for s in range(len(SUMMARIES))]
            f.write("%d,%d," % (d, (~np.isnan(x[:, 3])).sum()) + ",".join("" if np.isnan(y) else "%.6g" % y for y in v) + "\n")
    print(open(os.path.join(out, "f2a_spread.csv")).read())


if __name__ == "__main__":
    main()

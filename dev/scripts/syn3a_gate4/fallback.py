#!/usr/bin/env python3
"""KIM-239, gate 4(b)'s fallback: the two-sample test (spec/prereg/kim-239.md, section 4).
It decides only if a paired digest differed.

  python3 fallback.py <outdir>       reads the arms fb_A, fb_B (SpeedyCell), fb_C (InferCell)
  python3 fallback.py --selftest     false alarms and power on synthetic ensembles

Each theta has three arrays, cells x summaries, with NaN where a summary is undefined for a
cell. The first two summaries are 0/1 outcomes, compared by the absolute difference of
their means; the others by the Kolmogorov-Smirnov distance."""
import json
import os
import sys

import numpy as np

from common import N_CELLS, N_DRAWS, cells, minutes, outcome

SUMMARIES = ["completes", "collapses", "doubling_time", "CellV", "CellSA", "M_atp_c", "agg_NTP", "agg_dNTP", "M_pep_c",
             "agg_aa_free", "agg_mRNA", "agg_protein", "genes_total"]
N_FRACTIONS = 2        # the first two summaries are fractions
MINUTE = 60            # the fixed minute of every summary after doubling_time
MIN_USABLE = 5         # fewer usable cells in any ensemble: the pair is dropped
N_SPLITS = 1000
LEVEL = 0.99
SEED = 20261211


def statistics(x, isfrac, labels):
    """The two-sample statistic for each labelling: x is the pooled sample, labels a
    (splits x cells) array of booleans, true for the first sample."""
    use = ~np.isnan(x)
    if not use.any():
        return np.full(len(labels), np.nan)
    x, lab = x[use], labels[:, use]
    order = np.argsort(x, kind="stable")
    x, lab = x[order], lab[:, order]
    n1 = lab.sum(1, keepdims=True)
    n2 = lab.shape[1] - n1
    with np.errstate(divide="ignore", invalid="ignore"):
        if isfrac:
            s = np.abs((lab * x).sum(1, keepdims=True) / n1 - (~lab * x).sum(1, keepdims=True) / n2)[:, 0]
        else:
            last = np.append(x[1:] != x[:-1], True)          # compare the ECDFs after each distinct value
            c1 = np.cumsum(lab, 1)[:, last]
            c2 = np.cumsum(~lab, 1)[:, last]
            s = np.abs(c1 / n1 - c2 / n2).max(1)
    return np.where(np.isfinite(s), s, 0.0)                  # a relabelling that leaves one side empty


def upper(v):
    return np.quantile(v, LEVEL, method="higher")


def test(thetas, rng, nsplits=N_SPLITS):
    """thetas: a list of (A, B, C). Returns the count over the line, its cap and the table."""
    nsum = thetas[0][0].shape[1]
    count, null = 0, np.zeros(nsplits, int)
    table, dropped = [], 0
    for q, (A, B, C) in enumerate(thetas):
        na, nb, nc = len(A), len(B), len(C)
        splitAB = rng.permuted(np.tile(np.arange(na + nb) < na, (nsplits, 1)), axis=1)
        splitAC = rng.permuted(np.tile(np.arange(na + nc) < na, (nsplits, 1)), axis=1)    # whole cells move
        trueAC = (np.arange(na + nc) < na)[None, :]
        for s in range(nsum):
            if min((~np.isnan(E[:, s])).sum() for E in (A, B, C)) < MIN_USABLE:
                dropped += 1
                continue
            frac = s < N_FRACTIONS
            line = upper(statistics(np.concatenate([A[:, s], B[:, s]]), frac, splitAB))
            pooled = np.concatenate([A[:, s], C[:, s]])
            obs = statistics(pooled, frac, trueAC)[0]
            count += obs > line
            null += statistics(pooled, frac, splitAC) > line
            table.append((q, s, float(obs), float(line), bool(obs > line)))
    return int(count), int(upper(null)), table, dropped


def ensemble(outdir, engine, arm):
    rows, mins = cells(outdir, engine, arm), minutes(outdir, engine, arm)
    out = [[] for _ in range(N_DRAWS + 1)]
    for r in rows:
        done, coll, t = outcome(r)
        m = [x for x in mins.get((int(r["task"]), int(r["j"])), []) if x["minute"] == MINUTE]
        at60 = [float(m[0][s]) for s in SUMMARIES[3:]] if m else [np.nan] * len(SUMMARIES[3:])
        out[int(r["task"])].append([float(done), float(coll), np.nan if t is None else float(t)] + at60)
    bad = [q for q, x in enumerate(out) if len(x) != N_CELLS]
    if bad:
        raise SystemExit("%s has thetas without %d cells: %s" % (arm, N_CELLS, bad))
    return [np.array(x) for x in out]


def selftest():
    """Synthetic ensembles with correlated summaries: 51 thetas x 100 cells x 13 summaries."""
    rng = np.random.default_rng(SEED)
    nq, ns, sims, splits = N_DRAWS + 1, len(SUMMARIES), 100, 200

    def draw(shift):
        z = 0.6 * rng.standard_normal((N_CELLS, 1)) + 0.8 * rng.standard_normal((N_CELLS, ns))
        z[:, :N_FRACTIONS] = z[:, :N_FRACTIONS] > 0.3
        z[:, N_FRACTIONS:] = np.round(20 * (z[:, N_FRACTIONS:] + shift))     # ties, as in counts
        z[z[:, 0] == 0, 2] = np.nan                                          # doubling time, completing cells only
        return z

    out = {}
    for name, shift in (("identical engines", 0.0), ("every summary shifted by 0.3 SD", 0.3)):
        fails, every = 0, 0
        for _ in range(sims):
            c, cap, _, _ = test([(draw(0.0), draw(0.0), draw(shift)) for _ in range(nq)], rng, splits)
            fails += c > cap
            every += c > 0
        out[name] = dict(sims=sims, splits=splits, gate_fails=fails, some_pair_over_its_line=every)
    print(json.dumps(out, indent=1))
    ok = out["identical engines"]["gate_fails"] <= 5 and out["every summary shifted by 0.3 SD"]["gate_fails"] >= 95
    print("SELFTEST " + ("PASS" if ok else "FAIL"))
    sys.exit(0 if ok else 1)


def main():
    if sys.argv[1] == "--selftest":
        selftest()
    outdir = sys.argv[1]
    A, B = ensemble(outdir, "speedycell", "fb_A"), ensemble(outdir, "speedycell", "fb_B")
    C = ensemble(outdir, "infercell", "fb_C")
    count, cap, table, dropped = test(list(zip(A, B, C)), np.random.default_rng(SEED))
    os.makedirs(os.path.join(outdir, "summary"), exist_ok=True)
    with open(os.path.join(outdir, "summary", "fallback.csv"), "w") as f:
        f.write("theta,summary,statistic,line,over\n")
        for q, s, o, l, over in table:
            f.write("%d,%s,%.6g,%.6g,%d\n" % (q, SUMMARIES[s], o, l, over))
    print("FALLBACK %s: %d of %d pairs over their line, cap %d; %d pairs dropped" %
          ("PASS" if count <= cap else "FAIL", count, len(table), cap, dropped))
    sys.exit(0 if count <= cap else 1)


if __name__ == "__main__":
    main()

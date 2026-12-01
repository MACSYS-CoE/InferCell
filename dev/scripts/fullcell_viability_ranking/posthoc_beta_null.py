#!/usr/bin/env python3
"""KIM-231 post-hoc: a permutation null on the all-draws |beta|, at the C the fit chose.

    python3 -I dev/scripts/fullcell_viability_ranking/posthoc_beta_null.py <KIM-58 outdir> <outdir> [workers]

POST-HOC. Added after the run of record (job 22093964, ranking.py at 1ca8a93), in answer
to PR #223's review. The review found that, at the default width, the inner CV chooses C
through the intercept: permuted labels choose the same C and keep about 150 to 250
constants. So a constant's |beta| in ranking_<width>.tsv carries no reading by itself.
This script asks which |beta| stand above the noise floor of the same fit. It changes
nothing in ranking.py or in the results of job 22093964.

The fit is ranking.py's own l1cv with Cs = [C_], where C_ is the C that the all-draws fit
chose at that width. The script asserts that this reproduces ranking_<width>.tsv's beta.
(sklearn 1.7.1's LogisticRegressionCV refit does not pass intercept_scaling on, so every
reported beta was fitted at intercept_scaling 1, while C was chosen at 10. Holding C
through l1cv keeps this null like for like with the reported fits.)

The null: 200 label permutations, y_p = default_rng(7000 + p).permutation(y), each refitted
at the same fixed C. The rule, fixed before the run:

- individual: constant j stands above the noise floor if |beta_j| exceeds the 95th
  percentile of the null's rank-1 |beta| (the largest |beta| in each permuted fit). It
  gets p_max = (1 + #{null rank-1 >= |beta_j|}) / 201. Only this licenses naming a
  constant;
- aggregate: rank k gets p_k = (1 + #{null rank-k >= observed rank-k}) / 201. K is the
  largest k with p_i <= 0.05 for every i <= k. This says how many of the top ranks
  exceed noise together; it names none of them.

It runs at the default and double widths. The half width is not read (design.md). Holding
C fixed is the conservative choice: on permuted labels, a C chosen per permutation is
smaller (default) or at the all-zero edge (double, 736 of 1,000 null fits in job
22093964), and either gives smaller null |beta|.
"""
import csv
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ranking as R  # noqa: E402

WIDTHS = ("default", "double")
NPERM = 200
PSEED = 7000
SHOW = (1, 2, 3, 4, 5, 10, 25, 50)


def fixed_fit(X, y, C):
    m = R.l1cv(R.SEED)
    m.set_params(Cs=[C])
    return m.fit(X, y).coef_[0]


def null_task(task):
    width, y, C, p = task
    yp = np.random.default_rng(PSEED + p).permutation(y)
    return np.sort(np.abs(fixed_fit(R._X[width], yp, C)))[::-1]


def reported_beta(resdir, width, ids):
    with open(os.path.join(resdir, f"ranking_{width}.tsv")) as f:
        b = {r["ID"]: float(r["beta"]) for r in csv.DictReader(f, delimiter="\t")}
    return np.array([b[i] for i in ids])


def report(width, ids, mods, beta, C, N, tblock):
    absb = np.abs(beta)
    order = R.topk_ranking(beta, len(beta))
    obs = np.sort(absb)[::-1]
    r1 = N[:, 0]
    q95 = float(np.quantile(r1, 0.95))
    pmax = lambda v: (1 + int((r1 >= v).sum())) / (1 + NPERM)  # noqa: E731
    pk = np.array([(1 + int((N[:, k] >= obs[k]).sum())) / (1 + NPERM) for k in range(len(obs))])
    K = int(np.argmax(pk > 0.05)) if (pk > 0.05).any() else len(pk)
    clear = [j for j in order if absb[j] > q95]
    L = [f"## {width} (C = {C:.4g}, {int((beta != 0).sum())} nonzero)", "",
         f"Null rank-1 |beta| over {NPERM} permutations: median {np.median(r1):.3f}, "
         f"95th percentile **{q95:.3f}**, max {r1.max():.3f}. "
         f"Nonzero per null fit: {int((N > 0).sum(1).min())} to {int((N > 0).sum(1).max())} "
         f"(median {int(np.median((N > 0).sum(1)))}).", "",
         f"**Above the noise floor individually** (|beta| > {q95:.3f}): {len(clear)}.", "",
         "| rank | constant | module | beta | p_max |", "|---|---|---|---|---|"]
    L += [f"| {r + 1} | {ids[j]} | {mods[j]} | {beta[j]:+.3f} | {pmax(absb[j]):.3f} |"
          for r, j in enumerate(order[:max(len(clear), 5)])]
    L += ["", f"**Aggregate:** ranks 1 to {K} each exceed the null at the same rank "
          "(p_k <= 0.05); this names no constant.", "",
          "| rank | observed |beta| | null median, same rank | null 95th pct, same rank | p_k |",
          "|---|---|---|---|---|"]
    L += [f"| {k} | {obs[k - 1]:.3f} | {np.median(N[:, k - 1]):.3f} | "
          f"{np.quantile(N[:, k - 1], 0.95):.3f} | {pk[k - 1]:.3f} |" for k in SHOW]
    rank = {j: r + 1 for r, j in enumerate(order)}
    L += ["", "T's block (KIM-186):", "", "| constant | rank | beta | p_max |", "|---|---|---|---|"]
    for name in tblock:
        j = ids.index(name)
        L.append(f"| {name} | {rank[j]} | {beta[j]:+.3f} | {pmax(absb[j]):.3f} |" if j in rank
                 else f"| {name} | not selected | 0 | — |")
    return L


def main():
    outdir, resdir = sys.argv[1], sys.argv[2]
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
    sums = R.load_sums(outdir)
    ids, mods = R.read_modules()
    tblock = R.read_T_block()
    data = {w: R.load(outdir, sums, w, ids) for w in WIDTHS}
    out = ["# KIM-231 post-hoc: a permutation null on the all-draws |beta|", "",
           "POST-HOC (PR #223 review). The rule is in posthoc_beta_null.py's docstring, fixed "
           "before this run. C is held at the all-draws fit's C_; labels are permuted "
           f"{NPERM} times (default_rng({PSEED} + p)).", ""]
    with ProcessPoolExecutor(workers, initializer=R.init_worker,
                             initargs=({w: data[w][0] for w in WIDTHS},)) as pool:
        for w in WIDTHS:
            X, y = data[w]
            C = float(R.l1cv(R.SEED).fit(X, y).C_[0])
            beta = fixed_fit(X, y, C)
            d = np.abs(beta - reported_beta(here, w, ids)).max()
            assert d < 1e-5, f"{w}: fixed-C beta differs from ranking_{w}.tsv by {d}"
            N = np.array(list(pool.map(null_task, [(w, y, C, p) for p in range(NPERM)])))
            out += report(w, ids, mods, beta, C, N, tblock) + [""]
            print(f"{w}: done, max|beta - tsv| {d:.1e}", flush=True)
    with open(os.path.join(resdir, "posthoc_beta_null.md"), "w") as f:
        f.write("\n".join(out))


if __name__ == "__main__":
    main()

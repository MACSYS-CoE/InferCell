#!/usr/bin/env python3
"""KIM-231 smoke: ranking.py's pipeline on synthetic labels only, never KIM-59's.

    python3 -I dev/scripts/fullcell_viability_ranking/smoke.py <KIM-58 outdir> [workers]

It reads the default width's real u (checksummed), so the features are the run's own, and
sets two kinds of label in place of the viable flag:

- planted: y = 1[x_a + x_b + 0.5 e > t], e ~ N(0, 1), t set so 164 of 1,000 are 0, as at
  the default width. The all-draws fit must rank a and b first and second, and the mean
  AUC must exceed the null's 95th percentile;
- random: 836 ones and 164 zeros in random order. The mean AUC must not exceed the null's
  95th percentile (it can, about 5% of the time, by chance).

It runs one repeat of the outer CV and 20 permutations, so it is cheap. Nothing here reads
a viable flag, so no constant is related to any outcome.
"""
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ranking as R  # noqa: E402

A, B = 13, 500  # FBA.kcatF's column and an arbitrary other


def run(X, y, workers, nperm):
    with ProcessPoolExecutor(workers, initializer=R.init_worker, initargs=({"default": X},)) as pool:
        return R.analyse("default", X, y, pool, nperm=nperm)


def main():
    outdir = sys.argv[1]
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    R.NREP = 1
    ids, _ = R.read_modules()
    _, X = R.read_u(outdir, R.load_sums(outdir), "default", ids)
    rng = np.random.default_rng(20261201)
    z = X[:, A] + X[:, B] + 0.5 * rng.standard_normal(len(X))
    y = (z > np.sort(z)[163]).astype(int)
    assert int((1 - y).sum()) == 164
    t0 = time.time()
    a = run(X, y, workers, 20)
    top2 = set(R.ranking_order(a["beta"], a["sel"])[:2])
    print(f"planted ({ids[A]}, {ids[B]}): AUC {a['auc'].mean():.3f}, null q95 {a['q95']:.3f}, "
          f"top 2 {[ids[i] for i in top2]}, nonzero {int((a['beta'] != 0).sum())}, "
          f"C {a['C']:.4g}, {time.time() - t0:.0f} s")
    ok1 = top2 == {A, B} and a["auc"].mean() > a["q95"]
    yr = rng.permutation(np.r_[np.ones(836, int), np.zeros(164, int)])
    t0 = time.time()
    b = run(X, yr, workers, 20)
    print(f"random: AUC {b['auc'].mean():.3f}, null q95 {b['q95']:.3f}, "
          f"nonzero {int((b['beta'] != 0).sum())}, {time.time() - t0:.0f} s")
    ok2 = b["auc"].mean() <= b["q95"]
    print("SMOKE", "PASS" if ok1 and ok2 else "FAIL")
    sys.exit(0 if ok1 and ok2 else 1)


if __name__ == "__main__":
    main()

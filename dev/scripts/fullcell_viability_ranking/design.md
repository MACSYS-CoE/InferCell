# KIM-231: the frozen design

Linear: [KIM-231](https://linear.app/kimpson/issue/KIM-231/which-constants-separate-the-draws-that-keep-a-healthy-cell-from-those).
Tom made four calls on 2026-12-01, by AskUserQuestion, before any fit. They are recorded in
the Decision log entry of 2026-12-01 ("KIM-231: the groups, the classifier, the split and
the seed, fixed before any fit"). This file and `ranking.py`, at the commit that adds them,
are the freeze. Every fit on the real viable flag comes after that commit. A change to
either after the fit is a divergence, reported as one.

## What had been read before the freeze

- KIM-59's draw counts. Viable against non-viable draws: 989/11 at half width, 836/164 at
  default, 417/583 at double.
- KIM-186's collapse-share top 50 and doubling time's 6-constant block
  (`fullcell_variance/results/rule.md`).
- No constant had been related to the viable flag.
- The smoke (`smoke.py`) ran on the default width's real u with synthetic labels only.

## 1. The groups

- The labels are KIM-59's `viable` flag, from `fullcell_viability/results/draws_viability.csv`.
  y = 1 for a viable draw, one that keeps at least one healthy cell.
- Every width runs.
- **The half width is underpowered.** It has 11 non-viable draws, so its score is
  reported, not read. "Separates" is read at the default and double widths only.

## 2. The features

- x_i = u_i / s_w. Here u_i is the log-multiplier from KIM-58's `draws/<width>/u.csv`, which is
  checked against the archive's `SHA256SUMS`.
- s_w is ln 1.3 × ½, 1 and 2 for the half, default and double widths.
- The scaling comes from the prior, not the data, so it cannot leak across folds.

## 3. The classifier

- `LogisticRegressionCV` from sklearn, with `penalty="l1"`, `solver="liblinear"`,
  `class_weight="balanced"`, `intercept_scaling=10`, `scoring="neg_log_loss"` and
  `max_iter=1000`.
- `Cs` are 20 log-spaced values in [1e-3, 1e1].
- The inner CV is stratified 5-fold, shuffled. It runs on the training draws only.
- A C at either edge of the grid is reported, and the grid is not widened.

## 4. The split, the score and the seed

- **The outer split.** Stratified 5-fold, shuffled, repeated 5 times. Repeat r uses seed
  231 + 1000(r + 1). The inner CV and liblinear of fold f use that seed + f.
- **The score.** The AUC of the out-of-fold probabilities, pooled over the 1,000 draws of one
  repeat. The reported figures are its mean over the 5 repeats and its range.
- **The ranking's own score.**
  - In each outer fold, take the training fit's k largest |β|. Only nonzero coefficients
    count, so k_eff is reported when fewer are nonzero.
  - Refit an L2 logistic regression (C = 1, balanced, lbfgs) on those k constants.
  - Score it by the same pooled AUC, for k = 1, 5, 10, 25 and 50.
- **The null.**
  - There are 200 label permutations. Permutation p is permuted by
    `default_rng(231 + p)`.
  - Each permutation runs the whole nested pipeline at one repeat of 5-fold, with outer seed
    231 + p, and inner seed 231 + p + 10,000(f + 1).
  - The null gives its 95th percentile, and p = (1 + #{null ≥ mean observed AUC}) / 201.
- **"Separates"** means that the mean observed AUC over the 5 repeats exceeds the null's 95th
  percentile.
  - The null uses one repeat, and the mean over 5 repeats varies less than one repeat does.
    So this test is conservative.

## 5. The reported ranking

- **The ranking fit.** One fit on all 1,000 draws at each width, by the same
  `LogisticRegressionCV`, with seed 231.
- **The order.** Constants are ranked by |β| and listed with the sign of β. A positive β
  means that a larger constant makes viability more likely. A constant with β = 0 is not
  selected. Such constants sit below the selected ones, ordered by selection frequency.
- **Beside each constant:**
  - its module, from `fullcell_variance/results/modules.tsv`;
  - its selection frequency over the 25 outer fits;
  - its sign agreement: among the fits that select it, the share whose sign matches the
    all-draws fit.

## 6. The comparison with KIM-186

- **The width.** The comparison runs at the default width only, the only width at which
  KIM-186's collapse-share ranking exists (`prereg/kim-180` §6).
- **The lists.** The L1 ranking's nonzero top k is set against the collapse share's top k,
  for k = 4 (the collapse ranking's eligible count), 10 and 50.
- **The figures reported.** The overlap count, the shared names, and the chance overlap
  k²/838.
- **What the overlap cannot say.** The estimators differ: an L1 logistic regression on a
  binary flag, against binned first-order S on a share. So an overlap cannot separate a
  different outcome from a different estimator.
- **One more line.** The note reports, without using it, which constants of doubling
  time's 6-constant block the all-draws fit selects.

## 7. Software

- Python 3.10 from `/fred/oz022/tkimpson/miniconda3`, with numpy 2.2.6, scipy 1.15.3 and
  sklearn 1.7.1. The run records the versions it used in `results/versions.txt`.
- Each task seeds itself, so the output does not depend on the worker count.

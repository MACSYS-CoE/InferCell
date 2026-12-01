# KIM-231: which constants separate the draws that keep a healthy cell from those that do not

Linear: [KIM-231](https://linear.app/kimpson/issue/KIM-231/which-constants-separate-the-draws-that-keep-a-healthy-cell-from-those).
The design was frozen in `design.md` at 1ca8a93, before any fit (Decision log 2026-12-01).
The fits, scores and rankings come from Slurm job 22093964 at that commit. The post-hoc
|β| null and the archived smoke output come from job 22105305 at 20a4840 (§4). KIM-59's
counts and KIM-186's ranking are those PRs' committed results.

**Verdict.** The constants separate viable from non-viable draws, but only weakly.

- **The held-out AUC.**
  - At the default width it is **0.604**, against a null 95th percentile of 0.552.
  - At the double width it is **0.635**, against 0.530.
  - No permutation of the 200 reached either (p = 0.005, the floor).
  - The half width has 11 non-viable draws. Its 0.547 is reported, not read.
- **Few constants stand out on their own.** The fit's penalty keeps 230 constants at the
  default width, and on permuted labels the same penalty keeps 220 to 278. So a place in
  the ranking says little by itself. A post-hoc permutation null on |β| (job 22105305, §4)
  finds:
  - **Default width:** two constants clear it, FBA.kcatF (β +0.49, p_max 0.005) and
    RNDR1.kcatF (−0.35, 0.010). Ranks 1 to 7 exceed the null together, without naming
    which of them carry it.
  - **Double width:** riboKcat clears it (−0.19, p_max 0.035), and PIabc.kcatF only just
    (+0.179 against a threshold of 0.178, p_max 0.055). Ranks 1 to 27 exceed the null
    together.
- **A few constants score as well as the whole fit.** Refit on each training fold's top 5,
  the held-out AUC is 0.644 at the default width, against 0.604 for the L1 fit's
  190 or so constants. No interval is computed on that difference.
- **Against KIM-186's collapse-share ranking:**
  - **Top 4:** the lists share 2, FBA.kcatF and URIabc.kcatF, where chance gives 0.02.
  - **Top 10:** they share 4, where chance gives 0.12.
  - **Top 50:** they share 5, where chance gives 2.98.
  - All four shared constants in the top 10 are this run's ranks 1 to 4, inside the ranks
    that exceed the null together. Two clear it on their own, FBA.kcatF and RNDR1.kcatF;
    of the top-4 overlap, only FBA.kcatF does. The top-50 overlap
    lies at the noise floor and is not read (§5).
  - Of doubling time's six-constant block, one constant clears the |β| null at each width
    that is read: FBA.kcatF at the default width, riboKcat at the double width.

## 1. The run of record

- **Job.** Slurm job 22093964, at InferCell `1ca8a93`, the freeze commit. It ran on 16
  cores on john6 and took 24 min 32 s, about 6.5 CPU-h.
  - It ran from a detached worktree at that commit (`.worktrees/kim231-run-1ca8a93`).
  - The log is in `/fred/oz022/tkimpson/infercell-kim231-2026-12-01/logs/`.
  - The outputs are copied there, under `results/`, with a `SHA256SUMS`.
- **Inputs.**
  - KIM-58's archive, `/fred/oz022/tkimpson/infercell-kim58-2026-11-29/`, read-only. Its
    `draws/<width>/u.csv` were checked against its `SHA256SUMS`, whose own SHA-256 is in
    `results/meta.txt`.
  - KIM-59's `draws_viability.csv` (PR #219). The viable counts match KIM-59's.
- **Software.** Python 3.10.16, numpy 2.2.6, scipy 1.15.3 and sklearn 1.7.1
  (`results/versions.txt`).
- **A gap between the design and the fits, found after the run.** `design.md` sets
  `intercept_scaling = 10`. sklearn 1.7.1's `LogisticRegressionCV` uses it when it chooses
  C, but its refit does not pass it on: the refit call in `LogisticRegressionCV.fit`
  names no `intercept_scaling`, and `_logistic_regression_path` defaults it to 1. So every
  reported β, and every outer fold's predictions, come from a fit at scaling 1. No number
  here changes, and the AUC null ran the same pipeline, so its p-values stand.
- **Not fitted on the viable flag before the freeze.** Before 1ca8a93 the pipeline ran
  only in `smoke.py`, on synthetic labels. The figures below are from the pre-freeze run;
  job 22105305 reran the smoke on Slurm and archived it in `results/smoke.out`.
  - **A planted pair:** it was ranked 1st and 2nd, at AUC 0.960 against a null 95th
    percentile of 0.548.
  - **Random labels:** they gave AUC 0.496, against 0.559.

## 2. The design, in brief

The full design is in `design.md`.

- **Groups.** KIM-59's viable flag: a draw is viable if it keeps at least one healthy cell.
- **Features.** The 838 log-multipliers, each divided by the width's prior s, so that each
  has unit prior variance.
- **Classifier.** An L1 logistic regression with balanced class weights. Its C is chosen by
  an inner 5-fold CV on log loss, on the training draws only.
- **Score.** The out-of-fold AUC, pooled over draws, from stratified 5-fold CV repeated
  5 times with seed 231.
- **Null.** 200 label permutations, each run through the whole nested pipeline.
- **The reported ranking.** |β| from one fit on all draws, with its sign. Each constant also
  carries its selection frequency and its sign agreement over the 25 outer fits. These two
  are not a stability check: each outer fit shares 80% of its draws with the all-draws
  fit, and the review found the same high values on permuted labels. They are not read.
- **Post-hoc, after the review:** a permutation null on the all-draws |β| (§4).

## 3. Held-out scores

| width | gSD | viable / non-viable | mean AUC (5 repeats) | range | null mean | null 95th pct | p | read |
|---|---|---|---|---|---|---|---|---|
| half | 1.140 | 989 / 11 | 0.547 | 0.511–0.603 | 0.496 | 0.687 | 0.393 | no (underpowered, frozen) |
| **default** | 1.300 | 836 / 164 | **0.604** | 0.596–0.609 | 0.494 | 0.552 | 0.005 | **separates** |
| **double** | 1.690 | 417 / 583 | **0.635** | 0.616–0.649 | 0.499 | 0.530 | 0.005 | **separates** |

**The ranking scored on held-out draws.** In each outer fold, take the training fit's top k
constants. Refit an L2 logistic regression on them, then score it on the held-out fold:

| width | k = 1 | k = 5 | k = 10 | k = 25 | k = 50 |
|---|---|---|---|---|---|
| half | 0.451 | 0.421 | 0.441 | 0.479 | 0.565 |
| default | 0.629 | **0.644** | 0.634 | 0.604 | 0.575 |
| double | 0.537 | 0.582 | 0.631 | **0.643** | 0.616 |

**The fits.**

| width | C, all-draws fit | nonzero coefficients, all-draws fit | nonzero over the 25 outer fits (min, median, max) |
|---|---|---|---|
| half | 0.336 | 106 | 78, 92, 105 |
| default | 0.0785 | 230 | 171, 191, 233 |
| double | 0.0483 | 120 | 78, 90, 192 |

- No observed fit sat at an edge of the C grid.
- No fit raised a convergence warning.
- At the double width, 736 of the null's 1,000 fits sat at an edge of the C grid. The run
  does not record which edge. The review reran two of them, and both sat at the lower edge
  (C = 0.001).
  - At the lower edge every coefficient is zero, the fold's predictions are constant, and
    the fold's AUC is 0.5. That pulls the null toward 0.5 and lowers its 95th percentile.
  - Because the null is the frozen pipeline run on permuted labels, its 95th percentile is
    still the threshold the design fixed.

**What the scores say.**

- **The separation is real but weak.** At the default width an AUC of 0.60 means that, for a
  random viable and non-viable pair, the classifier puts the viable one higher 60% of the
  time.
  - KIM-59 found that viability is mostly fixed per draw: 277 draws complete under 10% of
    their cells, and 211 complete 90% or more.
  - So the constants decide viability. A sparse additive logistic model on the
    log-constants captures little of how they decide it.
  - KIM-186 found the same for the collapse share: only 4 constants are eligible, with S of
    0.038–0.053.
  - This run does not say what the rest is: interactions, thresholds, or many small effects.
- **A handful of constants carry what the classifier finds.** At the default width, the top 5
  of each training fold score higher than the whole L1 fit (0.644 against 0.604; no interval
  is computed on the difference). The penalty keeps a median of 191 constants in the
  outer fits. Most of those add noise to the held-out ranking of draws.
  - The penalty is chosen mainly through the intercept. With balanced class weights and an
    unweighted log loss, the inner CV's log loss falls most where the larger C frees the
    intercept, whatever the labels. Permuted labels keep as many constants (§4).
- **At the double width the signal is spread wider.** The curve peaks at k = 25 (0.643).

## 4. The ranking

The full rankings, all 838 constants per width, are in `results/ranking_<width>.tsv`. The
top 25 per width are in `results/scores.md`.

A flaw in the TSV, found after the run: where the all-draws β is 0, `sign_agreement` is
undefined. It prints 0.000 where some outer fit selected the constant (the code compares
the folds' signs with a sign of 0), and a blank where none did (0/0). At the default width
that is 411 and 197 constants. Read that column only for selected constants. `ranking.py` is not changed after the fit,
and no other column is affected.

**Default width, top 10:**

| rank | constant | module | β | selection freq | sign agreement |
|---|---|---|---|---|---|
| 1 | FBA.kcatF | ode_central_aa | +0.492 | 1.00 | 1.00 |
| 2 | RNDR1.kcatF | ode_nucleotide | −0.345 | 1.00 | 1.00 |
| 3 | translation_rate_restart.py:riboKcat | cme_gene_expression | −0.300 | 1.00 | 1.00 |
| 4 | URIabc.kcatF | ode_central_aa | −0.290 | 1.00 | 1.00 |
| 5 | SPRMabc.kcatF | ode_central_aa | −0.249 | 1.00 | 1.00 |
| 6 | R_ARG4abc.kcatF | ode_central_aa | −0.242 | 1.00 | 1.00 |
| 7 | PUNP1.kcatF | ode_nucleotide | +0.215 | 0.92 | 1.00 |
| 8 | MTHFD.KmProd2 | ode_central_aa | +0.196 | 1.00 | 1.00 |
| 9 | CA2abc.kcatF | ode_central_aa | −0.192 | 1.00 | 1.00 |
| 10 | PGK2.kcatF | ode_nucleotide | −0.175 | 0.96 | 1.00 |

β is per prior SD of the log-constant. A positive β means that the fit gives draws with a
larger constant a higher probability of being viable. Signs are reported as fitted, not
interpreted.

**Double width, top 10:**

1. riboKcat (−0.190)
2. PIabc.kcatF (+0.179)
3. GLCpts0.Const2 (−0.169)
4. FBA.kcatF (+0.158)
5. GLCpts3.Const1 (+0.156)
6. DADK.KmSub2 (+0.153)
7. PYK.kcatF (−0.141)
8. rnaPolKcat (−0.138)
9. PYK.KmProd2 (−0.138)
10. GLCpts4.Const1 (+0.124)

**What carries across widths.**

- **The default and double widths.** FBA.kcatF (+) and riboKcat (−) are in the top 4 at
  both, with the same signs. Each clears the |β| null below at one width only: FBA.kcatF
  at the default width, riboKcat at the double width.
- **The glucose PTS constants.** Five take places in the double width's top 13:
  GLCpts0.Const2, GLCpts3.Const1, GLCpts4.Const1, GLCpts0.Const1 and GLCpts2.Const1.
  None clears the |β| null on its own (GLCpts0.Const2, the highest, has p_max 0.080).
- **The half width.** Its top constants are different (PGM.kcatF, R_LEU4abc.kcatF,
  NNATr.KmProd2). It rests on 11 non-viable draws and is not read.

**Which |β| stand above noise (post-hoc).** The review found that a constant's |β| carries
no reading by itself, so `posthoc_beta_null.py` adds a null after the run (Slurm job
22105305 at 20a4840; `results/posthoc_beta_null.md`). Its rule was fixed in the script
before it ran (Decision log 2026-12-01).
- **The null.** The all-draws fit is refitted at its own C on 200 label permutations. The
  fit reproduces `ranking_<width>.tsv`'s β (to 5e-7). Each permuted fit keeps 220 to 278
  constants at the default width (230 on the real labels) and 100 to 140 at the double
  width (120).
- **Individual.** A constant clears if its |β| exceeds the 95th percentile of the null's
  largest |β|, with p_max = (1 + #) / 201. Only this names a constant.
- **Aggregate.** Rank k exceeds the null if the null's rank-k |β| reaches the observed one
  in at most 5% of permutations. This names no constant.

| width | null's largest \|β\|, 95th pct | clear on their own (p_max) | next two (p_max) | top ranks that exceed together |
|---|---|---|---|---|
| default | 0.316 | FBA.kcatF +0.492 (0.005), RNDR1.kcatF −0.345 (0.010) | riboKcat (0.104), URIabc.kcatF (0.184) | 1 to 7 |
| double | 0.178 | riboKcat −0.190 (0.035), PIabc.kcatF +0.179 (0.055) | GLCpts0.Const2 (0.080), FBA.kcatF (0.154) | 1 to 27 |

PIabc.kcatF clears by under 0.002, and its p_max is above 0.05: the percentile interpolates
between permutations. Read it as on the line.

At the default width, rank 10's p_k is 0.284 and rank 25's is 0.428. The selected
constants below rank 7 are at the noise floor, so their split across modules is not given.

## 5. Against KIM-186's collapse-share ranking (default width)

KIM-186's ranking is binned first-order S of the collapse share, over all 1,000 draws
(`fullcell_variance/results/rule.md`). This ranking is |β| of an L1 logistic regression on
the viable flag. The estimators differ. So an overlap or a miss cannot separate a different
outcome from a different estimator.

| k | overlap | chance (k²/838) | shared |
|---|---|---|---|
| 4 | 2 | 0.02 | FBA.kcatF, URIabc.kcatF |
| 10 | 4 | 0.12 | + riboKcat, RNDR1.kcatF |
| 50 | 5 | 2.98 | + GLCpts3.Const1 |

- **The tops of the two rankings agree far beyond chance.** The four shared constants in
  the top 10 are this run's ranks 1 to 4, which exceed the |β| null together. Two clear it
  on their own: FBA.kcatF, which is also in the top-4 overlap, and RNDR1.kcatF. The chance figure k²/838 treats both lists as random.
- **The top-50 overlap is not read.** Beyond rank 7 this run's ranks do not exceed the
  null (rank 10: p_k 0.284; rank 50: 0.587).
- **Collapse's top 4 not in this run's top 10:**
  - PIabc.kcatF, collapse's first, is not selected at the default width. Its β is 0 in the
    all-draws fit, and it is selected in 2 of the 25 outer fits. It is 2nd at the double
    width, where it only just clears the |β| null.
  - GLCpts3.Const1 is 22nd at the default width and 5th at the double width.
- **Doubling time's block** (KIM-186, 6 constants). Selection alone is not evidence here,
  so each is given with its p_max from the |β| null:

  | constant | default rank (p_max) | double rank (p_max) |
  |---|---|---|
  | FBA.kcatF | 1 (0.005) | 4 (0.154) |
  | riboKcat | 3 (0.104) | 1 (0.035) |
  | rnaPolKcat | 63 (1.000) | 8 (0.343) |
  | MinCell_restart.py:kcat | not selected | 81 (1.000) |
  | FAt.Const1 | not selected | 106 (1.000) |
  | CHOLt.Const1 | not selected | not selected |

  The fit selects 3 of the 6 at the default width and 5 at the double width. One clears
  the null at each width.

## 6. What this gives §3.2

- **What the run supports.**
  - Under the priors, viability depends on the constants above chance.
  - Few constants stand out on their own: FBA.kcatF and RNDR1.kcatF at the default width,
    riboKcat (and, only just, PIabc.kcatF) at the double width (post-hoc |β| null).
    FBA.kcatF and riboKcat are also in doubling time's block.
  - No small set of constants, entering additively on the log scale, predicts viability
    well: the held-out AUC is 0.60–0.64.
- **What it does not support.** It does not say that the inferred block decides viability.
  One of the block's six constants clears the |β| null at each width read. The others are
  unselected or at the noise floor.
- **Signs.** They are reported as fitted and not interpreted, neither FBA.kcatF's positive
  sign nor riboKcat's negative one.
- **What it leaves open.** Whether a nonlinear classifier would separate the groups much
  better, which would point to interactions or thresholds, is not tested. That would be a
  new design, past this issue.

## Reproduce

From a clean checkout of the freeze commit, or a later commit with the same `ranking.py`
and the same inputs (KIM-59's `draws_viability.csv`, KIM-186's `modules.tsv`, `indices.tsv`
and `rule.md`). The launcher checks that these are committed, not that they are unchanged:

```bash
mkdir -p <outdir>/logs
sbatch -o <outdir>/logs/%j.out dev/scripts/fullcell_viability_ranking/ranking.slurm
```

The output does not depend on the worker count, because every task seeds itself.
`meta.txt` records the commit, the job, the host and the date.

The post-hoc null and the smoke rerun, from the same kind of checkout at 20a4840 or later:

```bash
sbatch -o <outdir>/logs/%j.out dev/scripts/fullcell_viability_ranking/posthoc.slurm
```

It writes `results/posthoc_beta_null.md`, `results/smoke.out` and `results/posthoc_meta.txt`.

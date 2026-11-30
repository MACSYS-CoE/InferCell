# KIM-186: the variance decomposition of doubling time, and the inferred block

Linear: [KIM-186](https://linear.app/kimpson/issue/KIM-186/variance-decomposition-of-doubling-time-and-the-inferred-block).
The rule is `prereg/kim-180` §4 with Amendment 1. The readings and calls fixed before §4 was
read are in two Decision log entries of 2026-11-30. The design is in `README.md`.

**Verdict.** The rule names a block of **6 constants in 3 modules**.
- Their first-order indices sum to **0.755** of doubling time's parameter variance. That is
  short of the 0.80 target by 0.045, so §4.4 takes every eligible constant.
- No tie arose at the block's edge, and the cap of 25 was not reached.

| rank | constant | module | what it is | S | SE |
|---|---|---|---|---|---|
| 1 | translation_rate_restart.py:riboKcat | cme_gene_expression | ribosome kcat | 0.206 | 0.033 |
| 2 | MinCell_restart.py:kcat | cme_gene_expression | mRNA degradation kcat | 0.156 | 0.028 |
| 3 | CHOLt.Const1 | ode_transport_other | cholesterol transport rate | 0.146 | 0.026 |
| 4 | MinCell_restart.py:rnaPolKcat | cme_gene_expression | RNAP kcat | 0.134 | 0.026 |
| 5 | FAt.Const1 | ode_transport_other | fatty-acid transport rate | 0.059 | 0.022 |
| 6 | FBA.kcatF | ode_central_aa | aldolase forward kcat | 0.055 | 0.021 |

- **What carries the variance.** Gene expression's module carries about half of the linear
  share, transport about a fifth, and replication a little.
  - The other three ODE modules are consistent with zero. They hold 698 of the 838 constants.
- **Why three widths are reported.** The block is read at the default width, gSD 1.3, as frozen.
  - Post-hoc, gSD 1.3 would fail its own width rule (KIM-58 `result.md` §3).
  - The ranking moves with width (§4 below).

## 1. The runs of record

- **Code.** The runs of record are at bfb4b2d: the check is job 21999171 and the rule is job
  22000171. Each ran from a detached worktree at a pushed commit, and `../launcher_guard.sh`
  refused a dirty tree.
- **Inputs.** KIM-58's archive, `/fred/oz022/tkimpson/infercell-kim58-2026-11-29/`.
  - The per-cell rows give T and v_d (stage `vd`).
  - `draws/<width>/u.csv` gives the 838 log-multipliers (stage `rule`).
- **Archive.** `/fred/oz022/tkimpson/infercell-kim186-2026-11-30/` holds the results, the logs,
  `jobs.tsv` and `COMMIT`. Its `SHA256SUMS` covers every file outside `logs/`.
- **In the repo.** `results/` holds the small outputs, together with `jobs.tsv`, `COMMIT` and
  `SHA256SUMS`.

| stage | job | commit | state | elapsed |
|---|---|---|---|---|
| vd (T and v_d per draw) | 21977383 | acd1fa9 | COMPLETED | 0:35 |
| pilot, crashed on a tie with no second stage | 21977439 | dc9d01e | FAILED | 2:08 |
| pilot, sparse (0.38, 0.27, 0.20, 0.10, 0.05), 50 realisations | 21981738 | ffa8bd9 | COMPLETED | 6:44 |
| pilot, sparse (0.36, 0.30, 0.24, 0.08, 0.02), 100 | 21982211 | d4420df | COMPLETED | 12:33 |
| pilot, the same set, with module coverage | 21983574 | 58f9838 | COMPLETED | 14:16 |
| pilot, diffuse, 100 | 21983575 | 58f9838 | COMPLETED | 17:06 |
| pilot, sparse (0.40, 0.29, 0.22, 0.07, 0.02), 100 | 21983662 | 1aa7563 | COMPLETED | 13:37 |
| check (the gate) | 21990473 | d933d51 | COMPLETED, PASS | 3:24 |
| check, re-run with joint module intervals | 21999171 | bfb4b2d | COMPLETED, PASS | 3:08 |
| rule (§4 on KIM-58's draws) | 22000171 | bfb4b2d | COMPLETED | 1:53 |

- **Cost.** Every job used one CPU, so KIM-186's jobs total **1.26 CPU-h**. No new simulation
  was run.
- **Lost output.** Jobs 21983574 and 21983662 wrote the same summary file, and the later
  finisher overwrote the earlier. 21983662's summary was rebuilt from its log
  (`synthetic_pilot_sparse_21983662_fromlog.md`), but its module table was lost.
  - File names now carry the job id (4a0dd0f).
- **Unlabelled file.** `synthetic_pilot_21981738.md` predates the "True S" header; its set was
  (0.38, 0.27, 0.20, 0.10, 0.05).

## 2. Stage 1: T and v_d

T matches KIM-58's `results/production/draws_<width>.csv` on every draw at all three widths
(job 21977383).

| width | ranked | Var(T), divisor N | mean v_d | median v_d | max v_d | ranked with ≤ 3 healthy cells |
|---|---|---|---|---|---|---|
| default, gSD 1.3 | 836 | 331.594 | 53.908 | 1.393 | 1908.9 | 56 |
| half, gSD 1.140 | 989 | 102.976 | 10.428 | 0.857 | 1567.9 | 13 |
| double, gSD 1.690 | 417 | 835.591 | 71.711 | 1.581 | 2868.1 | 68 |

At the default width this gives **V = Var(T) − mean(v_d) = 277.686** min². Monte Carlo noise
is 16% of Var(T).

## 3. The synthetic check (prereg §5), before §4 was read

**The gate passes** (job 21990473; its re-run, job 21999171, gives identical estimates). The
constants, their true S and the margins were fixed in a KIM-186 comment before the gate ran.

- **Sparse, N = 836.**
  - The block is exactly the top 3 of the 5 (0.40, 0.29, 0.22), with sum 0.926.
  - All 5 estimates lie within 2.576 SE of their truth.
- **Diffuse, N = 836.**
  - No constant whose true S is 0 is eligible.
  - The block is the 5 constants at 0.1. It reaches only 0.539 of the target, so the
    shortfall is 0.261.
- **N = 10³.** Both cases pass.
- **Module shares.** At the joint 90% level, every summed-L interval covers its known share in
  all 4 cases.

**What the pilots changed before the gate** (Decision log 2026-11-30, "the sparse check
judges each S_i family-wise…"; Tom's calls).
- **The estimator is calibrated.**
  - The bootstrap SE of each S_i matches its spread across realisations (0.019–0.034), and
    2-SE coverage is 94–99%.
  - Estimates run 1.7% low. That is the attenuation of 20-bin binning on a normal input,
    which keeps 98.33% of a linear effect's variance.
- **The sparse clause.** Requiring all five estimates within 2 SE failed a correct
  estimator in about 20 of 100 realisations. It became 2.576 SE, family-wise 95% over the 5.
- **The drafted constants.** The drafted set had margins far below 2 SE: the SE of a
  nonzero index is about 2√(S(1−S)/N), not the null SE of 0.011. With the measured SEs,
  Amendment 1 item 6 can be met only at its limit.
- **Summed binned S cannot carry a module interval.**
  - Its bootstrap SE overstates its spread about 7× in the largest modules. A bootstrap copy
    shares a bin with its original, and the resulting bias is correlated across constants.
  - So module intervals come from summed L, which is unbiased and calibrated.
- **Joint module intervals.** The gate's first run (job 21990473) showed one narrow
  per-module 90% miss in 3 of its 4 cases. Module intervals were then made 90% joint over the
  6 modules (z = 2.394), before §4 was read.

## 4. §4 on KIM-58's draws (job 22000171)

**The rule at the default width** (N = 836).
- The permutation threshold is **c = 0.0466**, the 95th percentile of the maximum S over
  1,000 permutations.
- 6 constants exceed it, and their S sum to 0.755.
- The block is all 6 (table above). The 7th constant, PUNP5.KmSub1 (S = 0.041), is below c.
- The second stage of the tie rule was not needed. The tie test compares the k-th and
  (k+1)-th eligible constants, and there is no 7th eligible constant.

**Module shares** (summed L with a 90% joint interval; summed S as a point only).

| module | constants | ΣL | SE | 90% joint interval | ΣS (point) |
|---|---|---|---|---|---|
| cme_gene_expression | 25 | 0.526 | 0.045 | (0.418, 0.634) | 0.579 |
| ode_transport_other | 107 | 0.201 | 0.041 | (0.104, 0.299) | 0.292 |
| cme_replication | 8 | 0.052 | 0.020 | (0.005, 0.099) | 0.061 |
| ode_lipid | 89 | 0.026 | 0.035 | (−0.058, 0.110) | 0.039 |
| ode_central_aa | 345 | −0.018 | 0.069 | (−0.184, 0.147) | −0.199 |
| ode_nucleotide | 264 | −0.025 | 0.053 | (−0.152, 0.103) | −0.162 |

- **The residual.** 1 − ΣL over all 838 constants is 0.237, SE 0.112, 90% interval
  (0.053, 0.422). It is the share outside the linear part: interactions and non-linear
  effects.
- **FBA.kcatF is mostly non-linear.** Its S is 0.055 but its L is only 0.015. The other five
  block constants have S ≈ L.
- **The three leading modules can be named.** Their joint intervals exclude zero. That
  satisfies Tom's call 2, so no extra design is needed.

**Leading parameters inside the leading modules.** Reported only: §4.3's threshold decides
eligibility.
- cme_gene_expression: riboKcat, mRNA degradation kcat and RNAP kcat are in the block. Their
  90% intervals are (0.152, 0.260), (0.110, 0.202) and (0.090, 0.177). The next is
  rrnaPolKcat, S 0.035 (SE 0.021), below c.
- ode_transport_other: CHOLt.Const1 (0.103, 0.189) and FAt.Const1 (0.023, 0.095) are in the
  block. The next are PUNP5.KmSub1 at 0.041 and SMuptake.Kcat_R at 0.025, both below c.
- cme_replication: rep_restart.py:41:11, S 0.038 (SE 0.021), is below c. Its L of 0.036
  is most of the module's ΣL of 0.052.

**The ranking moves with width** (§6; the top 50 at each width are in `rule.md`).

| constant | default S (rank) | half S (rank) | double S (rank) |
|---|---|---|---|
| riboKcat | 0.206 (1) | 0.230 (1) | 0.085 (4) |
| mRNA degradation kcat | 0.156 (2) | 0.180 (3) | 0.024 (71) |
| CHOLt.Const1 | 0.146 (3) | 0.033 (8) | 0.365 (1) |
| RNAP kcat | 0.134 (4) | 0.183 (2) | −0.006 (499) |
| FAt.Const1 | 0.059 (5) | 0.054 (4) | 0.117 (2) |
| FBA.kcatF | 0.055 (6) | 0.010 (61) | 0.014 (160) |

- **Half width** (N = 989, V = 92.548, c = 0.0369). 6 constants are eligible.
  - The three CME gene-expression constants lead.
  - CHOLt.Const1 and FBA.kcatF fall below c; rep_restart.py:41:11 and URIabc.kcatF come in.
- **Double width** (N = 417, V = 763.880, c = 0.0843). 4 constants are eligible.
  - Transport leads: CHOLt, FAt, SMuptake.Kcat_R.
  - riboKcat is 4th.
  - mRNA degradation kcat, RNAP kcat and FBA.kcatF are not eligible.
- **The block's composition depends on the width.** At the double width the two
  lipid-precursor transport constants (cholesterol and fatty acid) lead; at the half width
  gene expression does. Why is not tested here.
  - The rule reads the default width only, as frozen.
  - FBA.kcatF sits nearest the threshold (S − c = 0.008, 0.4 SE) and is in the block at the
    default width only.

## 5. §6: reported, not gated

- **Default-width quantities.** V = 277.686 and mean v_d = 53.908. c = 0.0466, the eligible
  sum is 0.755 and the block sum is 0.755.
- **Censoring.** 5 ranked draws have T = 180 at the default width, 0 at half and 46 at double.
  - KIM-58 counts 4, 0 and 46 censored.
  - The fifth at default, draw 566, is not censored: its median healthy cell reached SA2 at
    the window's end.
- **Collapse share.** Over all 1,000 draws, the mean collapse share is 0.514 at default,
  0.275 at half and 0.816 at double.
- **The collapse share's own ranking** (default width, all 1,000 draws; not used for the block).
  - V = 0.1397 and c = 0.0329, with 4 eligible: PIabc.kcatF 0.053, FBA.kcatF 0.052,
    URIabc.kcatF 0.042 and GLCpts3.Const1 0.038.
  - Collapse and doubling time rank largely different constants. FBA.kcatF is the only
    constant in both. KIM-231 asks which constants separate healthy from collapsed draws.
- **Elsewhere.** T at the 120-min cut and the cost of KIM-58's run are in KIM-58's
  `result.md`.

## 6. Files

- `results/rule.md`: the full §4 and §6 report. It includes the top 50 per width with SEs and
  the collapse share's top 50.
- `results/indices.tsv`: S, SE, L and L's SE for all 838 constants at all three widths, with
  eligibility and block membership.
- `results/synthetic_check.md`: the gate of record (job 21999171).
  `results/synthetic_check_21990473.md`: its first run.
- `results/synthetic_pilot_*.md`: the pilots (§1).
- `results/vd_<width>.csv`: T and v_d per draw. `results/modules.tsv`: the 838 → 6 module
  map.

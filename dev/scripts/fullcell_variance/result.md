# KIM-186: the variance decomposition of doubling time, and the inferred block

Linear: [KIM-186](https://linear.app/kimpson/issue/KIM-186/variance-decomposition-of-doubling-time-and-the-inferred-block).
The rule is `prereg/kim-180` §4 with Amendment 1. The readings and calls fixed before §4 was
read are in two Decision log entries of 2026-11-30. The design is in `README.md`.

**Verdict.** The rule names a block of **6 constants in 3 modules**.
- Their first-order indices sum to **0.755** of doubling time's parameter variance V. That
  is short of the 0.80 target by 0.045, so §4.4 takes every eligible constant.
- No tie arose at the block's edge, and the cap of 25 was not reached.
  - `rule.md`'s "capped true" means only that 0.80 was not reached.
- **The shares rest on 56 draws whose v_d is inflated (§2).** They supply 91% of mean(v_d).
  - If their v_d were 0, every S_i, L_i and module share would be 0.85 times its value here.
  - The block would not change. Eligibility (S_i > c) does not depend on V, and the block's
    sum would fall further below 0.80.

| rank | constant | module | what it is | S | SE |
|---|---|---|---|---|---|
| 1 | translation_rate_restart.py:riboKcat | cme_gene_expression | ribosome kcat | 0.206 | 0.033 |
| 2 | MinCell_restart.py:kcat | cme_gene_expression | mRNA degradation kcat | 0.156 | 0.028 |
| 3 | CHOLt.Const1 | ode_transport_other | cholesterol transport rate | 0.146 | 0.026 |
| 4 | MinCell_restart.py:rnaPolKcat | cme_gene_expression | RNAP kcat | 0.134 | 0.026 |
| 5 | FAt.Const1 | ode_transport_other | fatty-acid transport rate | 0.059 | 0.022 |
| 6 | FBA.kcatF | ode_central_aa | aldolase forward kcat | 0.055 | 0.021 |

- **Module shares.** The linear parts (summed L) of the modules, as shares of V:
  - gene expression 0.526;
  - transport 0.201;
  - replication 0.052.
- **Only gene expression is resolved as the leading module.** Its interval's lower end
  (0.418) is above every other module's upper end.
  - Transport and replication exclude zero.
  - Transport's lower end (0.104) clears ode_nucleotide's upper end (0.103) by 0.001. It
    does not clear ode_lipid's (0.110) or ode_central_aa's (0.147).
  - Replication's lower end (0.005) clears none of them.
- **Why three widths are reported.** The block is read at the default width, gSD 1.3.
  - That width replaced prereg §2's gSD 2 in the Decision log entries of 2026-11-29 (KIM-58).
  - Post-hoc, gSD 1.3 would fail its own width rule (KIM-58 `result.md` §3).
  - The ranking moves with width (§4 below).

## 1. The runs of record

- **Code.**
  - The check of record is job 21999171, at bfb4b2d.
  - The rule of record is job 22004544, at cf5a59e. It reruns job 22000171 (bfb4b2d) with
    §3's censored-share assertion added in review. `indices.tsv` is identical, and `rule.md`
    differs only in its censoring table and the note under it.
  - Each ran from a detached worktree at a pushed commit, and `../launcher_guard.sh` refused
    a dirty tree.
- **Inputs.** KIM-58's archive, `/fred/oz022/tkimpson/infercell-kim58-2026-11-29/`.
  - The per-cell rows give T and v_d (stage `vd`).
  - `draws/<width>/u.csv` gives the 838 log-multipliers (stage `rule`).
  - KIM-58's committed `dev/scripts/fullcell_prior_predictive/results/production/draws_<width>.csv`
    gives the censored flag. `rule.jl` reads it from its own checkout for §3's check.
- **Archive.** `/fred/oz022/tkimpson/infercell-kim186-2026-11-30/` holds the results, the logs,
  `jobs.tsv` and `COMMIT`.
  - Its `SHA256SUMS` covers every file outside `logs/`, except itself.
  - Its paths are archive-relative: check it with `sha256sum -c SHA256SUMS` from the archive
    root.
  - The first rule run's outputs are kept there as `rule_22000171.md` and
    `indices_22000171.tsv`.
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
| rule, rerun with §3's assertion (of record) | 22004544 | cf5a59e | COMPLETED | 2:33 |

- **Cost.** Every job used one CPU, so KIM-186's jobs total **1.30 CPU-h**. No new simulation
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

**What sets mean(v_d).**
- 49.169 of mean(v_d) = 53.908 (91%) comes from the 56 ranked draws with 3 or fewer healthy
  cells. Amendment 1 item 1 says their v_d is inflated.
- **With their v_d at 0,** V would be 326.855.
- **What would scale by 0.850:** every S_i, L_i, module share and the threshold c. The block
  sum would be 0.64 and gene expression 0.45.
- **What would rise instead:** the shortfall, to 0.16, and the residual 1 − ΣL, to 0.35.
- **The block would not change.** Eligibility does not depend on V, and the sum moves further
  below 0.80.
- **This is a bound, and it assumes the other 780 draws' v_d is right.** Under that
  assumption, each share lies between 0.85 and 1 times its reported value.

## 3. The synthetic check (prereg §5), before §4 was read

**The gate passes** (job 21990473; its re-run, job 21999171, gives identical estimates). The
constants, their true S and the margins were fixed in a KIM-186 comment before the gate ran.

- **Sparse, N = 836.**
  - The block is exactly the top 3 of the 5 (0.40, 0.29, 0.22), with sum 0.926.
  - All 5 estimates lie within 2.576 SE of their truth.
- **Diffuse, N = 836.**
  - No constant whose true S is 0 is eligible.
  - The block is the 5 constants at 0.1. Its sum is 0.539, so the shortfall is 0.261.
  - The case adds 0.30 of V in a pure interaction of two constants. That is beyond §5's text
    ("the rest zero"), and was fixed before any run (acd1fa9).
- **N = 10³**, the pre-registered N. Both cases pass.
- **Module shares.** At the joint 90% level, every summed-L interval covers its known share in
  all 4 cases.

**What the pilots changed before the gate** (Decision log 2026-11-30, "the sparse check
judges each S_i family-wise…"; Tom's calls).
- **The per-constant SE is right for large S and conservative near zero.**
  - Bootstrap SE over the spread across realisations (job 21983574): 0.94–1.13 for S ≥ 0.08,
    and 1.32 at S = 0.02.
  - 2-SE coverage is 94–99%.
  - Estimates run 1.7% low. That is the attenuation of 20-bin binning on a normal input,
    which keeps 98.33% of a linear effect's variance.
- **The sparse clause.** Requiring all five estimates within 2 SE failed a correct
  estimator in about 20 of 100 realisations. It became 2.576 SE, family-wise 95% over the 5.
- **The drafted constants.** The drafted set had margins far below 2 SE: the SE of a
  nonzero index is about 2√(S(1−S)/N), not the null SE of 0.011.
  - With the measured spreads, Amendment 1 item 6 cannot be met in full (job 21983662): the
    0.29 − 0.22 gap is 1.67 SD of its spread, and the top-3 sum sits 1.96 SD above 0.80.
  - The gate does not judge order inside the block.
  - The KIM-186 comment that fixed the constants said item 6 was "met at its limit". It is
    not, by these figures.
- **Summed binned S cannot carry a module interval.**
  - Its bootstrap SE overstates its spread about 7× in the largest modules. A bootstrap copy
    shares a bin with its original, and the resulting bias is correlated across constants.
  - So module intervals come from summed L. In the pilots summed L is unbiased, and its SE is
    conservative: 1.09–1.73 times its spread, with 90% coverage of 94–100% (jobs 21983574 and
    21983575).
- **Joint module intervals.**
  - The gate's first run (job 21990473) had 4 per-module 90% misses in 3 of its 4 cases, each
    by 0.001–0.011.
  - How unlikely that is: in the pilots, 13–14% of cases had at least one miss. At that
    rate, a miss in 3 or more of 4 cases has about a 1% chance. It is not explained.
  - Module intervals were then made 90% joint over the 6 modules (z = 2.394), before §4 was
    read.
  - The re-run (job 21999171) judges the same four realisations, so it is not independent
    evidence.

## 4. §4 on KIM-58's draws (job 22004544)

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
- **FBA.kcatF.** S is 0.055 (SE 0.021) and L is 0.015 (SE 0.011), at the default width only.
  - The gap is not resolved.
    - Several constants just below c show the same pattern: PUNP5.KmSub1, GAPD.kcatF and
      R_THR4abc.KmProd1.
    - Selection near c inflates S.
    - At half and double width its S ≈ L.
  - The other five block constants have S ≈ L.
- **Tom's call 2.** Call 2 says the work stops if the module intervals are too wide to name
  the leading modules. Tom read it after seeing these intervals (2026-11-30):
  - the leading module is named: gene expression;
  - transport and replication are reported as nonzero, but not ranked against the ODE
    modules;
  - there is no stop and no extra design.
- **The modules are bookkeeping groups from the prior table** (`modules.py`).
  ode_transport_other is every ODE constant without an SBtab row, which is mostly transport.

**Leading parameters inside the leading modules.** Reported only: §4.3's threshold decides
eligibility.
- cme_gene_expression: riboKcat, mRNA degradation kcat and RNAP kcat are in the block. Their
  90% intervals are (0.152, 0.260), (0.110, 0.202) and (0.090, 0.177). The next is
  rrnaPolKcat, S 0.035 (SE 0.021), below c.
- ode_transport_other: CHOLt.Const1 (0.103, 0.189) and FAt.Const1 (0.023, 0.095) are in the
  block. The next are PUNP5.KmSub1 at 0.041, R_THR4abc.KmProd1 at 0.030 and SMuptake.Kcat_R
  at 0.025, all below c.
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
  - KIM-58's flag counts 4, 0 and 46 censored: shares of 0.005, 0.000 and 0.110.
  - The fifth at default, draw 566, is not censored: its median healthy cell reached SA2 at
    the window's end.
  - §3's rank fallback is judged at the default width (more than 10%), and does not apply.
    `rule.jl` asserts this.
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

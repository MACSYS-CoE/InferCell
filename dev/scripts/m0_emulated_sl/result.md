# KIM-226 result: the emulated synthetic likelihood (R4) on M0

R4 is the mixed route with the bulk factor's δ and S learned as functions of θ.
The design, the emulator and the reading rules were frozen before any design point
ran (`prereg.md`, tag `prereg/kim-226` at dbe98dc). Every stage below ran at that
tag unless stated. The outputs are in `/fred/oz022/tkimpson/infercell-kim226-run-2026-11-30`.
They are archived, with a smoke copy, in `infercell-kim226-archive-2026-11-30`
(SHA256SUMS 844 files, its own SHA256 ccbcf7ac…bbd).

## The answer

- **SBC passes, 6 of 6**, as AV6's did (merge, job 22008621).
- **On m0_v6, R4 closes two of KIM-90's three gaps: S_0779 and krnadeg.**
  - It is not resolved from V6 on either, by the rule fixed in advance. Their shifts
    go from −0.468 to −0.029 and from +0.564 to +0.046 V6 SD.
  - ENO is still resolved. Its shift moves by 0.102, inside KIM-90's floor of 0.105.
- **R4 opens a gap that AV6 did not have.** S_0607 becomes resolved, W1 0.362 against
  0.137, with its shift going from −0.129 to −0.362. σ_b, already resolved under AV6,
  goes from W1 0.091 to 0.185. Over all six marginals, AV6 resolves 5 and R4 resolves 3.
- **Most of the shift toward V6 is already in the frozen arm**, which holds the
  emulator at m0_v6's θ_ref. It moves S_0779 to −0.115 and krnadeg to +0.163.
  - By the rule, the frozen arm is still resolved on both, by 0.003 each. So both
    closures fall in the step from frozen to R4.
  - That split is not robust. R4 is unresolved on S_0779 by only 0.017, and the
    step from frozen to R4 there (+0.086) is inside KIM-90's floor and 1.2 SE of
    chain noise.
  - The robust moves are the frozen steps on S_0779 and krnadeg (4.7 and 5.6 SE),
    S_0607's step from frozen to R4 (−0.252, 4.1 SE), and σ_b's total move (−0.236,
    3.7 SE). The split of σ_b's move between the two steps is not robust.
  - This run does not separate what moves the frozen arm (§5).
- **Over V7's 50 replicates, R4 and AV6 are almost the same against the exact
  sampler.** The paired difference is within 1.4 SE on five parameters. On σ_b it is
  −0.041 ± 0.015, in R4's favour.
- **Cost:** 346.8 CPU-h. The design is 125.4 and the 51 R4 posteriors' chains are
  213.0.

## 1. What ran

| stage | jobs | commit | output |
|---|---|---|---|
| preflight (before the freeze) | 21979667 (precompile), 21979668 | 6362e71 | `preflight.md` |
| design, 250 points × 800 cells | 22000361 (precompile), 22000370 (array 1–250) | dbe98dc | `design/` |
| emulator fit | 22000371 | dbe98dc | `fit.md`, `emulator.jls` |
| held-out check (item 2) | 22000372 | dbe98dc | `heldout.md` |
| constant-emulator check (item 3) | 22000373 | dbe98dc | `check.md` |
| chains, 53 fits × 2 | 22008514 (precompile), 22008515–22008620 | dbe98dc | `r1/` … `r50/`, `v6/`, `control_v6/`, `frozen_v6/` |
| merge | 22008621 | dbe98dc | `summary.md`, `replicates.tsv` |
| convergence of the m0_v6 fits (read after the merge) | 22048718 | 18e8161 | `convergence_v6.md` |

The plumbing smoke ran at 95e6ab9 through efd5ff5 (jobs 21977191–21999049) and is
disclosed in prereg §5. It used 5.1 CPU-h. Its outdir is
`infercell-kim226-smoke-2026-11-30`; its `jobs.tsv` lists every job. Two points the
frozen prereg §5 does not list:
- the smoke ran two smoke-mode preflights (21977192, 21977632);
- two smoke jobs failed. The merge 21977642 failed and was rerun as 21978359. The
  held-out check 21979670 failed on an undefined `v6`, fixed at efd5ff5 and rerun as
  21999048. The merge 21979673, which waited on 21979670, is still queued and cannot
  run.

Earlier preflights ran at 87de10b and 4edbc27 (jobs 21978370–21978371,
21978612–21978613).

## 2. The emulator (item 2)

- **Design.** All 250 points succeeded (job array 22000370).
- **Choice by 5-fold CV** (job 22000371). Each score is a mean squared error over the
  point's own bootstrap variance, so 1 is the Monte Carlo noise level.

  | block | linear | quadratic | GP | chosen |
  |---|---|---|---|---|
  | δ | 8.575 | 2.432 | 1.973 | GP, ℓ = 2.00 prior SD |
  | log diag S | 12.250 | 4.323 | 4.361 | quadratic |

  The pooled correlation R has smallest eigenvalue 1.66e-5.
- **At the 51 held-out θ_ref ensembles** (job 22000372):
  - over all 8,670 δ entries, RMS z = 1.278, against the stop line of 2. With z
    standardised by the ensemble's own bootstrap SE, this puts the emulator's error
    at about √(1.278² − 1) ≈ 0.80 of that SE;
  - three points have their own RMS z(δ) above 2: r28 (2.075), r33 (2.318) and r40
    (3.441);
  - prereg §3 asks for the emulator's predictive SD beside the MC SE. Per point, the
    median ratio over δ's entries is 0.246 at the median point (0.171–0.566 over the
    51). The emulator mean is plugged in, and this SD is not;
  - over log diag S, RMS z = 2.420. The pre-registration set no line on S;
  - the bulk factor's KL from the archived one (at σ_b's prior median) has a median of
    0.266. The same KL for one bootstrap replicate of each archived ensemble has a
    median of 0.206;
  - at m0_v6 itself: RMS z(δ) 1.280, ‖δ_emu − δ_arch‖ 0.311, KL 0.508 against a
    bootstrap 0.513.

## 3. The constant-emulator check (item 3)

Job 22000373 holds the emulator constant at m0_v6's archived δ and S. The density and
its ForwardDiff gradient then equal the fixed-δ route's exactly, a relative difference
of 0, at five points: θ_ref, the prior median, and chain-1 draws 1, 100 and 200. The
tolerance was 1e-10.

control_v6 reruns the fixed-δ route on this branch with AV6's seeds and starts. It
reproduces AV6's archived m0_v6 draws bitwise: the maximum |difference| is 0 (merge,
job 22008621). The preflight had found today's fixed-δ log density up to 6.3e-9 from
the archived lp (`preflight.md` §5), so a bitwise match was not assured. This run did not
look into why it held.

## 4. SBC (the pass line; AV6 rule 3)

Merge, job 22008621. The rank-ECDF uses V7's 50 datasets, L = 100, and simultaneous
bands at 1 − 0.05/6.

| parameter (log) | R4: largest \|ECDF − z\| | R4 | AV6 (recomputed) |
|---|---|---|---|
| S_0607 | 0.061 | within | within |
| S_0779 | 0.133 | within | within |
| krnadeg | 0.145 | within | within |
| kcatF ENO | 0.126 | within | within |
| kcatF FBA | 0.133 | within | within |
| σ_b | 0.094 | within | within |

R4 is within the bands on 6 of 6.

- **Convergence (reported, not used to drop replicates).** 15 of R4's 50 replicates are
  below R̂ ≤ 1.02 and ESS ≥ 100, against AV6's 17 (`av6_89_b7_result.md`). R4's worst
  R̂ is 1.040 and its smallest bulk ESS 171.
- **Without those 15, as a sensitivity check:** 6 of 6 within, on 35 replicates.

## 5. m0_v6 against V6 (AV6 rule 4; KIM-90's shift)

W1 / SD_V6 to V6's pooled chains is read against F10's four matched nulls: a
marginal is resolved if its W1 is above all four. The shift is (mean − mean_V6) / SD_V6.
Merge, job 22008621.

| parameter (log) | largest null | W1 AV6 | W1 frozen | W1 R4 | R4 reading | shift AV6 | shift frozen | shift R4 | R4 − AV6 | KIM-90 floor |
|---|---|---|---|---|---|---|---|---|---|---|
| S_0607 | 0.186 | 0.137 | 0.116 | 0.362 | resolved, by 0.177 | −0.129 | −0.110 | −0.362 | −0.233 | — |
| S_0779 | 0.115 | 0.468 | 0.118 | 0.098 | not resolved | −0.468 | −0.115 | −0.029 | +0.439 | 0.164: moved |
| krnadeg | 0.210 | 0.564 | 0.213 | 0.133 | not resolved | +0.564 | +0.163 | +0.046 | −0.517 | 0.057: moved |
| kcatF ENO | 0.118 | 0.419 | 0.305 | 0.317 | resolved, by 0.199 | +0.419 | +0.305 | +0.317 | −0.102 | 0.105: within |
| kcatF FBA | 0.100 | 0.105 | 0.057 | 0.038 | not resolved | −0.093 | −0.051 | +0.000 | +0.093 | — |
| σ_b | 0.079 | 0.091 | 0.064 | 0.185 | resolved, by 0.107 | +0.054 | −0.060 | −0.182 | −0.236 | — |

- **The tally over all six.**
  - AV6 resolves 5 of 6: every marginal but S_0607. FBA is resolved by 0.005 and σ_b
    by 0.013, as AV6's note reads them.
  - R4 resolves 3 of 6.
  - Closed by the pre-registered rule: S_0779 and krnadeg, KIM-90's two largest
    gaps, and FBA, which AV6 resolved by 0.005.
  - Still resolved: ENO and σ_b, and σ_b's W1 doubles.
  - Newly resolved: S_0607.
- **The frozen arm** resolves 3 of 6. On S_0779 and krnadeg it is resolved by only
  0.003 each; it also resolves ENO.
- **Convergence of these fits** (job 22048718; read after the merge, at 18e8161):

  | fit | worst R̂ | smallest bulk ESS |
  |---|---|---|
  | R4 v6 | 1.007 | 467 |
  | control_v6 | 1.010 | 406 |
  | frozen_v6 | 1.014 | 304 |
  | AV6's archived v6 | 1.010 | 406 |

**Where R4's move comes from.** Each shift goes from AV6 to frozen to R4. The SE
treats each fit's mean as having MCSE 1/√ESS in V6 SD, from the bulk ESS above
(job 22048718), and the fits as independent.

| parameter | frozen − AV6 | R4 − frozen | R4 − AV6 |
|---|---|---|---|
| S_0779 | +0.353 ± 0.075 | +0.086 ± 0.072 | +0.439 ± 0.067 |
| krnadeg | −0.401 ± 0.071 | −0.117 ± 0.070 | −0.517 ± 0.067 |
| ENO | −0.114 ± 0.066 | +0.012 ± 0.058 | −0.102 ± 0.063 |
| S_0607 | +0.019 ± 0.060 | −0.252 ± 0.062 | −0.233 ± 0.063 |
| σ_b | −0.114 ± 0.076 | −0.122 ± 0.071 | −0.236 ± 0.064 |

- **Most of the shift toward V6 on S_0779 and krnadeg is in the frozen arm**, whose
  emulator's δ and S do not move with θ. Those steps are 4.7 and 5.6 SE.
- **By the rule, both closures fall in the step from frozen to R4.** The frozen arm
  is still resolved on both, by 0.003 each, and R4 is not, by 0.017 on S_0779 and
  0.077 on krnadeg. On S_0779 that verdict rests on small margins. The step itself
  is 1.2 SE and inside KIM-90's floor (0.086 against 0.164). On krnadeg it is
  1.7 SE, though above the floor (0.117 against 0.057).
- **S_0607 opens in the step from frozen to R4** (−0.252, 4.1 SE).
- **σ_b's total move is clear (−0.236, 3.7 SE), but its split is not.** Each step is
  1.5–1.7 SE.

The pre-registration labels frozen − AV6 as "the design pooling the reference's Monte
Carlo noise". This run cannot test that label. The frozen arm changes δ and S
together. Its δ is 0.311 from the archived one (job 22000372), and its S has a pooled
correlation R and smoothed variances, not the ensemble's own. So the frozen step may
come from:
- the emulator's S;
- the direction of its δ change;
- or less Monte Carlo noise.

The evidence at hand points both ways:
- **For noise.** At m0_v6, the frozen bulk factor's KL from the archived one is 0.508.
  One bootstrap replicate of the archived ensemble is 0.513 from it (job 22000372).
- **Against noise, weakly.** KIM-90's arms moved δ by 0.189 (n1600, 1,600 cells) and
  0.344 (postmean, δ and S at the posterior mean), against 0.311 here
  (`gap_diag_kim90_result.md` §3–4). Per unit of ‖Δδ‖, S_0779 moved 0.87, 0.51 and
  1.14, and krnadeg 0.22, 0.45 and 1.29.
- **KIM-90's caveats.** It says n1600 is not an upper bound on the noise effect, and
  that its arms cannot separate δ's dependence on θ from its sampling noise.

Neither settles it, and this run does not separate the three causes.

## 6. Against V7 over the 50 (AV6 rule 5, information)

d_r = (mean − mean_V7) / sd_V7, paired by replicate (merge, job 22008621).

| parameter (log) | R4 mean d ± SE | AV6 mean d ± SE | R4 − AV6 ± SE | \|d\| > 3 MCSE: R4, AV6 | median SD ratio: R4, AV6 |
|---|---|---|---|---|---|
| S_0607 | +0.001 ± 0.032 | +0.019 ± 0.030 | −0.019 ± 0.026 | 9, 9 | 1.01, 0.99 |
| S_0779 | −0.048 ± 0.028 | −0.064 ± 0.031 | +0.016 ± 0.018 | 22, 22 | 0.92, 0.92 |
| krnadeg | +0.029 ± 0.049 | +0.095 ± 0.050 | −0.066 ± 0.048 | 17, 18 | 0.98, 0.99 |
| kcatF ENO | +0.030 ± 0.033 | +0.064 ± 0.031 | −0.035 ± 0.026 | 18, 17 | 1.03, 1.07 |
| kcatF FBA | −0.037 ± 0.023 | −0.029 ± 0.018 | −0.008 ± 0.016 | 14, 12 | 1.01, 0.93 |
| σ_b | −0.009 ± 0.018 | +0.032 ± 0.018 | −0.041 ± 0.015 | 11, 13 | 0.99, 1.01 |

- **Over the 50, R4 is no closer to the exact posterior than AV6.**
  - The counts with |d| > 3 MCSE are 91 each.
  - Mean |d| agrees within 0.014 on five parameters. On FBA, R4's is larger, 0.121
    against 0.093 (`replicates.tsv`).
  - The one paired difference beyond 1.4 SE is σ_b's (−0.041 ± 0.015, 2.7 SE). There
    R4's mean d is the smaller (−0.009 against +0.032).
- **m0_v6's move, set against the 50.** Over the 50, the paired difference
  d(R4) − d(AV6) has an SD of 0.11–0.34, depending on the parameter (`replicates.tsv`).
  In those units, m0_v6's move (R4 − AV6 in §5) is:
  - 3.4 SD on S_0779, and no replicate moves as far;
  - 2.2 on σ_b (4 of 50 move as far);
  - 1.5 on krnadeg (2 of 50; r24 moves by −2.16);
  - 1.3 on S_0607 (5 of 50).

  Only S_0779's move stands out from the replicates. The units differ: m0_v6's move is
  in V6 SD, the replicates' in V7 SD. m0_v6 was also chosen for its large AV6 gaps, so
  part of its move toward V6 may be regression to the mean.

## 7. Cost

All CPU-h are from sacct.

| part | jobs | CPU-h |
|---|---|---|
| design, 250 points | 22000370 | 125.4 |
| R4 chains, 51 posteriors | 22008515–22008620 (less the arms) | 213.0 (median 4.05, range 3.23–6.94 per posterior) |
| control_v6, frozen_v6 chains | in 22008515–22008620 | 3.86, 3.79 |
| preflights, fit, held-out, check, merge, precompiles, convergence read | the rest of `jobs.tsv` | 0.7 |
| **total, this outdir** | `jobs.tsv` | **346.8** |
| smoke, not in the total | 21977191–21999049 | 5.1 |

The total is the sum of sacct's `CPUTimeRAW` over every job id in the outdir's
`jobs.tsv`:
`sacct -j $(cut -f2 jobs.tsv | sort -u | paste -sd,) -X -n -P --format=CPUTimeRAW`,
summed and divided by 3,600 (346.75).

- **Per posterior.** Spread over the 51 posteriors, the design adds 2.46 CPU-h, so R4
  costs 6.5 CPU-h at the median posterior and 6.6 on average. θ_ref and the starts
  are AV6's and were not rerun.
- **Against AV6.** AV6's median of 6.57 per posterior includes its MAP and its
  800-cell ensemble.
- **For a new dataset.** R4 needs the MAP only for the start. It needs no ensemble,
  because the design is shared.

## 8. Code notes

`esl.jl`'s merge helpers are adapted from `dev/scripts/av6_89_b7.jl`, not copied
unchanged as the comment at `esl.jl:625` says. `draws_of` and `sacct_cpuh` were
rewritten, `jobs_of` is new, and `in_band` was dropped. `esl.jl` is frozen at the tag,
so the comment stays.

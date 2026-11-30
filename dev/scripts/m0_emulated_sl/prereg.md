# KIM-226 pre-registration: the emulated synthetic likelihood (R4) on M0

This file fixes the design, the emulator, the sampler and the reading rules of KIM-226
before any point of this design is simulated and before any posterior with its emulator
runs. A plumbing smoke ran earlier with a throwaway emulator (§5). It is frozen at the
tag `prereg/kim-226`. Every stage reads its settings from `esl.jl` at
that tag; the constants there are the ones below.

The rules are M0's own, as AV6 used them (`spec/phases/approximate-method.md` §12
2026-10-24, "B7 as planned"), with no new pass number (Tom, 2026-11-30, in the
KIM-226 session).

## 1. The question

The mixed route's bulk factor is N(log z; m_MF(θ) + δ, σ_b² I + S). δ and S come from
an 800-cell reference ensemble at each dataset's θ_ref, and are held fixed. R4 replaces
them with δ(θ) and S(θ) learned from a design of simulations. On M0 the fixed-δ route
(AV6) passes SBC, 6 of 6 parameters, but on m0_v6 it sits 0.468, 0.564 and 0.419 V6 SD
from the long exact reference on S_0779, krnadeg and ENO (KIM-90). Does R4 keep SBC,
and does it close any of those three gaps?

## 2. The design

- **Inputs.** The five kinetic log coordinates of M0 (S_0607, S_0779, krnadeg, kcatF
  ENO, kcatF FBA), in prior SDs: z = (log θ − prior mean) / prior SD. δ and S do not
  depend on σ_b. The preflight (§5) checks that m_MF, and so δ and S, do not depend on
  the dataset, so one emulator serves all 51 datasets.
- **Points.** 250, a Latin hypercube in each coordinate's prior quantile over the
  central Φ(±3), from `Xoshiro(92_000_000_000)`. So the points follow the prior that
  M0's truths are drawn from. (The plan of 2026-11-30 said a scrambled Sobol sequence
  over ±3 prior SD. No Sobol package is a dependency, and a uniform box puts most of
  the points where no truth lies.)
- **Per point.** 800 cells, on seeds 92_000_000_000 + 1000 j + i for cell i. They are
  above every UInt32, so they are unique and meet none of the 51 datasets' cell seeds
  or AV6's reference seeds (all UInt32), which the preflight checks. (The first form,
  800 UInt32 draws per point, repeated within the design and met 2 recorded seeds: the
  preflight at 87de10b, job 21978371.) The panel, horizon and saves are M0's: `reference_ensemble` at
  `mixed_theta_values(s, x)`, then `delta_and_S(cells, m_MF; C = 50)`, as AV6's prep
  ran them (`src/mixed_likelihood.jl`).
- **Monte Carlo error.** Per point, 200 bootstrap resamples of the 800 cells give the
  SE of each δ entry and of each v = log diag S entry.
- **Failures.** A point is recorded as failed and dropped if route (ii) does not solve
  there, if the ensemble errors, or if any of its δ, v or bootstrap SEs is not finite or
  any SE is not positive (a floored pool, or a constant entry). The fit refuses if fewer than 90% of the points succeed.
- **Held out.** The 51 archived 800-cell ensembles at each dataset's θ_ref (AV6's
  preps, B7 archive) are not trained on. They are item 2's held-out check.

## 3. The emulator

- **Outputs.** Two blocks: δ (170 entries, pools fastest) and v = log diag S (170).
  S(θ) = D R D, with D = diag(exp(v̂(θ)/2)) and R the mean correlation matrix of S
  over the successful design points, unit diagonal. S(θ) is PSD by construction
  anywhere in the support box.
- **Candidates**, per block:
  - linear: OLS on (1, z);
  - quadratic: OLS on (1, z, z_i z_j for i ≤ j), 21 terms;
  - GP: the linear OLS mean, then a GP on its residuals with an isotropic
    squared-exponential kernel of length ℓ shared by all outputs, and per output a
    signal-to-noise variance ratio r and a nugget fixed at that output's median
    bootstrap variance over the design. ℓ is chosen from {0.5, 0.75, 1, 1.5, 2, 3, 4, 6}
    prior SDs by the summed log marginal likelihood, and each r from
    {0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100, 300, 1000} by its own.
- **Choice.** Per block, the candidate with the lowest 5-fold CV score on the design
  (folds from `Xoshiro(92_200_000_000)`). The score is the mean over held-out points
  and outputs of (prediction − y)² / that point's own bootstrap variance, so 1 is the
  Monte Carlo noise level. The chosen form is refitted on the whole design. Ties go to
  the simpler form, in the order linear, quadratic, GP.
- **Plug-in.** The emulator's mean is plugged in. Its predictive SD is reported beside
  the Monte Carlo SE at the held-out points, not added to S.
- **Held-out report (item 2).** At each of the 51 held-out ensembles:
  - z per δ and v entry, against that ensemble's bootstrap SE. Entries with a zero SE
    are excluded and counted.
  - KL(N(δ̂, σ²I + Ŝ) ‖ N(δ_arch, σ²I + S_arch)) at σ_b's prior median, beside the same
    KL for one bootstrap replicate of the archived ensemble. KL is the bulk factor's own
    distance. It sees R and weights each entry as the likelihood does. It is reported
    only, with no line.
- **The density.** `esl_loglik` in `esl.jl` is `mixed_loglik` line for line, with the
  bulk factor's δ and S read from the emulator at x. With the emulator held constant
  at a dataset's archived (δ, S) it is the fixed-δ route (item 3's check).

## 4. The sampler and the reading rules

**Sampler.** AV6's, unchanged:
- 2 chains of NUTS(200, 0.8), with 200 adaptation steps and 200 draws;
- each chain starts at the dataset's archived θ_ref (AV6's MAP) plus N(0, (0.25 prior SD)²),
  clipped to the box, from the seed `mixed_chain_seeds(ds, 2; arm = 0)[c]`, which is
  AV6's. The starts are therefore AV6's, and the comparison is paired.

**Fits.**
- r1 … r50 (V7's datasets) and v6 (m0_v6), each with the emulated δ(θ) and S(θ);
- control_v6, the fixed-δ route on this branch's code with AV6's seeds and inputs. It
  checks that AV6's archive reproduces. It is not a noise floor.
- frozen_v6, on m0_v6, with the emulator's δ and S held at m0_v6's θ_ref, for
  information. R4 − frozen is the part of R4's move on m0_v6 due to θ-dependence;
  frozen − AV6 is the part due to the design pooling the reference's Monte Carlo noise.
  This arm was added before the freeze (2026-11-30, advisor review), at about 7 CPU-h.

The comparator is AV6's archived chains (`infercell-89-b7-archive-2026-10-27/run`).

### 4.1 The pass line: SBC (AV6 rule 3)

- **Data:** V7's 50 datasets.
- **Ranks:** each replicate's 400 draws are thinned to L = 100, and the rank is
  `count(< truth)`.
- **Pass:** the rank-ECDF lies within simultaneous bands at 1 − 0.05/6 for all six
  parameters. The bands are V7's construction, 50,000 simulations from
  `Xoshiro(16_299_999)`.
- AV6's ranks are recomputed from its archived chains by the same code and shown beside.

### 4.2 m0_v6 against V6 (AV6 rule 4)

- W1 per marginal, in V6 SDs, between the R4 posterior and V6's pooled chains
  (chains 1–4, sweeps 101–1,650, `dev/scripts/f10_16a10_draws.tsv`). It is read
  against F10's four matched nulls as resolved (above all four) or not resolved.
- **A gap counts as closed** for a marginal that AV6 resolves from V6 if R4's W1 is
  not resolved. This is M0's own reading, and no new number is added.
- **The shift** is also reported: (mean − mean_V6) / SD_V6, as in KIM-90, for AV6,
  the control and R4.
- **A shift has moved** if |R4 − AV6| exceeds KIM-90's floor for that parameter, which
  is the larger of KIM-90's √2 × the mixed MCSE and its |n1600 − control| move:
  - S_0779: max(0.065, 0.164) = 0.164;
  - krnadeg: max(0.057, 0.041) = 0.057;
  - ENO: max(0.076, 0.105) = 0.105.
  (Tom's choice of 2026-11-30 named the n1600 spread. Where the n1600 move is smaller
  than KIM-90's own chain floor, which is krnadeg, the chain floor is used instead, so
  the floor is never below the chains' noise.) Information, not a gate.

### 4.3 Against V7 over the 50 (AV6 rule 5, information)

- Per replicate, d_r = (mean − mean_V7) / sd_V7, with V7's own MCSE (1/√ESS_r).
- It is reported per parameter, for R4 and for AV6, with the paired difference
  R4 − AV6 ± its SE across replicates, the count with |d| > 3 MCSE, and the median
  SD ratio.

### 4.4 Convergence and cost

- **Convergence** follows AV6 rule 2: R̂ ≤ 1.02 and bulk ESS ≥ 100. It is reported and
  not used to drop replicates. SBC is also shown without the replicates below it, as a
  sensitivity check.
- **The merge** runs only on a complete set of 51 fits plus control_v6 and frozen_v6.
- **If control_v6 does not reproduce AV6's m0_v6 draws bitwise**, the merge says so
  with the largest difference. On m0_v6, R4 is then also read against control_v6, which
  ran on the same code. On the 50 replicates, R4 is still read against AV6's archive,
  with the caveat stated. The preflight (§5) compares AV6's archived log density at
  three draws with today's.
- **Cost:** CPU-h by `sacct` for the design and per posterior's chains. θ_ref is AV6's
  and not rerun. The design's cost is reported in total and per posterior.

## 5. What was read before this freeze

**The preflight**, at 6362e71 (job 21979668), output `infercell-kim226-run-2026-11-30/preflight.md`.
An earlier run at 4edbc27 (job 21978613) gave the same numbers in parts 1–4 and had no part 5.
- **AV6's density today.** At m0_v6's archived chain-1 draws 1, 100 and 200, today's fixed-δ
  `mixed_logdensity` differs from the archived log density by 3.8e-9, 6.3e-9 and 5.2e-10
  relative. The code agrees, but not to the last bit, so control_v6 may not reproduce AV6's
  draws bitwise; §4.4 says how that is read.
- **ForwardDiff through a θ-dependent δ and S.** On a toy emulator, the bulk factor
  alone, with m_MF frozen, matches central differences to 7.7e-9 relative. The whole
  density matches to 0.050, beside 0.031 for the fixed-δ route, which is the
  differences' own error through the ODE solve.
- **The dataset.** m_MF at m0_v6's θ_ref is identical under m0_v6's and r1's setups
  (max |difference| 0).
- **Seeds.** 200,000 design cell seeds, all distinct, meeting 0 of the 43,350 recorded.
  An earlier preflight at 87de10b (job 21978371) found the first seed form repeating
  (§2); its other results were the same.
- **The sizing read.** Per δ entry, the SD of the archived δ across the 51 θ_ref
  ensembles over its median bootstrap SE is: median 1.75, 10% 1.05, 90% 6.78, max
  16.51. So δ varies with θ by more than its Monte Carlo noise, and the design is
  kept at 250 points.

**The smoke**, plumbing only, in `infercell-kim226-smoke-2026-11-30` at 95e6ab9,
4612376, 87de10b, 6362e71 and efd5ff5 (jobs 21977191–21977197, 21977631–21977642,
21978359, 21979669–21979672, 21999047–21999049):
- the design was 30 points × 8 cells;
- chains of 10 + 10 ran on r1, r2, v6, control_v6 and frozen_v6, with that emulator;
- 2-replicate merges were read, the last (job 21999049) with the m0_v6, V7 and cost
  tables on. The held-out stage failed once on a variable used before it was set
  (job 21979670, fixed in efd5ff5).

Those posteriors and SBC ranks say nothing about R4. An 8-cell emulator fails the
held-out line by a factor of 3 (RMS z 6.29, job 21999048), and 20 draws on 2 replicates cannot test
SBC. Item 3's check passed there exactly (relative difference 0 at all five points,
job 21977197).

**What was not read.** No emulator was fitted to the 51 held-out ensembles. No point
of this design had been simulated. No posterior with an emulator from this design
existed. Everything else comes from earlier issues: AV6's results, KIM-90's gaps and
arms, and KIM-225's.

## 6. Stops

- **Item 2.** If the emulator's RMS standardised error over the 51 held-out ensembles'
  δ entries is above 2 (that is, the emulator's error is more than √3 × the ensemble's
  own Monte Carlo SE), stop before any posterior and report to Tom. This is a
  stop-and-ask line, not a pass line.
- **Item 3.** If the constant-emulator density or gradient differs from the fixed-δ
  route's by more than 1e-10 relative at any of the five points, stop.
- **Compute.** If the projection passes 1,000 CPU-h (Spec D12), flag it to Tom before
  launch. Projected: the design is 250 × ~0.45 ≈ 115 CPU-h, and the chains are about
  53 × 6 ≈ 320 CPU-h (51 fits, control_v6 and frozen_v6), up to ~690 at AV6's maximum.

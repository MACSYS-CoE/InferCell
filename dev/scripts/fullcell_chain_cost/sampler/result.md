# KIM-229: fewer serial gradients per posterior, on the reduced model

2026-12-02. Linear: [KIM-229](https://linear.app/kimpson/issue/KIM-229), a sub-issue of
KIM-194, milestone M11. It feeds KIM-194's projection of days per chain, and T1.

- **Reference:** KIM-92's 1,600 pooled draws (`infercell-kim92-archive-2026-11-17`,
  chains 20660933–36 and extensions 20968974–77).
- **Outputs and logs:** `/fred/oz022/tkimpson/infercell-kim229-2026-11-30/`. Archived
  with `SHA256SUMS` in `/fred/oz022/tkimpson/infercell-kim229-archive-2026-12-02/`.
- **In `results/`:** copies of `summary.md`, `summary.tsv`, `baseline.md`, `check.md`,
  `resonance.md`, `resonance.tsv` and `jobs.tsv` (which lists 22207649, a merge that
  never ran: it waited on the failed smoke merge 22207648), and `check_psis.md`, copied from the
  log of job 22025389 (the PSIS check writes no file of its own).
- **Archives:** the review's merge (22208553) is in
  `/fred/oz022/tkimpson/infercell-kim229-archive-2026-12-03/`, with its own
  `SHA256SUMS`; the 2026-12-02 archive is unchanged.
- **Code:** every arm ran at `9e1cf9e`. The summary is merge job 22208553 at `00324f4`
  (`43b08ea` plus the review's merge fixes, on branch `tomkimpson/kim-229-merge-fixes`).
  It supersedes merges 22208041, 22192363 and 22026449. The Gaussian check is job
  22192531 at `745321a`. An earlier run of it, 22192408 at `c3a457d`, used a grid
  placed at 2π/n and is superseded.
- **Citations:** every number below cites its job.

Wall-clock is serial gradients × 35.43 s, the median ForwardDiff gradient in check job
22025387. The nodes ran slower:

- arm A's warm-up took 39.7 s per gradient: 137,206 s over 3,455 steps, without the
  search (job 22026445);
- KIM-92's chains took 42.8–48.4 s per gradient.

The hours below are therefore comparable across schemes, not predictions for a given
node.

## The answer

- **Laplace importance sampling (arm C) is the cheapest scheme by a wide margin, on this
  posterior.**
  - It used 4,000 draws from N(MAP, (−H)⁻¹) (jobs 22026444 and 22026448).
  - k̂ = 0.230, against a threshold of 0.70. The PSIS ESS is 3,929.
  - The SD ratios to KIM-92 are 0.952–1.033, and the mean shifts −0.07 to 0.08
    reference SD. 19 of 21 log SD ratios are within 2 MC SE.
  - The draws need densities only: 1.99 s median, 2.38 CPU-h in all, and 0.21 h of
    wall-clock on 16 tasks.
  - **Wall-clock.** Arm C's setup is the MAP (5,187 s) and −H (1,872 s, 42 gradients),
    both from KIM-178's job 21727400. With it, arm C comes to 2.2 h, or 1.7 h with −H's
    columns in parallel.
  - The chain schemes need 28.5–40.9 h of serial gradients to their first bulk ESS ≥ 100,
    before any setup (job 22208553). None of those crossings is at R̂ ≤ 1.02 (below).
- **Why it works here may not carry to the full cell.** This posterior is close to
  Gaussian: the unweighted Laplace SD ratios are already 0.960–1.025. Whether the full
  cell's posterior is close enough is what its k̂ will say. One draw set of a few
  thousand densities is cheap enough to try before a chain.
- **The dense Laplace metric (arm A) halves the gradients per kept draw.**
  - Kept draws took 6.99 leapfrog steps, against 13.48 in arm B on the same 16 starts
    and seeds, and 14.24 in arm 0 (jobs 22026446, 22026447).
  - Per gradient after the warm-up, on all cores, it gives 2.7–3.6× arm 0's bulk ESS.
    On the squared centred draws it gives 1.8× arm B's.
- **Serial gradients to bulk ESS ≥ 100 are mostly warm-up, and they do not rank the
  schemes** (job 22208553).
  - Arm A needs 3,525 at 8 chains of 10 draws, of which its warm-up is 3,455. Arm B needs
    2,895 at 8 × 10, of which KIM-92 chain 1's warm-up, which it reused, is 2,761. Arm 0
    needs 4,155 at 4 × 25, of which its slowest warm-up is 3,780.
  - Each scheme's warm-up is one realisation. KIM-92's four warm-ups took 2,761–3,780
    steps, and six of arm A's 75 iterations, at depth 6–10, took 2,942 of its 3,455
    (job 22026445). Arm A's warm-up lies inside KIM-92's spread. Arm B's is KIM-92
    chain 1's, the shortest of the four, while arm 0's count takes the longest, so most
    of the gap between B and 0 is which warm-up is counted.
  - **No scheme's crossing is converged by R̂.** Max R̂ there is 1.242 (A), 1.261 (B)
    and 1.134 (arm 0). At 8 × 10 arm A's min ESS is 152.2, the estimator's cap of
    N·log10 N for N = 80 draws, so the cap, not the chains, set its crossing. Arm B's is
    143.1 and arm 0's 133.7, both below their caps.
- **Most of arm A's deep warm-up trees came at step sizes where NUTS on a whitened
  Gaussian also builds long trees.** How many warm-up iterations at those step sizes
  stayed shallow was not tallied.
  - **The Gaussian check (job 22192531, post hoc).** It ran Turing's NUTS kernel on a
    21-dimensional standard normal with the identity metric, which is what an exact
    dense metric makes of a Gaussian. A leapfrog step of size ε turns each direction
    through 2 asin(ε/2), so n steps make one full turn at ε = 2 sin(π/n): 0.3902,
    0.7654 and 1.4142 for n = 16, 8 and 4.
  - **Mean tree length jumps at each of these step sizes, from below only.** 0.76 costs
    6.7 steps on average and 0.7654 costs 937. 1.4142 costs 3.0 and 1.42 costs 757. The
    trees stay long for some way above, to about 0.40, 0.82 and 1.57.
  - **Five of arm A's six deep trees fall in those ranges,** at 0.769–0.815 and 1.425.
    The sixth, depth 6 at 1.6 in the first iteration, does not.
  - **The Gaussian does not match every depth.** At 0.815 arm A's tree reached depth 10;
    the Gaussian's deepest at 0.80 and 0.82 are 7 and 9.
  - **The adapted step size, 0.6204, is outside those ranges.** It costs 7.0 steps on the
    Gaussian, and every kept draw in arm A took depth 3 or less.
- **R̂ ≤ 1.02 was not reached by arms A or B within 100 draws a chain, and longer chains
  were not run** (job 22208553).
  - Over all 16 × 100 draws, max R̂ is 1.034 in arm A and 1.022 in arm B. The excess is
    in the tail (folded) R̂; bulk R̂ is at most 1.002. The ESS of the squared centred
    draws is 511–782 of 1,600 in arm A and 560–1,106 in arm B.
  - For 21 coordinates of iid draws in 16 × 100, max R̂ has a median of 1.006 and a
    95th percentile of 1.0095.
  - At the same 4 × 100 shape, max R̂ is 1.039 in arm A, 1.030 in arm B and 1.063 in
    arm 0. Arm 0 reached R̂ ≤ 1.02 at 4 × 220, 7,040 serial gradients (baseline
    22025388).
  - Whether short chains from one warm-up reach R̂ ≤ 1.02 in fewer serial gradients than
    arm 0 is not measured. Whether gate 5's draft R̂ ≤ 1.02 governs is KIM-194's and
    Tom's call.
- **Not measured:**
  - the full cell;
  - Laplace IS on a posterior far from Gaussian;
  - a second warm-up of arm A, to see how much one warm-up's length varies;
  - a warm-up that keeps the step size out of the Gaussian's windows of long trees, for
    example by starting it below 0.76, jittering it, or adapting a dense metric in
    windows.

## Per scheme

Serial gradients count leapfrog steps: the warm-up the chains ran after, then the
slowest chain to the crossing. For arm 0, each chain ran its own warm-up, so the count
is the slowest chain's warm-up plus its kept draws. "Total" counts every leapfrog step
on every core. No count includes the initial step-size search, which is stated in the
warm-up column, or each chain's one start phase point. They exclude the setup in the
next table. All counts are from merge job 22208553.

| scheme | warm-up (serial leapfrog steps) | steps per kept draw | to bulk ESS ≥ 100: chains × draws | min ESS and max R̂ there | serial gradients | wall-clock at 35.4 s | total gradients | R̂ ≤ 1.02 reached? | SD ratio to KIM-92 | mean shift (ref SD) | jobs |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0: KIM-92's diagonal warm metric, Stan windows | 3,780 (slowest of 4: 2,761–3,780); search 61–108 per chain, deduced | 14.24 | 4 × 25 | 133.7; 1.134 | 4,155 | 40.9 h | 14,688 | at 4 × 220: 7,040 serial | (the reference) | — | 20660933–36, baseline 22025388 |
| A: dense (−H)⁻¹ at the MAP, step size adapted alone | 3,455 (one warm-up); search 107, measured | 6.99 | 8 × 10 | 152.2 (the cap); 1.242 | 3,525 | 34.7 h | 4,011 | no (max 1.034 at 16 × 100) | 0.946–1.023 | −0.05 to 0.08 | 22026445, 22026446 |
| B: KIM-92 chain 1's adapted state, short chains | 2,761 (KIM-92 chain 1's, reused); search 61–107, deduced | 13.48 | 8 × 10 | 143.1; 1.261 | 2,895 | 28.5 h | 3,769 | no (max 1.022 at 16 × 100) | 0.951–1.078 | −0.06 to 0.06 | 20660933, 22026447 |
| C: Laplace IS with PSIS | none | — (4,000 densities, no gradients) | 4,000 draws (PSIS ESS 3,929) | — | 0, and 1 density per core (11.4 s max) | 0.21 h on 16 tasks | 4,000 densities, 2.38 CPU-h | — | 0.952–1.033 | −0.07 to 0.08 | 22026444, 22026448 |

Notes on the table:

- **Arm C's row is the run as made.** It has no warm-up or chain length to truncate.

With 4 chains, arm A needs 20 draws (3,595 serial; min ESS 152.2, the cap; max R̂ 1.305)
and arm B 25 (3,128; min ESS 102.2; max R̂ 1.139). Discarding each chain's first 10 draws
(their steps counted) moves the 8-chain crossing to 3,595 serial steps in arm A and
3,053 in arm B, at max R̂ 1.341 and 1.372 (job 22208553).

**ESS per gradient** (from `summary.tsv`, job 22208553). The ESS is the min bulk ESS
over the 21 parameters. Two rates are given, each over the gradients after the warm-up:

- **per serial gradient:** gradients on the longest chain;
- **per gradient on all cores:** every chain's gradients.

The last column adds the warm-up to the serial count.

| arm | chains × draws | min bulk ESS | post-warm-up serial gradients | ESS per serial gradient | ESS per gradient, all cores | ESS per serial gradient with the warm-up |
|---|---|---|---|---|---|---|
| 0 | 4 × 100 | 549 | 1,500 | 0.37 | 0.096 | 0.10 |
| 0 | 4 × 400 (as it ran) | 2,302 | 5,928 | 0.39 | 0.101 | 0.24 |
| A | 4 × 100 | 730 | 700 | 1.04 | 0.26 | 0.18 |
| A | 16 × 100 | 4,069 | 700 | 5.8 | 0.36 | 0.98 |
| B | 4 × 100 | 438 | 1,380 | 0.32 | 0.081 | 0.11 |
| B | 16 × 100 | 2,016 | 1,404 | 1.44 | 0.093 | 0.48 |

- **The dense metric gives 2.7–3.6× the diagonal metric's bulk ESS per gradient** on
  all cores: 0.26–0.36 against 0.096–0.101. Bulk ESS only: on the squared centred draws
  over 16 × 100, arm A gets 511 from 11,176 post-warm-up gradients and arm B 560 from
  21,576, so 1.8×.
- **Arm B matches arm 0,** as it should, since it reuses arm 0's metric and step size.
- **With the warm-up counted, a scheme's rate depends mostly on the warm-up's length
  and on K.**

The warm-ups counted are 3,780 serial for arm 0 (the slowest of its four), 3,455 for
arm A and 2,761 for arm B. On all cores they are 13,284 (arm 0, four warm-ups), 3,455
(arm A) and 2,761 (arm B).

**Setup.** Arms A and C need the MAP and −H at it; arm B uses them only for its starts.
Arm 0 used −H at θ_ref.

| step | cost | job | serial gradients |
|---|---|---|---|
| the fitted MAP (A, B's starts, C) | 5,187 s | KIM-178 21727400 | ≈ 146 (argued: seconds ÷ 35.4 s; the optimiser's count was not recorded) |
| −H at the fitted MAP (A, B's starts, C) | 42 gradients, 1,872 s | KIM-178 21727400 | 42, or 1–2 with the columns in parallel |
| diagonal −H at θ_ref (arm 0) | 42 gradients | KIM-92 metric 20651329 | 42, or 1–2 with the columns in parallel |

The setup, about 188 serial gradients, is about 5% of arm A's serial count. It is most
of arm C's.

**Compute spent** (sacct): arm A 39.7 CPU-h warm-up and 149.1 CPU-h chains, arm B
255.4 CPU-h, arm C 4.2 CPU-h. That is 448 CPU-h, inside the 360–590 CPU-h sizing posted
on the issue.

## Arm A: the dense metric

- **The metric.** It is (−H)⁻¹ at KIM-178's fitted MAP, with eigenvalues floored at the
  smallest prior precision. The check job (22025387) floored none, and the smallest was
  128.4.
- **Only the step size adapted.** It used dual averaging over 75 iterations, from one
  warm-up chain. Then 16 chains of 100 ran on the shared metric and step size, from 16
  draws of N(MAP, (−H)⁻¹). Arm B started from the same 16 draws.
- **The step-size search.**
  - AdvancedHMC 0.8.3's initial search doubles ε from 0.1 until the acceptance ratio
    drops below ½, then bisects [ε, 2ε]. A midpoint whose ratio is below ¼ replaces the
    upper end; any other moves ε or ends the search. Every search here returned exactly
    0.1·2ʲ.
  - Arm A's search took 107 gradients and 4,326 s, measured by a counting Hamiltonian
    (job 22026445). That is the most a search ending at 1.6 can cost, so its bisection
    ran to its cap of 100.
  - KIM-92's searches were not logged. From their start step sizes of 1.6 and 3.2,
    each cost 61–108 gradients (baseline 22025388).
  - No table counts any search. Nor does any count include each chain's start phase
    point, one gradient per chain in every arm.
- **Leapfrog steps until the step size settles: 3,285, plus the search's 107.**
  - The replayed running average stays within 10% of its final value from iteration 49
    on (job 22208553).
  - This is read post hoc. No chain ran on a step size stopped there.
- **Where the warm-up's steps went** (job 22208553):

  | iteration | depth | steps | step size |
  |---|---|---|---|
  | 1 | 6 | 63 | 1.600 |
  | 4 | 10 | 1,023 | 0.815 |
  | 14 | 7 | 127 | 0.796 |
  | 15 | 9 | 511 | 0.777 |
  | 16 | 10 | 1,023 | 1.425 |
  | 30 | 7 | 195 | 0.769 |
  | the other 69 | ≤ 4 | 513 (7.4 per iteration) | — |

- **The kept draws** (job 22026446):
  - 6.99 steps a draw, all at depth 3 or less, with 0 numerical errors;
  - mean acceptance 0.873;
  - 7.9–10.2 h per chain;
  - min bulk ESS 4,069 over 1,600 draws. NUTS draws on a whitened Gaussian are
    anticorrelated, so the ESS exceeds the draw count.

**The Gaussian check** (job 22192531, `resonance.md`). In a Gaussian whitened by its own
covariance, every direction is the same unit-frequency oscillator. One leapfrog step of
size ε turns it through θ = 2 asin(ε/2), so n steps make one full turn at
ε = 2 sin(π/n). The check measures tree length at fixed step sizes; it does not test a
mechanism. The windows of long trees (mean steps per iteration, 2,000 iterations each)
open just above these values:

- **n = 16, opening at 0.3902:** 0.38 takes 12.5 steps; 0.3902–0.40 take 141–643.
- **n = 8, opening at 0.7654:** 0.76 takes 6.7 steps; 0.7654–0.82 take 88–937, and
  0.85 takes 32.
- **n = 4, opening at 1.4142:** 1.4142 takes 3.0 steps; 1.42–1.571 take 92–985, and
  1.60 takes 21.

Outside the windows:

- 0.45–0.75 take 6.7–7.0 steps;
- 0.30–0.38 take 12.5–14.9;
- 1.0–1.4142 take 3, at acceptance 0.39–0.64.

The real posterior is not exactly Gaussian and the metric not exactly its covariance,
so these edges need not sit at the same step sizes there. Arm A's deep warm-up trees
came at:

- 0.769–0.815, inside the n = 8 window. At 0.815 arm A's tree reached depth 10; the
  Gaussian's deepest at 0.80 and 0.82 are 7 and 9;
- 1.425, inside the n = 4 window, where the Gaussian takes 734 steps on average and
  arm A's tree took 1,023;
- 1.6, outside every window, where the Gaussian takes 21 steps on average and reaches
  depth 6, as arm A's first iteration did.

## Arm B: K short chains from KIM-92's adaptation

- **The warm state.** KIM-92 chain 1's adapted state (job 20660933) was rebuilt with no
  further adaptation. Its step size is 0.3742, matching chain 1's exactly, and its
  diagonal metric is chain 1's.
- **The chains** (job 22026447): 16 chains of 100 from the same 16 starts as arm A.
  - 13.48 steps a draw, max depth 5, 0 numerical errors;
  - mean acceptance 0.906;
  - 14.0–17.2 h per chain.
- **Diagnostics over all 16 × 100 draws:** min bulk ESS 2,016, max R̂ 1.022. 15 of 21
  log SD ratios are within 2 MC SE.
- **What is counted as warm-up.** The tables count KIM-92 chain 1's warm-up, 2,761
  steps, because that is the one the chains reused. Reusing a warm-up saves its cost
  only where one already exists; on the full cell none does, so this scheme would pay
  one. KIM-92's four took 2,761–3,780 steps.

## Arm C: Laplace importance sampling

- **The draws.** 4,000 draws from q = N(MAP, (−H)⁻¹), log w = log p̃ − log q, with p̃ the
  exact KIM-92 target. 16 single-thread tasks each evaluated 250 draws (array 22026448).
  0 draws failed.
- **The PSIS code** is hand-written (`psis.jl`), because loo-style PSIS is not in the
  Manifest. It fits a generalised Pareto (Zhang–Stephens, with Vehtari's weak prior) to
  the top min(S/5, 3√S) weights.
  - It was checked in job 22025389 (`results/check_psis.md`). All gated checks pass:
    - **Pareto weights with known k** of 0.20, 0.50 and 0.80 give k̂ = 0.1954, 0.4901
      and 0.7946 (mean of 20). Each is within its 3 SE bound.
    - **Light-tailed log weights** from N(0, 0.1²) give k̂ = −0.055, under the 0.2
      bound.
    - **With q = N(0, 1) and p = N(0, σ²),** the check is gated on E_p[x²] at
      σ² = 1.25. It gives 1.2564, against 1.25.
    - **The other Gaussian cases are reported, not gated.** At σ² = 2 and 4, k̂ is
      0.545 and 0.586, against 1 − 1/σ² = 0.50 and 0.75. At σ² = 4, E[x²] is 3.11,
      against 4. The pre-asymptotic tail is lighter than the limit, so k̂ reads low
      there.
    - **This run's weights are far from that regime:** k̂ = 0.230, and the PSIS ESS is
      98% of the draws.
- **Density time:** 1.99 s median and 11.39 s max per draw. That is 2.38 h serial and
  0.21 h on 16 tasks. With one core a draw it would be 11.4 s.
- **Against KIM-92 (PSIS weights).** The SD ratios are 0.952–1.033 and the mean shifts
  −0.07 to 0.08 reference SD. The worst SD ratio is S_0344 at 0.952, and the largest
  shift is ENO, +0.08.
- **The unweighted Laplace** gives 0.960–1.025 and −0.09 to 0.06, so the weights move
  little. KIM-178 found the same Laplace SD ratios.

## Reading the SD ratios

- **The MC SE of a log SD ratio** is taken as √(1/(2 ESS) + 1/(2 ESS_ref)).
- **At ESS ≈ 100** a single ratio's noise is about 7%, so the 21 ratios would spread over
  roughly 0.85–1.15 even with no bias.
- **At this run's ESS** (arm A 4,069, arm B 2,016, arm C 3,929) the expected spread is
  narrower. The ratios observed are 0.946–1.078.
- **The "within 2 MC SE" counts are too strict.** They use bulk ESS (2,016–4,069) for
  the SD's own ESS. The ESS of the squared centred draws is lower, 511–1,106 in arms A
  and B, so the true MC SE of an SD is larger and more ratios would fall within 2 SE.
- **No scheme shows a bias beyond 8% in SD or 0.08 SD in mean** on any of the 21
  parameters. The per-parameter table is in `results/summary.md`.
- **ENO's mean sits +0.06 to +0.08 reference SD above KIM-92's in all three schemes**
  (job 22208553). Its cause was not tested.

## Bearing on the full cell (KIM-194)

These points are argued, not measured.

- **The order to try on the full cell:**
  1. the MAP;
  2. −H, whose columns run in parallel;
  3. a few thousand densities, run in parallel;
  4. the k̂ read from those densities.
- **If k̂ passes,** this order costs about one MAP of serial time. If it fails, the same
  −H gives the dense metric for chains.
- **In arm A the warm-up, not the draws, set the serial cost,** and six deep trees set
  most of the warm-up. Whether a dense-metric warm-up on the full cell does the same was
  not measured.
- **The full-cell adjoint gradient is not bit-reproducible run to run (KIM-227).** That
  bears on HMC's reversibility. Importance sampling needs no gradient after the MAP and
  −H. The reduced model's ForwardDiff gradient, used here, is deterministic.

## Changes from the plan

- **The step-size search's gradients were not measured at first.** Arm A's are measured
  since `9e1cf9e`, before the real run. Since the review (`c56f3e5`, first run at
  `91f0236`) no count includes a search; each is stated beside the tables.
- **Two merge additions were made after the first merge (22026449) was read.** They are
  the R̂ split into bulk and tail with the iid noise floor, and the warm-up's depth
  breakdown. They explain its numbers and change none of them.
- **The Gaussian check (job 22192531, superseding 22192408) is post hoc.** The deep
  trees in arm A's warm-up prompted it.
- **After review (PR #232) the merge's accounting changed** (`00324f4`, merge
  22208553, superseding 22192363 and the review's first rerun, 22208041). Every arm
  counts the warm-up its chains ran after, with no step-size search; the discard table
  counts discarded draws per chain; each ESS crossing gives its min ESS and max R̂, and
  says so when the min ESS is the estimator's cap (computed after it splits each chain in
  two; `summary.tsv` gives the cap for every row). Arm A's serial and total counts
  and arm B's serial counts moved; arm B's totals and every ESS, R̂ and SD ratio did
  not.
- **The plan's PSIS check was k̂ within 0.05 of 1 − 1/σ² for Gaussian pairs.** The code
  gates on Pareto weights with known k instead, plus E[x²] at σ² = 1.25. The Gaussian
  k̂ only approaches 1 − 1/σ² asymptotically, and at σ² = 4 it reads 0.586.
- **The plan named `warmup_dense` and `chain <A|B> <k>` as stages.** They are `warmup`
  and `chain A|B k` in `sampler.jl`.

## Reproducing

The saved states (`warmup.jls`, `chain_A_*.jls`, `chain_B_*.jls` and the copy of KIM-92's
`chain_1.jls`) hold closures from `src/`. After main's `src/` changes, merged into this
branch at `bd1ad60`, they no longer deserialise (`UndefVarError`), so neither the arms
nor the merge run at this PR's head. Run them at `00324f4` (on branch
`tomkimpson/kim-229-merge-fixes`, merged into this one), which produced the summary. Its
`src/`, Manifest and `sampler.sh` are `9e1cf9e`'s, where the arms ran, and its
`sampler.jl` differs from `9e1cf9e`'s only in the check (it writes `check.jls` only on a
pass), the merge and comments.

```bash
# from a detached worktree at 00324f4
bash dev/scripts/fullcell_chain_cost/sampler/sampler.sh <outdir> check    # precompile, check, baseline, PSIS check
bash dev/scripts/fullcell_chain_cost/sampler/sampler.sh <outdir> all      # starts, warm-up, arms A, B, C, merge
# the Gaussian check (no saved state): at 745321a or later
julia --project dev/scripts/fullcell_chain_cost/sampler/resonance.jl <outdir>
```

`SMOKE=1` runs every stage at toy size: 2 chains of 3 draws, 3 warm-up iterations and 8
importance draws. The smokes are `infercell-kim229-smoke-bcda86d` and
`infercell-kim229-smoke-9e1cf9e`. At 3 draws a chain the merge's iid R̂ floor is
undefined, so a smoke merge at `43b08ea` or later stops there (job 22207648): after the
tables for arms 0, A and B, and before it writes any summary.

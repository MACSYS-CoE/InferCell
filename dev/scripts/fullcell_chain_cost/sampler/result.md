# KIM-229: fewer serial gradients per posterior, on the reduced model

2026-12-02. Linear: [KIM-229](https://linear.app/kimpson/issue/KIM-229), a sub-issue of
KIM-194, milestone M11. It feeds KIM-194's projection of days per chain, and T1.

- **Reference:** KIM-92's 1,600 pooled draws (`infercell-kim92-archive-2026-11-17`,
  chains 20660933–36 and extensions 20968974–77).
- **Outputs and logs:** `/fred/oz022/tkimpson/infercell-kim229-2026-11-30/`. Archived
  with `SHA256SUMS` in `/fred/oz022/tkimpson/infercell-kim229-archive-2026-12-02/`.
- **In `results/`:** copies of `summary.md`, `summary.tsv`, `baseline.md`, `check.md`,
  `resonance.md`, `resonance.tsv` and `jobs.tsv`.
- **Code:** every arm ran at `9e1cf9e`. The summary is merge job 22192363 at `43b08ea`,
  which adds the R̂ split and the warm-up's depth breakdown to the first merge, 22026449.
  The Gaussian check is job 22192531 at `745321a`. An earlier run of it, 22192408 at
  `c3a457d`, used a grid placed at 2π/n and is superseded.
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
  - **Wall-clock, setup included on both sides.** The setup is the MAP (5,187 s) and −H
    (1,872 s, 42 gradients), both from KIM-178's job 21727400.
    - Arm C: 5,187 + 1,872 s, plus 0.21 h on 16 tasks, comes to 2.2 h.
    - Arm A, with the same setup: 2.0 h + 35.7 h = 37.7 h.
    - Arm 0, with its diagonal −H (42 gradients, 0.4 h at 35.4 s): 41.3 h.
    - The ratio is 17–19×. With −H's columns in parallel, arm C is 1.7 h.
- **Why it works here may not carry to the full cell.** This posterior is close to
  Gaussian: the unweighted Laplace SD ratios are already 0.960–1.025. Whether the full
  cell's posterior is close enough is what its k̂ will say. One draw set of a few
  thousand densities is cheap enough to try before a chain.
- **The dense Laplace metric (arm A) halves the cost of a draw, but not the cost of a
  posterior.**
  - Kept draws took 6.99 leapfrog steps, against 14.24 on KIM-92's diagonal metric
    (arm 0) and 13.48 in arm B.
  - To reach bulk ESS ≥ 100, arm A needs 3,632 serial gradients at K = 8 or 16 chains,
    10 draws each. Arm 0 needs 4,155 and arm B 3,914. That is 13% fewer than arm 0.
  - The warm-up is 3,562 of arm A's 3,632. Six of its 75 iterations, all at depth 6–10,
    took 2,942 of its 3,455 steps (job 22026445).
- **The deep trees are a NUTS resonance on a well-whitened target. This is a finding,
  not an arm.**
  - **The Gaussian check (job 22192531).** It ran Turing's NUTS kernel on a
    21-dimensional standard normal with the identity metric, which is what an exact
    dense metric makes of a Gaussian. A leapfrog step of size ε turns each direction
    through 2 asin(ε/2), so n steps make one full turn at ε = 2 sin(π/n): 0.3902,
    0.7654 and 1.4142 for n = 16, 8 and 4.
  - **Each window opens sharply at that ε.** 0.76 costs 6.7 steps on average and
    0.7654 costs 937. 1.4142 costs 3.0 and 1.42 costs 757. Each window stays open for
    some way above the opening, out to about 0.40, 0.82 and 1.57.
  - **Arm A's warm-up passed through two windows.** Its deep trees came at step sizes
    0.769–0.815 and 1.425, all inside a window.
  - **The adapted step size, 0.6204, sits between windows.** It costs 7.0 steps on the
    Gaussian. Every kept draw in arm A took depth 3.
- **Short chains reach ESS ≥ 100 but not R̂ ≤ 1.02.**
  - In arms A and B, 8 chains of 10 draws reach bulk ESS ≥ 100. No subset of up to
    16 × 100 draws reaches R̂ ≤ 1.02: the maximum is 1.034 in arm A and 1.022 in arm B.
  - **The excess is in the tail (folded) R̂, not the bulk.** Bulk R̂ is at most 1.002.
  - **The chains pin their spread slowly.** The ESS of the squared centred draws is
    511–782 of 1,600 in arm A and 560–1,106 in arm B.
  - **iid draws of the same shape stay low.** Their max R̂ has a median of 1.006 and a
    95th percentile of 1.010.
  - **Arm 0 needed longer chains.** It reached R̂ ≤ 1.02 at 220 draws a chain, 7,040
    serial gradients.
  - **If gate 5's draft R̂ ≤ 1.02 governs, short chains buy little.** That is KIM-194's
    and Tom's call.
- **Not measured:**
  - the full cell;
  - Laplace IS on a posterior far from Gaussian;
  - a warm-up that avoids the resonance windows, for example by starting the step size
    below 0.76, jittering it, or adapting a dense metric in windows.

## Per scheme

Serial gradients count leapfrog steps and the initial step-size search. They also
include the warm-up the chains share, at the slowest chain. They exclude the setup in
the next table. "Total" counts every gradient on every core.

| scheme | warm-up (serial) | steps per kept draw | to bulk ESS ≥ 100: chains × draws | serial gradients | wall-clock at 35.4 s | total gradients | R̂ ≤ 1.02 reached? | SD ratio to KIM-92 | mean shift (ref SD) | jobs |
|---|---|---|---|---|---|---|---|---|---|---|
| 0: KIM-92's diagonal warm metric, Stan windows | 3,780 (max of 4), plus a search of 61–107 not counted | 14.24 | 4 × 25 | 4,155 | 40.9 h | 14,688 | at 4 × 220: 7,040 serial | (the reference) | — | 20660933–36, baseline 22025388 |
| A: dense (−H)⁻¹ at the MAP, step size adapted alone | 107 search + 3,455 | 6.99 | 8 × 10 | 3,632 | 35.7 h | 4,118 | no (max 1.034 at 16 × 100) | 0.946–1.023 | −0.05 to 0.08 | 22026445, 22026446 |
| B: KIM-92 chain 1's adapted state, short chains | 3,780 (KIM-92's slowest), search not counted | 13.48 | 8 × 10 | 3,914 | 38.5 h | 3,769 | no (max 1.022 at 16 × 100) | 0.951–1.078 | −0.06 to 0.06 | 20660933, 22026447 |
| C: Laplace IS with PSIS | none | — (4,000 densities, no gradients) | 4,000 draws (PSIS ESS 3,929) | 0, and 1 density per core (11.4 s max) | 0.21 h on 16 tasks | 4,000 densities, 2.38 CPU-h | — | 0.952–1.033 | −0.07 to 0.08 | 22026444, 22026448 |

Notes on the table:

- **Arm C's row is the run as made.** It has no warm-up or chain length to truncate: its
  serial cost is one density a core whatever S is. Its PSIS ESS of 3,929 is far above
  100, but k̂ needs a few thousand draws to be read. Fewer draws would cut CPU-h, not
  wall-clock.
- **Arm B's total (3,769) is below its serial count (3,914).** The total counts the
  shared warm-up once, as chain 1's 2,761 steps. The serial count takes KIM-92's slowest
  warm-up, 3,780.

With 4 chains, arm A needs 20 draws (3,702 serial) and arm B 25 (4,147). Discarding each
chain's first 10 draws adds 70 serial steps to arm A at K = 8 (3,702) and 174 to arm B
(4,088) (job 22192363).

**ESS per gradient** (from `summary.tsv`, job 22192363). The ESS is the min bulk ESS
over the 21 parameters. Two rates are given, each over the gradients after the warm-up:

- **per serial gradient:** gradients on the longest chain;
- **per gradient on all cores:** every chain's gradients.

The last column adds the warm-up to the serial count.

| arm | chains × draws | min bulk ESS | post-warm-up serial gradients | ESS per serial gradient | ESS per gradient, all cores | ESS per serial gradient with the warm-up |
|---|---|---|---|---|---|---|
| 0 | 4 × 100 | 549 | 1,500 | 0.37 | 0.096 | 0.10 |
| 0 | 4 × 400 (as it ran) | 2,302 | 5,928 | 0.39 | 0.101 | 0.24 |
| A | 4 × 100 | 730 | 700 | 1.04 | 0.26 | 0.17 |
| A | 16 × 100 | 4,069 | 700 | 5.8 | 0.36 | 0.95 |
| B | 4 × 100 | 438 | 1,380 | 0.32 | 0.081 | 0.085 |
| B | 16 × 100 | 2,016 | 1,404 | 1.44 | 0.093 | 0.39 |

- **The dense metric gives 2.7–3.6× the diagonal metric's ESS per gradient** on all
  cores: 0.26–0.36 against 0.096–0.101.
- **Arm B matches arm 0,** as it should, since it reuses arm 0's metric and step size.
- **With the warm-up counted, a scheme's rate depends mostly on the warm-up's length
  and on K.**

The warm-ups counted are 3,780 serial for arm 0 and arm B, and 3,562 for arm A. On all
cores they are 13,284 (arm 0, four warm-ups), 3,562 (arm A) and 2,761 (arm B).

**Setup.** Arms A and C need the MAP and −H at it; arm B uses them only for its starts.
Arm 0 used −H at θ_ref.

| step | cost | job | serial gradients |
|---|---|---|---|
| the fitted MAP (A, B's starts, C) | 5,187 s | KIM-178 21727400 | ≈ 146 (argued: seconds ÷ 35.4 s; the optimiser's count was not recorded) |
| −H at the fitted MAP (A, B's starts, C) | 42 gradients, 1,872 s | KIM-178 21727400 | 42, or 1–2 with the columns in parallel |
| diagonal −H at θ_ref (arm 0) | 42 gradients | KIM-92 metric 20651329 | 42, or 1–2 with the columns in parallel |

The setup is about 5% of a chain scheme's serial gradients. It is most of arm C's.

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
- **The step-size search is counted.**
  - AdvancedHMC's initial search doubles from 0.1 until the acceptance ratio drops below
    ½. It then bisects an interval whose two ends are both below ½, so it runs to its
    cap of 100 iterations.
  - Arm A's search took 107 gradients and 4,326 s (job 22026445).
  - KIM-92's searches were not logged. From their start step sizes of 1.6 and 3.2,
    each cost 61–108 gradients (baseline 22025388). They are left out of arm 0's and
    arm B's counts, and stated beside them.
- **Gradients until the step size settles: 3,392, including the search.**
  - The replayed running average stays within 10% of its final value from iteration 49
    on (job 22192363).
  - This is read post hoc. No chain ran on a step size stopped there.
- **Where the warm-up's steps went** (job 22192363):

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

**The resonance** (job 22192531, `resonance.md`). In a Gaussian whitened by its own
covariance, every direction is the same unit-frequency oscillator. One leapfrog step of
size ε turns it through θ = 2 asin(ε/2), so n steps make one full turn at
ε = 2 sin(π/n). When a tree's length nears a whole number of turns, the trajectory
comes back near its start and the no-U-turn check does not fire until a deep tree. The
windows found (mean steps per iteration, 2,000 iterations each) are:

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
so these edges are approximate there. Arm A's deep warm-up trees came at:

- 0.769–0.815, inside the n = 8 window;
- 1.425, inside the n = 4 window, where the Gaussian takes 734 steps on average and
  arm A's tree took 1,023;
- 1.6, where the Gaussian takes 21 steps on average and reaches depth 6, as arm A's
  iteration 1 did.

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
- **What is counted as warm-up.** Reusing a warm-up saves its cost only where a warm-up
  already exists. On the full cell none does, so the warm-up is counted as KIM-92's
  slowest, 3,780 steps.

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

## Bearing on the full cell (KIM-194)

These points are argued, not measured.

- **The order to try on the full cell:**
  1. the MAP;
  2. −H, whose columns run in parallel;
  3. a few thousand densities, run in parallel;
  4. the k̂ read from those densities.
- **If k̂ passes,** this order costs about one MAP of serial time. If it fails, the same
  −H gives the dense metric for chains.
- **A dense metric needs its warm-up kept out of the resonance windows.** In arm A the
  warm-up, not the draws, set the cost.
- **The full-cell adjoint gradient is not bit-reproducible run to run (KIM-227).** That
  bears on HMC's reversibility. Importance sampling needs no gradient after the MAP and
  −H. The reduced model's ForwardDiff gradient, used here, is deterministic.

## Changes from the plan

- **The step-size search's gradients were not counted at first.** They are counted
  since `9e1cf9e`, before the real run. The real run was submitted at that commit.
- **Two merge additions were made after the first merge (22026449) was read.** They are
  the R̂ split into bulk and tail with the iid noise floor, and the warm-up's depth
  breakdown. They explain its numbers and change none of them.
- **The resonance check (job 22192408) is post hoc.** The deep trees in arm A's warm-up
  prompted it.
- **The plan's PSIS check was k̂ within 0.05 of 1 − 1/σ² for Gaussian pairs.** The code
  gates on Pareto weights with known k instead, plus E[x²] at σ² = 1.25. The Gaussian
  k̂ only approaches 1 − 1/σ² asymptotically, and at σ² = 4 it reads 0.586.
- **The plan named `warmup_dense` and `chain <A|B> <k>` as stages.** They are `warmup`
  and `chain A|B k` in `sampler.jl`.

## Reproducing

```bash
# from a detached worktree at a pushed commit
bash dev/scripts/fullcell_chain_cost/sampler/sampler.sh <outdir> check    # precompile, check, baseline, PSIS check
bash dev/scripts/fullcell_chain_cost/sampler/sampler.sh <outdir> all      # starts, warm-up, arms A, B, C, merge
julia --project dev/scripts/fullcell_chain_cost/sampler/resonance.jl <outdir>
```

`SMOKE=1` runs every stage at toy size: 2 chains of 3 draws, 3 warm-up iterations and 8
importance draws. The smokes are `infercell-kim229-smoke-bcda86d` and
`infercell-kim229-smoke-9e1cf9e`.

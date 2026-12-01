# KIM-241 item 2: the walk's design, and the rule that picks its length

2026-12-01. Computed by `walk_design.jl` (exact first-passage algebra; its header
states the model and the estimands). The rule and the table were fixed at 5937a48,
before any M13 forward ensemble ran. The section on the k_b prior at the end was
added afterwards (3b89eed, job 22126391), and changes neither.

## The solver reproduces the PR #204 review

The review's full-cell chain (30 sites, k_b = 0.00495542 per DnaA per s, k_u =
0.55/s, no production): E[T] = 235.4 s at D = 148, 693.4 s at D = 129 (CV 0.792),
el = −10.970 at D = 129 by this script's ±0.05 central difference. The review gave
235 s, 693 s, CV 0.79 and −11.

## What sets the cost

At the operating point the issue asks for (el = −11, most cells initiating inside
600 s; here P600 = 0.9 at D₀ = 148 and k_D = D₀/6300 s), a short chain can reach
el = −11 only far from criticality, where the walk binds and unbinds thousands of
times per passage and its rates are fast. The expected walk events per passage
fall as the chain lengthens. Rates are capped at k_u ≤ 50/s in the fit.

| n | ρ = k_b·D₀/k_u | k_b (/DnaA/s) | k_u (/s) | E[T] (s) | CV | P600 | el | walk events per passage | job |
|---|---|---|---|---|---|---|---|---|---|
| 20, 22 | no crossing of el = −11 on the coarse grid with k_u ≤ 50/s (n = 20: −9.84 at 25/s, 11,538 events; n = 22: −9.85 at 11/s, 5,495 events, the last feasible grid points). Not run on the fine grid; n = 21 and 23 not run | | | | | | | | 22122893, 22122894 |
| 24 | 0.8006 | 0.175202 | 32.3877 | 316.0 | 0.650 | 0.9000 | −11.000 | 16,495 | 22123314 |
| 25 | 0.8343 | 0.121371 | 21.5310 | 316.6 | 0.647 | 0.9000 | −11.000 | 11,391 | 22123315 |
| **26** | **0.8629** | **0.0923243** | **15.8354** | **317.4** | **0.644** | **0.9000** | **−11.000** | **8,642** | 22123316 |
| 27 | 0.8877 | 0.0748950 | 12.4868 | 318.3 | 0.641 | 0.9000 | −11.000 | 6,993 | 22123317 |
| 28 | 0.9096 | 0.0635648 | 10.3420 | 319.3 | 0.636 | 0.9000 | −11.000 | 5,922 | 22123318 |
| 29 | 0.9294 | 0.0557338 | 8.87514 | 320.4 | 0.632 | 0.9000 | −11.000 | 5,182 | 22123319 |
| 30 | 0.9473 | 0.0501666 | 7.83763 | 321.6 | 0.627 | 0.9000 | −11.000 | 4,656 | 22123320 |
| 34 | 1.0070 | 0.0384843 | 5.65593 | 326.6 | 0.607 | 0.9000 | −11.001 | 3,546 | 22122899 |

The rows n = 24 to 30 come from the fine grid, and n = 34 from the coarse one:

```bash
julia --project dev/scripts/m13_model/walk_design.jl 34                            # coarse: ρ 0.5–2.5, 17 points
WALK_GRID=0.78:0.98:11 julia --project dev/scripts/m13_model/walk_design.jl 26    # fine: one n per job, 24 … 30
```

The bisection starts from the grid bracket that crosses −11, so another grid gives
a fit equal to the bisection tolerance, not to the last printed digit: the coarse
grid's n = 26 fit is k_b = 0.0923747, k_u = 15.8446 (job 22122896). The coarse grid
also misses n = 24 and n = 28, where it never brackets the crossing inside
k_u ≤ 50/s. The job logs are under `/fred/oz022/tkimpson/infercell-kim241-logs/`
(`walk_n*`, `walkfine_n*`). These jobs ran the script as it was committed at
5937a48, before the commit: the fine jobs ended by 23:01:56, the commit is
23:02:56. The coarse jobs ran an earlier draft that printed "no fit in ρ ∈ [0.5,
2.5]" where the committed script prints "no crossing of el = −11 on the grid".

## The rule (fixed here, before the ensemble)

The issue asks for "the shortest chain of binding steps whose elasticity … matches".
Taken literally that is at most n = 24, at 16,495 walk events per passage and rates
of 32/s. Events per passage rise as the chain shortens (16,495 at 24, 11,391 at 25,
8,642 at 26), so a shorter chain, if one fits at all within 50/s, costs more still.
So the rule is:

> **n is the smallest chain length whose exact fit (el = −11, P600 = 0.9, D₀ = 148,
> k_D = D₀/6300 s, rates ≤ 50/s) needs at most X = 10,000 walk events per
> passage.**

**X = 10,000** because charging, which Tom fixed as a jump reaction, already fires
about 5.4 × 10⁴ events in a 600 s M13 cell (an exploratory 2-cell run before the
rule, not kept: 55,620 and 53,127). At X the walk adds at most about a fifth to that,
so the walk's design choice is not what sets the exact sampler's event count
(KIM-242, KIM-244). The ensemble later measured 6.7 × 10⁴ per cell (run 3,
`ensemble_result.md`), so the walk's 8,642 is 13% of charging's.

**Result: n = 26**, k_b = 0.0923243 per DnaA per s, k_u = 15.8354/s, D₀ = 148,
k_D = 148/6300 per s. These are `M13_WALK`. The forward ensemble then checks the
frozen thresholds against them: el within ±2 of −11 with its SE, and an in-window
initiation fraction ≥ 0.8.

## The fork

Fixed, not fitted: k_f1 = 1/60 per s (ptsG, fork CC's 68 steps in 60 s on average)
and k_f2 = 68/(104·60) per s (GAPD, 104 more steps at the same speed).

## What the k_b prior does to the window (a finding for KIM-244)

`walk_design.jl sweep 26 0.0923243 15.8354` (job 22126391; its last line, the prior
masses, failed on an empty sum, fixed since; the masses below are the same
trapezoid over its printed rows). P600 at k_b·2^z, the walk alone at D₀ = 148:

| z | k_b | E[T] (s) | P600 |
|---|---|---|---|
| −1.00 | 0.046162 | 1.0e7 | 0.0000 |
| −0.75 | 0.054896 | 1.7e5 | 0.0000 |
| −0.50 | 0.065283 | 2,414 | 0.0021 |
| −0.25 | 0.077635 | 1,190 | 0.0894 |
| 0.00 | 0.092324 | 317.4 | 0.9000 |
| +0.25 | 0.10979 | 42.3 | 1.0000 |
| +0.50 | 0.13057 | 9.9 | 1.0000 |
| +1.00 | 0.18465 | 2.7 | 1.0000 |

Under the frozen prior (LogNormal, gSD 2 about the fit) a truth's k_b has prior
mass 0.550 at P600 ≥ 0.8 and 0.450 at P600 ≤ 0.2, on this grid of z in steps of
0.25. The whole transition lies within a factor 2^0.25 = 1.19 in k_b, between
z = −0.25 and 0. So about half of the replicate truths a gSD 2 prior draws will
have almost no initiation inside 600 s, and most of the rest initiate within
seconds to a minute. That is the steepness the check asks for, read through the
prior; the prior is Tom's (Decision log 2026-12-01) and is not changed here.
(Rows beyond |z| = 1 are in the job log; their E[T] past ~1e8 s is beyond the
solve's conditioning and is not quoted.)

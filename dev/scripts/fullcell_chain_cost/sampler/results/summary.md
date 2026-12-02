# KIM-229: serial gradients per posterior, by scheme

Commit `91f0236`, merge job 22208041. Seconds per gradient for the wall-clock column: 35.43 s (check job 22025387, ForwardDiff median of 3). KIM-92's own chains ran at 42.8–48.4 s per leapfrog step. Thresholds: bulk ESS ≥ 100 on all 21 parameters, R̂ ≤ 1.02 (gate 5's draft, reported).

## Setup, before any chain or draw

| step | cost | job | serial gradients |
|---|---|---|---|
| θ_ref MAP and the 800-cell ensemble for δ, S (every scheme) | 9,721 s + 16,332 s | KIM-92 prep 20545098 | common to all; not counted |
| arm 0: diagonal −H at θ_ref | 42 gradients, 0.70 CPU-h | KIM-92 metric 20651329 | 42 (1–2 if the columns run in parallel) |
| arms A, B, C: the fitted MAP | 5187 s | KIM-178 21727400 | ≈ 146 (argued: seconds ÷ 35.4 s; the optimiser's gradient count was not recorded) |
| arms A, B, C: −H at the fitted MAP | 42 gradients, 1,872 s | KIM-178 21727400 | 42 (1–2 if the columns run in parallel) |

## Arm 0: KIM-92's diagonal warm metric (as it ran)

Warm-up: 2761, 3333, 3410, 3780 leapfrog steps per chain over Stan's 200-iteration schedule (max 3780). Kept: 14.24 steps per draw. Not counted in these steps: the initial step-size search, 61–107, 61–107, 62–108, 61–107 gradients per chain (deduced from its start step sizes 1.6, 1.6, 3.2, 1.6; baseline.md).
- ESS ≥ 100: n = 25 per chain, 4155 serial steps (40.9 h at 35.4 s), 14688 total; min ESS 133.7, max R̂ 1.134.
- and R̂ ≤ 1.02: n = 220 per chain, 7040 serial steps (69.3 h at 35.4 s), 25708 total; min ESS 1232.9, max R̂ 1.016.

## Arm A: dense Laplace metric, step size adapted alone, K short chains

Warm-up (job 22026445): a step-size search of 107 gradients (4326 s, counted; in no table, as for arms 0 and B), then 75 iterations, 3455 leapfrog steps, 1 numerical errors, max depth 10; the tables count the leapfrog steps. step size 1.6 → 0.6204. Replayed x̄ (its end matches the adapted step size to 0) stays within 10% of its final value from iteration 49, after 3285 leapfrog steps (the search not included): what a warm-up stopped there would have cost (post hoc; no chain ran on that step size).

By tree depth: 6 of the 75 iterations reached depth 5 or more and took 2942 of the 3455 steps (iteration 1: depth 6, 63 steps at step size 1.600; iteration 4: depth 10, 1023 steps at step size 0.815; iteration 14: depth 7, 127 steps at step size 0.796; iteration 15: depth 9, 511 steps at step size 0.777; iteration 16: depth 10, 1023 steps at step size 1.425; iteration 30: depth 7, 195 steps at step size 0.769); the other 69 took 513, 7.4 per iteration.

Chains: 16 × 100 draws; 6.99 steps per draw (mean), max depth 3, 0 numerical errors, mean acceptance 0.873. Hours per chain: 7.9–10.2.

| chains | first n with ESS ≥ 100 | there | serial steps | wall-clock at 35.4 s | total steps | first n with R̂ ≤ 1.02 too | serial steps |
|---|---|---|---|---|---|---|---|
| 4 | 20 | min ESS 152.2 = the cap 152.2, max R̂ 1.305 | 3595.0 | 35.4 h | 4015.0 | — | — |
| 8 | 10 | min ESS 152.2 = the cap 152.2, max R̂ 1.242 | 3525.0 | 34.7 h | 4011.0 | — | — |
| 16 | 10 | min ESS 352.7 = the cap 352.7, max R̂ 1.247 | 3525.0 | 34.7 h | 4571.0 | — | — |

With the first 10 draws of each chain discarded (their steps counted as warm-up):

| chains | first n kept with ESS ≥ 100 | there | serial steps | first n with R̂ ≤ 1.02 too | serial steps |
|---|---|---|---|---|---|
| 4 | 20 | min ESS 118.7, max R̂ 1.272 | 3665.0 | — | — |
| 8 | 10 | min ESS 152.2 = the cap 152.2, max R̂ 1.341 | 3595.0 | — | — |
| 16 | 10 | min ESS 352.7 = the cap 352.7, max R̂ 1.293 | 3595.0 | — | — |

All 16 × 100 draws: min bulk ESS 4068.7, max R̂ 1.0342. SD ratio to KIM-92 0.946–1.023; mean shift -0.05 to 0.08 reference SD; 18 of 21 log ratios within 2 MC SE.

R̂ split: max bulk R̂ 0.9960, max tail (folded) R̂ 1.0342 (log_S_JCVISYN3A_0344); min tail ESS 1072; ESS of the squared centred draws 511–782 of 1600.

## Arm B: KIM-92's adapted state (chain 1), K short chains

Warm-up: KIM-92 chain 1's 200 iterations (job 20660933), 2761 leapfrog steps, the warm-up the K chains reused and the one the tables count; its step-size search (61–107 gradients, deduced) is in no table, as for arm 0. KIM-92's four warm-ups, on four seeds and starts, took 2761, 3333, 3410, 3780 steps. Step size 0.3742.

Chains: 16 × 100 draws; 13.48 steps per draw (mean), max depth 5, 0 numerical errors, mean acceptance 0.906. Hours per chain: 14.0–17.2.

| chains | first n with ESS ≥ 100 | there | serial steps | wall-clock at 35.4 s | total steps | first n with R̂ ≤ 1.02 too | serial steps |
|---|---|---|---|---|---|---|---|
| 4 | 25 | min ESS 102.2, max R̂ 1.139 | 3128.0 | 30.8 h | 4109.0 | — | — |
| 8 | 10 | min ESS 143.1, max R̂ 1.261 | 2895.0 | 28.5 h | 3769.0 | — | — |
| 16 | 10 | min ESS 312.1, max R̂ 1.197 | 2903.0 | 28.6 h | 4849.0 | — | — |

With the first 10 draws of each chain discarded (their steps counted as warm-up):

| chains | first n kept with ESS ≥ 100 | there | serial steps | first n with R̂ ≤ 1.02 too | serial steps |
|---|---|---|---|---|---|
| 4 | 30 | min ESS 109.2, max R̂ 1.139 | 3313.0 | — | — |
| 8 | 10 | min ESS 129.8, max R̂ 1.372 | 3053.0 | — | — |
| 16 | 10 | min ESS 269.7, max R̂ 1.215 | 3053.0 | — | — |

All 16 × 100 draws: min bulk ESS 2015.9, max R̂ 1.0224. SD ratio to KIM-92 0.951–1.078; mean shift -0.06 to 0.06 reference SD; 15 of 21 log ratios within 2 MC SE.

R̂ split: max bulk R̂ 1.0020, max tail (folded) R̂ 1.0224 (log_S_JCVISYN3A_0344); min tail ESS 1035; ESS of the squared centred draws 560–1106 of 1600.

Noise floor of max R̂ over 21 iid N(0, 1) coordinates (200 replicates, seed 229): 16 chains × 100 draws, median 1.0063, 95th percentile 1.0095; 4 chains × 220 draws, median 1.0066, 95th percentile 1.0104.

## Arm C: Laplace importance sampling (PSIS)

4000 draws from N(MAP, (−H)⁻¹), 16 tasks (jobs 22026628, 22026664, 22026665, 22026666, 22026667, 22026668, 22026697, 22026698, 22026699, 22026745, 22026746, 22026788, 22026789, 22026790, 22026791, 22026448). k̂ = 0.230 (threshold 0.70): usable. PSIS ESS 3929; raw ESS 3929. 0 draw(s) failed to evaluate.

Density time: 1.99 s median, 11.39 s max per draw; 2.38 h serial; 0.21 h on 16 tasks (slowest task); ≈ 11.39 s with one core per draw.

PSIS: SD ratio to KIM-92 0.952–1.033; mean shift -0.07 to 0.08 reference SD; 19 of 21 log ratios within 2 MC SE (PSIS ESS on every coordinate).
Unweighted Laplace: SD ratio 0.960–1.025; MAP − reference mean -0.09 to 0.06 reference SD.

## Per parameter

| parameter | ref SD | A ratio | A shift | B ratio | B shift | C ratio | C shift | Laplace ratio |
|---|---|---|---|---|---|---|---|---|
| log_S_JCVISYN3A_0445 | 0.0349 | 0.990 | -0.01 | 1.010 | -0.01 | 1.016 | -0.02 | 1.000 |
| log_S_JCVISYN3A_0220 | 0.0540 | 1.001 | +0.02 | 0.959 | +0.01 | 0.986 | +0.02 | 0.982 |
| log_S_JCVISYN3A_0131 | 0.0209 | 0.997 | -0.02 | 0.990 | -0.01 | 0.997 | -0.03 | 0.995 |
| log_S_JCVISYN3A_0727 | 0.0232 | 1.021 | +0.04 | 0.996 | +0.03 | 0.975 | +0.02 | 1.000 |
| log_S_JCVISYN3A_0607 | 0.0082 | 1.009 | -0.00 | 1.042 | -0.06 | 1.005 | -0.00 | 1.002 |
| log_S_JCVISYN3A_0606 | 0.0322 | 0.970 | -0.01 | 0.985 | -0.03 | 0.994 | -0.04 | 0.994 |
| log_S_JCVISYN3A_0729 | 0.0293 | 1.022 | +0.00 | 1.025 | -0.02 | 1.011 | +0.00 | 1.022 |
| log_S_JCVISYN3A_0213 | 0.0300 | 1.018 | -0.01 | 1.011 | +0.01 | 1.018 | -0.03 | 1.023 |
| log_S_JCVISYN3A_0221 | 0.0348 | 1.014 | +0.00 | 0.993 | +0.02 | 0.995 | -0.00 | 0.990 |
| log_S_JCVISYN3A_0475 | 0.0214 | 1.007 | -0.04 | 1.019 | -0.03 | 1.033 | -0.03 | 1.023 |
| log_S_JCVISYN3A_0233 | 0.0288 | 0.946 | -0.00 | 0.959 | -0.02 | 0.992 | -0.02 | 0.990 |
| log_S_JCVISYN3A_0234 | 0.0201 | 0.959 | -0.01 | 0.951 | -0.03 | 0.963 | +0.00 | 0.971 |
| log_S_JCVISYN3A_0694 | 0.0246 | 1.004 | -0.05 | 1.038 | -0.02 | 0.995 | -0.07 | 1.011 |
| log_S_JCVISYN3A_0779 | 0.0309 | 0.980 | -0.01 | 1.011 | -0.02 | 0.980 | -0.00 | 1.009 |
| log_S_JCVISYN3A_0651 | 0.0545 | 0.955 | +0.03 | 0.985 | +0.02 | 1.007 | +0.03 | 0.993 |
| log_S_JCVISYN3A_0344 | 0.0519 | 0.978 | +0.04 | 0.988 | -0.03 | 0.952 | -0.00 | 0.960 |
| log_S_JCVISYN3A_0203 | 0.0346 | 0.994 | +0.04 | 0.965 | -0.03 | 1.020 | -0.02 | 1.013 |
| log_krnadeg | 0.0067 | 1.023 | -0.01 | 1.069 | -0.03 | 1.015 | -0.02 | 1.005 |
| log_kcatF_R_ENO | 0.0446 | 1.010 | +0.08 | 1.032 | +0.06 | 1.018 | +0.08 | 1.025 |
| log_kcatF_R_FBA | 0.0891 | 0.976 | +0.01 | 0.984 | +0.01 | 0.983 | +0.01 | 0.990 |
| log_sigma_b | 0.0234 | 1.018 | -0.01 | 1.078 | -0.00 | 1.019 | +0.00 | 1.017 |

MC SE of a log SD ratio is taken as √(1/(2 ESS) + 1/(2 ESS_ref)), with bulk ESS standing in for the SD's own ESS. At ESS ≈ 100 a ratio's own noise is about 7%, so the 21 ratios would spread over roughly 0.85–1.15 with no bias.

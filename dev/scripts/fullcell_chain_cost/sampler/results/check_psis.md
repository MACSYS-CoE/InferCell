# PSIS analytic check (job 22025389, commit 9e1cf9e)

| case | true k | k̂ (mean of 20) | SD of k̂ | 3 SE bound | M | gated |
|---|---|---|---|---|---|---|
| Pareto | 0.20 | 0.1954 | 0.0460 | 0.0261 | 949 | pass |
| Pareto | 0.50 | 0.4901 | 0.0466 | 0.0327 | 949 | pass |
| Pareto | 0.80 | 0.7946 | 0.0496 | 0.0392 | 949 | pass |
| N(0, 0.1²) log weights | ≈ 0 | -0.0550 | — | < 0.2 | 949 | pass |

| q = N(0, 1), p = N(0, σ²) | c = 1 − 1/σ² | k̂ | E_p[x²] (truth σ²) | PSIS ESS | gated |
|---|---|---|---|---|---|
| σ² = 1.25 | 0.20 | 0.2926 | 1.2564 | 96689 | pass (E[x²]) |
| σ² = 2.00 | 0.50 | 0.5453 | 2.0164 | 48023 | reported |
| σ² = 4.00 | 0.75 | 0.5858 | 3.1119 | 10268 | reported |

All gated checks pass.

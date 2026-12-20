# KIM-234 `time`

- commit `3a8377b9d880c4e831df903e2c8bc837b71170cf`; job 24583636 on dave3
- Julia 1.11.9, OrdinaryDiffEq 7.8.1, LinearSolve 5.18.2, ForwardDiff 1.4.6
- threads 17, GC threads 9

The composite gradient on the B = 20 block at the published θ, abstol 1.0e-6, reltol 1.0e-8, coloured, over 3150.0 s (52 saves); the factor on 200 cells and 455 genes, 16 workers. Gate (Decision log 2026-12-20, fixed before any number): the median within ±20% of 25.4 s, i.e. [20.32, 30.48] s.

| repeat | wall (s) | forward | factor | backward | steps fwd/bwd |
|---|---|---|---|---|---|
| 1 | 26.03 | 6.31 | 2.35 | 17.37 | (7957, 38960) |
| 2 | 25.02 | 6.16 | 2.38 | 16.49 | (7957, 38960) |
| 3 | 24.95 | 6.31 | 2.38 | 16.26 | (7957, 38960) |

PR #246's split, for comparison (not gated): forward 6.2, factor 1.3, backward 17.9 s. The adjoint's fixed setup (`syn3a_adjoint_setup`, once per block) took 0.00 s and is outside the timed composite.

Repeats bitwise equal: true. Other jobs on the node: `24583636 tkimpson 64 kim234_time`

**median 25.02 s: PASS**

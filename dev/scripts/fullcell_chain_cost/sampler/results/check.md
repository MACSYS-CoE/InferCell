# KIM-229 check: the target, and the cost of a density and a gradient

Commit `9e1cf9e`, job 22025387, on gina10 (AMD EPYC 7543 32-Core Processor).

| point | log density here | KIM-178 (job 21727400) | relative difference |
|---|---|---|---|
| fitted MAP | -123852.972762 | -123852.972762 | 0 |
| θ_ref | -123856.681457 | -123856.681457 | 0 |

Tolerance 1e-08: **pass**.

Log density: median 1.63 s (1.62, 1.63, 1.66). Gradient (ForwardDiff, 21 coordinates): median 35.43 s (35.74, 35.37, 35.43).

The Laplace covariance floors 0 eigenvalue(s) of −H (floor 1; smallest eigenvalue 128.4).

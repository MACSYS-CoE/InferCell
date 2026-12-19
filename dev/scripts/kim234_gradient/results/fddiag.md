# KIM-234 `fddiag`

- commit `3a8377b9d880c4e831df903e2c8bc837b71170cf`; job 24583633 on dave14
- Julia 1.11.9, OrdinaryDiffEq 7.8.1, LinearSolve 5.18.2, ForwardDiff 1.4.6
- threads 11, GC threads 6

Post hoc (see the header), reported, not gated: FBA.kcatF (b = 6) at the published θ, (e2)'s data and tolerances. VJP -4.5375491377e+07; max|g| 4.5375e+07.

| h | central difference | \|Δ\|/max\|g\| |
|---|---|---|
| 1e-05 | -4.5375488725e+07 | 5.84e-08 |
| 3e-05 | -4.5375466919e+07 | 5.39e-07 |
| 1e-04 | -4.5375219703e+07 | 5.99e-06 |
| 3e-04 | -4.5373038268e+07 | 5.41e-05 |
| 1e-03 | -4.5347148159e+07 | 6.25e-04 |

| pair | h² extrapolation | \|Δ\|/max\|g\| |
|---|---|---|
| 1e-05, 3e-05 | -4.5375491451e+07 | 1.63e-09 |
| 3e-05, 1e-04 | -4.5375491369e+07 | 1.91e-10 |
| 1e-04, 3e-04 | -4.5375492383e+07 | 2.22e-08 |
| 3e-04, 1e-03 | -4.5375598829e+07 | 2.37e-06 |

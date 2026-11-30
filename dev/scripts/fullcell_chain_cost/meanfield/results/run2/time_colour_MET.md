# KIM-227 `time_colour_MET`

- job 21914278 on dave26, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 6671e14684c4b5d399f2256d1ea58b9ede5a9153; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever: the coloured flux Jacobian (8 colours), this loop; KIM-195's gradient beside it in the same job, interleaved. abstol 1.0e-10, reltol 1.0e-8; chunk 10.

| block | B | KIM-195, median (s) | repeats (s) | lever, median (s) | repeats (s) | speed-up | steps per pass, KIM-195 / lever | lever's gradient vs KIM-195's, max\|Δ\|/max\|g\| |
|---|---|---|---|---|---|---|---|---|
| MET | 10 | 181.745 | 182.115, 181.745, 181.078 | 97.666 | 97.738, 97.631, 97.666 | 1.86× | [16729] / [16729] | 0.00e+00 |
| MET | 20 | 366.632 | 366.632, 367.424, 364.938 | 197.848 | 197.848, 198.011, 197.355 | 1.85× | [17129, 16798] / [17129, 16798] | 0.00e+00 |
| MET | 40 | 759.480 | 718.579, 759.480, 786.361 | 387.107 | 387.107, 384.322, 411.461 | 1.96× | [16824, 16456, 16120, 15105] / [16824, 16456, 16120, 15105] | 0.00e+00 |

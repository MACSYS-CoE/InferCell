# KIM-227 `time_adjoint_GE`

- job 21916482 on dave16, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 6671e14684c4b5d399f2256d1ea58b9ede5a9153; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever: the segment adjoint (adjoint.jl) with the coloured flux Jacobian (8 colours); steps per pass are forward / backward, this loop; KIM-195's gradient beside it in the same job, interleaved. abstol 1.0e-10, reltol 1.0e-8; chunk 10.

| block | B | KIM-195, median (s) | repeats (s) | lever, median (s) | repeats (s) | speed-up | steps per pass, KIM-195 / lever | lever's gradient vs KIM-195's, max\|Δ\|/max\|g\| |
|---|---|---|---|---|---|---|---|---|
| GE | 10 | 265.441 | 284.632, 265.216, 265.441 | 32.093 | 34.268, 32.093, 31.894 | 8.27× | [14316] / [16511, 40576] | 2.92e-07 |
| GE | 20 | 564.173 | 564.173, 565.933, 548.298 | 33.598 | 33.222, 33.598, 34.528 | 16.79× | [14296, 14187] / [16487, 42651] | 5.18e-07 |
| GE | 40 | 1004.906 | 1011.615, 1004.906, 990.097 | 35.045 | 35.872, 35.045, 33.868 | 28.68× | [14288, 14171, 14294, 13305] / [16463, 43708] | 1.84e-06 |

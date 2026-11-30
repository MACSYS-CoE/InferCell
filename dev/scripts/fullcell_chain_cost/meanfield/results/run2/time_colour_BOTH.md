# KIM-227 `time_colour_BOTH`

- job 21914279 on dave35, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 6671e14684c4b5d399f2256d1ea58b9ede5a9153; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever: the coloured flux Jacobian (8 colours), this loop; KIM-195's gradient beside it in the same job, interleaved. abstol 1.0e-10, reltol 1.0e-8; chunk 10.

| block | B | KIM-195, median (s) | repeats (s) | lever, median (s) | repeats (s) | speed-up | steps per pass, KIM-195 / lever | lever's gradient vs KIM-195's, max\|Δ\|/max\|g\| |
|---|---|---|---|---|---|---|---|---|
| BOTH | 10 | 212.713 | 212.713, 213.632, 212.369 | 114.183 | 114.183, 114.202, 114.085 | 1.86× | [18141] / [18141] | 0.00e+00 |
| BOTH | 20 | 367.996 | 367.996, 368.490, 366.371 | 196.757 | 196.757, 198.043, 196.613 | 1.87× | [13939, 17232] / [13939, 17232] | 0.00e+00 |
| BOTH | 40 | 704.100 | 704.100, 702.421, 800.534 | 385.908 | 377.077, 385.908, 431.630 | 1.82× | [13118, 13070, 17124, 16775] / [13118, 13070, 17124, 16775] | 0.00e+00 |

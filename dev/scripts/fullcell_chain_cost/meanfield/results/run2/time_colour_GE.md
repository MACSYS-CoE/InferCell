# KIM-227 `time_colour_GE`

- job 21914277 on dave19, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 6671e14684c4b5d399f2256d1ea58b9ede5a9153; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever: the coloured flux Jacobian (8 colours), this loop; KIM-195's gradient beside it in the same job, interleaved. abstol 1.0e-10, reltol 1.0e-8; chunk 10.

| block | B | KIM-195, median (s) | repeats (s) | lever, median (s) | repeats (s) | speed-up | steps per pass, KIM-195 / lever | lever's gradient vs KIM-195's, max\|Δ\|/max\|g\| |
|---|---|---|---|---|---|---|---|---|
| GE | 10 | 209.217 | 200.304, 209.217, 221.389 | 117.564 | 117.564, 113.442, 118.849 | 1.78× | [14316] / [14316] | 0.00e+00 |
| GE | 20 | 427.333 | 404.857, 427.333, 461.278 | 224.887 | 219.536, 224.887, 227.865 | 1.90× | [14296, 14187] / [14296, 14187] | 0.00e+00 |
| GE | 40 | 887.560 | 887.560, 850.130, 900.127 | 459.937 | 429.377, 510.961, 459.937 | 1.93× | [14288, 14171, 14294, 13305] / [14288, 14171, 14294, 13305] | 0.00e+00 |

# KIM-227 `time_vnorm_GE`

- job 21914149 on dave16, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever: the error norm on the values alone, this loop; KIM-195's gradient beside it in the same job, interleaved. abstol 1.0e-10, reltol 1.0e-8; chunk 10.

| block | B | KIM-195, median (s) | repeats (s) | lever, median (s) | repeats (s) | speed-up | steps per pass, KIM-195 / lever | lever's gradient vs KIM-195's, max\|Δ\|/max\|g\| |
|---|---|---|---|---|---|---|---|---|
| GE | 10 | 201.624 | 201.624, 204.165, 192.216 | 234.377 | 234.712, 234.377, 228.956 | 0.86× | [14316] / [16511] | 3.70e-07 |
| GE | 20 | 522.122 | 406.841, 522.122, 547.774 | 636.392 | 572.801, 642.418, 636.392 | 0.82× | [14296, 14187] / [16487, 16487] | 9.08e-07 |
| GE | 40 | 962.752 | 1005.954, 962.752, 749.402 | 909.088 | 1190.626, 890.548, 909.088 | 1.06× | [14288, 14171, 14294, 13305] / [16463, 16463, 16463, 16463] | 6.78e-07 |

# KIM-227 `time_vnorm_MET`

- job 21914150 on dave16, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever: the error norm on the values alone, this loop; KIM-195's gradient beside it in the same job, interleaved. abstol 1.0e-10, reltol 1.0e-8; chunk 10.

| block | B | KIM-195, median (s) | repeats (s) | lever, median (s) | repeats (s) | speed-up | steps per pass, KIM-195 / lever | lever's gradient vs KIM-195's, max\|Δ\|/max\|g\| |
|---|---|---|---|---|---|---|---|---|
| MET | 10 | 238.020 | 238.020, 241.340, 225.728 | 214.794 | 219.903, 214.794, 214.489 | 1.11× | [16729] / [15276] | 5.01e-06 |
| MET | 20 | 630.421 | 485.151, 630.421, 671.360 | 599.237 | 599.237, 613.519, 575.463 | 1.05× | [17129, 16798] / [15823, 15823] | 2.22e-08 |
| MET | 40 | 977.169 | 1162.343, 977.169, 883.158 | 835.919 | 1124.150, 835.919, 814.288 | 1.17× | [16824, 16456, 16120, 15105] / [15523, 15523, 15523, 15523] | 7.85e-08 |

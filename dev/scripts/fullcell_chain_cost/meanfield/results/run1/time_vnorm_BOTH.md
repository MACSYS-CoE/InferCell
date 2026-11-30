# KIM-227 `time_vnorm_BOTH`

- job 21914151 on dave16, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever: the error norm on the values alone, this loop; KIM-195's gradient beside it in the same job, interleaved. abstol 1.0e-10, reltol 1.0e-8; chunk 10.

| block | B | KIM-195, median (s) | repeats (s) | lever, median (s) | repeats (s) | speed-up | steps per pass, KIM-195 / lever | lever's gradient vs KIM-195's, max\|Δ\|/max\|g\| |
|---|---|---|---|---|---|---|---|---|
| BOTH | 10 | 232.552 | 244.651, 232.552, 224.425 | 219.805 | 219.805, 242.811, 216.785 | 1.06× | [18141] / [17236] | 1.98e-08 |
| BOTH | 20 | 451.303 | 420.047, 451.303, 455.614 | 454.202 | 423.074, 454.202, 459.557 | 0.99× | [13939, 17232] / [15767, 15767] | 5.98e-06 |
| BOTH | 40 | 774.361 | 831.335, 774.361, 743.864 | 820.138 | 827.099, 820.138, 750.054 | 0.94× | [13118, 13070, 17124, 16775] / [15824, 15824, 15824, 15824] | 2.55e-08 |

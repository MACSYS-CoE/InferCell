# KIM-227 `time_adjoint_BOTH`

- job 21916484 on dave22, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 6671e14684c4b5d399f2256d1ea58b9ede5a9153; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever: the segment adjoint (adjoint.jl) with the coloured flux Jacobian (8 colours); steps per pass are forward / backward, this loop; KIM-195's gradient beside it in the same job, interleaved. abstol 1.0e-10, reltol 1.0e-8; chunk 10.

| block | B | KIM-195, median (s) | repeats (s) | lever, median (s) | repeats (s) | speed-up | steps per pass, KIM-195 / lever | lever's gradient vs KIM-195's, max\|Δ\|/max\|g\| |
|---|---|---|---|---|---|---|---|---|
| BOTH | 10 | 285.962 | 273.638, 285.962, 292.686 | 35.681 | 35.143, 35.681, 37.081 | 8.01× | [18141] / [17237, 34958] | 4.29e-06 |
| BOTH | 20 | 518.596 | 516.091, 518.596, 520.475 | 35.058 | 35.072, 35.058, 34.264 | 14.79× | [13939, 17232] / [15767, 35058] | 3.87e-05 |
| BOTH | 40 | 751.576 | 879.605, 751.576, 716.578 | 27.809 | 27.646, 28.373, 27.809 | 27.03× | [13118, 13070, 17124, 16775] / [15824, 33179] | 8.89e-07 |

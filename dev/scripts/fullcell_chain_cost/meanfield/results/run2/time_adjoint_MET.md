# KIM-227 `time_adjoint_MET`

- job 21916483 on dave22, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 6671e14684c4b5d399f2256d1ea58b9ede5a9153; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever: the segment adjoint (adjoint.jl) with the coloured flux Jacobian (8 colours); steps per pass are forward / backward, this loop; KIM-195's gradient beside it in the same job, interleaved. abstol 1.0e-10, reltol 1.0e-8; chunk 10.

| block | B | KIM-195, median (s) | repeats (s) | lever, median (s) | repeats (s) | speed-up | steps per pass, KIM-195 / lever | lever's gradient vs KIM-195's, max\|Δ\|/max\|g\| |
|---|---|---|---|---|---|---|---|---|
| MET | 10 | 256.112 | 253.138, 264.540, 256.112 | 34.279 | 33.983, 34.279, 34.693 | 7.47× | [16729] / [15276, 34518] | 1.14e-05 |
| MET | 20 | 539.829 | 536.039, 544.898, 539.829 | 34.647 | 34.647, 34.808, 31.890 | 15.58× | [17129, 16798] / [15823, 33509] | 8.08e-07 |
| MET | 40 | 933.748 | 952.607, 933.748, 836.534 | 29.595 | 30.444, 29.595, 29.419 | 31.55× | [16824, 16456, 16120, 15105] / [15523, 34185] | 1.39e-07 |

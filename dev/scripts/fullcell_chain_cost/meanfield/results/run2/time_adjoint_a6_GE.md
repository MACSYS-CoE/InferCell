# KIM-227 `time_adjoint_a6_GE`

- job 21932850 on dave22, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell ad18e372b66f593afb11a7162207a229d84c2933; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever: the segment adjoint (adjoint.jl) with the coloured flux Jacobian (8 colours); steps per pass are forward / backward; abstol 1e-6, reltol 1.0e-8 (forward and backward reltol), KIM-195's gradient at abstol 1.0e-10, this loop; KIM-195's gradient beside it in the same job, interleaved. abstol 1.0e-10, reltol 1.0e-8; chunk 10.

| block | B | KIM-195, median (s) | repeats (s) | lever, median (s) | repeats (s) | speed-up | steps per pass, KIM-195 / lever | lever's gradient vs KIM-195's, max\|Δ\|/max\|g\| |
|---|---|---|---|---|---|---|---|---|
| GE | 10 | 236.321 | 239.938, 236.321, 231.365 | 25.273 | 26.811, 25.273, 24.672 | 9.35× | [14316] / [7962, 40603] | 6.43e-07 |
| GE | 20 | 462.551 | 457.175, 468.171, 462.551 | 25.659 | 25.589, 25.659, 26.196 | 18.03× | [14296, 14187] / [7961, 42769] | 7.45e-07 |
| GE | 40 | 968.360 | 890.511, 976.425, 968.360 | 27.805 | 28.055, 27.805, 26.403 | 34.83× | [14288, 14171, 14294, 13305] / [7953, 43992] | 9.97e-07 |

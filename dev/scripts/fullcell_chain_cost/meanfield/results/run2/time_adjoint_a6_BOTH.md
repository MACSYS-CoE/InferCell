# KIM-227 `time_adjoint_a6_BOTH`

- job 21932852 on dave22, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell ad18e372b66f593afb11a7162207a229d84c2933; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever: the segment adjoint (adjoint.jl) with the coloured flux Jacobian (8 colours); steps per pass are forward / backward; abstol 1e-6, reltol 1.0e-8 (forward and backward reltol), KIM-195's gradient at abstol 1.0e-10, this loop; KIM-195's gradient beside it in the same job, interleaved. abstol 1.0e-10, reltol 1.0e-8; chunk 10.

| block | B | KIM-195, median (s) | repeats (s) | lever, median (s) | repeats (s) | speed-up | steps per pass, KIM-195 / lever | lever's gradient vs KIM-195's, max\|Δ\|/max\|g\| |
|---|---|---|---|---|---|---|---|---|
| BOTH | 10 | 307.115 | 313.026, 307.115, 288.175 | 22.451 | 22.900, 22.451, 21.929 | 13.68× | [18141] / [8114, 34927] | 3.45e-06 |
| BOTH | 20 | 527.400 | 527.725, 527.400, 513.902 | 20.883 | 20.883, 20.615, 25.883 | 25.25× | [13939, 17232] / [7476, 34932] | 3.50e-05 |
| BOTH | 40 | 1026.227 | 1026.227, 1068.514, 859.320 | 21.974 | 22.818, 21.974, 20.531 | 46.70× | [13118, 13070, 17124, 16775] / [7610, 33254] | 3.73e-07 |

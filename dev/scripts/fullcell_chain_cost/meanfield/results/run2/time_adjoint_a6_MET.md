# KIM-227 `time_adjoint_a6_MET`

- job 21932851 on dave22, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell ad18e372b66f593afb11a7162207a229d84c2933; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever: the segment adjoint (adjoint.jl) with the coloured flux Jacobian (8 colours); steps per pass are forward / backward; abstol 1e-6, reltol 1.0e-8 (forward and backward reltol), KIM-195's gradient at abstol 1.0e-10, this loop; KIM-195's gradient beside it in the same job, interleaved. abstol 1.0e-10, reltol 1.0e-8; chunk 10.

| block | B | KIM-195, median (s) | repeats (s) | lever, median (s) | repeats (s) | speed-up | steps per pass, KIM-195 / lever | lever's gradient vs KIM-195's, max\|Δ\|/max\|g\| |
|---|---|---|---|---|---|---|---|---|
| MET | 10 | 288.067 | 293.753, 288.067, 270.122 | 21.811 | 21.811, 22.212, 21.799 | 13.21× | [16729] / [7421, 34457] | 3.05e-05 |
| MET | 20 | 562.228 | 571.683, 562.228, 551.712 | 22.054 | 20.609, 22.172, 22.054 | 25.49× | [17129, 16798] / [7607, 33207] | 4.44e-07 |
| MET | 40 | 1114.310 | 1114.310, 1151.505, 828.948 | 22.682 | 22.682, 23.078, 19.588 | 49.13× | [16824, 16456, 16120, 15105] / [7468, 33870] | 4.62e-07 |

# KIM-227 `reference MET`

- job 21905339 on dave129, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell d60648108172cddaccc75520222799849b3d149e; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 10, BLAS threads 1, GC threads 11
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

abstol 1.0e-14, reltol 1.0e-12; B = 20; data at the working tolerances (1.0e-10/1.0e-8), serialized with the rows.

| point | log-density | max\|g\| | seconds per pass | pass 1 stats |
|---|---|---|---|---|
| zero | -5.550545476249e-13 | 4.119105e-02 | 3953.7, 3962.8 | steps 181959 (rejected 1120), f 1455778, J 180839, W 181959, solves 1455672 |
| star | -1.073528626864e+08 | 5.249460e+09 | 3919.1, 3933.0 | steps 176963 (rejected 1003), f 1415810, J 175960, W 176963, solves 1415704 |
| box1 | -5.404265813115e+09 | 2.287632e+11 | 4782.0, 4760.3 | steps 239222 (rejected 1350), f 1913882, J 237872, W 239222, solves 1913776 |
| box2 | -1.938469146552e+08 | 8.131414e+09 | 3854.5, 3847.3 | steps 174223 (rejected 995), f 1393890, J 173228, W 174223, solves 1393784 |
| box3 | -4.143459996093e+07 | 1.596257e+10 | 4380.8, 4209.6 | steps 206320 (rejected 1191), f 1650666, J 205129, W 206320, solves 1650560 |

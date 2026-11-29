# KIM-227 `reference GE`

- job 21905338 on dave101, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell d60648108172cddaccc75520222799849b3d149e; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 10, BLAS threads 1, GC threads 11
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

abstol 1.0e-14, reltol 1.0e-12; B = 20; data at the working tolerances (1.0e-10/1.0e-8), serialized with the rows.

| point | log-density | max\|g\| | seconds per pass | pass 1 stats |
|---|---|---|---|---|
| zero | -5.570389064814e-13 | 2.903962e-05 | 3326.9, 3366.2 | steps 131569 (rejected 1206), f 1052658, J 130363, W 131569, solves 1052552 |
| star | -5.948852749243e+00 | 7.457819e+01 | 3364.9, 3306.4 | steps 131338 (rejected 1206), f 1050810, J 130132, W 131338, solves 1050704 |
| box1 | -2.328466370583e+01 | 3.554245e+02 | 3327.5, 3333.6 | steps 131563 (rejected 1206), f 1052610, J 130357, W 131563, solves 1052504 |
| box2 | -1.220792895215e+01 | 1.339466e+02 | 3233.0, 3273.0 | steps 131576 (rejected 1203), f 1052714, J 130373, W 131576, solves 1052608 |
| box3 | -9.989639419326e+00 | 1.047290e+02 | 3286.6, 3340.0 | steps 131617 (rejected 1201), f 1053042, J 130416, W 131617, solves 1052936 |

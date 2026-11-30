# KIM-227 `tol_none_GE_1`

- job 21914161 on dave16, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 1.0e-10, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 322.350 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 720.377 | [14343, 14139] | -2.4378568132e-12 | 1.881e-12 | 1.052e-04 | 2.904e-05 | 3.624e+00 |
| star | 732.342 | [14296, 14187] | -5.9488540799e+00 | 1.331e-06 | 1.021e-04 | 7.458e+01 | 1.369e-06 |
| box1 | 623.099 | [14304, 14112] | -2.3284674132e+01 | 1.043e-05 | 9.565e-05 | 3.554e+02 | 2.691e-07 |
| box2 | 346.215 | [14338, 14137] | -1.2207932537e+01 | 3.585e-06 | 1.016e-04 | 1.339e+02 | 7.585e-07 |
| box3 | 324.406 | [14365, 14219] | -9.9896363418e+00 | 3.078e-06 | 1.472e-04 | 1.047e+02 | 1.405e-06 |

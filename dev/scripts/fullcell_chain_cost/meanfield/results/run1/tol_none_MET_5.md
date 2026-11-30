# KIM-227 `tol_none_MET_5`

- job 21914171 on dave26, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 1.0e-6, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 401.308 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 134.373 | [6214, 5941] | -3.1492826784e-09 | 3.149e-09 | 2.127e-01 | 4.119e-02 | 5.163e+00 |
| star | 125.323 | [5686, 5518] | -1.0735286157e+08 | 1.114e+00 | 9.689e+02 | 5.249e+09 | 1.846e-07 |
| box1 | 158.938 | [7063, 6841] | -5.4042657908e+09 | 2.229e+01 | 1.359e+06 | 2.288e+11 | 5.941e-06 |
| box2 | 130.671 | [5569, 5450] | -1.9384691440e+08 | 2.585e-01 | 3.835e+02 | 8.131e+09 | 4.716e-08 |
| box3 | 156.047 | [6806, 6569] | -4.1434600436e+07 | 4.750e-01 | 1.079e+04 | 1.596e+10 | 6.761e-07 |

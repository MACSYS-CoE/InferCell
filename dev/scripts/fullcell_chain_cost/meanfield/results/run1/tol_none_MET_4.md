# KIM-227 `tol_none_MET_4`

- job 21914170 on dave26, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 1.0e-7, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 876.194 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 316.505 | [6345, 6058] | -1.9349448707e-09 | 1.934e-09 | 2.167e-01 | 4.119e-02 | 5.261e+00 |
| star | 294.799 | [5825, 5652] | -1.0735286215e+08 | 5.402e-01 | 4.013e+02 | 5.249e+09 | 7.644e-08 |
| box1 | 354.543 | [7268, 7052] | -5.4042657884e+09 | 2.470e+01 | 1.452e+06 | 2.288e+11 | 6.348e-06 |
| box2 | 282.614 | [5697, 5552] | -1.9384691403e+08 | 6.283e-01 | 2.049e+02 | 8.131e+09 | 2.520e-08 |
| box3 | 334.370 | [7022, 6671] | -4.1434600528e+07 | 5.666e-01 | 1.317e+04 | 1.596e+10 | 8.252e-07 |

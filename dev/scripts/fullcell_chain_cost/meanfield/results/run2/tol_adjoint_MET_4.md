# KIM-227 `tol_adjoint_MET_4`

- job 21927172 on dave16, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 7407081032761694950776efe0e036583d8bb718; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 1.0e-7, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 28.860 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 13.316 | [5517, 14529] | -5.7403622831e-09 | 5.740e-09 | 1.218e+00 | 4.119e-02 | 2.958e+01 |
| star | 12.180 | [5253, 15461] | -1.0735286225e+08 | 4.387e-01 | 1.364e+06 | 5.249e+09 | 2.598e-04 |
| box1 | 14.219 | [6276, 17997] | -5.4042658017e+09 | 1.137e+01 | 5.086e+07 | 2.288e+11 | 2.223e-04 |
| box2 | 11.696 | [5174, 16238] | -1.9384691313e+08 | 1.522e+00 | 9.903e+04 | 8.131e+09 | 1.218e-05 |
| box3 | 12.201 | [5829, 16276] | -4.1434605026e+07 | 5.065e+00 | 4.551e+07 | 1.596e+10 | 2.851e-03 |

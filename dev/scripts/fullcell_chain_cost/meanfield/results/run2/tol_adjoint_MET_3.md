# KIM-227 `tol_adjoint_MET_3`

- job 21927171 on dave4, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 7407081032761694950776efe0e036583d8bb718; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 1.0e-8, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 29.424 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 14.189 | [6681, 15171] | -8.1103021354e-09 | 8.110e-09 | 2.786e+00 | 4.119e-02 | 6.763e+01 |
| star | 13.338 | [6411, 15473] | -1.0735286371e+08 | 1.028e+00 | 9.331e+05 | 5.249e+09 | 1.777e-04 |
| box1 | 15.553 | [7395, 17970] | -5.4042658043e+09 | 8.786e+00 | 2.380e+08 | 2.288e+11 | 1.040e-03 |
| box2 | 12.977 | [6319, 16275] | -1.9384690987e+08 | 4.787e+00 | 1.087e+06 | 8.131e+09 | 1.337e-04 |
| box3 | 13.669 | [7013, 16172] | -4.1434608189e+07 | 8.228e+00 | 3.785e+07 | 1.596e+10 | 2.371e-03 |

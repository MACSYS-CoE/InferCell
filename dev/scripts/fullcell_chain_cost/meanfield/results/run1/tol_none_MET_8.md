# KIM-227 `tol_none_MET_8`

- job 21916799 on dave26, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell da5b9b038e3d6e8b1f98f8c7c41dee32d01e29c6; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 0.001, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 576.340 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 310.443 | [7031, 5788] | -4.9250351802e-11 | 4.870e-11 | 1.146e-01 | 4.119e-02 | 2.783e+00 |
| star | 268.129 | [5634, 4947] | -1.0735286161e+08 | 1.080e+00 | 9.196e+02 | 5.249e+09 | 1.752e-07 |
| box1 | 367.570 | [7968, 6947] | -5.4042658089e+09 | 4.263e+00 | 2.704e+05 | 2.288e+11 | 1.182e-06 |
| box2 | 267.378 | [5589, 4988] | -1.9384691277e+08 | 1.883e+00 | 6.848e+02 | 8.131e+09 | 8.422e-08 |
| box3 | 333.488 | [8473, 7013] | -4.1434600533e+07 | 5.720e-01 | 1.156e+04 | 1.596e+10 | 7.242e-07 |

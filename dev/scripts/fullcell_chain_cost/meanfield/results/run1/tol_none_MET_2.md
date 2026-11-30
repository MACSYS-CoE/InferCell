# KIM-227 `tol_none_MET_2`

- job 21914168 on dave26, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 1.0e-9, reltol 1.0e-7; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 423.933 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 492.883 | [11293, 10987] | -9.2927340404e-12 | 8.738e-12 | 2.326e-02 | 4.119e-02 | 5.646e-01 |
| star | 485.616 | [10558, 10359] | -1.0735286264e+08 | 4.371e-02 | 3.435e+01 | 5.249e+09 | 6.543e-09 |
| box1 | 579.032 | [12799, 12540] | -5.4042658097e+09 | 3.427e+00 | 1.928e+05 | 2.288e+11 | 8.426e-07 |
| box2 | 480.567 | [10416, 10196] | -1.9384691454e+08 | 1.199e-01 | 3.644e+01 | 8.131e+09 | 4.482e-09 |
| box3 | 533.826 | [12211, 11915] | -4.1434600001e+07 | 4.031e-02 | 1.020e+03 | 1.596e+10 | 6.392e-08 |

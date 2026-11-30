# KIM-227 `tol_adjoint_MET_2`

- job 21927170 on dave4, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 7407081032761694950776efe0e036583d8bb718; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 1.0e-9, reltol 1.0e-7; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 27.198 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 20.972 | [10119, 22698] | -5.6364245560e-11 | 5.581e-11 | 3.790e-01 | 4.119e-02 | 9.202e+00 |
| star | 18.547 | [9676, 22350] | -1.0735286232e+08 | 3.634e-01 | 4.970e+04 | 5.249e+09 | 9.468e-06 |
| box1 | 22.697 | [11426, 26405] | -5.4042658119e+09 | 1.169e+00 | 1.888e+06 | 2.288e+11 | 8.254e-06 |
| box2 | 17.818 | [9512, 23428] | -1.9384691182e+08 | 2.835e+00 | 5.112e+05 | 8.131e+09 | 6.287e-05 |
| box3 | 20.370 | [10703, 23583] | -4.1434600486e+07 | 5.252e-01 | 1.299e+06 | 1.596e+10 | 8.136e-05 |

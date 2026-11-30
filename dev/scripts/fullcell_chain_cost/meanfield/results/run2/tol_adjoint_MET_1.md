# KIM-227 `tol_adjoint_MET_1`

- job 21927169 on dave4, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 7407081032761694950776efe0e036583d8bb718; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 1.0e-10, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 26.600 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 34.566 | [16487, 39317] | -4.1615008879e-17 | 5.550e-13 | 4.063e-02 | 4.119e-02 | 9.863e-01 |
| star | 28.622 | [15823, 33320] | -1.0735286263e+08 | 5.154e-02 | 5.191e+03 | 5.249e+09 | 9.889e-07 |
| box1 | 33.859 | [19005, 39322] | -5.4042658129e+09 | 1.799e-01 | 3.458e+05 | 2.288e+11 | 1.512e-06 |
| box2 | 28.563 | [15575, 34861] | -1.9384691442e+08 | 2.352e-01 | 4.413e+03 | 8.131e+09 | 5.428e-07 |
| box3 | 29.364 | [17625, 35361] | -4.1434599946e+07 | 1.501e-02 | 1.138e+05 | 1.596e+10 | 7.126e-06 |

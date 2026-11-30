# KIM-227 `tol_adjoint_MET_7`

- job 21927175 on dave19, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 7407081032761694950776efe0e036583d8bb718; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 1.0e-6, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 28.452 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 21.979 | [7957, 30012] | -1.1878971336e-12 | 6.328e-13 | 8.752e-02 | 4.119e-02 | 2.125e+00 |
| star | 20.853 | [7607, 33441] | -1.0735286255e+08 | 1.352e-01 | 3.672e+03 | 5.249e+09 | 6.995e-07 |
| box1 | 24.906 | [8333, 39184] | -5.4042658087e+09 | 4.398e+00 | 1.436e+05 | 2.288e+11 | 6.277e-07 |
| box2 | 21.413 | [7484, 34861] | -1.9384691431e+08 | 3.417e-01 | 1.315e+03 | 8.131e+09 | 1.617e-07 |
| box3 | 22.471 | [8084, 35325] | -4.1434599985e+07 | 2.409e-02 | 8.624e+04 | 1.596e+10 | 5.403e-06 |

# KIM-227 `tol_adjoint_MET_6`

- job 21927174 on dave16, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 7407081032761694950776efe0e036583d8bb718; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 1.0e-5, reltol 1.0e-5; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 29.114 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 10.143 | [3334, 10035] | -2.0194507043e+06 | 2.019e+06 | 1.152e+09 | 4.119e-02 | 2.797e+10 |
| star | 8.001 | [3154, 10893] | -1.0735287420e+08 | 1.151e+01 | 2.107e+05 | 5.249e+09 | 4.014e-05 |
| box1 | 9.598 | [3699, 12641] | -5.4043188468e+09 | 5.303e+04 | 1.063e+08 | 2.288e+11 | 4.649e-04 |
| box2 | 8.571 | [3114, 11278] | -1.9384710183e+08 | 1.872e+02 | 6.569e+08 | 8.131e+09 | 8.079e-02 |
| box3 | 8.447 | [3505, 11541] | -4.1434563587e+07 | 3.637e+01 | 3.536e+09 | 1.596e+10 | 2.215e-01 |

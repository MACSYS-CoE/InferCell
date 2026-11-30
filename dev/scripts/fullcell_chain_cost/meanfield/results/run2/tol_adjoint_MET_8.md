# KIM-227 `tol_adjoint_MET_8`

- job 21927176 on dave19, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 7407081032761694950776efe0e036583d8bb718; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 0.001, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 29.275 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 17.919 | [3108, 27837] | -1.3670763758e-07 | 1.367e-07 | 1.324e+00 | 4.119e-02 | 3.215e+01 |
| star | 17.330 | [2980, 33476] | -1.0721044857e+08 | 1.424e+05 | 2.286e+06 | 5.249e+09 | 4.355e-04 |
| box1 | 20.981 | [3230, 39451] | -5.4042758759e+09 | 1.006e+04 | 4.515e+08 | 2.288e+11 | 1.974e-03 |
| box2 | 18.949 | [2958, 34972] | -1.9384691467e+08 | 1.465e-02 | 1.900e+03 | 8.131e+09 | 2.336e-07 |
| box3 | 19.655 | [3127, 35311] | -4.1434754584e+07 | 1.546e+02 | 2.332e+06 | 1.596e+10 | 1.461e-04 |

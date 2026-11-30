# KIM-227 `tol_adjoint_GE_8`

- job 21927168 on dave4, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 7407081032761694950776efe0e036583d8bb718; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 0.001, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 32.691 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 17.491 | [3108, 28072] | -1.3670735735e-07 | 1.367e-07 | 6.655e-04 | 2.904e-05 | 2.292e+01 |
| star | 23.146 | [3116, 42655] | -5.9488614931e+00 | 8.744e-06 | 6.784e-04 | 7.458e+01 | 9.096e-06 |
| box1 | 22.604 | [3116, 41702] | -2.3284726779e+01 | 6.307e-05 | 7.493e-04 | 3.554e+02 | 2.108e-06 |
| box2 | 22.137 | [3129, 41971] | -1.2207951537e+01 | 2.259e-05 | 6.805e-04 | 1.339e+02 | 5.080e-06 |
| box3 | 22.296 | [3114, 41288] | -9.9896249657e+00 | 1.445e-05 | 5.751e-04 | 1.047e+02 | 5.491e-06 |

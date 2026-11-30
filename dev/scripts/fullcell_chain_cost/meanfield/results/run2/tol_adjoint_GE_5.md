# KIM-227 `tol_adjoint_GE_5`

- job 21927165 on dave4, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 7407081032761694950776efe0e036583d8bb718; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 1.0e-6, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 34.453 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 12.642 | [4948, 12433] | -5.2106883758e-09 | 5.210e-09 | 7.977e-05 | 2.904e-05 | 2.747e+00 |
| star | 13.149 | [4946, 19606] | -5.9488539573e+00 | 1.208e-06 | 8.449e-04 | 7.458e+01 | 1.133e-05 |
| box1 | 14.546 | [4965, 19331] | -2.3284673757e+01 | 1.005e-05 | 1.487e+00 | 3.554e+02 | 4.185e-03 |
| box2 | 10.678 | [4964, 11474] | -2.7015032431e+05 | 2.701e+05 | 1.408e+05 | 1.339e+02 | 1.051e+03 |
| box3 | 13.453 | [4946, 18802] | -9.9896377689e+00 | 1.650e-06 | 1.942e-01 | 1.047e+02 | 1.854e-03 |

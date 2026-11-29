# KIM-227 `tol_adjoint_GE_7`

- job 21927167 on dave4, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 7407081032761694950776efe0e036583d8bb718; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 1.0e-6, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 32.699 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 23.216 | [7957, 29915] | -1.1887460785e-12 | 6.317e-13 | 6.133e-05 | 2.904e-05 | 2.112e+00 |
| star | 27.112 | [7961, 42972] | -5.9488535151e+00 | 7.658e-07 | 1.006e-04 | 7.458e+01 | 1.349e-06 |
| box1 | 25.310 | [7965, 41661] | -2.3284669731e+01 | 6.025e-06 | 2.982e-04 | 3.554e+02 | 8.389e-07 |
| box2 | 25.866 | [7960, 41973] | -1.2207931003e+01 | 2.051e-06 | 1.667e-04 | 1.339e+02 | 1.245e-06 |
| box3 | 24.902 | [7949, 41381] | -9.9896380682e+00 | 1.351e-06 | 8.904e-05 | 1.047e+02 | 8.502e-07 |

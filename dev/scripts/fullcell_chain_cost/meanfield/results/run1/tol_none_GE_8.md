# KIM-227 `tol_none_GE_8`

- job 21916797 on dave26, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell da5b9b038e3d6e8b1f98f8c7c41dee32d01e29c6; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 0.001, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 679.845 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 137.429 | [3000, 2948] | -8.9825033486e-07 | 8.982e-07 | 9.237e-04 | 2.904e-05 | 3.181e+01 |
| star | 145.363 | [2969, 2952] | -5.9488414800e+00 | 1.127e-05 | 9.503e-04 | 7.458e+01 | 1.274e-05 |
| box1 | 144.350 | [2972, 2928] | -2.3284566380e+01 | 9.733e-05 | 9.293e-04 | 3.554e+02 | 2.615e-06 |
| box2 | 144.753 | [2982, 2933] | -1.2207900796e+01 | 2.816e-05 | 8.936e-04 | 1.339e+02 | 6.671e-06 |
| box3 | 146.622 | [2998, 2957] | -9.9896547507e+00 | 1.533e-05 | 8.732e-04 | 1.047e+02 | 8.338e-06 |

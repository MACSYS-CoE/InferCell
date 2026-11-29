# KIM-227 `tol_vnorm_GE_8`

- job 21916801 on dave32, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell da5b9b038e3d6e8b1f98f8c7c41dee32d01e29c6; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever vnorm; abstol 0.001, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 736.340 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 111.927 | [3108, 3108] | -1.3670759337e-07 | 1.367e-07 | 6.658e-04 | 2.904e-05 | 2.293e+01 |
| star | 121.928 | [3116, 3116] | -5.9488614931e+00 | 8.744e-06 | 6.411e-04 | 7.458e+01 | 8.596e-06 |
| box1 | 149.012 | [3116, 3116] | -2.3284726830e+01 | 6.312e-05 | 4.734e-04 | 3.554e+02 | 1.332e-06 |
| box2 | 138.864 | [3129, 3129] | -1.2207951537e+01 | 2.259e-05 | 6.027e-04 | 1.339e+02 | 4.500e-06 |
| box3 | 131.192 | [3114, 3114] | -9.9896249765e+00 | 1.444e-05 | 6.873e-04 | 1.047e+02 | 6.563e-06 |

# KIM-227 `tol_vnorm_GE_7`

- job 21916800 on dave26, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell da5b9b038e3d6e8b1f98f8c7c41dee32d01e29c6; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever vnorm; abstol 1.0e-6, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 506.027 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 390.427 | [7957, 7957] | -1.1939037164e-12 | 6.369e-13 | 6.203e-05 | 2.904e-05 | 2.136e+00 |
| star | 387.768 | [7961, 7961] | -5.9488535241e+00 | 7.748e-07 | 5.953e-05 | 7.458e+01 | 7.983e-07 |
| box1 | 387.806 | [7965, 7965] | -2.3284669733e+01 | 6.027e-06 | 5.523e-05 | 3.554e+02 | 1.554e-07 |
| box2 | 329.970 | [7960, 7960] | -1.2207931060e+01 | 2.108e-06 | 5.971e-05 | 1.339e+02 | 4.458e-07 |
| box3 | 264.979 | [7949, 7949] | -9.9896380718e+00 | 1.348e-06 | 6.416e-05 | 1.047e+02 | 6.126e-07 |

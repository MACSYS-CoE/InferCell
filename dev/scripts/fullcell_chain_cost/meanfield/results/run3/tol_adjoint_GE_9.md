# KIM-227 `tol_adjoint_GE_9`

- job 21939353 on dave301, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 81e5b21fb8dcf47e213193254b13bc4e2f2b949b; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 1.0e-12, reltol 1.0e-10; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 39.236 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 91.860 | [50824, 79271] | -5.5151640455e-13 | 5.523e-15 | 1.227e-07 | 2.904e-05 | 4.225e-03 |
| star | 92.918 | [50858, 97509] | -5.9488527499e+00 | 6.501e-10 | 6.169e-07 | 7.458e+01 | 8.272e-09 |
| box1 | 89.942 | [51129, 95288] | -2.3284663706e+01 | 4.634e-11 | 1.676e-06 | 3.554e+02 | 4.716e-09 |
| box2 | 92.120 | [50914, 95599] | -1.2207928944e+01 | 8.253e-09 | 8.768e-07 | 1.339e+02 | 6.546e-09 |
| box3 | 84.089 | [50767, 93767] | -9.9896394251e+00 | 5.813e-09 | 1.229e-06 | 1.047e+02 | 1.173e-08 |

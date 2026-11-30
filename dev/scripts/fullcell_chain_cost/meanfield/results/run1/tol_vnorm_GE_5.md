# KIM-227 `tol_vnorm_GE_5`

- job 21914177 on dave35, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever vnorm; abstol 1.0e-6, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 465.428 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 146.824 | [4948, 4948] | -5.2106886961e-09 | 5.210e-09 | 7.992e-05 | 2.904e-05 | 2.752e+00 |
| star | 149.817 | [4946, 4946] | -5.9488539560e+00 | 1.207e-06 | 9.105e-05 | 7.458e+01 | 1.221e-06 |
| box1 | 150.759 | [4965, 4965] | -2.3284673749e+01 | 1.004e-05 | 7.052e-05 | 3.554e+02 | 1.984e-07 |
| box2 | 151.393 | [5011, 5011] | -2.7015032430e+05 | 2.701e+05 | 2.768e+25 | 1.339e+02 | 2.067e+23 |
| box3 | 150.428 | [4946, 4946] | -9.9896377656e+00 | 1.654e-06 | 6.903e-05 | 1.047e+02 | 6.591e-07 |

# KIM-227 `tol_vnorm_GE_1`

- job 21914173 on dave35, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever vnorm; abstol 1.0e-10, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 411.278 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 608.713 | [16487, 16487] | -1.9072458942e-16 | 5.568e-13 | 2.950e-05 | 2.904e-05 | 1.016e+00 |
| star | 600.268 | [16487, 16487] | -5.9488531926e+00 | 4.434e-07 | 3.441e-05 | 7.458e+01 | 4.614e-07 |
| box1 | 578.936 | [16544, 16544] | -2.3284667152e+01 | 3.446e-06 | 3.238e-05 | 3.554e+02 | 9.111e-08 |
| box2 | 465.907 | [16498, 16498] | -1.2207930201e+01 | 1.249e-06 | 3.546e-05 | 1.339e+02 | 2.647e-07 |
| box3 | 409.391 | [16477, 16477] | -9.9896385140e+00 | 9.053e-07 | 4.283e-05 | 1.047e+02 | 4.089e-07 |

# KIM-227 `tol_vnorm_GE_3`

- job 21914175 on dave35, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever vnorm; abstol 1.0e-8, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 588.983 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 239.747 | [6681, 6681] | -8.1101455250e-09 | 8.110e-09 | 1.921e-03 | 2.904e-05 | 6.616e+01 |
| star | 238.724 | [6674, 6674] | -5.9488378976e+00 | 1.485e-05 | 1.151e-03 | 7.458e+01 | 1.543e-05 |
| box1 | 239.457 | [6692, 6692] | -2.3284530892e+01 | 1.328e-04 | 1.336e-03 | 3.554e+02 | 3.760e-06 |
| box2 | 239.128 | [6690, 6690] | -1.2207882677e+01 | 4.627e-05 | 1.364e-03 | 1.339e+02 | 1.018e-05 |
| box3 | 228.646 | [6663, 6663] | -9.9897009914e+00 | 6.157e-05 | 2.935e-03 | 1.047e+02 | 2.802e-05 |

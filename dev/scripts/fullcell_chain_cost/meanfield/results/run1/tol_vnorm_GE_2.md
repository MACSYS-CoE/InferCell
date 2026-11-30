# KIM-227 `tol_vnorm_GE_2`

- job 21914174 on dave35, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever vnorm; abstol 1.0e-9, reltol 1.0e-7; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 468.775 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 367.543 | [10119, 10119] | -5.6403728926e-11 | 5.585e-11 | 2.758e-04 | 2.904e-05 | 9.497e+00 |
| star | 375.540 | [10081, 10081] | -5.9488564588e+00 | 3.710e-06 | 2.856e-04 | 7.458e+01 | 3.830e-06 |
| box1 | 375.825 | [10117, 10117] | -2.3284692751e+01 | 2.905e-05 | 2.671e-04 | 3.554e+02 | 7.514e-07 |
| box2 | 355.414 | [10096, 10096] | -1.2207938838e+01 | 9.886e-06 | 2.795e-04 | 1.339e+02 | 2.087e-06 |
| box3 | 355.802 | [10107, 10107] | -9.9896342516e+00 | 5.168e-06 | 2.456e-04 | 1.047e+02 | 2.345e-06 |

# KIM-227 `tol_vnorm_MET_4`

- job 21914182 on dave37, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever vnorm; abstol 1.0e-7, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 467.035 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 168.667 | [5517, 5517] | -5.7403276762e-09 | 5.740e-09 | 1.217e+00 | 4.119e-02 | 2.956e+01 |
| star | 165.675 | [5253, 5253] | -1.0735286225e+08 | 4.386e-01 | 1.199e+03 | 5.249e+09 | 2.284e-07 |
| box1 | 194.602 | [6276, 6276] | -5.4042658017e+09 | 1.137e+01 | 7.079e+05 | 2.288e+11 | 3.095e-06 |
| box2 | 169.079 | [5174, 5174] | -1.9384691313e+08 | 1.522e+00 | 4.955e+03 | 8.131e+09 | 6.094e-07 |
| box3 | 267.418 | [5829, 5829] | -4.1434605026e+07 | 5.065e+00 | 2.458e+05 | 1.596e+10 | 1.540e-05 |

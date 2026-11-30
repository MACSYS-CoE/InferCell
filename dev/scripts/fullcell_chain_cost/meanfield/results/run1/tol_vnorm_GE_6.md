# KIM-227 `tol_vnorm_GE_6`

- job 21914178 on dave35, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever vnorm; abstol 1.0e-5, reltol 1.0e-5; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 498.827 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 98.517 | [3332, 3332] | -2.0194507043e+06 | 2.019e+06 | 4.896e+05 | 2.904e-05 | 1.686e+10 |
| star | 101.468 | [3332, 3332] | -5.9487804462e+00 | 7.230e-05 | 5.745e-03 | 7.458e+01 | 7.704e-05 |
| box1 | 102.382 | [3364, 3364] | -1.0689113711e+04 | 1.067e+04 | 2.284e+04 | 3.554e+02 | 6.425e+01 |
| box2 | 102.343 | [3340, 3340] | -1.2207720022e+01 | 2.089e-04 | 6.169e-03 | 1.339e+02 | 4.605e-05 |
| box3 | 102.017 | [3340, 3340] | -9.9897968087e+00 | 1.574e-04 | 7.604e-03 | 1.047e+02 | 7.260e-05 |

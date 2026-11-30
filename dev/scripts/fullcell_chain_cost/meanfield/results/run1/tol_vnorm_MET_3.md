# KIM-227 `tol_vnorm_MET_3`

- job 21914181 on dave35, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever vnorm; abstol 1.0e-8, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 416.847 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 163.639 | [6681, 6681] | -8.1101781261e-09 | 8.110e-09 | 2.790e+00 | 4.119e-02 | 6.773e+01 |
| star | 161.245 | [6411, 6411] | -1.0735286371e+08 | 1.028e+00 | 1.799e+04 | 5.249e+09 | 3.428e-06 |
| box1 | 186.418 | [7395, 7395] | -5.4042658043e+09 | 8.790e+00 | 5.868e+05 | 2.288e+11 | 2.565e-06 |
| box2 | 159.010 | [6319, 6319] | -1.9384690987e+08 | 4.786e+00 | 2.483e+03 | 8.131e+09 | 3.053e-07 |
| box3 | 176.704 | [7013, 7013] | -4.1434608189e+07 | 8.228e+00 | 3.791e+05 | 1.596e+10 | 2.375e-05 |

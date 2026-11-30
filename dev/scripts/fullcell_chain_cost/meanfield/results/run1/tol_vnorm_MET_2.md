# KIM-227 `tol_vnorm_MET_2`

- job 21914180 on dave35, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever vnorm; abstol 1.0e-9, reltol 1.0e-7; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 440.650 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 302.962 | [10119, 10119] | -5.6397285748e-11 | 5.584e-11 | 3.755e-01 | 4.119e-02 | 9.116e+00 |
| star | 290.425 | [9676, 9676] | -1.0735286232e+08 | 3.631e-01 | 1.256e+03 | 5.249e+09 | 2.393e-07 |
| box1 | 341.915 | [11426, 11426] | -5.4042658119e+09 | 1.168e+00 | 7.786e+04 | 2.288e+11 | 3.403e-07 |
| box2 | 269.134 | [9512, 9512] | -1.9384691182e+08 | 2.835e+00 | 5.456e+02 | 8.131e+09 | 6.710e-08 |
| box3 | 291.607 | [10703, 10703] | -4.1434600487e+07 | 5.256e-01 | 4.023e+04 | 1.596e+10 | 2.520e-06 |

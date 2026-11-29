# KIM-227 `tol_none_MET_1`

- job 21914167 on dave26, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 1.0e-10, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 364.494 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 866.748 | [18157, 17673] | -4.5927530660e-13 | 9.578e-14 | 8.601e-04 | 4.119e-02 | 2.088e-02 |
| star | 803.468 | [17129, 16798] | -1.0735286268e+08 | 5.579e-03 | 5.545e+00 | 5.249e+09 | 1.056e-09 |
| box1 | 922.280 | [21110, 20705] | -5.4042658127e+09 | 4.446e-01 | 2.363e+04 | 2.288e+11 | 1.033e-07 |
| box2 | 410.804 | [16962, 16604] | -1.9384691464e+08 | 1.300e-02 | 2.151e+00 | 8.131e+09 | 2.645e-10 |
| box3 | 420.271 | [19882, 19371] | -4.1434599965e+07 | 3.749e-03 | 8.487e+01 | 1.596e+10 | 5.317e-09 |

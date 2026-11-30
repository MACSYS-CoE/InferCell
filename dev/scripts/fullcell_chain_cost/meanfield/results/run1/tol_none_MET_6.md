# KIM-227 `tol_none_MET_6`

- job 21914172 on dave32, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 1.0e-5, reltol 1.0e-5; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 456.971 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 102.881 | [3997, 3820] | -1.6249086799e-07 | 1.625e-07 | 3.035e+00 | 4.119e-02 | 7.369e+01 |
| star | 93.451 | [3626, 3517] | -1.0735285673e+08 | 5.958e+00 | 4.846e+03 | 5.249e+09 | 9.231e-07 |
| box1 | 114.791 | [4519, 4415] | -5.4042658405e+09 | 2.734e+01 | 1.922e+06 | 2.288e+11 | 8.402e-06 |
| box2 | 92.556 | [3605, 3483] | -1.9384692392e+08 | 9.268e+00 | 9.871e+03 | 8.131e+09 | 1.214e-06 |
| box3 | 110.729 | [4350, 4184] | -4.1434602457e+07 | 2.496e+00 | 7.043e+04 | 1.596e+10 | 4.412e-06 |

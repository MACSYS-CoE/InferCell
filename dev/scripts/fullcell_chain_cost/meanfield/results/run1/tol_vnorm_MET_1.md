# KIM-227 `tol_vnorm_MET_1`

- job 21914179 on dave35, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever vnorm; abstol 1.0e-10, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 380.922 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 501.908 | [16487, 16487] | -1.0866844608e-17 | 5.550e-13 | 4.113e-02 | 4.119e-02 | 9.986e-01 |
| star | 484.892 | [15823, 15823] | -1.0735286264e+08 | 5.116e-02 | 1.107e+02 | 5.249e+09 | 2.110e-08 |
| box1 | 535.823 | [19005, 19005] | -5.4042658129e+09 | 1.734e-01 | 1.158e+04 | 2.288e+11 | 5.061e-08 |
| box2 | 434.907 | [15575, 15575] | -1.9384691442e+08 | 2.367e-01 | 3.941e+01 | 8.131e+09 | 4.847e-09 |
| box3 | 429.814 | [17625, 17625] | -4.1434599946e+07 | 1.444e-02 | 4.252e+03 | 1.596e+10 | 2.663e-07 |

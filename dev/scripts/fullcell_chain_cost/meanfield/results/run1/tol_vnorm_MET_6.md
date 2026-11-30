# KIM-227 `tol_vnorm_MET_6`

- job 21914184 on dave37, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever vnorm; abstol 1.0e-5, reltol 1.0e-5; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 616.201 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 107.427 | [3332, 3332] | -2.0194507043e+06 | 2.019e+06 | 9.997e+08 | 4.119e-02 | 2.427e+10 |
| star | 101.981 | [3154, 3154] | -1.0735287420e+08 | 1.151e+01 | 1.865e+05 | 5.249e+09 | 3.553e-05 |
| box1 | 117.340 | [3703, 3703] | -5.4043188468e+09 | 5.303e+04 | 1.092e+07 | 2.288e+11 | 4.772e-05 |
| box2 | 101.210 | [3114, 3114] | -1.9384710183e+08 | 1.872e+02 | 6.890e+05 | 8.131e+09 | 8.474e-05 |
| box3 | 112.661 | [3505, 3505] | -4.1434563587e+07 | 3.637e+01 | 3.313e+07 | 1.596e+10 | 2.076e-03 |

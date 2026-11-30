# KIM-227 `tol_vnorm_MET_5`

- job 21914183 on dave37, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever vnorm; abstol 1.0e-6, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 549.038 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 148.899 | [4948, 4948] | -5.2106896233e-09 | 5.210e-09 | 6.511e-02 | 4.119e-02 | 1.581e+00 |
| star | 149.424 | [4693, 4693] | -1.0735286208e+08 | 6.090e-01 | 1.182e+04 | 5.249e+09 | 2.251e-06 |
| box1 | 171.748 | [5446, 5446] | -5.4042658018e+09 | 1.130e+01 | 7.515e+05 | 2.288e+11 | 3.285e-06 |
| box2 | 149.413 | [4593, 4593] | -1.9384691566e+08 | 1.005e+00 | 1.578e+04 | 8.131e+09 | 1.940e-06 |
| box3 | 204.421 | [5196, 5196] | -4.1434605572e+07 | 5.611e+00 | 2.778e+05 | 1.596e+10 | 1.741e-05 |

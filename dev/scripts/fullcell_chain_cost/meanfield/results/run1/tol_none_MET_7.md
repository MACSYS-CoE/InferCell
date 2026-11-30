# KIM-227 `tol_none_MET_7`

- job 21916798 on dave26, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell da5b9b038e3d6e8b1f98f8c7c41dee32d01e29c6; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 1.0e-6, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 426.427 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 662.603 | [15337, 13953] | -4.1016284649e-13 | 1.449e-13 | 4.215e-03 | 4.119e-02 | 1.023e-01 |
| star | 628.529 | [13349, 12406] | -1.0735286267e+08 | 1.364e-02 | 1.401e+01 | 5.249e+09 | 2.670e-09 |
| box1 | 621.697 | [17380, 16188] | -5.4042658127e+09 | 3.687e-01 | 2.064e+04 | 2.288e+11 | 9.024e-08 |
| box2 | 398.530 | [13391, 12520] | -1.9384691464e+08 | 1.603e-02 | 2.746e+00 | 8.131e+09 | 3.377e-10 |
| box3 | 421.093 | [17256, 15977] | -4.1434599966e+07 | 5.230e-03 | 1.349e+02 | 1.596e+10 | 8.452e-09 |

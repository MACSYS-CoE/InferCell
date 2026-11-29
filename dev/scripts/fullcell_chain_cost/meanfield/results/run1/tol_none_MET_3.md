# KIM-227 `tol_none_MET_3`

- job 21914169 on dave26, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 1.0e-8, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 859.893 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 322.180 | [6772, 6228] | -2.5911128179e-09 | 2.591e-09 | 1.971e-01 | 4.119e-02 | 4.785e+00 |
| star | 299.783 | [6096, 5831] | -1.0735286249e+08 | 1.937e-01 | 5.253e+01 | 5.249e+09 | 1.001e-08 |
| box1 | 364.341 | [7877, 7502] | -5.4042657903e+09 | 2.281e+01 | 1.308e+06 | 2.288e+11 | 5.719e-06 |
| box2 | 285.205 | [5862, 5728] | -1.9384691423e+08 | 4.255e-01 | 6.567e+01 | 8.131e+09 | 8.076e-09 |
| box3 | 347.340 | [7529, 7075] | -4.1434600406e+07 | 4.446e-01 | 1.100e+04 | 1.596e+10 | 6.889e-07 |

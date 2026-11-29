# KIM-227 `tol_none_GE_3`

- job 21914163 on dave16, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 1.0e-8, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 718.138 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 259.259 | [5240, 5176] | -1.1771616342e-06 | 1.177e-06 | 5.127e-03 | 2.904e-05 | 1.765e+02 |
| star | 261.493 | [5202, 5197] | -5.9487517280e+00 | 1.010e-04 | 7.868e-03 | 7.458e+01 | 1.055e-04 |
| box1 | 253.333 | [5223, 5175] | -2.3283854658e+01 | 8.090e-04 | 7.633e-03 | 3.554e+02 | 2.148e-05 |
| box2 | 250.497 | [5213, 5178] | -1.2207565029e+01 | 3.639e-04 | 1.048e-02 | 1.339e+02 | 7.826e-05 |
| box3 | 256.001 | [5245, 5199] | -9.9897661014e+00 | 1.267e-04 | 6.081e-03 | 1.047e+02 | 5.806e-05 |

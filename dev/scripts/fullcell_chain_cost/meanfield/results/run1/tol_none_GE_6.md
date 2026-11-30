# KIM-227 `tol_none_GE_6`

- job 21914166 on dave19, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 1.0e-5, reltol 1.0e-5; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 445.338 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 92.123 | [3116, 3090] | -5.8384353968e-06 | 5.838e-06 | 7.377e-02 | 2.904e-05 | 2.540e+03 |
| star | 92.048 | [3122, 3099] | -5.9479704572e+00 | 8.823e-04 | 6.802e-02 | 7.458e+01 | 9.121e-04 |
| box1 | 94.023 | [3114, 3092] | -2.3277624755e+01 | 7.039e-03 | 6.496e-02 | 3.554e+02 | 1.828e-04 |
| box2 | 96.594 | [3135, 3089] | -1.2205432062e+01 | 2.497e-03 | 7.156e-02 | 1.339e+02 | 5.342e-04 |
| box3 | 97.584 | [3122, 3095] | -9.9912699804e+00 | 1.631e-03 | 7.894e-02 | 1.047e+02 | 7.538e-04 |

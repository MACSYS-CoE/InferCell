# KIM-227 `tol_none_GE_2`

- job 21914162 on dave16, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 1.0e-9, reltol 1.0e-7; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 375.077 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 334.877 | [9063, 8933] | -2.4197217954e-10 | 2.414e-10 | 6.512e-04 | 2.904e-05 | 2.242e+01 |
| star | 414.670 | [9032, 8934] | -5.9488574760e+00 | 4.727e-06 | 5.234e-04 | 7.458e+01 | 7.018e-06 |
| box1 | 405.099 | [9052, 8917] | -2.3284701288e+01 | 3.758e-05 | 4.645e-04 | 3.554e+02 | 1.307e-06 |
| box2 | 429.843 | [9047, 8939] | -1.2207940429e+01 | 1.148e-05 | 5.313e-04 | 1.339e+02 | 3.967e-06 |
| box3 | 459.137 | [9087, 8947] | -9.9896315912e+00 | 7.828e-06 | 8.406e-04 | 1.047e+02 | 8.027e-06 |

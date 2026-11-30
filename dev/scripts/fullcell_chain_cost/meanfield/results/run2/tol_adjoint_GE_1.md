# KIM-227 `tol_adjoint_GE_1`

- job 21927161 on dave4, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 7407081032761694950776efe0e036583d8bb718; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 1.0e-10, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 31.106 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 34.993 | [16487, 40123] | -2.9808556635e-17 | 5.570e-13 | 2.884e-05 | 2.904e-05 | 9.932e-01 |
| star | 34.344 | [16487, 42925] | -5.9488531928e+00 | 4.435e-07 | 7.712e-05 | 7.458e+01 | 1.034e-06 |
| box1 | 31.330 | [16544, 41764] | -2.3284667080e+01 | 3.374e-06 | 4.561e-04 | 3.554e+02 | 1.283e-06 |
| box2 | 30.873 | [16498, 41727] | -1.2207930221e+01 | 1.269e-06 | 9.475e-05 | 1.339e+02 | 7.073e-07 |
| box3 | 30.950 | [16477, 41068] | -9.9896385266e+00 | 8.927e-07 | 6.628e-05 | 1.047e+02 | 6.329e-07 |

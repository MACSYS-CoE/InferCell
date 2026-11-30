# KIM-227 `tol_adjoint_GE_2`

- job 21927162 on dave4, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 7407081032761694950776efe0e036583d8bb718; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 1.0e-9, reltol 1.0e-7; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 31.409 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 20.381 | [10119, 22560] | -5.6403897963e-11 | 5.585e-11 | 2.758e-04 | 2.904e-05 | 9.497e+00 |
| star | 23.374 | [10081, 28499] | -5.9488564550e+00 | 3.706e-06 | 6.805e-04 | 7.458e+01 | 9.124e-06 |
| box1 | 22.497 | [10117, 27977] | -2.3284692746e+01 | 2.904e-05 | 3.631e-03 | 3.554e+02 | 1.021e-05 |
| box2 | 21.872 | [10096, 27921] | -1.2207938834e+01 | 9.882e-06 | 1.269e-03 | 1.339e+02 | 9.476e-06 |
| box3 | 19.633 | [10107, 27587] | -9.9896342535e+00 | 5.166e-06 | 4.048e-04 | 1.047e+02 | 3.865e-06 |

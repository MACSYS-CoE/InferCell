# KIM-227 `tol_adjoint_GE_6`

- job 21927166 on dave4, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 7407081032761694950776efe0e036583d8bb718; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 1.0e-5, reltol 1.0e-5; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 35.210 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 9.908 | [3331, 10032] | -2.0194507043e+06 | 2.019e+06 | 5.053e+05 | 2.904e-05 | 1.740e+10 |
| star | 10.856 | [3332, 14251] | -5.9487804459e+00 | 7.230e-05 | 2.931e+01 | 7.458e+01 | 3.930e-01 |
| box1 | 9.433 | [3364, 11859] | -1.0689113710e+04 | 1.067e+04 | 6.272e+11 | 3.554e+02 | 1.765e+09 |
| box2 | 10.174 | [3340, 13972] | -1.2207720021e+01 | 2.089e-04 | 8.100e-01 | 1.339e+02 | 6.047e-03 |
| box3 | 10.038 | [3340, 13728] | -9.9897968072e+00 | 1.574e-04 | 1.065e+00 | 1.047e+02 | 1.017e-02 |

# KIM-227 `tol_none_GE_7`

- job 21916796 on dave19, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell da5b9b038e3d6e8b1f98f8c7c41dee32d01e29c6; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 1.0e-6, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 414.014 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 237.916 | [7516, 7320] | -1.2546438084e-11 | 1.199e-11 | 1.683e-04 | 2.904e-05 | 5.794e+00 |
| star | 218.653 | [7477, 7348] | -5.9488548520e+00 | 2.103e-06 | 1.610e-04 | 7.458e+01 | 2.159e-06 |
| box1 | 197.372 | [7437, 7262] | -2.3284680067e+01 | 1.636e-05 | 1.493e-04 | 3.554e+02 | 4.202e-07 |
| box2 | 198.228 | [7487, 7315] | -1.2207934670e+01 | 5.718e-06 | 1.620e-04 | 1.339e+02 | 1.209e-06 |
| box3 | 206.215 | [7517, 7353] | -9.9896357808e+00 | 3.639e-06 | 1.743e-04 | 1.047e+02 | 1.664e-06 |

# KIM-227 `tol_vnorm_MET_7`

- job 21916802 on dave32, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell da5b9b038e3d6e8b1f98f8c7c41dee32d01e29c6; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever vnorm; abstol 1.0e-6, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 467.348 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 269.042 | [7957, 7957] | -1.1929280399e-12 | 6.379e-13 | 8.461e-02 | 4.119e-02 | 2.054e+00 |
| star | 247.152 | [7607, 7607] | -1.0735286255e+08 | 1.361e-01 | 1.370e+02 | 5.249e+09 | 2.610e-08 |
| box1 | 279.495 | [8333, 8333] | -5.4042658087e+09 | 4.399e+00 | 2.275e+05 | 2.288e+11 | 9.945e-07 |
| box2 | 253.267 | [7484, 7484] | -1.9384691431e+08 | 3.411e-01 | 2.810e+01 | 8.131e+09 | 3.455e-09 |
| box3 | 226.078 | [8084, 8084] | -4.1434599985e+07 | 2.405e-02 | 5.226e+03 | 1.596e+10 | 3.274e-07 |

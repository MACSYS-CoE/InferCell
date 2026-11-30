# KIM-227 `tol_vnorm_MET_8`

- job 21916803 on dave32, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell da5b9b038e3d6e8b1f98f8c7c41dee32d01e29c6; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever vnorm; abstol 0.001, reltol 1.0e-8; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 548.294 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 105.338 | [3108, 3108] | -1.3670766089e-07 | 1.367e-07 | 1.324e+00 | 4.119e-02 | 3.214e+01 |
| star | 109.596 | [2980, 2980] | -1.0721044857e+08 | 1.424e+05 | 2.278e+06 | 5.249e+09 | 4.339e-04 |
| box1 | 113.177 | [3230, 3230] | -5.4042758759e+09 | 1.006e+04 | 4.277e+08 | 2.288e+11 | 1.870e-03 |
| box2 | 99.411 | [2958, 2958] | -1.9384691467e+08 | 1.509e-02 | 2.040e+03 | 8.131e+09 | 2.509e-07 |
| box3 | 110.341 | [3127, 3127] | -4.1434754584e+07 | 1.546e+02 | 6.391e+06 | 1.596e+10 | 4.003e-04 |

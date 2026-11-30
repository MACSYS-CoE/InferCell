# KIM-227 `tol_adjoint_MET_9`

- job 21939354 on dave309, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 81e5b21fb8dcf47e213193254b13bc4e2f2b949b; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 1.0e-12, reltol 1.0e-10; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 35.184 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 98.103 | [50824, 79388] | -5.5364195580e-13 | 1.413e-15 | 2.409e-03 | 4.119e-02 | 5.849e-02 |
| star | 88.995 | [49390, 75581] | -1.0735286269e+08 | 1.503e-04 | 2.778e+00 | 5.249e+09 | 5.293e-10 |
| box1 | 104.192 | [62399, 89182] | -5.4042658131e+09 | 1.859e-03 | 3.804e+02 | 2.288e+11 | 1.663e-09 |
| box2 | 83.775 | [48858, 79141] | -1.9384691465e+08 | 2.606e-03 | 3.243e+01 | 8.131e+09 | 3.988e-09 |
| box3 | 96.421 | [55980, 79907] | -4.1434599962e+07 | 8.833e-04 | 6.445e+02 | 1.596e+10 | 4.037e-08 |

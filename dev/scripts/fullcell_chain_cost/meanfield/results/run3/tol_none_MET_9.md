# KIM-227 `tol_none_MET_9`

- job 21939356 on dave311, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 81e5b21fb8dcf47e213193254b13bc4e2f2b949b; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 1.0e-12, reltol 1.0e-10; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 814.052 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 3150.159 | [55594, 53866] | -5.5698238636e-13 | 1.928e-15 | 7.129e-04 | 4.119e-02 | 1.731e-02 |
| star | 2978.959 | [53566, 51988] | -1.0735286269e+08 | 6.676e-05 | 7.819e-01 | 5.249e+09 | 1.490e-10 |
| box1 | 3591.599 | [68759, 67366] | -5.4042658131e+09 | 1.146e-03 | 6.803e+02 | 2.288e+11 | 2.974e-09 |
| box2 | 2542.044 | [53012, 51608] | -1.9384691466e+08 | 3.302e-04 | 2.861e+00 | 8.131e+09 | 3.518e-10 |
| box3 | 3064.697 | [62034, 60329] | -4.1434599961e+07 | 3.078e-04 | 1.348e+00 | 1.596e+10 | 8.442e-11 |

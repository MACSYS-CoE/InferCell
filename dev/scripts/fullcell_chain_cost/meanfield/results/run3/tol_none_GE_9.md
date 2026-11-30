# KIM-227 `tol_none_GE_9`

- job 21939355 on dave311, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 81e5b21fb8dcf47e213193254b13bc4e2f2b949b; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 1.0e-12, reltol 1.0e-10; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 725.705 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 1720.604 | [41513, 40836] | -5.2732899933e-13 | 2.971e-14 | 8.876e-07 | 2.904e-05 | 3.057e-02 |
| star | 2148.423 | [41382, 40953] | -5.9488527643e+00 | 1.503e-08 | 1.200e-06 | 7.458e+01 | 1.609e-08 |
| box1 | 2329.245 | [41395, 40751] | -2.3284663839e+01 | 1.330e-07 | 1.231e-06 | 3.554e+02 | 3.463e-09 |
| box2 | 2275.346 | [41460, 40821] | -1.2207928986e+01 | 3.394e-08 | 9.662e-07 | 1.339e+02 | 7.213e-09 |
| box3 | 2210.712 | [41537, 40943] | -9.9896394059e+00 | 1.346e-08 | 6.598e-07 | 1.047e+02 | 6.300e-09 |

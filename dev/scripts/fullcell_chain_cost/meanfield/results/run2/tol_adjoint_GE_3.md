# KIM-227 `tol_adjoint_GE_3`

- job 21927163 on dave4, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 7407081032761694950776efe0e036583d8bb718; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 1.0e-8, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 33.399 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 15.321 | [6681, 15125] | -8.1100480934e-09 | 8.109e-09 | 1.922e-03 | 2.904e-05 | 6.618e+01 |
| star | 14.645 | [6674, 19658] | -5.9488378988e+00 | 1.485e-05 | 2.448e-03 | 7.458e+01 | 3.283e-05 |
| box1 | 15.572 | [6692, 19315] | -2.3284530824e+01 | 1.329e-04 | 4.720e-02 | 3.554e+02 | 1.328e-04 |
| box2 | 14.678 | [6690, 19231] | -1.2207882675e+01 | 4.628e-05 | 2.941e-02 | 1.339e+02 | 2.196e-04 |
| box3 | 15.342 | [6663, 18895] | -9.9897009977e+00 | 6.158e-05 | 1.735e-02 | 1.047e+02 | 1.657e-04 |

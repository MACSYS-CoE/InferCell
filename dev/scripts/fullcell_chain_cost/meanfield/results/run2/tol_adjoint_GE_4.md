# KIM-227 `tol_adjoint_GE_4`

- job 21927164 on dave4, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 7407081032761694950776efe0e036583d8bb718; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 1.0e-7, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 33.416 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 14.083 | [5517, 14560] | -5.7403718776e-09 | 5.740e-09 | 8.829e-04 | 2.904e-05 | 3.040e+01 |
| star | 13.990 | [5528, 19470] | -5.9488625286e+00 | 9.779e-06 | 2.524e-02 | 7.458e+01 | 3.384e-04 |
| box1 | 14.780 | [5522, 19364] | -2.3284740068e+01 | 7.636e-05 | 1.456e-01 | 3.554e+02 | 4.097e-04 |
| box2 | 14.211 | [5534, 19245] | -1.2207957523e+01 | 2.857e-05 | 1.381e-02 | 1.339e+02 | 1.031e-04 |
| box3 | 14.468 | [5502, 18780] | -9.9896183868e+00 | 2.103e-05 | 9.969e-02 | 1.047e+02 | 9.519e-04 |

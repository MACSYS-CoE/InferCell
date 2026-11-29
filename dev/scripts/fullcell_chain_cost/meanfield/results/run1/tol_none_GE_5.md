# KIM-227 `tol_none_GE_5`

- job 21914165 on dave16, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 1.0e-6, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 335.187 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 103.395 | [4572, 4489] | -1.5873002048e-06 | 1.587e-06 | 2.684e-02 | 2.904e-05 | 9.242e+02 |
| star | 103.308 | [4557, 4514] | -5.9485398787e+00 | 3.129e-04 | 2.467e-02 | 7.458e+01 | 3.308e-04 |
| box1 | 104.300 | [4550, 4473] | -2.3282145244e+01 | 2.518e-03 | 2.339e-02 | 3.554e+02 | 6.582e-05 |
| box2 | 108.336 | [4552, 4500] | -1.2207013855e+01 | 9.151e-04 | 2.618e-02 | 1.339e+02 | 1.954e-04 |
| box3 | 109.499 | [4568, 4504] | -9.9902528897e+00 | 6.135e-04 | 2.939e-02 | 1.047e+02 | 2.806e-04 |

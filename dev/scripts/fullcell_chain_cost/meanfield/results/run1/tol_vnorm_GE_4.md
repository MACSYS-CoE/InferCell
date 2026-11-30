# KIM-227 `tol_vnorm_GE_4`

- job 21914176 on dave35, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever vnorm; abstol 1.0e-7, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 456.068 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 144.278 | [5517, 5517] | -5.7403364706e-09 | 5.740e-09 | 8.818e-04 | 2.904e-05 | 3.037e+01 |
| star | 153.096 | [5528, 5528] | -5.9488625306e+00 | 9.781e-06 | 7.464e-04 | 7.458e+01 | 1.001e-05 |
| box1 | 154.207 | [5522, 5522] | -2.3284740068e+01 | 7.636e-05 | 6.772e-04 | 3.554e+02 | 1.905e-06 |
| box2 | 154.323 | [5534, 5534] | -1.2207957507e+01 | 2.855e-05 | 7.995e-04 | 1.339e+02 | 5.968e-06 |
| box3 | 153.897 | [5502, 5502] | -9.9896183881e+00 | 2.103e-05 | 1.010e-03 | 1.047e+02 | 9.640e-06 |

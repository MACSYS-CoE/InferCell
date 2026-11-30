# KIM-227 `tol_none_GE_4`

- job 21914164 on dave16, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever none; abstol 1.0e-7, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 756.153 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 225.804 | [4986, 4905] | -1.5067423104e-06 | 1.507e-06 | 2.462e-02 | 2.904e-05 | 8.478e+02 |
| star | 247.202 | [4974, 4932] | -5.9486535551e+00 | 1.992e-04 | 2.271e-02 | 7.458e+01 | 3.045e-04 |
| box1 | 243.938 | [4963, 4912] | -2.3283050865e+01 | 1.613e-03 | 2.048e-02 | 3.554e+02 | 5.763e-05 |
| box2 | 241.729 | [4987, 4908] | -1.2207315134e+01 | 6.138e-04 | 2.236e-02 | 1.339e+02 | 1.669e-04 |
| box3 | 243.060 | [4983, 4929] | -9.9900844721e+00 | 4.451e-04 | 3.001e-02 | 1.047e+02 | 2.866e-04 |

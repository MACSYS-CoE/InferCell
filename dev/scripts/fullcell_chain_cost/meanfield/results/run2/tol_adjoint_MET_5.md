# KIM-227 `tol_adjoint_MET_5`

- job 21927173 on dave16, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 7407081032761694950776efe0e036583d8bb718; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever adjoint; abstol 1.0e-6, reltol 1.0e-6; B = 20; against the tight reference (/fred/oz022/tkimpson/infercell-kim227-2026-11-29/run1, abstol 1.0e-14, reltol 1.0e-12) on its data. Pair in this job: the working tolerances at θ*, 28.172 s.

| point | seconds | steps per pass | log-density | \|Δ log-density\| | max\|Δg\| | max\|g_ref\| | max\|Δg\|/max\|g_ref\| |
|---|---|---|---|---|---|---|---|
| zero | 11.837 | [4948, 12437] | -5.2106899855e-09 | 5.210e-09 | 7.430e-02 | 4.119e-02 | 1.804e+00 |
| star | 11.268 | [4693, 15441] | -1.0735286208e+08 | 6.091e-01 | 1.323e+06 | 5.249e+09 | 2.521e-04 |
| box1 | 12.729 | [5446, 17944] | -5.4042658018e+09 | 1.130e+01 | 8.880e+06 | 2.288e+11 | 3.882e-05 |
| box2 | 12.073 | [4593, 16245] | -1.9384691566e+08 | 1.005e+00 | 2.510e+06 | 8.131e+09 | 3.087e-04 |
| box3 | 11.852 | [5196, 16248] | -4.1434605572e+07 | 5.611e+00 | 1.949e+07 | 1.596e+10 | 1.221e-03 |

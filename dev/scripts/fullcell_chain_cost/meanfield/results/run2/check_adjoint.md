# KIM-227 `check_adjoint`

- job 21916481 on dave16, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 6671e14684c4b5d399f2256d1ea58b9ede5a9153; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 3, BLAS threads 1, GC threads 4
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

The segment adjoint (adjoint.jl) with the coloured flux Jacobian. Criterion (fixed before any number): at tight tolerances over the first 300.0 s, B = 20 at θ*, max|g_adj − g_dual| ≤ 1.0e-6 · max|g_dual|; 60 s and 120 s reported on the way. Seconds here are under 3 threads sharing the node.

Rebuild pull-back against a dense ForwardDiff Jacobian: 3.327e-15 (tolerance 1e-10; |R| = 347). pass

| block | window (s) | max\|Δg\|/max\|g\| | \|Δ log-density\| | dual (s) | adjoint (s) | adjoint steps fwd/bwd | gated | pass |
|---|---|---|---|---|---|---|---|---|
| GE | 60 | 5.455e-12 | 9.54e-14 | 97.0 | 96.0 | [8887, 5266] | false | true |
| GE | 120 | 3.228e-11 | 6.28e-13 | 230.2 | 34.7 | [11622, 10450] | false | true |
| GE | 300 | 1.861e-10 | 7.76e-12 | 420.7 | 45.1 | [20338, 24389] | true | true |
| MET | 60 | 4.247e-13 | 6.74e-09 | 877.6 | 49.8 | [9146, 5444] | false | true |
| MET | 120 | 1.121e-11 | 1.59e-08 | 155.6 | 22.4 | [11907, 9945] | false | true |
| MET | 300 | 5.388e-11 | 1.88e-07 | 407.2 | 25.1 | [16302, 21043] | true | true |
| BOTH | 60 | 1.423e-12 | 2.00e-09 | 713.1 | 77.0 | [8999, 5965] | false | true |
| BOTH | 120 | 1.007e-11 | 5.49e-09 | 290.4 | 42.3 | [11771, 10126] | false | true |
| BOTH | 300 | 2.947e-11 | 4.81e-08 | 403.0 | 34.5 | [18032, 21685] | true | true |

**PASS**

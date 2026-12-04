# KIM-194 `factor`

- job 22286407 on dave305, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0; ForwardDiff 0.10.39
- InferCell de793f3e792246dcfc6dc83da1c7337dc0a28d95; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 17, BLAS threads 1, GC threads 9
- KIM-195's model and objective, window 0–3150.0 s in minute segments; KIM-185's factor (`/fred/oz022/tkimpson/infercell-kim185-2026-11-26/run/data.jls`) reading the mean field's NTP pools

The pool gradient alone (KIM-228's TX.pool_gradient), 455 genes × 200 cells × 52 windows, at the mean-field pools at θ* (BOTH, B = 6, abstol 1.0e-6, reltol 1.0e-8) and at KIM-185's own pools. Median of 3 interleaved repeats. Post hoc (combined.jl's header). The node's jobs:

```
22286407 tkimpson 64 kim194_factor
```

| pools | workers | median (s) | repeats (s) |
|---|---|---|---|
| mean field | 1 | 79.11 | 67.97, 80.53, 79.11 |
| mean field | 16 | 21.28 | 20.77, 21.28, 22.26 |
| KIM-185 | 1 | 74.59 | 82.70, 74.59, 72.29 |
| KIM-185 | 16 | 21.41 | 19.68, 21.98, 21.41 |

The work the cache leaves, all genes: distinct (window, start count, cap) keys, and Σ (cap + 1) × uniformisation terms over them:

| cells | pools | keys | Σ (cap + 1) × terms |
|---|---|---|---|
| 50 | mean field | 151415 | 1567553736 |
| 50 | KIM-185 | 151415 | 1566935946 |
| 100 | mean field | 178147 | 1859173787 |
| 100 | KIM-185 | 178147 | 1858372863 |
| 200 | mean field | 206049 | 2159959931 |
| 200 | KIM-185 | 206049 | 2158964370 |

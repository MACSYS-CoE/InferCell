# KIM-194 `cells`

- job 22258328 on dave308, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0; ForwardDiff 0.10.39
- InferCell d5bb1561a3c3423730e3def1a117108f6a45eecd; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 17, BLAS threads 1, GC threads 9
- KIM-195's model and objective, window 0–3150.0 s in minute segments; KIM-185's factor (`/fred/oz022/tkimpson/infercell-kim185-2026-11-26/run/data.jls`) reading the mean field's NTP pools

The pool gradient alone (KIM-228's TX.pool_gradient) at the mean-field pools at θ* (BOTH, B = 6, abstol 1.0e-6, reltol 1.0e-8), on the first n cells of KIM-185's 200. Median of 3. The node's jobs:

```
22258328 tkimpson 64 kim194_cells
```

| cells | genes | windows | workers | median (s) | repeats (s) |
|---|---|---|---|---|---|
| 50 | 455 | 52 | 1 | 45.19 | 45.19, 45.15, 45.72 |
| 50 | 455 | 52 | 16 | 14.45 | 14.49, 14.45, 14.22 |
| 100 | 455 | 52 | 1 | 79.49 | 80.95, 79.49, 77.61 |
| 100 | 455 | 52 | 16 | 16.95 | 16.95, 16.90, 18.31 |
| 200 | 455 | 52 | 1 | 76.13 | 73.45, 76.13, 78.84 |
| 200 | 455 | 52 | 16 | 21.59 | 21.44, 22.06, 21.59 |

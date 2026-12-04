# KIM-194 `cells` (SMOKE: a plumbing pass, not a result)

- job 22236304 on dave110, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0; ForwardDiff 0.10.39
- InferCell d5bb1561a3c3423730e3def1a117108f6a45eecd; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 17, BLAS threads 1, GC threads 9
- KIM-195's model and objective, window 0–300.0 s in minute segments; KIM-185's factor (`/fred/oz022/tkimpson/infercell-kim185-2026-11-26/run/data.jls`) reading the mean field's NTP pools

The pool gradient alone (KIM-228's TX.pool_gradient) at the mean-field pools at θ* (BOTH, B = 6, abstol 1.0e-6, reltol 1.0e-8), on the first n cells of KIM-185's 200. Median of 2. The node's jobs:

```
22236304 tkimpson 64 kim194_cells
```

| cells | genes | windows | workers | median (s) | repeats (s) |
|---|---|---|---|---|---|
| 1 | 12 | 5 | 1 | 0.01 | 0.01, 0.01 |
| 1 | 12 | 5 | 16 | 0.01 | 0.02, 0.01 |
| 2 | 12 | 5 | 1 | 0.01 | 0.01, 0.01 |
| 2 | 12 | 5 | 16 | 0.01 | 0.02, 0.01 |
| 3 | 12 | 5 | 1 | 0.02 | 0.02, 0.02 |
| 3 | 12 | 5 | 16 | 0.01 | 0.01, 0.01 |

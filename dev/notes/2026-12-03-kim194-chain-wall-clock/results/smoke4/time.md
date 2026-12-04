# KIM-194 `time` (SMOKE: a plumbing pass, not a result)

- job 22236303 on dave124, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0; ForwardDiff 0.10.39
- InferCell d5bb1561a3c3423730e3def1a117108f6a45eecd; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 17, BLAS threads 1, GC threads 9
- KIM-195's model and objective, window 0–300.0 s in minute segments; KIM-185's factor (`/fred/oz022/tkimpson/infercell-kim185-2026-11-26/run/data.jls`) reading the mean field's NTP pools

BOTH at θ*; mean field at abstol 1.0e-6, reltol 1.0e-8 with the coloured flux Jacobian (8 colours), except KIM-195's duals (its defaults, abstol 1.0e-10, reltol 1.0e-8, chunk 10); factor 12 genes × 3 cells × 5 windows at the mean-field pools. Median of 2 interleaved repeats after a one-minute warm-up. The node's jobs at the start:

```
22236303 tkimpson 64 kim194_time
```

| B | configuration | median (s) | repeats (s) | forward / factor / backward (s) |
|---|---|---|---|---|
| 6 | KIM-195 duals | 24.46 | 24.44, 24.48 |  |
| 6 | adjoint alone | 4.08 | 4.38, 3.77 |  |
| 6 | pool gradient, 1 worker | 0.02 | 0.02, 0.02 |  |
| 6 | pool gradient, 16 workers | 0.02 | 0.02, 0.01 |  |
| 6 | composite adjoint, 1 worker | 3.38 | 3.41, 3.35 | 1.11 / 0.14 / 2.12 |
| 6 | composite adjoint, 16 workers | 3.72 | 3.64, 3.80 | 1.36 / 0.05 / 2.30 |
| 6 | composite duals (one pass of width 6), 16 workers | 5.60 | 5.57, 5.63 |  |
| 6 | density, 1 worker | 1.07 | 1.12, 1.03 |  |
| 6 | density, 16 workers | 0.94 | 0.94, 0.94 |  |
| 20 | KIM-195 duals | 43.92 | 43.84, 44.00 |  |
| 20 | adjoint alone | 3.19 | 3.28, 3.10 |  |
| 20 | pool gradient, 1 worker | 0.02 | 0.02, 0.02 |  |
| 20 | pool gradient, 16 workers | 0.01 | 0.01, 0.00 |  |
| 20 | composite adjoint, 1 worker | 2.79 | 2.82, 2.76 | 1.09 / 0.08 / 1.62 |
| 20 | composite adjoint, 16 workers | 3.10 | 3.11, 3.09 | 1.28 / 0.02 / 1.79 |
| 20 | density, 1 worker | 1.03 | 1.08, 0.98 |  |
| 20 | density, 16 workers | 0.95 | 0.98, 0.93 |  |

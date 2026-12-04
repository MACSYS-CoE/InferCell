# KIM-194 `time`

- job 22258327 on dave305, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0; ForwardDiff 0.10.39
- InferCell d5bb1561a3c3423730e3def1a117108f6a45eecd; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 17, BLAS threads 1, GC threads 9
- KIM-195's model and objective, window 0–3150.0 s in minute segments; KIM-185's factor (`/fred/oz022/tkimpson/infercell-kim185-2026-11-26/run/data.jls`) reading the mean field's NTP pools

BOTH at θ*; mean field at abstol 1.0e-6, reltol 1.0e-8 with the coloured flux Jacobian (8 colours), except KIM-195's duals (its defaults, abstol 1.0e-10, reltol 1.0e-8, chunk 10); factor 455 genes × 200 cells × 52 windows at the mean-field pools. Median of 3 interleaved repeats after a one-minute warm-up. The node's jobs at the start:

```
22258327 tkimpson 64 kim194_time
```

| B | configuration | median (s) | repeats (s) | forward / factor / backward (s) |
|---|---|---|---|---|
| 6 | KIM-195 duals | 261.17 | 261.17, 260.73, 274.31 |  |
| 6 | adjoint alone | 20.44 | 19.15, 20.44, 21.30 |  |
| 6 | pool gradient, 1 worker | 81.15 | 70.45, 81.15, 222.07 |  |
| 6 | pool gradient, 16 workers | 21.07 | 21.07, 19.67, 21.58 |  |
| 6 | composite adjoint, 1 worker | 108.02 | 102.88, 116.43, 108.02 | 6.97 / 86.24 / 14.24 |
| 6 | composite adjoint, 16 workers | 42.51 | 43.84, 42.20, 42.51 | 6.78 / 21.82 / 15.02 |
| 6 | composite duals (one pass of width 6), 16 workers | 73.09 | 73.09, 71.77, 74.25 |  |
| 6 | density, 1 worker | 52.90 | 52.90, 54.31, 49.30 |  |
| 6 | density, 16 workers | 14.56 | 14.56, 14.87, 14.10 |  |
| 20 | KIM-195 duals | 452.36 | 466.07, 452.36, 446.34 |  |
| 20 | adjoint alone | 22.23 | 21.77, 22.23, 22.51 |  |
| 20 | pool gradient, 1 worker | 83.08 | 83.08, 84.86, 77.66 |  |
| 20 | pool gradient, 16 workers | 22.19 | 20.70, 22.19, 22.56 |  |
| 20 | composite adjoint, 1 worker | 113.78 | 113.78, 114.55, 106.76 | 6.19 / 90.71 / 16.58 |
| 20 | composite adjoint, 16 workers | 45.95 | 47.54, 45.95, 43.11 | 6.09 / 22.18 / 18.02 |
| 20 | density, 1 worker | 51.26 | 53.61, 51.26, 51.07 |  |
| 20 | density, 16 workers | 14.14 | 14.50, 14.14, 13.95 |  |

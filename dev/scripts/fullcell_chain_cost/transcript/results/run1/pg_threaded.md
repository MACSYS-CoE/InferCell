# KIM-228: the transcript factor's gradient through its pools, threaded over genes

Commit `059b0be`, job 22002729, on dave128 (AMD EPYC 7543 32-Core Processor), Julia 1.10.5, ForwardDiff 0.10.39, 32 threads, GC threads 17 (sweep 1), BLAS 1 thread(s). SMOKE = false. W tasks pull genes off a shared counter, heaviest first (KIM-185's `over_genes`). At every W the pool gradient and the width-10 pass equal one worker's bit for bit. A full GC ran before each call.

The width-10 pass runs gene by gene here; its sum equals the whole factor's pass to 1.87e-14 (partials, max |Δ| / max |g|) and 2.39e-15 (value).
Check (b) on it: 1.80e-14, worst column 2.69e-13, value 2.99e-16: **PASS**.

| workers | pool gradient, each s | median s | speed-up | width-10 pass, each s | median s | speed-up | ratio wide / pool | GC s pool (median) |
|---|---|---|---|---|---|---|---|---|
| 1 | 51.92, 52.31, 52.10, 52.39, 52.47 | 52.31 | 1.00 | 70.07, 69.06, 69.34 | 69.34 | 1.00 | 1.3 | 4.01 |
| 4 | 14.52, 15.45, 15.42, 14.56, 15.85 | 15.42 | 3.39 | 26.28, 27.64, 26.50 | 26.50 | 2.62 | 1.7 | 2.88 |
| 16 | 6.79, 7.28, 7.15, 7.35, 7.67 | 7.28 | 7.19 | 17.05, 15.57, 17.56 | 17.05 | 4.07 | 2.3 | 2.54 |

Speed-up is against the first row, on the same node in the same job.

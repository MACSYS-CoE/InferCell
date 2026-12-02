# KIM-228: the transcript factor's gradient through its pools, threaded over genes

Commit `ed3677b`, job 22043294, on dave26 (AMD EPYC 7543 32-Core Processor), Julia 1.10.5, ForwardDiff 0.10.39, 32 threads, GC threads 17 (sweep 1), BLAS 1 thread(s). SMOKE = false. W tasks pull genes off a shared counter, heaviest first (KIM-185's `over_genes`). At every W the pool gradient and the width-10 pass equal one worker's bit for bit. A full GC ran before each call.

The width-10 pass runs gene by gene here; its sum equals the whole factor's pass to 1.87e-14 (partials, max |Δ| / max |g|) and 2.39e-15 (value).
Check (b) on it at 16 workers: 1.80e-14, worst column 2.69e-13, value 2.99e-16: **PASS**. Check (c) compares the width-10 pass's value and partials, not only the value (ForwardDiff's `==` compares values).

| workers | pool gradient, each s | median s | speed-up | width-10 pass, each s | median s | speed-up | ratio wide / pool | GC s pool (median) |
|---|---|---|---|---|---|---|---|---|
| 1 | 54.87, 53.58, 55.23, 54.63, 54.31 | 54.63 | 1.00 | 73.93, 71.98, 72.22 | 72.22 | 1.00 | 1.3 | 3.78 |
| 4 | 14.40, 14.24, 14.25, 14.12, 15.53 | 14.25 | 3.83 | 29.36, 26.53, 29.90 | 29.36 | 2.46 | 2.1 | 2.73 |
| 16 | 7.91, 8.32, 8.00, 8.39, 8.48 | 8.32 | 6.57 | 15.45, 17.43, 15.83 | 15.83 | 4.56 | 1.9 | 2.69 |

Speed-up is against the first row, on the same node in the same job.

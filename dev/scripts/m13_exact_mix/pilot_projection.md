# KIM-265 pilot: the exact sampler with the joint move

Report at commit 7f291b2, 2026-12-07T21:16:17.677; KIM-245's check.jl at 1b9e203. Every CPU-h is wall × cores held, as prereg §5 bills it, or sacct where named.

## ref_1 (seed 24510001), sweeps per chain 10, 10, 10, 10

Joint move accepted: k_chg 185 of 200 proposals, k_b 124 of 200.

| coordinate | step (KIM-245) | step (joint) | spread (KIM-245) | spread (joint) | ballistic (joint) | diffusive (joint) |
|---|---|---|---|---|---|---|
| S_JCVISYN3A_0607 | 0.269 | 0.246 | 0.307 | 0.396 | 1.61 | 2.59 |
| S_JCVISYN3A_0779 | 0.212 | 0.248 | 0.397 | 0.425 | 1.71 | 2.94 |
| krnadeg | 0.363 | 0.366 | 0.0673 | 0.0523 | 0.143 | 0.0205 |
| kcatF_R_ENO | 0.0955 | 0.0947 | 0.178 | 0.226 | 2.39 | 5.72 |
| kcatF_R_FBA | 5.25 | 5.25 | 0.813 | 0.907 | 0.173 | 0.0298 |
| k_b | 0.0122 | 0.149 | 0.931 | 0.382 | 2.57 | 6.6 |
| k_chg | 0.0107 | 0.0242 | 1.02 | 1.07 | 44.1 | 1.94e+03 |
| sigma_b | 19.9 | 19.7 | 0.299 | 0.0358 | 0.00181 | 3.29e-06 |

## ref_2 (seed 24510002), sweeps per chain 10, 10, 10, 10

Joint move accepted: k_chg 197 of 200 proposals, k_b 134 of 200.

| coordinate | step (KIM-245) | step (joint) | spread (KIM-245) | spread (joint) | ballistic (joint) | diffusive (joint) |
|---|---|---|---|---|---|---|
| S_JCVISYN3A_0607 | 0.151 | 0.242 | 0.254 | 0.251 | 1.04 | 1.08 |
| S_JCVISYN3A_0779 | 0.231 | 0.217 | 0.279 | 0.29 | 1.34 | 1.78 |
| krnadeg | 0.284 | 0.268 | 0.0577 | 0.147 | 0.547 | 0.3 |
| kcatF_R_ENO | 0.0271 | 0.0305 | 0.144 | 0.227 | 7.46 | 55.6 |
| kcatF_R_FBA | 0.0687 | 0.0775 | 0.225 | 0.186 | 2.4 | 5.77 |
| k_b | 0.00465 | 0.13 | 0.426 | 0.414 | 3.18 | 10.1 |
| k_chg | 0.00067 | 0.0243 | 0.512 | 0.536 | 22.1 | 487 |
| sigma_b | 4.57 | 5.24 | 0.0385 | 0.0428 | 0.00817 | 6.67e-05 |

## ref_3 (seed 24510003), sweeps per chain 10, 10, 10, 10

Joint move accepted: k_chg 138 of 200 proposals, k_b 138 of 200.

| coordinate | step (KIM-245) | step (joint) | spread (KIM-245) | spread (joint) | ballistic (joint) | diffusive (joint) |
|---|---|---|---|---|---|---|
| S_JCVISYN3A_0607 | 0.226 | 0.197 | 0.219 | 0.182 | 0.922 | 0.851 |
| S_JCVISYN3A_0779 | 0.643 | 0.663 | 0.349 | 0.301 | 0.454 | 0.206 |
| krnadeg | 0.252 | 0.246 | 0.124 | 0.333 | 1.35 | 1.83 |
| kcatF_R_ENO | 0.0206 | 0.0207 | 0.0174 | 0.0511 | 2.47 | 6.11 |
| kcatF_R_FBA | 0.0979 | 0.111 | 0.362 | 0.319 | 2.87 | 8.21 |
| k_b | 0.00586 | 0.157 | 0.938 | 0.857 | 5.46 | 29.9 |
| k_chg | 0.000499 | 0.0142 | 0.98 | 0.964 | 67.7 | 4.58e+03 |
| sigma_b | 1.21 | 1.3 | 0.149 | 0.103 | 0.0792 | 0.00628 |

Median CPU-h per sweep: 5.009 over 120 sweeps (KIM-245: 3.704).

## Against the cap

| line | CPU-h |
|---|---|
| R1 (KIM-245's jobs, projected) | 4000 |
| data (KIM-245's jobs) | 12.1 |
| exact, ballistic lower bound | 2681 |
| exact, diffusive | 140384 |
| exact pilot spent (this run) | 624.4 |

**Projection by prereg §5: 6693 CPU-h with the exact lower bound, 144396 with the diffusive projection, against the 12000 cap: UNDER ONLY ON THE LOWER BOUND.** Exact alone: lower bound 2681, diffusive 140384.

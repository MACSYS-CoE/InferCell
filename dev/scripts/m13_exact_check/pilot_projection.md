# KIM-245 pilot projection (prereg §5)

Commit 1b9e203, 2026-12-07T07:03:14.089. Every CPU-h below is sacct's CPUTimeRAW of the named jobs.

## The exact sampler

step: RMS change of x per sweep over every chain's sweeps (start → 1 → … → last). spread: SD over the 4 chains of their last x. ballistic: sweeps per chain to cross the spread at one step a sweep, spread / step (the lower bound the stop reads). diffusive: (spread / step)², for information.

### ref_1 (seed 24510001), sweeps per chain 10, 10, 10, 10

| coordinate | step | spread | ballistic sweeps/chain | diffusive sweeps/chain |
|---|---|---|---|---|
| S_JCVISYN3A_0607 | 0.269 | 0.307 | 1.14 | 1.29 |
| S_JCVISYN3A_0779 | 0.212 | 0.397 | 1.87 | 3.5 |
| krnadeg | 0.363 | 0.0673 | 0.185 | 0.0343 |
| kcatF_R_ENO | 0.0955 | 0.178 | 1.87 | 3.48 |
| kcatF_R_FBA | 5.25 | 0.813 | 0.155 | 0.024 |
| k_b | 0.0122 | 0.931 | 76.5 | 5.85e+03 |
| k_chg | 0.0107 | 1.02 | 95.7 | 9.15e+03 |
| sigma_b | 19.9 | 0.299 | 0.0151 | 0.000227 |

### ref_2 (seed 24510002), sweeps per chain 10, 10, 10, 10

| coordinate | step | spread | ballistic sweeps/chain | diffusive sweeps/chain |
|---|---|---|---|---|
| S_JCVISYN3A_0607 | 0.151 | 0.254 | 1.69 | 2.84 |
| S_JCVISYN3A_0779 | 0.231 | 0.279 | 1.21 | 1.47 |
| krnadeg | 0.284 | 0.0577 | 0.203 | 0.0413 |
| kcatF_R_ENO | 0.0271 | 0.144 | 5.32 | 28.3 |
| kcatF_R_FBA | 0.0687 | 0.225 | 3.28 | 10.7 |
| k_b | 0.00465 | 0.426 | 91.7 | 8.41e+03 |
| k_chg | 0.00067 | 0.512 | 764 | 5.84e+05 |
| sigma_b | 4.57 | 0.0385 | 0.00844 | 7.12e-05 |

### ref_3 (seed 24510003), sweeps per chain 10, 10, 10, 10

| coordinate | step | spread | ballistic sweeps/chain | diffusive sweeps/chain |
|---|---|---|---|---|
| S_JCVISYN3A_0607 | 0.226 | 0.219 | 0.969 | 0.939 |
| S_JCVISYN3A_0779 | 0.643 | 0.349 | 0.543 | 0.295 |
| krnadeg | 0.252 | 0.124 | 0.492 | 0.242 |
| kcatF_R_ENO | 0.0206 | 0.0174 | 0.847 | 0.717 |
| kcatF_R_FBA | 0.0979 | 0.362 | 3.7 | 13.7 |
| k_b | 0.00586 | 0.938 | 160 | 2.56e+04 |
| k_chg | 0.000499 | 0.98 | 1.96e+03 | 3.85e+06 |
| sigma_b | 1.21 | 0.149 | 0.123 | 0.015 |

Median CPU-h per sweep (wall × cores held): 3.704, over 120 sweeps.

## R1's cost pilot

| fit | arm | prep CPU-h | chains CPU-h | total | jobs |
|---|---|---|---|---|---|
| sbc_1 | ca | 13.19 | 20.89 | 34.07 | 22330461, 22330462, 22330463 |
| sbc_2 | ca | 5.98 | 34.75 | 40.73 | 22330468, 22330469, 22330470 |
| sbc_1 | pm | 13.56 | 14.53 | 28.09 | 22330464, 22330465, 22330466 |
| sbc_2 | pm | 5.91 | 36.13 | 42.04 | 22330471, 22330472, 22330473 |

Mean CPU-h: prep CA 9.58, PM 9.74; a chain CA 13.91, PM 12.67. R1 in all (50 SBC fits per arm at 2 chains, 3 reference fits at 4): 4000 CPU-h.

## Against the cap

| line | CPU-h |
|---|---|
| R1 (projected) | 4000 |
| exact, ballistic lower bound | 41822 |
| exact, diffusive (information) | 65870708 |
| data built so far | 12.1 |
| exact pilot spent | 471.1 |

**Projection: 45834 CPU-h with the exact lower bound, 65874720 with the diffusive projection, against the 12000 cap: OVER.** The run stops here and goes to Tom (prereg §5).

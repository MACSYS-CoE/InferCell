# KIM-58 prior predictive: pilot set, 20 draws × 5 cells

Outdir `/fred/oz022/tkimpson/infercell-kim58-pilot-2026-11-29`. Draw-level only; nothing per constant (prereg §5).

Task metas checked against COMMIT and the syn3a-ensemble pin: 140, mismatches 0.

## Width g1.05

- Cell rows 100 of 100; errors 0, ODE failures 0, sa0_ok false 0, stop_ok false 0, duplicate rows 0.
- Draws 20: ranked 20, dropped 0; censored 0 (0.0% of ranked; more than 10% at the default width sends §4 to ranks).
- Ranked draws with 3 or fewer healthy cells (prereg Amendment 1, item 1): 1.
- T (min, 5%, median, 95%, max) over ranked draws: 93.0, 93.0, 98.5, 107.0, 108.0
- T at the 120-min cut, over the draws ranked in that window (a censored draw is 120): 93.0, 93.0, 98.5, 107.0, 108.0
- Completion fraction per draw: 0.400, 0.780, 1.000, 1.000, 1.000
- Wall s per cell (min, 5%, median, 95%, max): 26.4, 38.6, 51.5, 55.6, 56.6
- CME events per cell: 48121000, 77242636, 141166694, 156266230, 164981285
- Sum of cell wall times: 1.39 h.

## Width g1.1

- Cell rows 100 of 100; errors 0, ODE failures 2, sa0_ok false 0, stop_ok false 0, duplicate rows 0.
- Draws 20: ranked 20, dropped 0; censored 0 (0.0% of ranked; more than 10% at the default width sends §4 to ranks).
- Ranked draws with 3 or fewer healthy cells (prereg Amendment 1, item 1): 5.
- T (min, 5%, median, 95%, max) over ranked draws: 92.0, 92.0, 100.5, 115.4, 123.0
- T at the 120-min cut, over the draws ranked in that window (a censored draw is 120): 92.0, 92.0, 100.5, 115.2, 120.0
- Completion fraction per draw: 0.200, 0.200, 0.900, 1.000, 1.000
- Wall s per cell (min, 5%, median, 95%, max): 20.7, 29.0, 49.2, 56.9, 59.4
- CME events per cell: 29778833, 49009045, 129837474, 156477323, 171385474
- Sum of cell wall times: 1.33 h.

## Width g1.2

- Cell rows 100 of 100; errors 0, ODE failures 4, sa0_ok false 0, stop_ok false 0, duplicate rows 0.
- Draws 20: ranked 18, dropped {'no healthy cell': 2}; censored 0 (0.0% of ranked; more than 10% at the default width sends §4 to ranks).
- Ranked draws with 3 or fewer healthy cells (prereg Amendment 1, item 1): 9.
- T (min, 5%, median, 95%, max) over ranked draws: 90.0, 92.5, 103.0, 122.4, 125.0
- T at the 120-min cut, over the draws ranked in that window (a censored draw is 120): 90.0, 92.5, 103.0, 120.0, 120.0
- Completion fraction per draw: 0.000, 0.000, 0.600, 1.000, 1.000
- Wall s per cell (min, 5%, median, 95%, max): 9.7, 12.9, 47.7, 56.2, 60.8
- CME events per cell: 3456154, 4998394, 104282784, 154794264, 166384602
- Sum of cell wall times: 1.17 h.

## Width g1.3

- Cell rows 100 of 100; errors 0, ODE failures 10, sa0_ok false 0, stop_ok false 0, duplicate rows 0.
- Draws 20: ranked 16, dropped {'no healthy cell': 4}; censored 0 (0.0% of ranked; more than 10% at the default width sends §4 to ranks).
- Ranked draws with 3 or fewer healthy cells (prereg Amendment 1, item 1): 4.
- T (min, 5%, median, 95%, max) over ranked draws: 98.0, 98.8, 121.5, 151.8, 163.0
- T at the 120-min cut, over the draws ranked in that window (a censored draw is 120): 98.0, 98.8, 120.0, 120.0, 120.0
- Completion fraction per draw: 0.000, 0.000, 0.800, 1.000, 1.000
- Wall s per cell (min, 5%, median, 95%, max): 14.4, 18.1, 44.9, 60.5, 73.8
- CME events per cell: 7813249, 21058756, 79897979, 145281037, 162079386
- Sum of cell wall times: 1.20 h.

## Width g1.5

- Cell rows 100 of 100; errors 0, ODE failures 7, sa0_ok false 0, stop_ok false 0, duplicate rows 0.
- Draws 20: ranked 9, dropped {'no healthy cell': 11}; censored 0 (0.0% of ranked; more than 10% at the default width sends §4 to ranks).
- Ranked draws with 3 or fewer healthy cells (prereg Amendment 1, item 1): 6.
- T (min, 5%, median, 95%, max) over ranked draws: 78.0, 86.8, 115.0, 158.8, 170.0
- T at the 120-min cut, over the draws ranked in that window (a censored draw is 120): 78.0, 86.8, 115.0, 120.0, 120.0
- Completion fraction per draw: 0.000, 0.000, 0.000, 0.810, 1.000
- Wall s per cell (min, 5%, median, 95%, max): 1.5, 2.7, 30.2, 44.5, 58.8
- CME events per cell: 823677, 1181729, 28677658, 108840718, 118625483
- Sum of cell wall times: 0.76 h.

## Width ode2

- Cell rows 100 of 100; errors 0, ODE failures 16, sa0_ok false 0, stop_ok false 0, duplicate rows 0.
- Draws 20: ranked 4, dropped {'no healthy cell': 16}; censored 0 (0.0% of ranked; more than 10% at the default width sends §4 to ranks).
- Ranked draws with 3 or fewer healthy cells (prereg Amendment 1, item 1): 2.
- T (min, 5%, median, 95%, max) over ranked draws: 100.0, 101.2, 119.0, 157.2, 162.0
- T at the 120-min cut, over the draws ranked in that window (a censored draw is 120): 100.0, 101.2, 114.0, 120.0, 120.0
- Completion fraction per draw: 0.000, 0.000, 0.000, 1.000, 1.000
- Wall s per cell (min, 5%, median, 95%, max): 1.1, 1.8, 9.0, 49.7, 59.7
- CME events per cell: 68874, 554711, 4735458, 86171234, 100162530
- Sum of cell wall times: 0.41 h.

## Width cme2

- Cell rows 100 of 100; errors 0, ODE failures 11, sa0_ok false 0, stop_ok false 0, duplicate rows 0.
- Draws 20: ranked 11, dropped {'no healthy cell': 9}; censored 0 (0.0% of ranked; more than 10% at the default width sends §4 to ranks).
- Ranked draws with 3 or fewer healthy cells (prereg Amendment 1, item 1): 6.
- T (min, 5%, median, 95%, max) over ranked draws: 83.0, 87.0, 136.0, 165.0, 168.0
- T at the 120-min cut, over the draws ranked in that window (a censored draw is 120): 83.0, 87.0, 120.0, 120.0, 120.0
- Completion fraction per draw: 0.000, 0.000, 0.200, 1.000, 1.000
- Wall s per cell (min, 5%, median, 95%, max): 5.0, 10.8, 32.6, 50.3, 52.5
- CME events per cell: 3711725, 4380121, 27990544, 136806986, 152335607
- Sum of cell wall times: 0.90 h.

## The width rule (Decision log 2026-11-29, "gSD 2 kills most cells…")

A step passes if at least 80% of its draws keep a healthy cell and at least half of its cells are healthy. The default width is the largest gSD on the ladder that passes. ode2 and cme2 are the module split, a diagnostic only.

| width | draws with a healthy cell | healthy cells | passes |
|---|---|---|---|
| g1.05 | 20 of 20 | 91 of 100 | yes |
| g1.1 | 20 of 20 | 78 of 100 | yes |
| g1.2 | 18 of 20 | 58 of 100 | yes |
| g1.3 | 16 of 20 | 65 of 100 | yes |
| g1.5 | 9 of 20 | 26 of 100 | no |
| ode2 | 4 of 20 | 14 of 100 | no |
| cme2 | 11 of 20 | 37 of 100 | no |

Default width by the rule: gSD 1.3.

## Cost (sacct, allocated CPU-h)

| job | id | allocations | CPU-h | peak MaxRSS (GB) | states |
|---|---|---|---|---|---|
| precompile | 21917267 | 1 | 0.02 | 0.57 | COMPLETED:1 |
| draws_pilot | 21917268 | 1 | 0.00 | 0.00 | COMPLETED:1 |
| draws_rerun_pilot | 21917269 | 1 | 0.00 | 0.00 | COMPLETED:1 |
| check_draws | 21917270 | 1 | 0.01 | 0.00 | COMPLETED:1 |
| task_pilot_g1.05 | 21917271 | 20 | 1.71 | 0.83 | COMPLETED:20 |
| task_pilot_g1.1 | 21917272 | 20 | 1.66 | 0.83 | COMPLETED:20 |
| task_pilot_g1.2 | 21917273 | 20 | 1.49 | 0.80 | COMPLETED:20 |
| task_pilot_g1.3 | 21917274 | 20 | 1.52 | 0.82 | COMPLETED:20 |
| task_pilot_g1.5 | 21917275 | 20 | 1.04 | 0.81 | COMPLETED:20 |
| task_pilot_ode2 | 21917276 | 20 | 0.70 | 0.80 | COMPLETED:20 |
| task_pilot_cme2 | 21917277 | 20 | 1.20 | 0.82 | COMPLETED:20 |

Total: 9.36 CPU-h.

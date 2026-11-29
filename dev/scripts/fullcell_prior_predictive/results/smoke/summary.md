# KIM-58 prior predictive: smoke set, 10 draws × 5 cells

Outdir `/fred/oz022/tkimpson/infercell-kim58-smoke-2026-11-29`. Draw-level only; nothing per constant (prereg §5).

Task metas checked against COMMIT and the syn3a-ensemble pin: 30, mismatches 0.

## Width half

- Cell rows 50 of 50; errors 0, ODE failures 12, sa0_ok false 0, stop_ok false 0, duplicate rows 0.
- Draws 10: ranked 6, dropped {'no healthy cell': 4}; censored 0 (0.0% of ranked; more than 10% at the default width sends §4 to ranks).
- Ranked draws with 3 or fewer healthy cells (prereg Amendment 1, item 1): 3.
- T (min, 5%, median, 95%, max) over ranked draws: 109.0, 110.8, 121.5, 147.5, 154.0
- T at the 120-min cut, over the draws ranked in that window (a censored draw is 120): 109.0, 110.8, 119.0, 120.0, 120.0
- Completion fraction per draw: 0.000, 0.000, 0.300, 0.910, 1.000
- Wall s per cell (min, 5%, median, 95%, max): 1.6, 2.3, 32.7, 59.5, 62.3
- CME events per cell: 940122, 1037765, 45971219, 169532560, 197892460
- Sum of cell wall times: 0.41 h.

## Width default

- Cell rows 50 of 50; errors 0, ODE failures 14, sa0_ok false 0, stop_ok false 0, duplicate rows 0.
- Draws 10: ranked 1, dropped {'no healthy cell': 9}; censored 0 (0.0% of ranked; more than 10% at the default width sends §4 to ranks).
- Ranked draws with 3 or fewer healthy cells (prereg Amendment 1, item 1): 0.
- T (min, 5%, median, 95%, max) over ranked draws: 141.0, 141.0, 141.0, 141.0, 141.0
- T at the 120-min cut, over the draws ranked in that window (a censored draw is 120): 120.0, 120.0, 120.0, 120.0, 120.0
- Completion fraction per draw: 0.000, 0.000, 0.000, 0.440, 0.800
- Wall s per cell (min, 5%, median, 95%, max): 0.9, 1.2, 13.6, 41.0, 42.1
- CME events per cell: 485261, 538696, 5750114, 51616652, 55090029
- Sum of cell wall times: 0.23 h.

## Width double

- Cell rows 50 of 50; errors 0, ODE failures 29, sa0_ok false 0, stop_ok false 0, duplicate rows 0.
- Draws 10: none ranked; dropped {'no healthy cell': 10}.
- Ranked draws with 3 or fewer healthy cells (prereg Amendment 1, item 1): 0.
- T (min, 5%, median, 95%, max) over ranked draws: , , , , 
- T at the 120-min cut, over the draws ranked in that window (a censored draw is 120): , , , , 
- Completion fraction per draw: 0.000, 0.000, 0.000, 0.000, 0.000
- Wall s per cell (min, 5%, median, 95%, max): 0.4, 0.4, 1.6, 25.0, 27.8
- CME events per cell: 31200, 45712, 761466, 16465848, 19486887
- Sum of cell wall times: 0.09 h.

## Cost (sacct, allocated CPU-h)

| job | id | allocations | CPU-h | peak MaxRSS (GB) | states |
|---|---|---|---|---|---|
| precompile | 21914334 | 1 | 0.05 | 0.55 | COMPLETED:1 |
| draws_smoke | 21914335 | 1 | 0.00 | 0.00 | COMPLETED:1 |
| draws_rerun_smoke | 21914336 | 1 | 0.00 | 0.00 | COMPLETED:1 |
| check | 21914337 | 1 | 0.24 | 0.79 | COMPLETED:1 |
| task_smoke_half | 21914338 | 10 | 0.55 | 0.79 | COMPLETED:10 |
| task_smoke_default | 21914339 | 10 | 0.38 | 0.69 | COMPLETED:10 |
| task_smoke_double | 21914340 | 10 | 0.25 | 0.82 | COMPLETED:10 |

Total: 1.47 CPU-h.

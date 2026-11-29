# KIM-58 prior predictive: production set, 1000 draws × 100 cells

Outdir `/fred/oz022/tkimpson/infercell-kim58-2026-11-29`. Draw-level only; nothing per constant (prereg §5).

Task metas checked against COMMIT and the syn3a-ensemble pin: 3000, mismatches 0.

## Width half

- Cell rows 100000 of 100000; errors 0, ODE failures 2738, sa0_ok false 0, stop_ok false 0, duplicate rows 0.
- Draws 1000: ranked 989, dropped {'no healthy cell': 11}; censored 0 (0.0% of ranked; more than 10% at the default width sends §4 to ranks).
- Ranked draws with 3 or fewer healthy cells (prereg Amendment 1, item 1): 13.
- T (min, 5%, median, 95%, max) over ranked draws: 85.0, 91.0, 103.0, 123.6, 163.0
- T at the 120-min cut, over the draws ranked in that window (a censored draw is 120): 85.0, 91.0, 103.0, 120.0, 120.0
- Completion fraction per draw: 0.000, 0.170, 0.800, 0.980, 1.000
- Wall s per cell (min, 5%, median, 95%, max): 3.4, 18.7, 46.6, 55.1, 178.2
- CME events per cell: 3322861, 26987524, 126078422, 159482096, 207532707
- Sum of cell wall times: 1213.51 h.

## Width default

- Cell rows 100000 of 100000; errors 0, ODE failures 8144, sa0_ok false 0, stop_ok false 0, duplicate rows 0.
- Draws 1000: ranked 836, dropped {'no healthy cell': 164}; censored 4 (0.5% of ranked; more than 10% at the default width sends §4 to ranks).
- Ranked draws with 3 or fewer healthy cells (prereg Amendment 1, item 1): 56.
- T (min, 5%, median, 95%, max) over ranked draws: 75.0, 91.0, 112.0, 150.0, 180.0
- T at the 120-min cut, over the draws ranked in that window (a censored draw is 120): 75.0, 91.0, 113.0, 120.0, 120.0
- Completion fraction per draw: 0.000, 0.000, 0.500, 0.990, 1.000
- Wall s per cell (min, 5%, median, 95%, max): 1.5, 8.7, 40.1, 55.9, 82.3
- CME events per cell: 1140696, 4378494, 73744682, 153214619, 215920076
- Sum of cell wall times: 972.71 h.

## Width double

- Cell rows 100000 of 100000; errors 1, ODE failures 18694, sa0_ok false 0, stop_ok false 0, duplicate rows 0.
- Draws 1000: ranked 417, dropped {'no healthy cell': 583}; censored 46 (11.0% of ranked; more than 10% at the default width sends §4 to ranks).
- Ranked draws with 3 or fewer healthy cells (prereg Amendment 1, item 1): 68.
- T (min, 5%, median, 95%, max) over ranked draws: 68.0, 90.0, 135.0, 180.0, 180.0
- T at the 120-min cut, over the draws ranked in that window (a censored draw is 120): 68.0, 90.0, 120.0, 120.0, 120.0
- Completion fraction per draw: 0.000, 0.000, 0.000, 0.930, 1.000
- Wall s per cell (min, 5%, median, 95%, max): 0.5, 1.7, 22.4, 54.2, 180.5
- CME events per cell: 99480, 1212196, 10266326, 120224843, 256356039
- Sum of cell wall times: 670.97 h.

## Cost (sacct, allocated CPU-h)

| job | id | allocations | CPU-h | peak MaxRSS (GB) | states |
|---|---|---|---|---|---|
| precompile | 21917812 | 1 | 0.01 | 0.54 | COMPLETED:1 |
| draws_production | 21917813 | 1 | 0.00 | 0.00 | COMPLETED:1 |
| draws_rerun_production | 21917814 | 1 | 0.00 | 0.00 | COMPLETED:1 |
| check_draws | 21917815 | 1 | 0.00 | 0.00 | COMPLETED:1 |
| task_production_default | 21917816 | 1000 | 987.22 | 0.84 | COMPLETED:1000 |
| task_production_half | 21917817 | 1000 | 1229.51 | 0.85 | COMPLETED:1000 |
| task_production_double | 21917818 | 1000 | 687.27 | 0.85 | COMPLETED:1000 |

Total: 2904.02 CPU-h.

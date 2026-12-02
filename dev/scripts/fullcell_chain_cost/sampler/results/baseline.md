# KIM-229 arm 0: KIM-92's diagonal warm metric, as it ran

Commit `9e1cf9e`, job 22025388. Read from `/fred/oz022/tkimpson/infercell-kim92-archive-2026-11-17` (chains and extensions, jobs 20660933+20968974, 20660934+20968975, 20660935+20968976, 20660936+20968977); no model is evaluated.

Stan's windowed schedule fixes the warm-up at 200 iterations: the metric is re-estimated at the window ends and the step size's dual averaging restarts there, so the step size alone has no earlier settling point.

| chain | warm-up steps (iterations 1–200) | numerical errors in warm-up | max depth in warm-up | adapted step size | kept steps per draw (201–600) |
|---|---|---|---|---|---|
| 1 | 2761 | 9 | 7 | 0.3742 | 13.58 |
| 2 | 3333 | 11 | 7 | 0.3205 | 14.76 |
| 3 | 3410 | 12 | 9 | 0.3447 | 13.82 |
| 4 | 3780 | 6 | 10 | 0.3236 | 14.82 |

The initial step-size search spent gradients no iteration records. Each chain started at 1.6, 1.6, 3.2, 1.6, exactly 0.1·2ʲ, which means AdvancedHMC 0.8.3's bisection never moved (see `search_bounds`): 61–107, 61–107, 62–108, 61–107 gradients per chain, deduced, not counted below.

By truncation of the kept draws (4 chains): serial steps = max over chains of (warm-up + kept to n).

| n per chain | min bulk ESS | max R̂ | serial steps | total steps |
|---|---|---|---|---|
| 5 | NaN | 1.8508 | 3855 | 13560 |
| 10 | 38.0 | 1.2274 | 3930 | 13828 |
| 15 | 67.4 | 1.2044 | 4005 | 14120 |
| 20 | 85.6 | 1.1816 | 4080 | 14396 |
| 25 (ESS ≥ 100) | 133.7 | 1.1343 | 4155 | 14688 |
| 30 | 154.4 | 1.0883 | 4230 | 14972 |
| 35 | 186.1 | 1.0770 | 4305 | 15256 |
| 40 | 196.0 | 1.0685 | 4380 | 15532 |
| 45 | 226.2 | 1.0995 | 4455 | 15816 |
| 50 | 152.2 | 1.1221 | 4530 | 16108 |
| 55 | 322.7 | 1.1258 | 4605 | 16400 |
| 60 | 383.5 | 1.0999 | 4680 | 16676 |
| 65 | 291.2 | 1.0614 | 4755 | 16968 |
| 70 | 263.1 | 1.0787 | 4830 | 17244 |
| 75 | 338.1 | 1.0695 | 4905 | 17520 |
| 80 | 445.9 | 1.0678 | 4980 | 17804 |
| 85 | 494.1 | 1.0877 | 5055 | 18088 |
| 90 | 499.1 | 1.0974 | 5130 | 18372 |
| 95 | 520.1 | 1.0864 | 5205 | 18688 |
| 100 | 549.0 | 1.0628 | 5280 | 18988 |
| 200 | 1190.7 | 1.0284 | 6740 | 24580 |
| 300 | 1832.0 | 1.0093 | 8224 | 30348 |
| 400 | 2301.6 | 1.0102 | 9708 | 36076 |

First n with min bulk ESS ≥ 100: 25 (serial steps 4155). With R̂ ≤ 1.02 as well: 220 (serial steps 7040).

## 1. Time to minute 105, one core (s)
| procid | InferCell | SpeedyCell (same job) | ratio | InferCell status | t_SA2 IC / SC | t_short IC / SC |
|---|---|---|---|---|---|---|
| 1 | 47.64 | 50.35 | 0.95 | ok | 102 / 102 | -1 / -1 |
| 3 | 46.16 | 49.01 | 0.94 | ok | 96 / 96 | -1 / -1 |
| 5 | 44.20 | 52.01 | 0.85 | ok | 92 / 92 | -1 / -1 |
median: InferCell 46.16 s, SpeedyCell 50.35 s (ratio of medians 0.92); line 120 s: PASS
SpeedyCell, the other procids of its run (not read): 2: 28.55 s, 4: 34.40 s

## 2. InferCell per cell: allocation, GC and time split (s)
| procid | GiB allocated | GC | CME loop | ODE solve | ODE setup | rest of hook | rate rebuild | record |
|---|---|---|---|---|---|---|---|---|
| 1 | 1.74 | 0.29 | 28.880 | 18.420 | 0.314 | 0.010 | 0.016 | 0.001 |
| 3 | 1.75 | 0.07 | 27.341 | 18.508 | 0.282 | 0.009 | 0.016 | 0.000 |
| 5 | 1.74 | 0.07 | 26.909 | 17.003 | 0.263 | 0.010 | 0.015 | 0.000 |
SpeedyCell procid 1 split (to minute 105): CME 31.597, ODE 18.266, ODE setup 0.444, rest of hook 0.009, rebuild 0.037
SpeedyCell procid 3 split (to minute 105): CME 29.852, ODE 18.466, ODE setup 0.653, rest of hook 0.009, rebuild 0.030
SpeedyCell procid 5 split (to minute 105): CME 32.479, ODE 18.971, ODE setup 0.513, rest of hook 0.010, rebuild 0.032

## 3. The five summaries at minute 105
| summary | InferCell 1 / 3 / 5 | SpeedyCell 1 / 3 / 5 (port_minutes_cycle.csv) | SpeedyCell seed 1: median [5%, 95%] (range) | seed 2 | both (400 cells) |
|---|---|---|---|---|---|
| CellV | 670 / 670 / 670 | 670 / 670 / 670 | 670 [670, 670] (586–670) | 670 [670, 670] (609–670) | 670 [670, 670] (586–670) |
| CellSA | 1032576 / 1063974 / 1090519 | 1032576 / 1063974 / 1090519 | 1041306 [827633, 1094354] (729203–1145582) | 1044689 [832440, 1104071] (748394–1142899) | 1042896 [828829, 1101203] (729203–1145582) |
| M_pep_c | 59362 / 1413 / 16435 | 59362 / 1413 / 16435 | 1256 [0, 33292] (0–76692) | 1358 [0, 37242] (0–66258) | 1296 [0, 36414] (0–76692) |
| genes_total | 1193 / 1423 / 986 | 1193 / 1423 / 986 | 1126 [858, 1446] (781–1746) | 1152 [891, 1501] (792–1593) | 1133 [872, 1486] (781–1746) |
| agg_ATP | 1410541 / 296316 / 1756248 | 1410541 / 296316 / 1756248 | 645724 [23927, 1693751] (0–2100057) | 621958 [28562, 1484591] (0–2120574) | 638372 [25374, 1632354] (0–2120574) |
SpeedyCell in this job equals port_minutes_cycle.csv (CellSA, CellV, hooks, events; procids 1, 3, 5; minutes 0-105): True
InferCell equals port_minutes_cycle.csv (CellSA, CellV, hooks, events, M_pep_c, genes_total, agg_ATP; procids 1, 3, 5; minutes 0-105): True

## 4. Minute by minute against SpeedyCell's same cells (same job)
procid 1: identical through minute 105 (all); events to minute 105 IC 159986206 vs SC 159986206 (ratio 1.0000); hooks 6195 vs 6195; max |rel diff| per minute: CellSA 0.0000, events 0.0000
procid 3: identical through minute 105 (all); events to minute 105 IC 148917920 vs SC 148917920 (ratio 1.0000); hooks 6195 vs 6195; max |rel diff| per minute: CellSA 0.0000, events 0.0000
procid 5: identical through minute 105 (all); events to minute 105 IC 149267645 vs SC 149267645 (ratio 1.0000); hooks 6195 vs 6195; max |rel diff| per minute: CellSA 0.0000, events 0.0000

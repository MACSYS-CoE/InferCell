# KIM-186 synthetic pilot: the sparse case at N = 836, 50 realisations (seeds 20261200 + r; B = 200, 200 permutations)

| true S | mean estimate | SD over realisations | mean bootstrap SE | share within 2 SE |
|---|---|---|---|---|
| 0.38 | 0.3692 | 0.0345 | 0.0337 | 0.96 |
| 0.27 | 0.2577 | 0.0290 | 0.0323 | 0.98 |
| 0.20 | 0.1954 | 0.0310 | 0.0303 | 0.94 |
| 0.10 | 0.1024 | 0.0246 | 0.0259 | 0.94 |
| 0.05 | 0.0458 | 0.0175 | 0.0215 | 0.98 |

- top-3 sum: mean 0.8223, SD 0.0490 (truth 0.85; distance from 0.80 in SDs: 1.0)
- threshold c: mean 0.0468
- block size: [0, 0, 34, 11, 5, 0] (counts of 1:6)
- tie at the edge in 16 of 50
- block exactly the top 3: 34 of 50; all 5 within 2 SE: 41 of 50
- full sparse criterion passed in 29 of 50

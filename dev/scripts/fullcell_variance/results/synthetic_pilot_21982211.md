# KIM-186 synthetic pilot: the sparse case at N = 836, 100 realisations (seeds 20261200 + r; B = 200, 200 permutations)

True S: [0.36, 0.3, 0.24, 0.08, 0.02]; expected block: the top 3.

| true S | mean estimate | SD over realisations | mean bootstrap SE | share within 2 SE |
|---|---|---|---|---|
| 0.36 | 0.3524 | 0.0360 | 0.0337 | 0.95 |
| 0.30 | 0.2934 | 0.0305 | 0.0330 | 0.97 |
| 0.24 | 0.2381 | 0.0293 | 0.0316 | 0.94 |
| 0.08 | 0.0781 | 0.0215 | 0.0243 | 0.96 |
| 0.02 | 0.0209 | 0.0143 | 0.0189 | 0.99 |

- top-3 sum: mean 0.8840, SD 0.0558 (truth 0.90; distance from 0.80 in SDs: 1.8; the top 2's truth 0.66 is 2.5 SDs below)
- threshold c: mean 0.0469
- block size: [0, 0, 95, 5, 0, 0] (counts of 1:6)
- tie at the edge in 2 of 100
- block exactly the top 3: 95 of 100; all 5 within 2 SE: 82 of 100
- full sparse criterion passed in 80 of 100

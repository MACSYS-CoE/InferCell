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
- block exactly the top 3: 95 of 100; all 5 within 2 SE: 82 of 100
- threshold c: mean 0.0469
- block size: [0, 0, 95, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0] (counts of 1:30)
- tie at the edge in 2 of 100
- sparse criterion passed in 80 of 100

Module shares, 90% normal intervals (point ± 1.645 SE):

| module | truth | sum S: mean | SD | mean SE | 90% covers | sum L: mean | SD | mean SE | 90% covers |
|---|---|---|---|---|---|---|---|---|---|
| ode_central_aa | 0.360 | 0.3475 | 0.1663 | 1.1101 | 1.00 | 0.3600 | 0.0592 | 0.0726 | 0.96 |
| ode_nucleotide | 0.300 | 0.2738 | 0.1509 | 0.8559 | 1.00 | 0.2975 | 0.0424 | 0.0646 | 0.97 |
| ode_lipid | 0.240 | 0.2422 | 0.0903 | 0.3136 | 1.00 | 0.2443 | 0.0334 | 0.0451 | 0.97 |
| ode_transport_other | 0.080 | 0.0938 | 0.0852 | 0.3719 | 1.00 | 0.0808 | 0.0278 | 0.0413 | 0.99 |
| cme_gene_expression | 0.020 | 0.0177 | 0.0436 | 0.1097 | 1.00 | 0.0198 | 0.0131 | 0.0201 | 0.99 |
| cme_replication | 0.000 | -0.0015 | 0.0245 | 0.0508 | 1.00 | 0.0010 | 0.0064 | 0.0099 | 0.98 |

- all 12 module intervals cover in 87 of 100

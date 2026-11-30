# KIM-186 synthetic pilot: the diffuse case at N = 836, 100 realisations (seeds 20261400 + r; B = 200, 200 permutations)

- zero-truth constants eligible: [97, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0] (counts of 0:10)
- threshold c: mean 0.0470
- block size: [0, 0, 0, 5, 91, 3, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0] (counts of 1:30)
- tie at the edge in 0 of 100
- diffuse criterion passed in 100 of 100

Module shares, 90% normal intervals (point ± 1.645 SE):

| module | truth | sum S: mean | SD | mean SE | 90% covers | sum L: mean | SD | mean SE | 90% covers |
|---|---|---|---|---|---|---|---|---|---|
| ode_central_aa | 0.180 | 0.1764 | 0.1611 | 1.1858 | 1.00 | 0.1858 | 0.0464 | 0.0709 | 0.98 |
| ode_nucleotide | 0.160 | 0.1654 | 0.1633 | 0.9113 | 1.00 | 0.1665 | 0.0401 | 0.0637 | 0.99 |
| ode_lipid | 0.140 | 0.1296 | 0.0867 | 0.3302 | 1.00 | 0.1328 | 0.0312 | 0.0413 | 0.97 |
| ode_transport_other | 0.120 | 0.1341 | 0.0954 | 0.3926 | 1.00 | 0.1219 | 0.0310 | 0.0434 | 0.98 |
| cme_gene_expression | 0.100 | 0.1002 | 0.0541 | 0.1144 | 1.00 | 0.0995 | 0.0256 | 0.0279 | 0.94 |
| cme_replication | 0.000 | 0.0016 | 0.0272 | 0.0514 | 1.00 | -0.0003 | 0.0059 | 0.0102 | 1.00 |

- all 12 module intervals cover in 86 of 100

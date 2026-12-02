# KIM-186 synthetic check (prereg/kim-180 §5, Amendment 1 item 6)

Measured at the default width (vd_default.csv): 836 ranked draws, Var(T) − mean(v_d) = 277.686, mean v_d 53.908. Inputs iid N(0, s²), s = ln 1.3. Bootstrap B = 1000 and 1000 permutations, seed 20261128.

### sparse, N = 836

- V = 306.716 (target 277.686), threshold c = 0.0461, eligible 3, block ["PGI.KmSub1", "GLYK.KmSub1", "ADPT.KmSub1"], k = 3, capped false, sum 0.926, shortfall 0.000
- PGI.KmSub1: true S 0.40, estimate 0.4044, SE 0.0324, within 2.576 SE: true
- ADPT.KmSub1: true S 0.29, estimate 0.2571, SE 0.0364, within 2.576 SE: true
- GLYK.KmSub1: true S 0.22, estimate 0.2641, SE 0.0299, within 2.576 SE: true
- GLCpts0.Const1: true S 0.07, estimate 0.0367, SE 0.0202, within 2.576 SE: true
- MinCell_restart.py:1483:72: true S 0.02, estimate 0.0049, SE 0.0176, within 2.576 SE: true
- block inside the 5: true; block is the top 3: true
- tie at the edge: (tested = false,)
- linear residual 1 − ΣL: -0.057 (SE 0.108)
- **PASS**; summed-L module intervals all cover: true

| module | estimator | truth | estimate | SE (90% joint interval) | covers |
|---|---|---|---|---|---|
| ode_central_aa | sum S | 0.400 | 0.342 | 1.058 (-2.191, 2.875) | yes (not judged) |
| ode_central_aa | sum L | 0.400 | 0.408 | 0.069 (0.243, 0.573) | yes |
| ode_nucleotide | sum S | 0.290 | 0.263 | 0.812 (-1.680, 2.205) | yes (not judged) |
| ode_nucleotide | sum L | 0.290 | 0.338 | 0.069 (0.174, 0.502) | yes |
| ode_lipid | sum S | 0.220 | 0.279 | 0.302 (-0.445, 1.003) | yes (not judged) |
| ode_lipid | sum L | 0.220 | 0.288 | 0.041 (0.191, 0.386) | yes |
| ode_transport_other | sum S | 0.070 | 0.156 | 0.371 (-0.732, 1.043) | yes (not judged) |
| ode_transport_other | sum L | 0.070 | 0.020 | 0.035 (-0.064, 0.104) | yes |
| cme_gene_expression | sum S | 0.020 | 0.051 | 0.114 (-0.221, 0.323) | yes (not judged) |
| cme_gene_expression | sum L | 0.020 | 0.003 | 0.017 (-0.038, 0.045) | yes |
| cme_replication | sum S | 0.000 | -0.014 | 0.048 (-0.129, 0.101) | yes (not judged) |
| cme_replication | sum L | 0.000 | -0.001 | 0.009 (-0.023, 0.022) | yes |

### diffuse, N = 836

- V = 293.167 (target 277.686), threshold c = 0.0472, eligible 5, block ["MinCell_restart.py:1484:75", "PGI.KmProd1", "GLYK.KmSub2", "GLCpts0.Const2", "ADPT.KmSub2"], k = 5, capped true, sum 0.539, shortfall 0.261
- eligible with true S 0: 0 (at most 1 passes); eligible sum 0.539
- tie at the edge: (tested = false,)
- linear residual 1 − ΣL: 0.293 (SE 0.113)
- **PASS**; summed-L module intervals all cover: true

| module | estimator | truth | estimate | SE (90% joint interval) | covers |
|---|---|---|---|---|---|
| ode_central_aa | sum S | 0.180 | 0.129 | 1.165 (-2.659, 2.917) | yes (not judged) |
| ode_central_aa | sum L | 0.180 | 0.244 | 0.074 (0.068, 0.421) | yes |
| ode_nucleotide | sum S | 0.160 | 0.071 | 0.891 (-2.063, 2.204) | yes (not judged) |
| ode_nucleotide | sum L | 0.160 | 0.123 | 0.063 (-0.029, 0.275) | yes |
| ode_lipid | sum S | 0.140 | 0.002 | 0.323 (-0.773, 0.776) | yes (not judged) |
| ode_lipid | sum L | 0.140 | 0.133 | 0.043 (0.030, 0.236) | yes |
| ode_transport_other | sum S | 0.120 | 0.144 | 0.383 (-0.774, 1.061) | yes (not judged) |
| ode_transport_other | sum L | 0.120 | 0.054 | 0.039 (-0.038, 0.147) | yes |
| cme_gene_expression | sum S | 0.100 | 0.154 | 0.116 (-0.125, 0.433) | yes (not judged) |
| cme_gene_expression | sum L | 0.100 | 0.154 | 0.032 (0.079, 0.230) | yes |
| cme_replication | sum S | 0.000 | -0.013 | 0.050 (-0.133, 0.107) | yes (not judged) |
| cme_replication | sum L | 0.000 | -0.002 | 0.010 (-0.026, 0.022) | yes |

### sparse, N = 1000

- V = 277.363 (target 277.686), threshold c = 0.0389, eligible 4, block ["PGI.KmSub1", "ADPT.KmSub1", "GLYK.KmSub1"], k = 3, capped false, sum 0.857, shortfall 0.000
- PGI.KmSub1: true S 0.40, estimate 0.3705, SE 0.0331, within 2.576 SE: true
- ADPT.KmSub1: true S 0.29, estimate 0.2444, SE 0.0275, within 2.576 SE: true
- GLYK.KmSub1: true S 0.22, estimate 0.2416, SE 0.0271, within 2.576 SE: true
- GLCpts0.Const1: true S 0.07, estimate 0.0668, SE 0.0215, within 2.576 SE: true
- MinCell_restart.py:1483:72: true S 0.02, estimate 0.0175, SE 0.0153, within 2.576 SE: true
- block inside the 5: true; block is the top 3: true
- tie at the edge: (tested = true, a = 399, b = 493, d = 0.17486203576866843, se = 0.033936379112823364, tied = false)
- linear residual 1 − ΣL: 0.036 (SE 0.103)
- **PASS**; summed-L module intervals all cover: true

| module | estimator | truth | estimate | SE (90% joint interval) | covers |
|---|---|---|---|---|---|
| ode_central_aa | sum S | 0.400 | 0.308 | 0.939 (-1.940, 2.556) | yes (not judged) |
| ode_central_aa | sum L | 0.400 | 0.364 | 0.058 (0.226, 0.502) | yes |
| ode_nucleotide | sum S | 0.290 | -0.015 | 0.704 (-1.700, 1.670) | yes (not judged) |
| ode_nucleotide | sum L | 0.290 | 0.252 | 0.053 (0.125, 0.380) | yes |
| ode_lipid | sum S | 0.220 | 0.161 | 0.261 (-0.463, 0.785) | yes (not judged) |
| ode_lipid | sum L | 0.220 | 0.256 | 0.040 (0.160, 0.352) | yes |
| ode_transport_other | sum S | 0.070 | 0.011 | 0.309 (-0.729, 0.751) | yes (not judged) |
| ode_transport_other | sum L | 0.070 | 0.083 | 0.039 (-0.010, 0.176) | yes |
| cme_gene_expression | sum S | 0.020 | -0.023 | 0.094 (-0.249, 0.203) | yes (not judged) |
| cme_gene_expression | sum L | 0.020 | 0.015 | 0.016 (-0.023, 0.054) | yes |
| cme_replication | sum S | 0.000 | -0.036 | 0.040 (-0.133, 0.061) | yes (not judged) |
| cme_replication | sum L | 0.000 | -0.006 | 0.006 (-0.021, 0.009) | yes |

### diffuse, N = 1000

- V = 227.079 (target 277.686), threshold c = 0.0393, eligible 5, block ["MinCell_restart.py:1484:75", "GLCpts0.Const2", "PGI.KmProd1", "GLYK.KmSub2", "ADPT.KmSub2"], k = 5, capped true, sum 0.458, shortfall 0.342
- eligible with true S 0: 0 (at most 1 passes); eligible sum 0.458
- tie at the edge: (tested = false,)
- linear residual 1 − ΣL: 0.248 (SE 0.103)
- **PASS**; summed-L module intervals all cover: true

| module | estimator | truth | estimate | SE (90% joint interval) | covers |
|---|---|---|---|---|---|
| ode_central_aa | sum S | 0.180 | -0.076 | 0.809 (-2.013, 1.861) | yes (not judged) |
| ode_central_aa | sum L | 0.180 | 0.125 | 0.065 (-0.030, 0.280) | yes |
| ode_nucleotide | sum S | 0.160 | 0.120 | 0.612 (-1.346, 1.586) | yes (not judged) |
| ode_nucleotide | sum L | 0.160 | 0.265 | 0.057 (0.129, 0.401) | yes |
| ode_lipid | sum S | 0.140 | 0.170 | 0.238 (-0.399, 0.739) | yes (not judged) |
| ode_lipid | sum L | 0.140 | 0.147 | 0.034 (0.066, 0.229) | yes |
| ode_transport_other | sum S | 0.120 | 0.114 | 0.277 (-0.549, 0.778) | yes (not judged) |
| ode_transport_other | sum L | 0.120 | 0.114 | 0.039 (0.021, 0.207) | yes |
| cme_gene_expression | sum S | 0.100 | 0.093 | 0.092 (-0.128, 0.314) | yes (not judged) |
| cme_gene_expression | sum L | 0.100 | 0.102 | 0.025 (0.043, 0.162) | yes |
| cme_replication | sum S | 0.000 | 0.016 | 0.042 (-0.083, 0.116) | yes (not judged) |
| cme_replication | sum L | 0.000 | -0.001 | 0.009 (-0.022, 0.020) | yes |

## Gate (N = 836): **PASS**

# KIM-231 post-hoc: a permutation null on the all-draws |beta|

POST-HOC (PR #223 review). The rule is in posthoc_beta_null.py's docstring, fixed before this run. C is held at the all-draws fit's C_; labels are permuted 200 times (default_rng(7000 + p)).

## default (C = 0.07848, 230 nonzero)

Null rank-1 |beta| over 200 permutations: median 0.255, 95th percentile **0.316**, max 0.350. Nonzero per null fit: 220 to 278 (median 250).

**Above the noise floor individually** (|beta| > 0.316): 2.

| rank | constant | module | beta | p_max |
|---|---|---|---|---|
| 1 | FBA.kcatF | ode_central_aa | +0.492 | 0.005 |
| 2 | RNDR1.kcatF | ode_nucleotide | -0.345 | 0.010 |
| 3 | translation_rate_restart.py:riboKcat | cme_gene_expression | -0.300 | 0.104 |
| 4 | URIabc.kcatF | ode_central_aa | -0.290 | 0.184 |
| 5 | SPRMabc.kcatF | ode_central_aa | -0.249 | 0.577 |

**Aggregate:** ranks 1 to 7 each exceed the null at the same rank (p_k <= 0.05); this names no constant.

| rank | observed |beta| | null median, same rank | null 95th pct, same rank | p_k |
|---|---|---|---|---|
| 1 | 0.492 | 0.255 | 0.316 | 0.005 |
| 2 | 0.345 | 0.229 | 0.275 | 0.005 |
| 3 | 0.300 | 0.213 | 0.250 | 0.005 |
| 4 | 0.290 | 0.202 | 0.232 | 0.005 |
| 5 | 0.249 | 0.194 | 0.225 | 0.005 |
| 10 | 0.175 | 0.169 | 0.190 | 0.284 |
| 25 | 0.129 | 0.128 | 0.141 | 0.428 |
| 50 | 0.094 | 0.095 | 0.102 | 0.587 |

T's block (KIM-186):

| constant | rank | beta | p_max |
|---|---|---|---|
| FBA.kcatF | 1 | +0.492 | 0.005 |
| FAt.Const1 | not selected | 0 | — |
| CHOLt.Const1 | not selected | 0 | — |
| MinCell_restart.py:kcat | not selected | 0 | — |
| MinCell_restart.py:rnaPolKcat | 63 | -0.081 | 1.000 |
| translation_rate_restart.py:riboKcat | 3 | -0.300 | 0.104 |

## double (C = 0.04833, 120 nonzero)

Null rank-1 |beta| over 200 permutations: median 0.130, 95th percentile **0.178**, max 0.213. Nonzero per null fit: 100 to 140 (median 122).

**Above the noise floor individually** (|beta| > 0.178): 2.

| rank | constant | module | beta | p_max |
|---|---|---|---|---|
| 1 | translation_rate_restart.py:riboKcat | cme_gene_expression | -0.190 | 0.035 |
| 2 | PIabc.kcatF | ode_central_aa | +0.179 | 0.055 |
| 3 | GLCpts0.Const2 | ode_transport_other | -0.169 | 0.080 |
| 4 | FBA.kcatF | ode_central_aa | +0.158 | 0.154 |
| 5 | GLCpts3.Const1 | ode_transport_other | +0.156 | 0.169 |

**Aggregate:** ranks 1 to 27 each exceed the null at the same rank (p_k <= 0.05); this names no constant.

| rank | observed |beta| | null median, same rank | null 95th pct, same rank | p_k |
|---|---|---|---|---|
| 1 | 0.190 | 0.130 | 0.178 | 0.035 |
| 2 | 0.179 | 0.111 | 0.140 | 0.010 |
| 3 | 0.169 | 0.101 | 0.123 | 0.005 |
| 4 | 0.158 | 0.095 | 0.113 | 0.005 |
| 5 | 0.156 | 0.090 | 0.109 | 0.005 |
| 10 | 0.124 | 0.073 | 0.087 | 0.005 |
| 25 | 0.062 | 0.050 | 0.058 | 0.015 |
| 50 | 0.033 | 0.030 | 0.035 | 0.164 |

T's block (KIM-186):

| constant | rank | beta | p_max |
|---|---|---|---|
| FBA.kcatF | 4 | +0.158 | 0.154 |
| FAt.Const1 | 106 | -0.008 | 1.000 |
| CHOLt.Const1 | not selected | 0 | — |
| MinCell_restart.py:kcat | 81 | -0.018 | 1.000 |
| MinCell_restart.py:rnaPolKcat | 8 | -0.138 | 0.343 |
| translation_rate_restart.py:riboKcat | 1 | -0.190 | 0.035 |

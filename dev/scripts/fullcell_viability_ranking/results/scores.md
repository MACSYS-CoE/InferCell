# KIM-231: held-out scores

AUC is pooled over draws within a repeat, from out-of-fold probabilities (5-fold stratified CV, 5 repeats, seed 231). The null runs the whole nested pipeline on 200 label permutations at one repeat each. "Separates" means the mean AUC over repeats exceeds the null's 95th percentile. The half width is reported, not read (design.md).

| width | gSD | viable / non-viable | mean AUC | AUC by repeat | null mean | null 95th pct | p | read | separates |
|---|---|---|---|---|---|---|---|---|---|
| half | 1.140 | 989 / 11 | **0.547** | 0.603, 0.511, 0.570, 0.534, 0.516 | 0.496 | 0.687 | 0.393 | no | (not read) |
| default | 1.300 | 836 / 164 | **0.604** | 0.596, 0.598, 0.608, 0.608, 0.609 | 0.494 | 0.552 | 0.005 | yes | yes |
| double | 1.690 | 417 / 583 | **0.635** | 0.649, 0.632, 0.644, 0.616, 0.633 | 0.499 | 0.530 | 0.005 | yes | yes |

## The ranking scored on held-out draws (top k of each training fold, L2 refit)

| width | k = 1 | k = 5 | k = 10 | k = 25 | k = 50 |
|---|---|---|---|---|---|
| half | 0.451 | 0.421 | 0.441 | 0.479 | 0.565 |
| default | 0.629 | 0.644 | 0.634 | 0.604 | 0.575 |
| double | 0.537 | 0.582 | 0.631 | 0.643 | 0.616 |

k_eff is the mean number of constants used when a training fit selects fewer than k.

## The fits

| width | C, all draws | nonzero, all draws | C over outer fits (min, median, max) | outer fits at a C edge | nonzero over outer fits (min, median, max) | convergence warnings (observed; null) | null fits at a C edge |
|---|---|---|---|---|---|---|---|
| half | 0.336 | 106 | 0.336, 0.336, 0.5456 | 0 of 25 | 78, 92, 105 | 0; 0 | 0 of 1000 |
| default | 0.07848 | 230 | 0.07848, 0.07848, 0.1274 | 0 of 25 | 171, 191, 233 | 0; 0 | 0 of 1000 |
| double | 0.04833 | 120 | 0.04833, 0.04833, 0.07848 | 0 of 25 | 78, 90, 192 | 0; 0 | 736 of 1000 |

## Top of the ranking, half (all-draws fit; nonzero only, at most 25)

| rank | constant | module | beta | selection freq | sign agreement |
|---|---|---|---|---|---|
| 1 | PGM.kcatF | ode_central_aa | -0.462 | 1.00 | 1.00 |
| 2 | R_LEU4abc.kcatF | ode_central_aa | +0.455 | 1.00 | 1.00 |
| 3 | NNATr.KmProd2 | ode_central_aa | -0.452 | 0.96 | 1.00 |
| 4 | DGSNabc.KmProd3 | ode_central_aa | +0.311 | 0.92 | 1.00 |
| 5 | MG2abc.kcatF | ode_central_aa | +0.311 | 0.92 | 1.00 |
| 6 | MinCell_restart.py:1485:88 | cme_gene_expression | +0.310 | 1.00 | 1.00 |
| 7 | NADK.kcatR | ode_central_aa | +0.303 | 0.96 | 1.00 |
| 8 | PGM.KmSub1 | ode_central_aa | -0.295 | 0.92 | 1.00 |
| 9 | GUAPRT.KmSub2 | ode_nucleotide | +0.289 | 1.00 | 1.00 |
| 10 | R_LYSt2r.KmSub1 | ode_transport_other | -0.284 | 0.80 | 1.00 |
| 11 | DURIK1.KmSub1 | ode_nucleotide | -0.283 | 0.84 | 1.00 |
| 12 | PIabc.kcatF | ode_central_aa | +0.254 | 0.76 | 1.00 |
| 13 | DGSNK.KmSub1 | ode_nucleotide | +0.245 | 0.80 | 1.00 |
| 14 | NTD6.kcatF | ode_nucleotide | +0.240 | 0.80 | 1.00 |
| 15 | RNDR4.KmProd2 | ode_nucleotide | -0.237 | 0.84 | 1.00 |
| 16 | GAPD.KmProd2 | ode_central_aa | -0.236 | 0.76 | 1.00 |
| 17 | DCYTabc.KmProd3 | ode_central_aa | +0.229 | 0.88 | 1.00 |
| 18 | NNATr.kcatF | ode_central_aa | -0.222 | 0.72 | 1.00 |
| 19 | PGK.KmSub2 | ode_central_aa | +0.222 | 0.80 | 1.00 |
| 20 | CHOLt.Const1 | ode_transport_other | +0.222 | 0.84 | 1.00 |
| 21 | PGK.kcatR | ode_central_aa | +0.201 | 0.72 | 1.00 |
| 22 | PPM.kcatF | ode_central_aa | +0.198 | 0.92 | 1.00 |
| 23 | R_THRt2r.kcatF | ode_central_aa | +0.195 | 0.96 | 1.00 |
| 24 | THMPPabc.KmProd1 | ode_central_aa | -0.195 | 0.72 | 1.00 |
| 25 | PYK4.KmProd2 | ode_nucleotide | +0.191 | 0.68 | 1.00 |

## Top of the ranking, default (all-draws fit; nonzero only, at most 25)

| rank | constant | module | beta | selection freq | sign agreement |
|---|---|---|---|---|---|
| 1 | FBA.kcatF | ode_central_aa | +0.492 | 1.00 | 1.00 |
| 2 | RNDR1.kcatF | ode_nucleotide | -0.345 | 1.00 | 1.00 |
| 3 | translation_rate_restart.py:riboKcat | cme_gene_expression | -0.300 | 1.00 | 1.00 |
| 4 | URIabc.kcatF | ode_central_aa | -0.290 | 1.00 | 1.00 |
| 5 | SPRMabc.kcatF | ode_central_aa | -0.249 | 1.00 | 1.00 |
| 6 | R_ARG4abc.kcatF | ode_central_aa | -0.242 | 1.00 | 1.00 |
| 7 | PUNP1.kcatF | ode_nucleotide | +0.215 | 0.92 | 1.00 |
| 8 | MTHFD.KmProd2 | ode_central_aa | +0.196 | 1.00 | 1.00 |
| 9 | CA2abc.kcatF | ode_central_aa | -0.192 | 1.00 | 1.00 |
| 10 | PGK2.kcatF | ode_nucleotide | -0.175 | 0.96 | 1.00 |
| 11 | PGSA.KmProd2 | ode_lipid | +0.162 | 0.96 | 1.00 |
| 12 | NCTPPRT.kcatF | ode_central_aa | -0.159 | 1.00 | 1.00 |
| 13 | PUNP5.Kprod | ode_transport_other | +0.156 | 0.96 | 1.00 |
| 14 | ACKr.KmSub1 | ode_central_aa | +0.154 | 0.96 | 1.00 |
| 15 | PUNP4.KmSub2 | ode_nucleotide | -0.152 | 0.96 | 1.00 |
| 16 | PYK7.KmSub2 | ode_nucleotide | +0.148 | 0.92 | 1.00 |
| 17 | R_ALAt2r.kcatF | ode_central_aa | -0.146 | 0.80 | 1.00 |
| 18 | CTPSDUMP.KmProd2 | ode_nucleotide | +0.145 | 0.96 | 1.00 |
| 19 | PUNP2.KmSub1 | ode_nucleotide | -0.143 | 1.00 | 1.00 |
| 20 | GAPD.kcatF | ode_central_aa | -0.142 | 1.00 | 1.00 |
| 21 | DGSNabc.KmSub2 | ode_central_aa | -0.140 | 1.00 | 1.00 |
| 22 | GLCpts3.Const1 | ode_transport_other | +0.139 | 0.96 | 1.00 |
| 23 | MinCell_restart.py:trnaPolKcat | cme_gene_expression | -0.131 | 1.00 | 1.00 |
| 24 | Kt6.KmSub3 | ode_transport_other | +0.130 | 0.92 | 1.00 |
| 25 | PUNP3.kcatF | ode_nucleotide | +0.129 | 0.96 | 1.00 |

## Top of the ranking, double (all-draws fit; nonzero only, at most 25)

| rank | constant | module | beta | selection freq | sign agreement |
|---|---|---|---|---|---|
| 1 | translation_rate_restart.py:riboKcat | cme_gene_expression | -0.190 | 1.00 | 1.00 |
| 2 | PIabc.kcatF | ode_central_aa | +0.179 | 1.00 | 1.00 |
| 3 | GLCpts0.Const2 | ode_transport_other | -0.169 | 1.00 | 1.00 |
| 4 | FBA.kcatF | ode_central_aa | +0.158 | 1.00 | 1.00 |
| 5 | GLCpts3.Const1 | ode_transport_other | +0.156 | 1.00 | 1.00 |
| 6 | DADK.KmSub2 | ode_nucleotide | +0.153 | 1.00 | 1.00 |
| 7 | PYK.kcatF | ode_central_aa | -0.141 | 1.00 | 1.00 |
| 8 | MinCell_restart.py:rnaPolKcat | cme_gene_expression | -0.138 | 1.00 | 1.00 |
| 9 | PYK.KmProd2 | ode_central_aa | -0.138 | 1.00 | 1.00 |
| 10 | GLCpts4.Const1 | ode_transport_other | +0.124 | 0.96 | 1.00 |
| 11 | GLCpts0.Const1 | ode_transport_other | +0.121 | 1.00 | 1.00 |
| 12 | DRPA.KmProd2 | ode_central_aa | -0.118 | 1.00 | 1.00 |
| 13 | GLCpts2.Const1 | ode_transport_other | +0.116 | 1.00 | 1.00 |
| 14 | PYK.KmSub2 | ode_central_aa | +0.105 | 1.00 | 1.00 |
| 15 | R_LYS4abc.KmSub1 | ode_transport_other | +0.082 | 1.00 | 1.00 |
| 16 | NTD1.kcatR | ode_nucleotide | -0.078 | 0.96 | 1.00 |
| 17 | PYK.KmSub1 | ode_central_aa | +0.077 | 0.88 | 1.00 |
| 18 | R_VAL4abc.kcatF | ode_central_aa | +0.076 | 0.84 | 1.00 |
| 19 | GALU.KmSub1 | ode_lipid | -0.074 | 0.92 | 1.00 |
| 20 | MinCell_restart.py:rrnaPolKcat | cme_gene_expression | -0.072 | 1.00 | 1.00 |
| 21 | R_GLU4abc.KmSub1 | ode_transport_other | +0.071 | 0.84 | 1.00 |
| 22 | PYK3.KmSub1 | ode_nucleotide | +0.069 | 0.88 | 1.00 |
| 23 | PYK5.kcatR | ode_nucleotide | -0.066 | 0.84 | 1.00 |
| 24 | TMDK1.kcatR | ode_nucleotide | +0.064 | 0.84 | 1.00 |
| 25 | PUNP2.KmSub1 | ode_nucleotide | -0.062 | 0.80 | 1.00 |

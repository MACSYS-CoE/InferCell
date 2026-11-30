# KIM-186: prereg/kim-180 §4 on KIM-58's draws

Default width (gSD 1.3): N = 836 ranked draws; Var(T) = 331.594 (divisor N); mean v_d = 53.908; **V = 277.686**; ranked draws with 3 or fewer healthy cells: 56.

- Permutation threshold c (§4.3, 95th percentile of 1000 maxima): **0.0466**
- Eligible constants: 6, with S summing to 0.755
- **Block (§4.4–4.5):** k = 6, 6 constants, capped true, S sum 0.755, shortfall 0.045
- Tie at the edge: (tested = false,)

| rank | constant | module | S | SE | 90% interval | L (linear) | in block |
|---|---|---|---|---|---|---|---|
| 1 | translation_rate_restart.py:riboKcat | cme_gene_expression | 0.2059 | 0.0330 | (0.1516, 0.2602) | 0.1995 | yes |
| 2 | MinCell_restart.py:kcat | cme_gene_expression | 0.1559 | 0.0281 | (0.1098, 0.2021) | 0.1505 | yes |
| 3 | CHOLt.Const1 | ode_transport_other | 0.1463 | 0.0261 | (0.1034, 0.1892) | 0.1460 | yes |
| 4 | MinCell_restart.py:rnaPolKcat | cme_gene_expression | 0.1335 | 0.0262 | (0.0903, 0.1766) | 0.1453 | yes |
| 5 | FAt.Const1 | ode_transport_other | 0.0587 | 0.0219 | (0.0227, 0.0947) | 0.0513 | yes |
| 6 | FBA.kcatF | ode_central_aa | 0.0549 | 0.0207 | (0.0208, 0.0890) | 0.0152 | yes |

## Module shares (default width; Decision log 2026-11-30)

The share with an interval is ΣL, the sum of the debiased linear indices L_i: the module's linear part, with a bootstrap SE on §4.2's 1,000 replicates and a normal interval that is 90% joint over the 6 modules (Bonferroni, z = 2.394; Tom's call of 2026-11-30, made after the synthetic check's module intervals missed narrowly in 3 of 4 cases, job 21990473, and before §4 was read). The per-module 90% interval is beside it. ΣS, the sum of binned S_i, is a point only: its bootstrap SE overstates its spread about 7× for the largest modules (synthetic pilots, jobs 21983574 and 21983575; Tom's call of 2026-11-30).

| module | constants | ΣL | SE | 90% joint interval | 90% per module | ΣS (point) |
|---|---|---|---|---|---|---|
| cme_gene_expression | 25 | 0.526 | 0.045 | (0.418, 0.634) | (0.452, 0.600) | 0.579 |
| ode_transport_other | 107 | 0.201 | 0.041 | (0.104, 0.299) | (0.134, 0.268) | 0.292 |
| cme_replication | 8 | 0.052 | 0.020 | (0.005, 0.099) | (0.020, 0.084) | 0.061 |
| ode_lipid | 89 | 0.026 | 0.035 | (-0.058, 0.110) | (-0.032, 0.084) | 0.039 |
| ode_central_aa | 345 | -0.018 | 0.069 | (-0.184, 0.147) | (-0.132, 0.095) | -0.199 |
| ode_nucleotide | 264 | -0.025 | 0.053 | (-0.152, 0.103) | (-0.112, 0.063) | -0.162 |

- Residual, 1 − ΣL over all 838 (interactions, non-linear effects and what L misses): 0.237, SE 0.112, 90% (0.053, 0.422)

## §6: per width

| width | draws | ranked | ranked with T = 180 | censored (KIM-58's flag) | censored share | mean collapse share, all draws |
|---|---|---|---|---|---|---|
| default | 1000 | 836 | 5 | 4 | 0.005 | 0.514 |
| half | 1000 | 989 | 0 | 0 | 0.000 | 0.275 |
| double | 1000 | 417 | 46 | 46 | 0.110 | 0.816 |

A censored draw has T = 180; a ranked draw can also reach T = 180 uncensored, when its median healthy cell reaches SA2 at the window's end. §3's rank fallback is judged at the default width only (more than 10% censored), and does not apply. T at the 120-min cut and the cost of KIM-58's run are in KIM-58's `result.md`.

### The collapse share's own ranking (default width, all 1000 draws; not used)

V = 0.1397, threshold c = 0.0329, eligible 4.

| rank | constant | module | S | SE |
|---|---|---|---|---|
| 1 | PIabc.kcatF | ode_central_aa | 0.0530 | 0.0168 |
| 2 | FBA.kcatF | ode_central_aa | 0.0522 | 0.0163 |
| 3 | URIabc.kcatF | ode_central_aa | 0.0424 | 0.0163 |
| 4 | GLCpts3.Const1 | ode_transport_other | 0.0381 | 0.0162 |
| 5 | translation_rate_restart.py:riboKcat | cme_gene_expression | 0.0291 | 0.0144 |
| 6 | RNDR1.kcatF | ode_nucleotide | 0.0247 | 0.0138 |
| 7 | MinCell_restart.py:rnaPolKcat | cme_gene_expression | 0.0230 | 0.0139 |
| 8 | UDPG4E.kcatF | ode_lipid | 0.0222 | 0.0143 |
| 9 | PUNP4.KmProd2 | ode_nucleotide | 0.0201 | 0.0125 |
| 10 | RPI.kcatR | ode_central_aa | 0.0198 | 0.0137 |
| 11 | GLCpts4.Const1 | ode_transport_other | 0.0182 | 0.0138 |
| 12 | CLPNS.KmSub2 | ode_lipid | 0.0175 | 0.0127 |
| 13 | DUTPDP.kcatF | ode_nucleotide | 0.0172 | 0.0129 |
| 14 | GLCpts1.Const1 | ode_transport_other | 0.0171 | 0.0129 |
| 15 | PYK2.kcatF | ode_nucleotide | 0.0166 | 0.0130 |
| 16 | R_GLUt2pr.kcatF | ode_central_aa | 0.0163 | 0.0123 |
| 17 | R_LEU4abc.KmSub1 | ode_transport_other | 0.0159 | 0.0128 |
| 18 | 5FTHFabc.KmProd1 | ode_central_aa | 0.0155 | 0.0126 |
| 19 | MTHFC.KmProd1 | ode_central_aa | 0.0142 | 0.0122 |
| 20 | THMDabc.KmProd2 | ode_central_aa | 0.0141 | 0.0123 |
| 21 | TKT2.KmProd2 | ode_central_aa | 0.0141 | 0.0129 |
| 22 | CYTK1.kcatF | ode_nucleotide | 0.0141 | 0.0145 |
| 23 | DADNK.KmSub2 | ode_nucleotide | 0.0137 | 0.0123 |
| 24 | PYK9.KmProd2 | ode_nucleotide | 0.0136 | 0.0119 |
| 25 | MinCell_restart.py:1521:83 | cme_gene_expression | 0.0134 | 0.0130 |
| 26 | FAKr.KmSub1 | ode_lipid | 0.0133 | 0.0136 |
| 27 | PGK.kcatR | ode_central_aa | 0.0133 | 0.0125 |
| 28 | THMDabc.KmSub2 | ode_central_aa | 0.0131 | 0.0129 |
| 29 | DADNK.kcatF | ode_nucleotide | 0.0128 | 0.0134 |
| 30 | PGPP.kcatF | ode_lipid | 0.0124 | 0.0125 |
| 31 | ADNabc.kcatF | ode_central_aa | 0.0122 | 0.0120 |
| 32 | CA2abc.KmSub1 | ode_transport_other | 0.0119 | 0.0123 |
| 33 | GALU.kcatF | ode_lipid | 0.0118 | 0.0126 |
| 34 | URIabc.KmProd2 | ode_central_aa | 0.0117 | 0.0121 |
| 35 | MinCell_restart.py:1531:81 | cme_gene_expression | 0.0113 | 0.0115 |
| 36 | NADHK.KmSub2 | ode_central_aa | 0.0112 | 0.0121 |
| 37 | ADK1.kcatR | ode_nucleotide | 0.0111 | 0.0114 |
| 38 | NTD8.KmProd2 | ode_nucleotide | 0.0109 | 0.0123 |
| 39 | PYK6.kcatR | ode_nucleotide | 0.0108 | 0.0129 |
| 40 | R_GLNt2r.KmProd1 | ode_central_aa | 0.0108 | 0.0123 |
| 41 | TKT2.KmSub2 | ode_central_aa | 0.0108 | 0.0126 |
| 42 | DGK1.KmProd2 | ode_nucleotide | 0.0107 | 0.0128 |
| 43 | MinCell_restart.py:rrnaPolKcat | cme_gene_expression | 0.0106 | 0.0127 |
| 44 | R_THRt2r.kcatF | ode_central_aa | 0.0106 | 0.0125 |
| 45 | PTAr.KmProd1 | ode_central_aa | 0.0105 | 0.0120 |
| 46 | GAPD.KmProd2 | ode_central_aa | 0.0105 | 0.0134 |
| 47 | PGM.kcatF | ode_central_aa | 0.0105 | 0.0125 |
| 48 | RNDR1.KmSub1 | ode_nucleotide | 0.0104 | 0.0130 |
| 49 | UMPK.KmProd2 | ode_nucleotide | 0.0104 | 0.0136 |
| 50 | FAKr.KmProd1 | ode_lipid | 0.0104 | 0.0121 |

## §6: the top 50 at each width

### default (N = 836, V = 277.686, c = 0.0466, eligible 6)

| rank | constant | module | S | SE | L |
|---|---|---|---|---|---|
| 1 | translation_rate_restart.py:riboKcat | cme_gene_expression | 0.2059 | 0.0330 | 0.1995 |
| 2 | MinCell_restart.py:kcat | cme_gene_expression | 0.1559 | 0.0281 | 0.1505 |
| 3 | CHOLt.Const1 | ode_transport_other | 0.1463 | 0.0261 | 0.1460 |
| 4 | MinCell_restart.py:rnaPolKcat | cme_gene_expression | 0.1335 | 0.0262 | 0.1453 |
| 5 | FAt.Const1 | ode_transport_other | 0.0587 | 0.0219 | 0.0513 |
| 6 | FBA.kcatF | ode_central_aa | 0.0549 | 0.0207 | 0.0152 |
| 7 | PUNP5.KmSub1 | ode_transport_other | 0.0412 | 0.0190 | -0.0012 |
| 8 | GAPD.kcatF | ode_central_aa | 0.0405 | 0.0196 | -0.0012 |
| 9 | rep_restart.py:41:11 | cme_replication | 0.0382 | 0.0208 | 0.0359 |
| 10 | MinCell_restart.py:rrnaPolKcat | cme_gene_expression | 0.0349 | 0.0207 | 0.0270 |
| 11 | DADK.KmProd1 | ode_nucleotide | 0.0339 | 0.0211 | 0.0039 |
| 12 | R_THR4abc.KmProd1 | ode_transport_other | 0.0298 | 0.0186 | -0.0002 |
| 13 | PAPA.KmProd1 | ode_lipid | 0.0296 | 0.0221 | 0.0033 |
| 14 | ADK1.KmSub1 | ode_nucleotide | 0.0264 | 0.0204 | 0.0141 |
| 15 | R_HISt2r.kcatF | ode_central_aa | 0.0262 | 0.0178 | 0.0007 |
| 16 | PYK9.KmProd1 | ode_nucleotide | 0.0261 | 0.0196 | 0.0034 |
| 17 | NADHK.KmProd2 | ode_central_aa | 0.0254 | 0.0194 | -0.0010 |
| 18 | SMuptake.Kcat_R | ode_transport_other | 0.0251 | 0.0189 | 0.0297 |
| 19 | NADHK.KmSub2 | ode_central_aa | 0.0250 | 0.0177 | 0.0032 |
| 20 | MinCell_restart.py:1485:88 | cme_gene_expression | 0.0243 | 0.0183 | -0.0015 |
| 21 | CLPNS.KmProd1 | ode_lipid | 0.0243 | 0.0187 | -0.0003 |
| 22 | PTAr.KmProd2 | ode_central_aa | 0.0242 | 0.0178 | 0.0037 |
| 23 | RPE.kcatF | ode_central_aa | 0.0237 | 0.0183 | -0.0007 |
| 24 | 5FTHFPGS.KmSub5 | ode_central_aa | 0.0237 | 0.0190 | -0.0009 |
| 25 | RNDR1.kcatF | ode_nucleotide | 0.0221 | 0.0181 | 0.0010 |
| 26 | ADK1.kcatR | ode_nucleotide | 0.0215 | 0.0186 | -0.0009 |
| 27 | PUNP1.KmProd2 | ode_nucleotide | 0.0215 | 0.0190 | 0.0009 |
| 28 | R_VALt2r.kcatF | ode_central_aa | 0.0213 | 0.0186 | -0.0015 |
| 29 | GK1.KmProd2 | ode_nucleotide | 0.0211 | 0.0201 | 0.0075 |
| 30 | DADNabc.KmSub2 | ode_central_aa | 0.0202 | 0.0180 | -0.0011 |
| 31 | GALU.kcatF | ode_lipid | 0.0200 | 0.0193 | 0.0020 |
| 32 | PTAr.KmProd1 | ode_central_aa | 0.0200 | 0.0180 | -0.0002 |
| 33 | THMDabc.KmProd1 | ode_central_aa | 0.0199 | 0.0180 | -0.0009 |
| 34 | PGK3.KmSub1 | ode_nucleotide | 0.0187 | 0.0180 | -0.0002 |
| 35 | PYK6.kcatR | ode_nucleotide | 0.0186 | 0.0178 | -0.0011 |
| 36 | PGM.KmSub1 | ode_central_aa | 0.0185 | 0.0187 | 0.0044 |
| 37 | NTD5.KmSub1 | ode_nucleotide | 0.0184 | 0.0193 | 0.0140 |
| 38 | GALU.KmProd1 | ode_lipid | 0.0181 | 0.0210 | -0.0004 |
| 39 | NADS.kcatF | ode_central_aa | 0.0180 | 0.0174 | 0.0003 |
| 40 | URIabc.kcatF | ode_central_aa | 0.0179 | 0.0186 | 0.0184 |
| 41 | PPA.kcatF | ode_nucleotide | 0.0178 | 0.0203 | 0.0014 |
| 42 | PDH_E3.KmProd2 | ode_central_aa | 0.0177 | 0.0173 | -0.0006 |
| 43 | GLCpts1.Const2 | ode_transport_other | 0.0176 | 0.0209 | 0.0023 |
| 44 | R_GLY4abc.KmSub1 | ode_transport_other | 0.0176 | 0.0205 | 0.0002 |
| 45 | R_MET4abc.kcatF | ode_central_aa | 0.0176 | 0.0173 | -0.0014 |
| 46 | RBFK.KmSub2 | ode_central_aa | 0.0176 | 0.0167 | -0.0006 |
| 47 | MTHFC.kcatR | ode_central_aa | 0.0174 | 0.0177 | -0.0013 |
| 48 | UPPRT.KmProd1 | ode_nucleotide | 0.0172 | 0.0165 | -0.0010 |
| 49 | TRDR.kcatF | ode_nucleotide | 0.0168 | 0.0200 | -0.0014 |
| 50 | PPM2.kcatR | ode_central_aa | 0.0168 | 0.0167 | 0.0003 |

### half (N = 989, V = 92.548, c = 0.0369, eligible 6)

| rank | constant | module | S | SE | L |
|---|---|---|---|---|---|
| 1 | translation_rate_restart.py:riboKcat | cme_gene_expression | 0.2297 | 0.0294 | 0.2342 |
| 2 | MinCell_restart.py:rnaPolKcat | cme_gene_expression | 0.1830 | 0.0249 | 0.1820 |
| 3 | MinCell_restart.py:kcat | cme_gene_expression | 0.1803 | 0.0264 | 0.1813 |
| 4 | FAt.Const1 | ode_transport_other | 0.0540 | 0.0178 | 0.0483 |
| 5 | rep_restart.py:41:11 | cme_replication | 0.0494 | 0.0186 | 0.0317 |
| 6 | URIabc.kcatF | ode_central_aa | 0.0459 | 0.0176 | 0.0394 |
| 7 | SMuptake.Kcat_R | ode_transport_other | 0.0351 | 0.0173 | 0.0214 |
| 8 | CHOLt.Const1 | ode_transport_other | 0.0332 | 0.0175 | 0.0360 |
| 9 | rep_restart.py:k_off | cme_replication | 0.0262 | 0.0160 | 0.0301 |
| 10 | MinCell_restart.py:rrnaPolKcat | cme_gene_expression | 0.0255 | 0.0155 | 0.0273 |
| 11 | PUNP2.kcatR | ode_nucleotide | 0.0243 | 0.0150 | 0.0026 |
| 12 | TRDR.KmSub2 | ode_nucleotide | 0.0227 | 0.0151 | 0.0010 |
| 13 | NNATr.kcatF | ode_central_aa | 0.0221 | 0.0148 | 0.0063 |
| 14 | PRPPS.KmSub2 | ode_central_aa | 0.0219 | 0.0175 | 0.0121 |
| 15 | AGPAT.KmProd2 | ode_lipid | 0.0205 | 0.0153 | -0.0011 |
| 16 | DASYN.KmSub1 | ode_lipid | 0.0204 | 0.0148 | -0.0013 |
| 17 | PDH_acald.KmSub3 | ode_central_aa | 0.0194 | 0.0142 | -0.0001 |
| 18 | RBFK.KmSub1 | ode_central_aa | 0.0193 | 0.0152 | -0.0004 |
| 19 | RNDR1.KmSub2 | ode_nucleotide | 0.0186 | 0.0139 | -0.0009 |
| 20 | DRPA.KmProd1 | ode_central_aa | 0.0185 | 0.0143 | -0.0006 |
| 21 | MinCell_restart.py:1508:107 | cme_gene_expression | 0.0185 | 0.0142 | -0.0001 |
| 22 | PUNP3.KmSub1 | ode_nucleotide | 0.0182 | 0.0149 | -0.0008 |
| 23 | MG2abc.kcatF | ode_central_aa | 0.0182 | 0.0148 | 0.0026 |
| 24 | TKT1.KmProd2 | ode_central_aa | 0.0173 | 0.0164 | 0.0004 |
| 25 | ADPT.KmSub1 | ode_nucleotide | 0.0162 | 0.0140 | -0.0013 |
| 26 | NOX.KmProd2 | ode_central_aa | 0.0154 | 0.0151 | -0.0001 |
| 27 | CLPNS.KmSub1 | ode_lipid | 0.0151 | 0.0149 | -0.0010 |
| 28 | PAPA.kcatR | ode_lipid | 0.0149 | 0.0155 | -0.0012 |
| 29 | ADPT.KmProd1 | ode_nucleotide | 0.0149 | 0.0137 | -0.0003 |
| 30 | GUAPRT.kcatR | ode_nucleotide | 0.0148 | 0.0148 | -0.0006 |
| 31 | FAKr.KmProd2 | ode_lipid | 0.0146 | 0.0134 | 0.0005 |
| 32 | ACPS.kcatR | ode_lipid | 0.0141 | 0.0144 | 0.0003 |
| 33 | PPA.KmProd2 | ode_nucleotide | 0.0137 | 0.0142 | 0.0007 |
| 34 | PYK8.KmSub2 | ode_nucleotide | 0.0137 | 0.0138 | -0.0008 |
| 35 | GAPDP.KmSub1 | ode_central_aa | 0.0136 | 0.0136 | -0.0002 |
| 36 | R_CYS4abc.KmProd1 | ode_transport_other | 0.0134 | 0.0146 | 0.0001 |
| 37 | CYTK2.kcatR | ode_nucleotide | 0.0133 | 0.0140 | 0.0043 |
| 38 | DAGGALT.KmProd2 | ode_lipid | 0.0131 | 0.0131 | -0.0011 |
| 39 | NADS.kcatF | ode_central_aa | 0.0131 | 0.0141 | -0.0009 |
| 40 | TKT2.KmProd2 | ode_central_aa | 0.0130 | 0.0133 | 0.0009 |
| 41 | GSNabc.kcatF | ode_central_aa | 0.0130 | 0.0145 | -0.0009 |
| 42 | PYK.KmProd2 | ode_central_aa | 0.0129 | 0.0127 | 0.0072 |
| 43 | ACKr.KmSub2 | ode_central_aa | 0.0128 | 0.0148 | -0.0010 |
| 44 | DGSNK.KmProd2 | ode_nucleotide | 0.0128 | 0.0133 | -0.0006 |
| 45 | PYRt2r.Const1 | ode_transport_other | 0.0127 | 0.0139 | 0.0007 |
| 46 | DUTPDP.KmSub1 | ode_nucleotide | 0.0125 | 0.0146 | 0.0037 |
| 47 | APG3PAT.kcatR | ode_lipid | 0.0121 | 0.0137 | 0.0019 |
| 48 | 5FTHFPGS.KmSub5 | ode_central_aa | 0.0119 | 0.0128 | -0.0003 |
| 49 | PDH_acald.KmProd1 | ode_central_aa | 0.0118 | 0.0143 | -0.0010 |
| 50 | PGM.kcatF | ode_central_aa | 0.0116 | 0.0130 | -0.0010 |

### double (N = 417, V = 763.880, c = 0.0843, eligible 4)

| rank | constant | module | S | SE | L |
|---|---|---|---|---|---|
| 1 | CHOLt.Const1 | ode_transport_other | 0.3645 | 0.0435 | 0.3458 |
| 2 | FAt.Const1 | ode_transport_other | 0.1172 | 0.0381 | 0.1193 |
| 3 | SMuptake.Kcat_R | ode_transport_other | 0.0923 | 0.0365 | 0.0848 |
| 4 | translation_rate_restart.py:riboKcat | cme_gene_expression | 0.0851 | 0.0377 | 0.0860 |
| 5 | R_GLN4abc.kcatF | ode_central_aa | 0.0839 | 0.0360 | 0.0398 |
| 6 | R_GLU4abc.kcatF | ode_central_aa | 0.0657 | 0.0358 | 0.0103 |
| 7 | UMPK.KmSub2 | ode_nucleotide | 0.0619 | 0.0335 | 0.0147 |
| 8 | PCuptake.Kcat_R | ode_transport_other | 0.0517 | 0.0326 | -0.0018 |
| 9 | 5FTHFPGS.KmSub3 | ode_central_aa | 0.0508 | 0.0334 | 0.0196 |
| 10 | R_GLY4abc.kcatF | ode_central_aa | 0.0460 | 0.0307 | -0.0024 |
| 11 | CA2abc.KmProd3 | ode_central_aa | 0.0450 | 0.0355 | -0.0019 |
| 12 | 5FTHFPGS.KmProd5 | ode_central_aa | 0.0432 | 0.0376 | -0.0025 |
| 13 | TRDR.kcatF | ode_nucleotide | 0.0426 | 0.0317 | 0.0018 |
| 14 | PGMT.KmProd1 | ode_lipid | 0.0418 | 0.0299 | 0.0003 |
| 15 | BPNT.KmProd1 | ode_lipid | 0.0414 | 0.0315 | -0.0027 |
| 16 | FTHFCL.kcatF | ode_central_aa | 0.0411 | 0.0310 | -0.0013 |
| 17 | GLYK.KmProd2 | ode_lipid | 0.0400 | 0.0330 | 0.0127 |
| 18 | PYK4.kcatR | ode_nucleotide | 0.0389 | 0.0312 | 0.0001 |
| 19 | R_PRO4abc.kcatF | ode_central_aa | 0.0378 | 0.0365 | -0.0004 |
| 20 | DRPA.KmProd2 | ode_central_aa | 0.0377 | 0.0326 | -0.0027 |
| 21 | TMPK.kcatR | ode_nucleotide | 0.0375 | 0.0321 | -0.0022 |
| 22 | PYK8.kcatR | ode_nucleotide | 0.0375 | 0.0375 | 0.0025 |
| 23 | GALU.kcatR | ode_lipid | 0.0368 | 0.0343 | 0.0058 |
| 24 | NCTPPRT.KmSub2 | ode_central_aa | 0.0356 | 0.0325 | -0.0009 |
| 25 | DGSNabc.KmProd2 | ode_central_aa | 0.0348 | 0.0328 | 0.0215 |
| 26 | R_CYS4abc.KmSub1 | ode_transport_other | 0.0344 | 0.0301 | 0.0016 |
| 27 | PGK.kcatF | ode_central_aa | 0.0338 | 0.0321 | 0.0034 |
| 28 | PYK3.kcatR | ode_nucleotide | 0.0337 | 0.0312 | -0.0001 |
| 29 | CLPNS.KmProd1 | ode_lipid | 0.0332 | 0.0306 | 0.0006 |
| 30 | PAPA.kcatR | ode_lipid | 0.0325 | 0.0315 | 0.0006 |
| 31 | R_PROt2r.KmSub1 | ode_transport_other | 0.0324 | 0.0341 | -0.0012 |
| 32 | DAGGALT.kcatF | ode_lipid | 0.0317 | 0.0323 | 0.0090 |
| 33 | R_TRPt2r.KmSub1 | ode_transport_other | 0.0309 | 0.0335 | 0.0040 |
| 34 | TALA.KmSub1 | ode_central_aa | 0.0306 | 0.0303 | 0.0081 |
| 35 | TMPK.kcatF | ode_nucleotide | 0.0304 | 0.0346 | -0.0018 |
| 36 | NNATr.kcatR | ode_central_aa | 0.0303 | 0.0295 | -0.0021 |
| 37 | R_LEU4abc.KmSub1 | ode_transport_other | 0.0302 | 0.0318 | 0.0017 |
| 38 | MinCell_restart.py:rnaPolKd | cme_gene_expression | 0.0301 | 0.0285 | 0.0075 |
| 39 | FBA.KmProd1 | ode_central_aa | 0.0300 | 0.0301 | -0.0015 |
| 40 | NTD5.KmProd2 | ode_nucleotide | 0.0300 | 0.0314 | -0.0022 |
| 41 | GLYK.KmSub2 | ode_lipid | 0.0300 | 0.0318 | -0.0023 |
| 42 | NACabc.kcatF | ode_central_aa | 0.0299 | 0.0317 | 0.0162 |
| 43 | PUNP4.kcatF | ode_nucleotide | 0.0292 | 0.0348 | -0.0022 |
| 44 | PRPPS.KmProd2 | ode_central_aa | 0.0291 | 0.0287 | 0.0003 |
| 45 | MTHFD.KmProd2 | ode_central_aa | 0.0287 | 0.0317 | 0.0004 |
| 46 | APG3PAT.KmSub2 | ode_lipid | 0.0286 | 0.0296 | -0.0025 |
| 47 | PGK3.KmProd1 | ode_nucleotide | 0.0285 | 0.0321 | 0.0052 |
| 48 | CA2abc.KmProd2 | ode_central_aa | 0.0282 | 0.0318 | 0.0003 |
| 49 | FMNAT.KmProd1 | ode_central_aa | 0.0280 | 0.0307 | 0.0003 |
| 50 | TPI.kcatF | ode_central_aa | 0.0279 | 0.0303 | -0.0026 |


# KIM-234 `dual`

- commit `1e7388e8e4e9ae9f0bf15369edd2b53f8ef6975e`; job 24581057 on dave69
- Julia 1.11.9, OrdinaryDiffEq 7.8.1, LinearSolve 5.18.2, ForwardDiff 1.4.6
- threads 3, GC threads 2

(e1): the VJP against dual θ through `solve_syn3a_mean_field`, at θ* on the block, abstol 1.0e-14, reltol 1.0e-12, over 300.0 s. Criterion (fixed before any number): max|Δg| ≤ 1.0e-6·max|g_dual|.

| b | constant | VJP | dual | \|Δ\|/max\|g\| |
|---|---|---|---|---|
| 1 | `translation_rate_restart.py:riboKcat` | 1.702866088552e+08 | 1.702866088512e+08 | 1.76e-11 |
| 2 | `MinCell_restart.py:kcat` | -3.871126955704e+07 | -3.871126955600e+07 | 4.49e-12 |
| 3 | `CHOLt.Const1` | 3.260879299577e+05 | 3.260879299602e+05 | 1.11e-14 |
| 4 | `MinCell_restart.py:rnaPolKcat` | 7.402062111641e+07 | 7.402062111464e+07 | 7.65e-12 |
| 5 | `FAt.Const1` | 2.669010131984e+05 | 2.669010132475e+05 | 2.13e-13 |
| 6 | `FBA.kcatF` | -2.306102469812e+08 | -2.306102469740e+08 | 3.12e-11 |
| 7 | `PUNP5.KmSub1` | -1.463476765048e+05 | -1.463476764887e+05 | 7.01e-14 |
| 8 | `GAPD.kcatF` | -4.456391269691e+06 | -4.456391269245e+06 | 1.93e-12 |
| 9 | `rep_restart.py:41:11` | 1.016324775125e+08 | 1.016324775136e+08 | 4.96e-12 |
| 10 | `MinCell_restart.py:rrnaPolKcat` | 1.206019723481e+07 | 1.206019723441e+07 | 1.72e-12 |
| 11 | `DADK.KmProd1` | -2.955409808728e+04 | -2.955409808769e+04 | 1.79e-15 |
| 12 | `R_THR4abc.KmProd1` | 1.383866496765e+05 | 1.383866496734e+05 | 1.35e-14 |
| 13 | `PAPA.KmProd1` | 2.071050336210e+05 | 2.071050336127e+05 | 3.60e-14 |
| 14 | `ADK1.KmSub1` | 2.614828515458e+05 | 2.614828515474e+05 | 7.23e-15 |
| 15 | `R_HISt2r.kcatF` | -7.754786846540e+04 | -7.754786846337e+04 | 8.81e-15 |
| 16 | `PYK9.KmProd1` | 1.762221608505e+01 | 1.762221608528e+01 | 9.66e-19 |
| 17 | `NADHK.KmProd2` | -1.323118654296e+06 | -1.323118654357e+06 | 2.64e-13 |
| 18 | `SMuptake.Kcat_R` | 1.571087514228e+05 | 1.571087514252e+05 | 1.02e-14 |
| 19 | `NADHK.KmSub2` | 2.484357666557e+06 | 2.484357666666e+06 | 4.70e-13 |
| 20 | `MinCell_restart.py:1485:88` | 3.470081964287e+05 | 3.470081964243e+05 | 1.91e-14 |

VJP 102.0 s (steps forward/backward (16435, 108323)); dual 875.0 s (two passes of width 10, side by side).

**max|Δg|/max|g| = 3.118e-11: PASS**

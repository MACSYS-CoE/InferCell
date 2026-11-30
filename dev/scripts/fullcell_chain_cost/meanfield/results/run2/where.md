# KIM-227 `where`

- job 21916508 on dave16, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell e3f60d9205a3bb707f4ccb558786789a2267579b; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

The primal at θ = 0, abstol 1.0e-10, reltol 1.0e-8. On every error estimate (a call of the norm on the full scaled residual), the species with the largest entry: the one setting the step. Steps 16487 with the recording norm, 16487 with the default (the recording norm returns the default's value). 16752 estimates; ODE species set 83.5% of them.

| species | estimates | share | ODE species |
|---|---|---|---|
| M_datp_c | 9916 | 59.2% | yes |
| dATP_DNArep | 826 | 4.9% |  |
| M_nadh_c | 716 | 4.3% | yes |
| M_dadp_c | 685 | 4.1% | yes |
| M_g3p_c | 586 | 3.5% | yes |
| M_glyc_c | 530 | 3.2% | yes |
| LEU_cost | 491 | 2.9% |  |
| dTTP_DNArep | 380 | 2.3% |  |
| ILE_cost | 261 | 1.6% |  |
| M_gua_c | 253 | 1.5% | yes |
| M_ppi_c | 224 | 1.3% | yes |
| MET_cost | 207 | 1.2% |  |
| M_ACP_R_c | 188 | 1.1% | yes |
| M_ura_c | 171 | 1.0% | yes |
| LYS_cost | 164 | 1.0% |  |
| FMET_cost_paid | 152 | 0.9% |  |
| M_1ag3p_c | 148 | 0.9% | yes |
| ptsg | 130 | 0.8% | yes |
| M_thymd_c | 113 | 0.7% | yes |
| M_pg3p_c | 77 | 0.5% | yes |
| M_ade_c | 72 | 0.4% | yes |
| JCVISYN3A_0837_ATP | 69 | 0.4% |  |
| M_dgdp_c | 44 | 0.3% | yes |
| M_PTN_JCVISYN3A_0076_c | 43 | 0.3% |  |
| ptsi_P | 32 | 0.2% | yes |
| ptsh | 32 | 0.2% | yes |
| JCVISYN3A_0718_inter | 27 | 0.2% |  |
| M_2dr1p_c | 27 | 0.2% | yes |
| M_PTN_JCVISYN3A_0288_c | 23 | 0.1% |  |
| JCVISYN3A_0126_ATP | 21 | 0.1% |  |
| JCVISYN3A_0613_ATP | 19 | 0.1% |  |
| M_gmp_c | 18 | 0.1% | yes |
| M_dcyt_c | 16 | 0.1% | yes |
| M_glc__D_e | 15 | 0.1% |  |
| dGTP_DNArep | 15 | 0.1% |  |
| ATP_DNArep | 14 | 0.1% |  |
| JCVISYN3A_0719_inter | 9 | 0.1% |  |
| JCVISYN3A_0287_ATP | 7 | 0.0% |  |
| M_dhap_c | 6 | 0.0% | yes |
| JCVISYN3A_0076_ATP | 4 | 0.0% |  |

By minute: estimates, and those set by the top five species (M_datp_c, dATP_DNArep, M_nadh_c, M_dadp_c, M_g3p_c).

| minute | estimates | M_datp_c | dATP_DNArep | M_nadh_c | M_dadp_c | M_g3p_c |
|---|---|---|---|---|---|---|
| 1 | 871 | 0 | 0 | 152 | 0 | 86 |
| 2 | 230 | 0 | 0 | 17 | 0 | 14 |
| 3 | 188 | 0 | 0 | 2 | 0 | 3 |
| 4 | 121 | 0 | 3 | 12 | 32 | 4 |
| 5 | 562 | 305 | 0 | 8 | 0 | 4 |
| 6 | 386 | 266 | 25 | 5 | 14 | 2 |
| 7 | 396 | 260 | 7 | 3 | 0 | 56 |
| 8 | 317 | 203 | 19 | 0 | 32 | 0 |
| 9 | 147 | 0 | 0 | 3 | 0 | 73 |
| 10 | 367 | 263 | 11 | 12 | 18 | 5 |
| 11 | 320 | 207 | 21 | 2 | 30 | 0 |
| 12 | 149 | 0 | 0 | 3 | 0 | 77 |
| 13 | 398 | 296 | 8 | 11 | 6 | 6 |
| 14 | 341 | 233 | 25 | 8 | 35 | 2 |
| 15 | 135 | 0 | 1 | 8 | 4 | 60 |
| 16 | 419 | 334 | 6 | 12 | 8 | 4 |
| 17 | 376 | 259 | 25 | 11 | 17 | 4 |
| 18 | 421 | 315 | 16 | 10 | 6 | 19 |
| 19 | 360 | 248 | 25 | 10 | 25 | 5 |
| 20 | 390 | 278 | 16 | 10 | 8 | 17 |
| 21 | 330 | 227 | 26 | 7 | 29 | 4 |
| 22 | 227 | 113 | 15 | 12 | 11 | 10 |
| 23 | 224 | 127 | 27 | 0 | 33 | 0 |
| 24 | 109 | 0 | 7 | 13 | 10 | 5 |
| 25 | 419 | 344 | 4 | 23 | 0 | 4 |
| 26 | 382 | 270 | 27 | 15 | 7 | 5 |
| 27 | 429 | 333 | 15 | 13 | 7 | 5 |
| 28 | 377 | 260 | 27 | 16 | 14 | 5 |
| 29 | 417 | 310 | 17 | 15 | 10 | 6 |
| 30 | 353 | 251 | 28 | 14 | 21 | 4 |
| 31 | 284 | 170 | 18 | 15 | 14 | 6 |
| 32 | 249 | 151 | 29 | 4 | 27 | 0 |
| 33 | 107 | 0 | 6 | 15 | 17 | 5 |
| 34 | 418 | 328 | 8 | 21 | 5 | 5 |
| 35 | 369 | 255 | 28 | 15 | 16 | 5 |
| 36 | 334 | 224 | 21 | 14 | 17 | 5 |
| 37 | 277 | 177 | 29 | 7 | 24 | 1 |
| 38 | 106 | 0 | 6 | 14 | 17 | 5 |
| 39 | 416 | 326 | 7 | 17 | 7 | 4 |
| 40 | 360 | 246 | 29 | 14 | 17 | 6 |
| 41 | 245 | 133 | 19 | 13 | 15 | 6 |
| 42 | 220 | 130 | 30 | 0 | 24 | 0 |
| 43 | 106 | 0 | 6 | 13 | 13 | 6 |
| 44 | 417 | 324 | 9 | 15 | 8 | 6 |
| 45 | 363 | 251 | 30 | 13 | 14 | 5 |
| 46 | 333 | 221 | 20 | 13 | 10 | 6 |
| 47 | 274 | 175 | 31 | 6 | 20 | 3 |
| 48 | 108 | 0 | 6 | 13 | 7 | 5 |
| 49 | 419 | 331 | 6 | 14 | 8 | 4 |
| 50 | 371 | 257 | 30 | 14 | 11 | 4 |
| 51 | 397 | 288 | 20 | 14 | 2 | 4 |
| 52 | 322 | 227 | 29 | 10 | 12 | 3 |
| 53 | 96 | 0 | 8 | 15 | 3 | 3 |

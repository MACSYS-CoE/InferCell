# KIM-228: the transcript factor's gradient through its pools, serial

Commit `059b0be`, job 22002728, on dave301 (AMD EPYC 7543 32-Core Processor), Julia 1.10.5, ForwardDiff 0.10.39, 1 thread(s), BLAS 1 thread(s). SMOKE = false. 200 cells × 455 genes × 52 windows. A full GC ran before each call; each call's types compiled first on a one-cell copy.

## Identity and item 1

- **KIM-185's density at the truth:** -1557198.882524 here, against -1557198.882524 (job 21665221), rel. diff 2.10e-13.
- **Pool inputs:** 212. `rate_constants` gives the same rates bitwise with the switch times moved by 17 s: true. A θ of 10 coordinates entering only through the pools, pools held fixed (genes 1–6): value unchanged true, partials all zero true. This last is structural.
- **What the factor reads:**
  - pools: M_atp_c, M_ctp_c, M_gtp_c, M_utp_c at 53 switch times (212 inputs)
  - per gene: promoter strength S_g (log S_g a coordinate of KIM-185's block)
  - per gene: μ_g = krnadeg / len_g (krnadeg a coordinate of KIM-185's block)
  - constants: the gene's length, base counts and first two bases; rnap_conc = 0.009266422713373407; base mapping :corrected
  - data: each factor's y0, y, caps, kmax, μmin, τ = 60.0 s, switch = 1.0 s

## Timing

| call | AD | each, s | median, s | GiB allocated (median) | GC s (median) |
|---|---|---|---|---|---|
| pool gradient (value, ∂ℓ/∂k, ∂ℓ/∂P) | ForwardDiff, Dual width 2 per window on (k_m, k_{m+1}) | 70.38, 70.98, 71.29, 71.07, 71.07 | 71.07 | 105.91 | 12.26 |
| R1-shaped pass, whole factor | pools as Dual width 10, seeded with J | 146.86, 148.24, 148.25 | 148.24 | 366.18 | 21.75 |
| KIM-185's naive pass, whole factor | Dual width 12 over log S and log krnadeg | 269.51, 272.18, 289.28 | 272.18 | 431.01 | 28.34 |

## Check (b): the contraction against the width-10 pass

max_b |Δ_b| / max_b |g_b| = 3.27e-14 (tolerance 1e-08); worst single column 5.59e-13; value -1556729.1285873859 against -1556729.1285873901, rel. 2.69e-15. **PASS**

| column | width-10 pass | (∂ℓ/∂P)ᵀ J | rel. diff |
|---|---|---|---|
| 1 | -9.040543046438e+00 | -9.040543046438e+00 | 1.08e-14 |
| 2 | -1.318322643725e+00 | -1.318322643725e+00 | 8.29e-14 |
| 3 | 4.996883396825e+00 | 4.996883396825e+00 | 4.12e-14 |
| 4 | -5.288899395981e-01 | -5.288899395978e-01 | 5.59e-13 |
| 5 | -1.959282566936e+00 | -1.959282566936e+00 | 2.35e-14 |
| 6 | 1.895186832972e+00 | 1.895186832972e+00 | 7.42e-14 |
| 7 | 6.102906077571e+00 | 6.102906077571e+00 | 1.48e-14 |
| 8 | 1.303366789929e+00 | 1.303366789929e+00 | 6.54e-14 |
| 9 | -2.916579613739e+00 | -2.916579613739e+00 | 5.06e-14 |
| 10 | -3.645982811512e+00 | -3.645982811512e+00 | 7.67e-15 |

## Check (a): central differences

h = 0.0001 · |P_j|; Richardson (4 D(h/2) − D(h)) / 3; differences summed gene by gene. Tolerance 1.0e-6.

| pool | switch | ∂ℓ/∂P (AD) | Richardson | rel. diff | D(h) alone, rel. | verdict |
|---|---|---|---|---|---|---|
| M_atp_c | 1 | -2.999283884482e-01 | -2.999283557232e-01 | 1.09e-07 | 3.97e-08 | PASS |
| M_gtp_c | 13 | 3.582143688728e+00 | 3.582142320737e+00 | 3.82e-07 | 7.52e-07 | PASS |
| M_ctp_c | 27 | -1.497273317726e+00 | -1.497272632877e+00 | 4.57e-07 | 3.43e-07 | PASS |
| M_utp_c | 40 | -4.162302301997e-01 | -4.162300048240e-01 | 5.41e-07 | 3.90e-07 | PASS |
| M_atp_c | 53 | -7.686713860042e-02 | -7.686667249006e-02 | 6.06e-06 | 7.56e-06 | FAIL |

# KIM-194 `check`

- job 22258326 on dave117, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0; ForwardDiff 0.10.39
- InferCell d5bb1561a3c3423730e3def1a117108f6a45eecd; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 17, BLAS threads 1, GC threads 9
- KIM-195's model and objective, window 0–3150.0 s in minute segments; KIM-185's factor (`/fred/oz022/tkimpson/infercell-kim185-2026-11-26/run/data.jls`) reading the mean field's NTP pools

Checks as fixed in combined.jl's header before any number was read. Coloured flux Jacobian (the coloured flux Jacobian (8 colours)).

**(a)** KIM-185's density at its truth: -1557198.882524 against -1557198.882524, relative 2.10e-13 (tolerance 1e-11): PASS

**(b)** tight tolerances (abstol 1.0e-14, reltol 1.0e-12), first 300.0 s, BOTH at θ*; factor 455 genes × 200 cells × 5 windows. max|g_adj − g_dual| / max|g_dual| (tolerance 1.0e-6):

| B | sum | misfit only | factor only | max\|g_mis\| | max\|g_tx\| | pass |
|---|---|---|---|---|---|---|
| 6 | 6.854e-12 | 1.141e-11 | 9.642e-11 | 1.162e+04 | 1.038 | true |
| 20 | 3.101e-11 | 2.959e-11 | 1.126e-10 | 2.355e+06 | 13.5 | true |

**(c)** B = 6 duals against central differences, |Δ| / max|g_dual| of the term (tolerance 1.0e-6); the misfit gated at h = 0.0001, the factor at h = 0.001 (amended after smoke job 22224466). FD columns are at h = 0.0001:

| coordinate | misfit dual | misfit FD | rel (gated) | rel (h = 1e-3) | factor dual | factor FD | rel | rel (h = 1e-3, gated) |
|---|---|---|---|---|---|---|---|---|
| 4 | -11620.498 | -11620.498 | 2.46e-08 | 2.43e-06 | 1.0377084 | 1.037709 | 6.06e-07 | 3.53e-07 |
| 6 | -4485.911 | -4485.9032 | 6.74e-07 | 6.72e-05 | -0.16269356 | -0.16269303 | 5.12e-07 | 1.07e-07 |

PASS

**(d)** whole window, abstol 1e-06, reltol 1e-08, B = 6 at θ*: ℓ_tx -1559088.097408 at the mean-field pools; 1 vs 16 workers bitwise true; finite true: PASS

The mean-field pools against KIM-185's (KIM-92's panel), ratio over the 53 switch columns:

| pool | min | max | t = 0, mean field (mM) | t = 0, KIM-185 (mM) |
|---|---|---|---|---|
| M_atp_c | 0.999 | 46.791 | 3.651 | 3.653 |
| M_ctp_c | 0.494 | 10.414 | 0.3398 | 0.6874 |
| M_gtp_c | 0.409 | 85.240 | 0.6796 | 1.663 |
| M_utp_c | 0.246 | 2.357 | 0.6796 | 2.768 |

**PASS**

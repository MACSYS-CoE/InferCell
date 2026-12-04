# KIM-194 `check` (SMOKE: a plumbing pass, not a result)

- job 22236302 on dave8, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0; ForwardDiff 0.10.39
- InferCell d5bb1561a3c3423730e3def1a117108f6a45eecd; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 17, BLAS threads 1, GC threads 9
- KIM-195's model and objective, window 0–300.0 s in minute segments; KIM-185's factor (`/fred/oz022/tkimpson/infercell-kim185-2026-11-26/run/data.jls`) reading the mean field's NTP pools

Checks as fixed in combined.jl's header before any number was read. Coloured flux Jacobian (the coloured flux Jacobian (8 colours)).

**(a)** KIM-185's density at its truth: -1557198.882524 against -1557198.882524, relative 2.10e-13 (tolerance 1e-11): PASS

**(b)** tight tolerances (abstol 1.0e-14, reltol 1.0e-12), first 120.0 s, BOTH at θ*; factor 12 genes × 3 cells × 2 windows. max|g_adj − g_dual| / max|g_dual| (tolerance 1.0e-6):

| B | sum | misfit only | factor only | max\|g_mis\| | max\|g_tx\| | pass |
|---|---|---|---|---|---|---|
| 6 | 2.986e-12 | 3.563e-12 | 1.374e-10 | 2497 | 0.0008881 | true |
| 20 | 1.340e-11 | 1.007e-11 | 1.021e-10 | 1.001e+06 | 0.001867 | true |

**(c)** B = 6 duals against central differences, |Δ| / max|g_dual| of the term (tolerance 1.0e-6); the misfit gated at h = 0.0001, the factor at h = 0.001 (amended after smoke job 22224466). FD columns are at h = 0.0001:

| coordinate | misfit dual | misfit FD | rel (gated) | rel (h = 1e-3) | factor dual | factor FD | rel | rel (h = 1e-3, gated) |
|---|---|---|---|---|---|---|---|---|
| 5 | 798.2458 | 798.24712 | 5.26e-07 | 5.26e-05 | -0.00088811794 | -0.00088811882 | 9.89e-07 | 2.27e-07 |
| 4 | -2497.3986 | -2497.3988 | 7.30e-08 | 7.28e-06 | 0.00013016649 | 0.00013016856 | 2.33e-06 | 2.28e-07 |

PASS

**(d)** whole window, abstol 1e-06, reltol 1e-08, B = 6 at θ*: ℓ_tx -81.029668 at the mean-field pools; 1 vs 16 workers bitwise true; finite true: PASS

The mean-field pools against KIM-185's (KIM-92's panel), ratio over the 6 switch columns:

| pool | min | max | t = 0, mean field (mM) | t = 0, KIM-185 (mM) |
|---|---|---|---|---|
| M_atp_c | 0.999 | 3.404 | 3.651 | 3.653 |
| M_ctp_c | 0.494 | 1.905 | 0.3398 | 0.6874 |
| M_gtp_c | 0.409 | 5.615 | 0.6796 | 1.663 |
| M_utp_c | 0.246 | 1.268 | 0.6796 | 2.768 |

**PASS**

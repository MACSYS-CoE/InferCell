# KIM-227 `check_colour`

- job 21914276 on dave37, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 6671e14684c4b5d399f2256d1ea58b9ede5a9153; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 3, BLAS threads 1, GC threads 4
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever: the coloured flux Jacobian (8 colours). Flux Jacobian: 175 fluxes × 146 ODE species, 493 structural non-zeros.

| Jacobian check | max per-row rel | tolerance |
|---|---|---|
| x1, Float64, vs ForwardDiff dense | 3.973e-15 | 1e-08 |
| x1, duals (GE, B = 20, pass 1), vs SegJac: values | 0.000e+00 | 1e-08 |
| x1, duals (GE, B = 20, pass 1), vs SegJac: partials | 0.000e+00 | 1e-08 |
| x1, duals (MET, B = 20, pass 1), vs SegJac: values | 0.000e+00 | 1e-08 |
| x1, duals (MET, B = 20, pass 1), vs SegJac: partials | 0.000e+00 | 1e-08 |

KIM-195's FD check (abstol 1.0e-14, reltol 1.0e-12, first 300.0 s, B = 20 at θ*, h = 0.0001):

| block | θ | dual | FD | \|Δ\|/max\|g\| | vs KIM-195's gradient | pass |
|---|---|---|---|---|---|---|
| GE | 1 | 3.771916853421e-02 | 3.771917819639e-02 | 2.71e-09 | 0.00e+00 | true |
| GE | 10 | -3.043792757703e+00 | -3.043792394489e+00 | 1.02e-07 | 0.00e+00 | true |
| GE | 20 | -6.776917112543e-01 | -6.776916651516e-01 | 1.29e-08 | 0.00e+00 | true |
| MET | 1 | -4.045045203426e+05 | -4.045045278878e+05 | 4.21e-10 | 0.00e+00 | true |
| MET | 10 | 1.147976506597e+06 | 1.147976491981e+06 | 8.16e-10 | 0.00e+00 | true |
| MET | 20 | 1.912735127642e+04 | 1.912735376303e+04 | 1.39e-10 | 0.00e+00 | true |
| BOTH | 1 | 2.470933554273e-01 | 2.473256608937e-01 | 9.87e-11 | 0.00e+00 | true |
| BOTH | 10 | 4.324608348680e+01 | 4.324588640884e+01 | 8.37e-11 | 0.00e+00 | true |
| BOTH | 20 | -9.882645092510e+04 | -9.882645239042e+04 | 6.22e-10 | 0.00e+00 | true |

**PASS**

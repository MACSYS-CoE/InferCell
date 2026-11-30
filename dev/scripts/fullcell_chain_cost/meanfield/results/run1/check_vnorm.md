# KIM-227 `check_vnorm`

- job 21914148 on dave4, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 2d359f622dc2f963392602877a249d31687eab7c; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 3, BLAS threads 1, GC threads 4
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Lever: the error norm on the values alone. Flux Jacobian: 175 fluxes × 146 ODE species, 493 structural non-zeros.

Steps (accepted, rejected) at θ*, B = 20, abstol 1.0e-10, reltol 1.0e-8 (reported, not a gate):

| block | primal | dual passes | equal |
|---|---|---|---|
| GE | (15332, 1155) | (15332, 1155), (15332, 1155) | true |
| MET | (14735, 1088) | (14735, 1088), (14735, 1088) | true |

KIM-195's FD check (abstol 1.0e-14, reltol 1.0e-12, first 300.0 s, B = 20 at θ*, h = 0.0001):

| block | θ | dual | FD | \|Δ\|/max\|g\| | vs KIM-195's gradient | pass |
|---|---|---|---|---|---|---|
| GE | 1 | 3.771916853478e-02 | 3.771918485079e-02 | 4.58e-09 | 1.74e-10 | true |
| GE | 10 | -3.043792757619e+00 | -3.043792381638e+00 | 1.06e-07 | 1.74e-10 | true |
| GE | 20 | -6.776917112793e-01 | -6.776916695267e-01 | 1.17e-08 | 1.74e-10 | true |
| MET | 1 | -4.045045203419e+05 | -4.045045256782e+05 | 2.98e-10 | 1.45e-12 | true |
| MET | 10 | 1.147976506594e+06 | 1.147976489702e+06 | 9.43e-10 | 1.45e-12 | true |
| MET | 20 | 1.912735127646e+04 | 1.912734753729e+04 | 2.09e-10 | 1.45e-12 | true |
| BOTH | 1 | 2.470933554290e-01 | 2.469195169397e-01 | 7.38e-11 | 1.57e-13 | true |
| BOTH | 10 | 4.324608348724e+01 | 4.324622357672e+01 | 5.95e-11 | 1.57e-13 | true |
| BOTH | 20 | -9.882645092547e+04 | -9.882645252226e+04 | 6.78e-10 | 1.57e-13 | true |

**PASS**

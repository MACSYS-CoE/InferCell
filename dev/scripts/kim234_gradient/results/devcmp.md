# KIM-234 `devcmp`

- commit `1e7388e8e4e9ae9f0bf15369edd2b53f8ef6975e`; job 24581060 on dave304
- Julia 1.11.9, OrdinaryDiffEq 7.8.1, LinearSolve 5.18.2, ForwardDiff 1.4.6
- threads 1, GC threads 2

(f): KIM-227's `gradient_adjoint` (coloured Jacobian) on KIM-195's model against src's VJP, at the published model, on KIM-195's BOTH B = 20 block, abstol 1.0e-14, reltol 1.0e-12, over 300.0 s. Criterion (fixed before any number): max|g_src − g_dev| ≤ 1.0e-8·max|g_dev|.

- The models are the same: names true, x0 true, ra true, rb true, ptr true, row true, coef true, k true.
- KIM-227's script loaded on main's stack, with these LinearSolve-3-only statements dropped (devref.jl):
  - `const KLU = (Base.get_extension(LinearSolve, :LinearSolveSparseArraysExt)).KLU`
  - `const LSFD = Base.get_extension(LinearSolve, :LinearSolveForwardDiffExt)`
  - `SciMLBase.init(prob::LSFD.DualAbstractLinearProblem, alg::DualKLUAlg, args...; kwargs...) = begin`
  - `LinearSolve.needs_concrete_A(::DualKLUAlg) = begin`
- |ℓ_src − ℓ_dev| = 0.000e+00 (ℓ_dev -6.322494533984e+04). KIM-227 102.6 s, src 104.0 s.

| slot | coordinate | KIM-227 | src | \|Δ\|/max\|g\| |
|---|---|---|---|---|
| 1 | reaction 1541 (GE) | -4.569631233256e-01 | -4.569631233256e-01 | 0.00e+00 |
| 2 | reaction 1540 (GE) | 9.284550445273e-02 | 9.284550445273e-02 | 0.00e+00 |
| 3 | reaction 1466 (GE) | -4.319354655613e-01 | -4.319354655613e-01 | 0.00e+00 |
| 4 | reaction 1465 (GE) | 4.190460600682e-01 | 4.190460600682e-01 | 0.00e+00 |
| 5 | reaction 1467 (GE) | -4.242374449683e+01 | -4.242374449683e+01 | 0.00e+00 |
| 6 | reaction 1468 (GE) | -2.725677057695e+01 | -2.725677057695e+01 | 0.00e+00 |
| 7 | reaction 1469 (GE) | -5.147708554695e-03 | -5.147708554695e-03 | 0.00e+00 |
| 8 | reaction 1528 (GE) | -3.548202948518e-01 | -3.548202948518e-01 | 0.00e+00 |
| 9 | reaction 1527 (GE) | 2.024614999774e-01 | 2.024614999774e-01 | 0.00e+00 |
| 10 | reaction 1529 (GE) | -1.173251518470e+02 | -1.173251518470e+02 | 0.00e+00 |
| 11 | `GAPD.kcatF` (MET) | 6.680953452500e+04 | 6.680953452500e+04 | 0.00e+00 |
| 12 | `PGM.kcatF` (MET) | -6.239534520822e+04 | -6.239534520822e+04 | 0.00e+00 |
| 13 | `ENO.kcatF` (MET) | -6.824751893744e+04 | -6.824751893744e+04 | 0.00e+00 |
| 14 | `LDH_L.kcatF` (MET) | -8.776982126792e+02 | -8.776982126792e+02 | 0.00e+00 |
| 15 | `PGK.kcatF` (MET) | -1.263129725557e+05 | -1.263129725557e+05 | 0.00e+00 |
| 16 | `PGI.kcatF` (MET) | 3.113156984142e+04 | 3.113156984142e+04 | 0.00e+00 |
| 17 | `TPI.kcatF` (MET) | 2.196471738578e+04 | 2.196471738578e+04 | 0.00e+00 |
| 18 | `FBA.kcatF` (MET) | 2.727663283770e+06 | 2.727663283770e+06 | 0.00e+00 |
| 19 | `PFK.kcatF` (MET) | 5.036152526490e+03 | 5.036152526490e+03 | 0.00e+00 |
| 20 | `PYK.kcatF` (MET) | 8.322078347954e+04 | 8.322078347954e+04 | 0.00e+00 |

**max|Δg|/max|g| = 0.000e+00: PASS**

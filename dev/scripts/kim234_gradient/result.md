# KIM-234: the full-cell block gradient in `src/`, checked and timed

Linear: [KIM-234](https://linear.app/kimpson/issue/KIM-234/gradients-for-the-full-cell-block-in-src-the-mean-fields-sensitivities).
Calls of record: Decision log (from 2026-12-05), entry 2026-12-20 (the timing gate, the
check against KIM-227's script, the B = 20 block).

**Verdict.**
- The timing gate passes.
- Four of the five checks pass. One of them, (g), passes as amended after its first run
  (below).
- KIM-234 is not closed by this note: (e2) is a fail by its own rule, and the call is Tom's.
- (e2) fails one of its 40 rows by the rule fixed before the run: FBA.kcatF at the
  published θ. Two post-hoc checks trace that row to the central difference's h²
  truncation, not to the gradient. A step scan's extrapolation agrees with the VJP to
  1.9e-10, and a width-1 dual at that point agrees to 1.2e-11 (below). Whether that
  closes (e2) is Tom's call.

## What is in `src/`

- **`src/organisms/syn3a/mean_field/adjoint.jl`.** KIM-227's segment adjoint with the
  coloured flux Jacobian, the method KIM-194 chose, on `Syn3AMeanField`.
  - `syn3a_forward_store`, then `syn3a_mean_field_vjp(fwd, block, jumps; extra, log)`.
    This maps ∂ℓ/∂x at the whole-minute saves, plus optional ∂ℓ/∂k per minute, to ∂ℓ/∂θ
    on a block of the 838 named constants.
  - `syn3a_adjoint_setup` and `syn3a_block`.
  - **New against the dev adjoint:** the rebuild's pull-back in θ, at every minute, through
    both DAGs. A named CME constant enters k and p there, where the dev scripts put θ on
    each reaction's rate.
- **`Syn3ASegJacColour`.** It reuses the engine's colouring (`_SYN3A_COLOR`).
  `Syn3ASegJac`'s CME and payment part moved to `_syn3a_segjac_kinetics!`, shared by both.
- **`src/transcript_factor.jl`.**
  - `transcript_rate_gradient(fs, k, μ; workers)` gives the value, ∂ℓ/∂k and ∂ℓ/∂μ. It
    runs one width-3 dual pass per (gene, window, start count, cap), and its result is
    bitwise the same for any number of workers. ∂ℓ/∂μ is for constants that reach the
    factor through μ (KIM-194's note, §6a).
  - `transcript_pool_gradient(dk, rate, P)` is the pool layer for a rate law the caller
    supplies.
- **The objective is not in `src/`.** M15 assembles the likelihood. The misfit and the
  composite below are test-side.
- **Not exported.** These follow KIM-233's syn3A functions, which are imported by name.

## Unit tests (job 24576967, on the worktree before commit; its src/ and test/ were committed unchanged as b39bbbc)

| Test | Result |
|---|---|
| Rebuild pull-back against a dense ForwardDiff Jacobian | 6.9e-16 (x), 2.4e-14 (θ); the first minute (θ only) is tested to the same 1e-10 but not logged |
| VJP against dual θ, 90 s, 1e-12/1e-10, 3 constants, with `extra` on minute 2's k | 2.4e-11 |
| Coloured Jacobian against the dense one | bitwise equal |
| VJP at 1e-6/1e-8 on a repeat | bitwise equal |
| Factor toy (3 genes, 4 cells, 5 windows): ∂ℓ/∂k, ∂ℓ/∂μ, pool layer against ForwardDiff | within 1e-8 |
| Factor toy: 2 and 3 workers against 1 | bitwise equal |
| KIM-233's mean-field tests after the Jacobian refactor | 98/98 |

## Full-size checks (Slurm; `results/`, jobs in `results/jobs.tsv`)

All five checks were fixed in `check.jl`'s header before any number was read. (g) was
amended after its first run, as described below.

| Check | What | Result |
|---|---|---|
| (e1) `dual`, job 24581057 | VJP against dual θ, B = 20, θ*, 1e-14/1e-12, 300 s | **3.1e-11, PASS** (≤ 1e-6) |
| (e2) `fd`, job 24581059 | VJP against central differences, all 20 coordinates, at the published θ and θ*, h = 1e-4 or 1e-3 | **39/40, FAIL** (≤ 1e-6): FBA.kcatF at the published θ, 6.0e-6 |
| (f) `devcmp`, job 24581060 | KIM-227's `gradient_adjoint` against src, on KIM-195's BOTH B = 20 block (10 per-reaction, 10 ODE coordinates), published model, 1e-14/1e-12, 300 s | **0.0, PASS** (≤ 1e-8); the two models equal field by field |
| (g) `factor`, job 24583629 | KIM-185's factor (200 cells, 455 genes, 52 windows): density identity; ∂ℓ/∂k and ∂ℓ/∂P against KIM-228's code and its archived tsv; 16 workers against 1 | **PASS**: 2.1e-13; 0.0 and 0.0; 2.3e-15; bitwise |
| `time`, job 24583636 | the composite, B = 20, 1e-6/1e-8, 3150 s, one whole milan node, 17 threads | **median 25.02 s, PASS** (20.32–30.48 s) |

**(e2), the failed row.**
- **Rule as fixed:** coordinate b passes if |g − FD| ≤ 1e-6·max|g| at h = 1e-4 or h = 1e-3.
  FBA.kcatF holds the block's largest derivative (−4.54e7), and its errors at the
  published θ are 6.0e-6 (h = 1e-4) and 6.2e-4 (h = 1e-3). At θ* it passes (4.1e-7). The
  next-worst passing row is riboKcat at 2.3e-7.
- **Post hoc (`fddiag`, jobs 24583633 and 24586085; reported, not gated).** The same point at five
  steps:

  | h | central difference against the VJP |
  |---|---|
  | 1e-3 | 6.25e-4 |
  | 3e-4 | 5.41e-5 |
  | 1e-4 | 5.99e-6 |
  | 3e-5 | 5.39e-7 |
  | 1e-5 | 5.84e-8 |

  - The error falls as h², the signature of truncation.
  - The h² extrapolations from the four adjacent pairs, finest first, agree with the VJP to
    1.6e-9, 1.9e-10, 2.2e-8 and 2.4e-6. The coarsest pair still carries the h⁴ term.
  - (e1)'s dual check agrees to 3.1e-11, but at θ*, not at the failed point. (f) is not
    independent.
  - So `fddiag` was rerun with one more number (job 24586085, 9a02208): that coordinate's
    derivative under a width-1 dual through `solve_syn3a_mean_field`, at the failed point.
    It is −4.5375491377e7, 1.2e-11 from the VJP. The rerun's step scan is identical to
    the first run's.
  - The reading: the rule's steps were too coarse for this coordinate's curvature, and the
    gradient is right there. The rule itself is not changed here.

**(g), amended post hoc.** The first factor job (24581061) compared src's factor value with
KIM-185's density. That density is the factor plus `log_prior(d, x)`. The gradients agreed
bitwise even then. The check now adds the prior, and the amendment is recorded in
`check.jl`'s header.

**What (f) and (g) show.** Both agree exactly (0.0). So they show that `src/` reproduces the
dev scripts' arithmetic. They are not independent evidence: KIM-239 made the same point
about gate 4. The independent checks are (e1), (e2) and the unit tests.

**(f) on main's stack.** KIM-227's script was loaded unchanged in the same process by
`devref.jl`. Four top-level statements reach LinearSolve 3's internals for KIM-184's dual
linear solve, which the adjoint does not use, and they were dropped. The pinned
environment is no longer installed, and it pins InferCell's dependencies below main's
compat.

## Timing against #246 (not gated)

| | forward | factor | backward | total |
|---|---|---|---|---|
| #246 (job 24080687; KIM-195's BOTH block on KIM-195's model) | 6.2 | 1.3 | 17.9 | 25.4 |
| here (median repeat; KIM-186's top 20 on src) | 6.16 | 2.38 | 16.49 | 25.02 |

- **The factor's extra second.** The factor term here contains src's rate gradient, the
  pool layer (455 × 53 small gradients) and the pool jumps. Its 2.2–2.3 s on 16 workers
  alone (job 24583629) is close to KIM-228's 2.7 s on the same data. That split was not
  profiled further.
- **Excluded from the total.** `syn3a_adjoint_setup`, once per block, is outside the timed
  composite, as KIM-194's setup was.
- **What the timing does not check.** The timed composite's value is checked only for
  bitwise equality across repeats. The pieces are checked above, at 300 s. Assembling them
  into a likelihood is M15's work.

## Cost

19.9 CPU-h for the checks and timing (`sacct`, the eight jobs in `results/jobs.tsv`), plus the smoke runs and unit tests.

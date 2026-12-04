# KIM-194: the full-cell chain's wall-clock, each lever measured or argued

2026-12-03. Linear: [KIM-194](https://linear.app/kimpson/issue/KIM-194), milestone M11.
It is R1's stop condition 1 (Decision log 2026-11-29, KIM-187), and it feeds the route
decision, T1 and KIM-234. Outputs and logs are in
`/fred/oz022/tkimpson/infercell-kim194-2026-12-03/`. Each stage's markdown is copied
into `results/`, with `jobs.tsv`. Every number below cites its job, or says it is argued.

## The answer

**A full-cell R1 chain is projected at 4.4 days at B = 6 and 4.8 days at B = 20,
against the 7-day target.** The gradient is the best combination of KIM-227's and
KIM-228's levers (KIM-229 enters only as gradient counts), measured end to end on
KIM-195's system in one process (job 22258327, one whole node with no other job on it):

- the mean field by KIM-227's segment adjoint with the coloured flux Jacobian, at abstol
  1e-6 and reltol 1e-8;
- the transcript factor by KIM-228's pool gradient, on 16 workers, its ∂ℓ_tx/∂P fed to
  the adjoint as a jump at each save;
- 17 cores a chain (17 threads; the timing job held a whole node, so a 17-core
  allocation is argued, not measured).

It takes **42.5 s at B = 6** and **46.0 s at B = 20** (medians of 3). The projection
multiplies by KIM-195's 9,000 gradients a chain, which is **argued**, not measured on
the full cell. The target holds up to **14,200 gradients a chain at B = 6** (13,200 at
B = 20). R1's stop condition 1 is not met. The run times KIM-195's BOTH ranking, not
KIM-186's real block; the real block's terms are argued in §6a, and the headroom
(24.7 s a gradient at B = 6) exceeds the whole factor term (§7).

- **Where the time goes (B = 6, 16 workers):** forward 6.8 s, factor 21.8 s, backward
  15.0 s. The factor is half the gradient.
- **The factor ran slower than KIM-228 measured, and the pools are not why.** In this
  environment it takes 74.6 s on one worker and 21.4 s on 16 at KIM-185's own pools
  (job 22286407), against KIM-228's 52.6 s and 7.3 s: 1.4× and 2.9× slower (§4). The
  two runs differ in three ways: Julia (1.11.9 here, 1.10.5 there); threads (17 threads
  and 9 GC threads here, 32 and 17 there); and here the mean field shares the process.
  Which one is the cause is not measured. Regaining KIM-228's 16-worker time would take
  about 14 s off the gradient, to about 2.9 days a chain (argued).
- **Fidelity.** The composite adjoint agrees with the composite duals to 1e-10 of
  max|g| per term at tight tolerances over the first 300 s (check (b)), and to 2.8e-6
  of max|g| at the working tolerances over the whole window (§5). That last figure
  covers the misfit: the factor's term is probably too small to show in it. The
  factor's side is exact to roundoff and bitwise across workers (checks (b)–(d)). The adjoint is not
  reproducible run to run: the 1- and 16-worker gradients differ by 9.3e-7 (B = 6) and
  4.9e-5 (B = 20) of max|g|; per coordinate, by up to 4.0e-6 (B = 6) and 8.7e-4
  (B = 20, coordinate 18). The spread is argued to be the mean field's, since the
  factor was bitwise across workers in check (d).
- **Recommendation (§7).** Keep R1 with this gradient. Run KIM-229's order first on
  the full cell (the MAP, −H, then Laplace importance sampling with its k̂), and chains
  with the dense metric only if k̂ fails. The route call is Tom's.

| lever | gradient | s per gradient, B = 6 / 20 | days a chain at 9,000 | cores a chain | source |
|---|---|---|---|---|---|
| KIM-195's dual gradient, mean field only | duals | 261.2 / 452.4 | 27.2 / 47.1 | 1 | measured, 22258327 |
| + KIM-227: segment adjoint, coloured Jacobian, 1e-6/1e-8, mean field only | adjoint | 20.4 / 22.2 | 2.1 / 2.3 | 1 | measured, 22258327 |
| KIM-228's pool gradient, factor only, 16 workers | AD through the pools | 21.1 / 22.2 | 2.2 / 2.3 | 17 | measured, 22258327 |
| KIM-228's pool gradient, as KIM-228 measured it | AD through the pools | 7.3 (any B) | 0.8 | 16 workers in a 32-thread process | measured, KIM-228 22002729; Julia 1.10.5, 17 GC threads |
| composite duals, one pass of width 6, 16 workers | duals | 73.1 / — | 7.6 / — | 17 | measured, 22258327 |
| composite adjoint, factor on 1 worker | adjoint | 108.0 / 113.8 | 11.3 / 11.9 | 1 | measured, 22258327 |
| **composite adjoint, factor on 16 workers (best combination)** | adjoint | **42.5 / 46.0** | **4.4 / 4.8** | 17 | measured, 22258327 |
| best combination, factor at KIM-228's 7.3 s | adjoint | about 28 / — | about 2.9 / — | 17 | argued |
| best combination × KIM-229's counts (reduced model) | adjoint | 42.5 | 1.7 (3,525), 2.0 (4,155), 3.5 (7,040) | 17 | argued |
| Laplace importance sampling (KIM-229 arm C) | MAP, −H, densities | density 14.6 s on 16 workers | one MAP, plus −H and the densities in parallel | — | argued |

The mean-field-only and factor-only rows are not chains: they show the lever's term.
KIM-229's counts are on the reduced model (21 coordinates): 3,525 and 4,155 serial
gradients to a bulk ESS of 100 (arms A and 0), and 7,040 to R̂ ≤ 1.02 (arm 0). They are
sensitivity rows, not a measurement on the full cell, and KIM-229 qualifies them: the
counts to bulk ESS are mostly warm-up (3,455 of arm A's 3,525), each from one warm-up,
and do not rank the schemes; neither crossing is converged by R̂ (max 1.242 for A,
1.134 for 0).

## 1. What was run

**The target.** 7 days a chain (Spec, "Full cell › Open questions"; restated in the
Decision log on 2026-12-03, since the entry of 2026-11-29 that set it is missing). It
is a target, not a hard line. There is no core cap and no preset fidelity rule.

**The block and the headline row**, both named before any timing (Decision log
2026-12-03):

- The run times KIM-195's BOTH ranking at **B = 6**, the size of KIM-186's real block,
  and at **B = 20**, the size KIM-234 names.
- The row read against the target is **B = 6, the factor on 16 workers (17 cores a
  chain), 9,000 gradients**. KIM-229's gradient counts are sensitivity rows.

**One process, one environment.** `dev/scripts/fullcell_chain_cost/combined/` holds an
environment with KIM-195's pins (Julia 1.11.9, ForwardDiff 0.10.39, LinearSolve 3.87.0,
OrdinaryDiffEq 6.107.0, SciMLBase 2.153.1, OrdinaryDiffEqCore 3.1.0 and 20 others held
as direct dependencies) and InferCell dev'ed from this tree, before KIM-236. Of KIM-195's
175 packages one moved: OrderedCollections 2.0.3 → 1.8.2, which Turing 0.39 (through
MCMCChains) forces. `combined.jl` includes the mean field (KIM-195's `model.jl` and
`route_cost_meanfield.jl`, KIM-227's `levers.jl` and `adjoint.jl`) and the factor
(KIM-228's `pool_gradient.jl`, which includes KIM-185's driver) unchanged, each in its
own module, since both sides define `environment`, `say`, `SMOKE` and `fd_check`.

**The objective.** ℓ(θ) = ℓ_mis(θ) + ℓ_tx(P(θ)):

- ℓ_mis is KIM-195's Gaussian misfit over every state at the 52 minute saves.
- ℓ_tx is KIM-185's 455-gene factor (200 cells, 52 windows) at its truth. Its promoter
  strengths and krnadeg are held fixed, since they are not in KIM-195's block.
- The factor reads its 4 NTP pools from the mean field, in mM as `rate_constants`
  reads them: P_j = x_NTP(t_j) / c(x(t_j)), with c = NA·V/1000 and V from the surface
  area that the next minute's rebuild computes. Column 1 is t = 0; column j + 1 is
  save j. So the pools depend on the NTP, lipid and membrane-protein states.

**Three gradients.**

- **The composite adjoint.** KIM-227's segment adjoint with one change: at each save the
  λ jump is the misfit's plus ∇_x Σ_i (∂ℓ_tx/∂P_j)_i P_j,i(x). ∂ℓ_tx/∂P comes from
  KIM-228's pool gradient, once per gradient, on W workers.
- **The composite duals.** KIM-227's solve loop under θ-duals; ℓ_tx's part is
  ∂ℓ_tx/∂P contracted with the pools' partials.
- **The density.** The primal and ℓ_tx's value, gene by gene on W workers.

**Tolerances.** The mean field runs at KIM-227's combination: the coloured flux
Jacobian, abstol 1e-6 and reltol 1e-8, forward and backward. KIM-195's dual gradient,
timed beside it, runs at its own defaults (abstol 1e-10, reltol 1e-8).

## 2. The checks

Fixed in `combined.jl`'s header before any number was read (commit 4fb342c), except
that (c) was amended after a smoke run (below). Full run: job 22258326 on dave117,
`results/run/check.md`.

| check | what | result |
|---|---|---|
| (a) | KIM-185's density at its truth, against −1557198.882524 (job 21665221), < 1e-11 relative | 2.10e-13: PASS |
| (b) | composite adjoint against composite duals, tight tolerances (1e-14/1e-12), first 300 s, all 455 genes and 200 cells, ≤ 1e-6 of max\|g_dual\| per term and summed | B = 6: sum 6.9e-12, misfit 1.1e-11, factor 9.6e-11. B = 20: sum 3.1e-11, misfit 3.0e-11, factor 1.1e-10: PASS |
| (c) | composite duals against central differences on two coordinates, ≤ 1e-6 of max\|g_dual\| per term; the misfit at h = 1e-4, the factor at h = 1e-3 | misfit 2.5e-8 and 6.7e-7; factor 3.5e-7 and 1.1e-7: PASS |
| (d) | full window, working tolerances, B = 6: the pool gradient on 16 workers equals 1 worker bit for bit; ℓ_tx finite | bitwise, ℓ_tx = −1559088.10: PASS |

- **(c) was amended after smoke job 22224466** (Decision log 2026-12-03, "KIM-194:
  check (c) gates each term at its own finite-difference step"). As first fixed, both
  terms were gated at h = 1e-4. On the smoke's 12 genes and 3 cells the factor term
  failed there on roundoff (2.33e-6; 2.28e-7 at h = 1e-3), while the misfit fails at
  h = 1e-3 on truncation. At full size the factor term also passes at h = 1e-4 (6.1e-7
  and 5.1e-7), so the original rule would have passed this run.
- **Two package extensions fail to precompile in every job:** DiffEqBase's Enzyme
  extension and DistributionsAD's ReverseDiff extension. Nothing here calls either, and
  every stage ran past them.

## 3. The timings

Job 22258327 on dave305, the only job on the node (`results/run/time.md`). BOTH at θ*,
median of 3 interleaved repeats after a one-minute warm-up.

| B | configuration | median (s) | forward / factor / backward (s) |
|---|---|---|---|
| 6 | KIM-195's duals (mean field only, its defaults: abstol 1e-10, reltol 1e-8) | 261.17 | |
| 6 | KIM-227's adjoint alone (mean field only) | 20.44 | |
| 6 | pool gradient alone, 1 / 16 workers | 81.15 / 21.07 | |
| 6 | composite adjoint, 1 worker | 108.02 | 6.97 / 86.24 / 14.24 |
| 6 | **composite adjoint, 16 workers** | **42.51** | 6.78 / 21.82 / 15.02 |
| 6 | composite duals, one pass of width 6, 16 workers | 73.09 | |
| 6 | density, 1 / 16 workers | 52.90 / 14.56 | |
| 20 | KIM-195's duals (mean field only) | 452.36 | |
| 20 | KIM-227's adjoint alone (mean field only) | 22.23 | |
| 20 | pool gradient alone, 1 / 16 workers | 83.08 / 22.19 | |
| 20 | composite adjoint, 1 worker | 113.78 | 6.19 / 90.71 / 16.58 |
| 20 | **composite adjoint, 16 workers** | **45.95** | 6.09 / 22.18 / 18.02 |
| 20 | density, 1 / 16 workers | 51.26 / 14.14 | |

- **The parts.** Forward, factor and backward are each the median of its own repeats,
  so they do not sum to the total's median (43.6 s against 42.5 s at B = 6). Garbage
  collection from the factor may fall in the backward pass, so the split between them
  is approximate.
- **Like for like, the mean field alone:** the adjoint is 12.8× faster than KIM-195's
  duals at B = 6 and 20.3× at B = 20, in the same job.
- **B.** The composite adjoint costs 8% more at B = 20 than at B = 6. The factor's
  part does not depend on B.
- **The composite duals** are 1.7× slower than the composite adjoint at B = 6. At
  B = 20 they would need two passes of width 10 and were not timed.

## 4. The factor: cells, pools and the gap to KIM-228

**Cells** (job 22258328 on dave308, `results/run/cells.md`; the pool gradient alone,
median of 3):

| cells | 1 worker (s) | 16 workers (s) |
|---|---|---|
| 50 | 45.19 | 14.45 |
| 100 | 79.49 | 16.95 |
| 200 | 76.13 | 21.59 |

**Why the cost grows less than the cells.** The factor caches each window's count
distribution under (window, start count, cap), shared across cells, so cells that
repeat a key add no work. The post-hoc `factor` stage (job 22286407 on dave305,
`results/run/factor.md`) counted the keys and Σ (cap + 1) × the uniformisation terms
over them, over all 455 genes. From 50 to 200 cells the keys grow 1.36× (151,415 →
206,049) and the work 1.38×. One-worker time grows 1.68× over the same range. The 100-
and 200-cell times are within their repeats' spread (cells: 77.6–81.0 s and
73.5–78.8 s; the time stage's 200-cell repeats span 70.5–222.1 s), so they do not rank.
The cache explains why the cost grows less than the cells, but not the whole curve:
from 50 to 100 cells the work grows 1.19× and the one-worker time 1.76×. The rest is
not explained.

**The pools.** In the same job the pool gradient on 200 cells took:

| pools | 1 worker (s) | 16 workers (s) |
|---|---|---|
| the mean field's at θ* | 79.11 (67.97–80.53) | 21.28 (20.77–22.26) |
| KIM-185's own | 74.59 (72.29–82.70) | 21.41 (19.68–21.98) |

The work count at the two pool sets agrees to 0.05%: the uniformisation terms barely
move with the birth rates. So the cost is the same at either pool set,
although the mean field's NTP pools drift far from KIM-185's (up to 47× for ATP, 85×
for GTP, 10× for CTP and 2.4× for UTP at the switch times; check job 22258326). ℓ_tx's
value at the mean field's pools is a stand-in; its cost is not.

**The gap to KIM-228.** KIM-228 measured 52.57 s serial (job 22009008) and 7.28–8.32 s
on 16 workers (jobs 22002729, 22043294) on the same data and code path. Here it is
74.59 s and 21.41 s at the same pools: 1.4× slower on one worker and 2.9× on 16. Its
16-worker speed-up is 3.5× here, against 6.6–7.2× there. The processes differ in three
ways:

- **Julia.** KIM-228 ran on Julia 1.10.5 in the project environment; this run on Julia
  1.11.9 with KIM-195's pins. KIM-236's move to Julia 1.11 made the unit suite 1.4×
  slower but the reduced model's gradient 0.77× (faster), so it does not settle the
  version's effect on this code.
- **Threads.** KIM-228's 16-worker jobs ran with 32 threads and 17 GC threads
  (`pg_threaded.md` in `dev/scripts/fullcell_chain_cost/transcript/results/run1/` and
  `.../fix/`); this run with 17 threads and 9 GC threads (`--threads=17 --gcthreads=8,1`). The pool gradient
  allocates about 106 GiB a call (KIM-228), so fewer GC threads is a candidate, and the
  cheapest to test.
- **The shared process.** Here the mean field is loaded in the same process, so garbage
  collection runs over a larger heap.

None of the three is measured. The production chain will run on Julia 1.11 in one
process, so the 42.5 s is the figure to plan with, and the gap is a lever (§6). It will
also run on main's newer stack, which this run did not time (§7).

## 5. Fidelity

- **The composite adjoint is the right gradient.** At tight tolerances it agrees with
  the composite duals to 9.6e-11–1.1e-10 of max|g| on the factor term and 1.1e-11–3.0e-11
  on the misfit (check (b)). The duals agree with central differences (check (c)).
- **At the working tolerances, over the whole window** (`results/run/agreement.md`,
  from the gradients the time stage stored, `agreement.jl`):

| B | a | b | max\|a − b\| / max\|b\| |
|---|---|---|---|
| 6 | composite adjoint, 16 workers | composite duals, 16 workers | 2.77e-6 |
| 6 | adjoint alone | KIM-195's duals | 3.19e-6 |
| 20 | adjoint alone | KIM-195's duals | 2.56e-5 |
| 6 | composite adjoint, 16 workers | composite adjoint, 1 worker | 9.34e-7 |
| 20 | composite adjoint, 16 workers | composite adjoint, 1 worker | 4.90e-5 |

- Both sides of each comparison carry tolerance error, so the first three rows bound
  the difference, not the error. KIM-227 measured the adjoint's error against a tight
  reference at 1.35e-6 (GE) and 5.4e-6 (MET) at B = 20. BOTH at B = 20 was not
  measured against a tight reference, and its 2.56e-5 here is larger.
- The last two rows are the adjoint's run-to-run spread (KIM-227: not reproducible;
  cause not found). Per coordinate, the largest relative difference is 4.0e-6 at B = 6
  and 8.7e-4 at B = 20 (coordinate 18, |g| 1.1e8), recomputed from the same `time.jls`.
  The spread is argued to be the mean field's: the factor was bitwise across workers in
  check (d), which is B = 6 in another job, and the time stage stores no per-term split.
  4.9e-5 at B = 20 is larger than KIM-227's 1.1e-6 on MET. Whether that matters to NUTS
  is not measured. KIM-229 notes it bears on HMC's reversibility, and that importance
  sampling needs no gradient after the MAP and −H.
- **These figures cover the misfit, not the factor.** The time stage stores the sum.
  Over check (b)'s first 300 s the factor term's largest partial is 1.0 (B = 6) and
  13.5 (B = 20), against the misfit's 1.2e4 and 2.4e6. If the whole window is alike,
  the factor term is below the 1-vs-16-worker spread (52 absolute at B = 6), so it
  cannot show here. It is verified by checks (b)–(d) only.
- **What each lever costs in fidelity:**
  - the adjoint with the coloured Jacobian at 1e-6/1e-8: about 1e-6–5e-6 of max|g|
    (KIM-227), and the spread above;
  - the pool gradient: none beyond roundoff (3e-14 against the width-10 pass, KIM-228;
    check (b) here);
  - 16 workers on the factor: none (bitwise, check (d));
  - Laplace importance sampling: an approximation whose adequacy k̂ reports (KIM-229).

## 6. Block size, cells, save times, and the levers left

- **B.** 6 and 20 measured: 42.5 s and 46.0 s. KIM-227 found the adjoint flat in B
  from 10 to 40 (21–28 s); the factor's term does not depend on B. So B = 21–26, which
  KIM-180's cap allows, is argued at about the B = 20 figure.
- **Cells.** 50, 100 and 200 measured on the factor alone (§4): 14.5, 17.0 and 21.6 s on
  16 workers. Halving the cells would save about 5 s a gradient.
- **Save times.** Not measured. More saves over the same window add factor windows and
  keys, and jumps in the backward pass; the adjoint's segments are the minute rebuilds,
  so their number is set by the window, not the saves. The factor's cost grows about
  linearly with windows (argued).
- **The levers left (argued; the second and third overlap, since KIM-228's 7.3 s
  already includes its better scaling):**
  - fewer gradients (KIM-229's counts, rows above: up to 2.7 days a chain off the
    headline, on the reduced model);
  - the factor's gap to KIM-228 (up to about 14 s on 16 workers): find whether Julia
    1.11, the GC threads or the shared heap causes it;
  - the factor's thread scaling, 3.5× on 16 workers;
  - KIM-227's looser pair, 1e-7/1e-6, at 12–14 s for the mean field, with errors of
    9.5e-4 (GE) and 2.9e-3 (MET) of max|g| (Tom's call in KIM-227).

## 6a. What the run did not cover (argued)

The run puts θ into the factor through the pools only, and times KIM-195's BOTH
ranking, not KIM-186's real block (Decision log 2026-12-03). The real block is 6
constants: riboKcat, the mRNA-degradation kcat and rnaPolKcat (gene expression), and
CHOLt.Const1, FAt.Const1 and FBA.kcatF (ODE).

- **The ODE constants follow KIM-195's MET path.** All three are rows of
  `ode_constants.csv` (FBA.kcatF is K__14; FAt.Const1 and CHOLt.Const1 are K__504 and
  K__505, the constant rates of `RateForm4`). KIM-195's MET block multiplies exactly
  such rows (`ode_constants` in its `model.jl`), and KIM-227's adjoint takes them as
  coloured columns of ∂f/∂kode (`adj_params`). Three of them cost what three MET
  coordinates cost now.
- **riboKcat, rnaPolKcat and the mRNA-degradation kcat are global CME constants.**
  KIM-195's GE block multiplies one rebuilt rate each instead (its frame, §1.2), and
  argues the dual cost is the same either way. For the adjoint: every segment already
  accumulates the adjoint of every rebuilt rate (`acc.k`, all reactions), and every
  segment after the first pulls it back through the rebuild's rate rules
  (`rebuild_pullback`, a ForwardDiff gradient over the entries the rebuild reads). A
  global constant adds one input to that gradient, so three add three inputs to a pass
  that already has many; the first segment needs one small gradient of its own. Argued,
  not measured.
- **The direct factor terms.** rnaPolKcat and the mRNA-degradation kcat also enter the
  factor directly, not only through the pools. KIM-228's method goes through ∂ℓ/∂k, the
  partials of the factor's rates (its Divergences, item 1):
  - rnaPolKcat enters the rates k[g, j] through the rate law, so its partial is
    Σ ∂ℓ/∂k · ∂k/∂rnaPolKcat, from the ∂ℓ/∂k the pool gradient already computes. That
    changes only the rate-law step.
  - The mRNA-degradation kcat enters through μ_g = krnadeg / len_g (krnadeg is that
    kcat), which is not a rate the pass reads through k. Its partial needs one more
    dual in each window's pass: width 3 instead of 2. Its cost is not measured; the headroom in §7 bounds it.
- **Own-protein counts and CellV.** The full cell's transcription reads them (KIM-177:
  29 own-protein promoters, and CellV on all 486 rules); KIM-185's stand-in does not.
  By KIM-228's argument they change only the rate-law step (∂k/∂input). In the
  composite adjoint they add terms to each save's λ jump, over the protein and volume
  states, as the pools do now. While the rates come from the mean field, they are the
  same for every cell, so the cache over cells is unchanged.
- **The 1 s switch offset.** The factor's own switch falls 1 s before each save
  (`src/transcript_factor.jl`); this run reads the pools at the save. That moves
  ℓ_tx's value, not its cost: the windows and keys are the same. Reading at the switch
  instead would put each jump 1 s inside a segment, one more stop of the backward
  solve a segment.

## 7. Recommendation for the route decision

- **R1 stays feasible.** The best combination projects to 4.4 days a chain at B = 6,
  on 17 cores, at 9,000 gradients: about 1,800 CPU-h a chain and 7,200 for 4 chains.
  The target holds to 14,200 gradients a chain.
- **Use the composite adjoint, with the factor on 16 workers.** It is 1.7× faster than
  the composite duals. For the mean field alone the adjoint is 12.8× faster than
  KIM-195's duals at B = 6 (§3).
- **Try KIM-229's order on the full cell first:** the MAP, −H (its 2B columns in
  parallel), then a few thousand densities (14.6 s each on 16 workers) and k̂. If k̂
  passes, no chain is needed. If it fails, −H gives the dense metric for the chains.
- **Risks to the projection, none measured:**
  - the 9,000 gradients;
  - the real block's constants, CellV and own-protein inputs, and the 1 s switch
    offset (§6a). The one most likely to add cost is the mRNA-degradation kcat's extra
    partial in the factor's window pass. The headroom bounds it: the target allows 67.2 s a gradient
    at 9,000 gradients, 24.7 s above the measured 42.5 s, which is more than the whole
    factor term (21.8 s). So the factor term could double and the chain stay under
    7 days (6.7 days at 64.3 s);
  - the production stack. The chain will run on main's stack (ForwardDiff 1,
    SciMLBase 3, OrdinaryDiffEq 7, since KIM-236), which this run did not time;
  - cores. The timing job held a whole node; 17 cores a chain on a 17-core
    allocation, and 4 chains sharing one 64-core node, were not measured;
  - the adjoint's run-to-run spread under NUTS.
- The route call is Tom's (KIM-187: R1 provisionally).

## 8. Changes from the plan

- **Check (c) amended after smoke job 22224466** (§2; Decision log 2026-12-03).
- **The `factor` stage is post hoc** (commit de793f3), added after the full run showed
  the pool gradient at 81.2 s on one worker and 21.1 s on 16, against KIM-228's 52.6 s
  and 7.3 s. Its first question was whether the mean field's pools caused it; they do
  not.
- **`agreement.jl` is post hoc.** It reads the gradients the time stage stored.
- **Smoke runs.** Five before or beside the full run (`smoke1`–`smoke5` in the output
  directory). A preflight hit the home quota (job 22223141), so the depot moved to /fred;
  smoke1 then failed to find ForwardDiff on that depot path (job 22223345; fixed in the
  launcher, 65ee75b); smoke2 on a world-age error (3f80647); smoke3 on check (c)
  (above). smoke4 (d5bb156) passed every stage; smoke5 is the factor stage's smoke.

## 9. Reproducing

The branch merges main after the runs. main's KIM-236 moves InferCell to ForwardDiff 1
and SciMLBase 3; this environment pins ForwardDiff 0.10.39 and SciMLBase 2.153.1. At
the branch's head the environment still loads InferCell, with a warning, but a rerun
there would mix the two stacks. Run each stage from a detached worktree at the commit
that produced it:

```bash
# check, time and cells: d5bb156
dev/scripts/fullcell_chain_cost/combined/combined.sh <outdir> all
# the factor stage: de793f3 (combined.jl's other stages are d5bb156's)
dev/scripts/fullcell_chain_cost/combined/combined.sh <outdir> factor
# the gradient agreement, from the time stage's output (agreement.jl exists from c76c275)
julia --project=dev/scripts/fullcell_chain_cost/combined \
    dev/scripts/fullcell_chain_cost/combined/agreement.jl <outdir>/time.jls
```

`SMOKE=1` runs every stage at 3 cells, 12 genes and a 300 s window: a plumbing pass,
never a result. Job ids are in `results/run/jobs.tsv`.

**Inputs outside the repo**, read by the included scripts at fixed paths on /fred:

- the syn3A model, `/fred/oz022/tkimpson/syn3a-ensemble` at 2075809 (each stage's
  header checks it unmodified);
- KIM-185's data, `/fred/oz022/tkimpson/infercell-kim185-2026-11-26/run/data.jls`
  (SHA-256 c76df5648b42b8e1fe4a8485234f50bc368244d58b47e913196d0ace2b1fc5c6), which
  check (a) gates;
- KIM-195's ranking, `/fred/oz022/tkimpson/infercell-kim195-2026-11-27/run2/ranking.jls`
  (SHA-256 e467e7daa577ba6030c644948c4b9bbf6ee3b1592f1ea4afe584cb3f04c940bd), which sets
  the blocks. No check gates it; the hash is recorded here, on 2026-12-05;
- KIM-185's driver also names the KIM-92 and KIM-116 archives
  (`infercell-kim92-archive-2026-11-17`, `infercell-kim116-archive-2026-11-26`), read
  by its own stages (data, serial, projection), which this run does not call.

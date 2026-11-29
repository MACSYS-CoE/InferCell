# KIM-227: mean-field gradient levers on KIM-195's full-cell system

2026-11-30. Linear: [KIM-227](https://linear.app/kimpson/issue/KIM-227), a sub-issue
of KIM-194, milestone M11. It feeds KIM-194's projection of days per chain, and T1.
Outputs and logs are in `/fred/oz022/tkimpson/infercell-kim227-2026-11-29/`. Every
stage's markdown is copied into `results/run1/`, `results/run2/` and `results/run3/`,
with each run's `jobs.tsv`. Every number below cites its job.

## The answer

At B = 20, a mean-field gradient goes from 305–360 s to 21–26 s on one core. The
combination taken is the segment adjoint, with the coloured flux Jacobian, at abstol
1e-6 and reltol 1e-8. That pair is the fastest whose gradient error is no larger than
the working tolerances', within the adjoint's run-to-run spread (§4): 1.35e-6 against
1.3e-6 on GE, 5.4e-6 against 7.1e-6 on MET. The rule was chosen after the results (§6). Looser pairs that also
hold all five points are faster, at larger error: at 1e-7/1e-6 the adjoint takes 14.2 s
(GE) and 12.2 s (MET), at errors of 9.5e-4 and 2.9e-3 of max|g| (jobs 21927164,
21927172).

- **Speed-up at B = 20:**
  - Against KIM-195's code on a clean node (job 21911127): 11.9× on GE (305 s → 25.7 s)
    and 16.3× on MET (360 s → 22.1 s).
  - Against the same code timed in the same job (jobs 21932850–52), which ran slower on
    that shared node: 18× (GE), 25× (MET), 25× (BOTH).
- **The cost is roughly flat in B.** It is 21–28 s at B = 10, 20 and 40 (GE rises about
  10% from B = 10 to 40), while KIM-195's grows linearly. At B = 40 the speed-up is 35–49× in the same job.
- **Accuracy at B = 20, against a tight-tolerance reference (1e-14/1e-12).** The metric
  is max|g − g_ref| over max|g_ref|, at each of the four points with a non-zero gradient
  (θ = 0 is in §8).
  - The combination's worst is 1.35e-6 (GE) and 5.4e-6 (MET). KIM-195's dual gradient
    at the working tolerances gives 1.4e-6 and 1.0e-7.
  - Point by point, on GE the combination's error is 0.6–3.1× the duals'. On MET it is
    6× at box1 and 600–1,000× at the other three points (the duals: jobs 21914161 and
    21914167; the combination: jobs 21927167 and 21927175). At θ* the adjoint's
    run-to-run spread on MET (1.1e-6, §4) exceeds its error there (7.0e-7), so that
    point's ratio is a single draw.
  - Component by component, the GE errors differ more. The combination's worst relative
    error per point is 6.9e-5 to 3.7e-4, on small components; the duals' is 2.2e-6 to
    2.3e-5. Point by point that is 3× at θ* and 50–90× at the boxes
    (`results/diag/percomp.jl`).
  - The gap is the adjoint's tolerance error, not a floor. At 1e-12/1e-10 its worst MET
    error falls to 4.0e-8 (job 21939354). Point by point it is then 0.6–480× the duals'
    at that pair: better at box1, 480× worse at box3. That pair costs 2.3–2.7× the
    working tolerances' time in the same jobs (92–96 s a gradient, on shared nodes).
  - Whether 5e-6 matters to NUTS is not measured.
- **One core per chain.** Passes on separate processes are about 4× faster in
  wall-clock than KIM-195's threads, but take 20–40 cores and are still slower than the
  adjoint on one.
- **Argued, not measured:** at KIM-195's 9,000 gradients a chain, the mean-field term
  costs 9,000 × 21–28 s ≈ 2.2–2.9 days a chain on one core. The transcript factor
  (KIM-228) and the sampler (KIM-229) come on top. KIM-194 makes the projection.

| lever (item) | gradient path | B = 10 / 20 / 40, s per gradient (median of 3) | KIM-195's in the same job, s | speed-up | gradient error vs tight reference (B = 20, GE / MET) | job |
|---|---|---|---|---|---|---|
| baseline (1) | KIM-195's code / this loop | GE — / 305.4 / —, MET — / 360.2 / — | — | 1× (this loop 303.9 / 357.7) | 1.4e-6 / 1.0e-7 | 21911127 |
| coloured flux Jacobian (2) | duals | GE 117.6 / 224.9 / 459.9 | 209.2 / 427.3 / 887.6 | 1.78–1.96× (all blocks) | as the baseline (bit for bit) | 21914276–79 |
| value-only error norm (3) | duals | GE 234.4 / 636.4 / 909.1 | 201.6 / 522.1 / 962.8 | 0.82–1.17× (all blocks) | 4.6e-7 / 2.7e-7 | 21914148–51 |
| segment adjoint (4) | adjoint | GE 32.1 / 33.6 / 35.0 | 265.4 / 564.2 / 1004.9 | 7.5–31.6× (all blocks) | 1.3e-6 / 7.1e-6 | 21916481–84 |
| passes on processes (5) | duals, width 1, B processes | GE 44.5 / 51.1 / 60.8 wall | serial 180.8 / 358.8 / 703.6 (job 21842557) | ~4× on wall against 4 threads, on B cores (2.2–2.7× the serial CPU-s on GE) | as the baseline | 21916783–85 |
| tolerances (6) | all three | see §6 | — | — | see §6 | 21914161–84, 21916796–803, 21927161–76, 21939353–56 |
| structure (7) | — | argued: no split | — | — | — | 21916508 |
| **best combination (8)** | adjoint + colour, abstol 1e-6 | GE 25.3 / 25.7 / 27.8; MET 21.8 / 22.1 / 22.7; BOTH 22.5 / 20.9 / 22.0 | GE 236.3 / 462.6 / 968.4; MET 288.1 / 562.2 / 1114.3; BOTH 307.1 / 527.4 / 1026.2 | 9.4–49.1× | 1.35e-6 / 5.4e-6 | 21932850–52 |

The seconds in this table are from different jobs and nodes. Only the ratios within a
job are comparable. The per-block tables are in the sections below.

## How it was run

- **The harness, `levers.jl`.** It includes KIM-195's `model.jl` and
  `route_cost_meanfield.jl` unchanged, and runs in KIM-195's environment (Julia 1.11.9,
  its Manifest). It writes nothing under `fullcell_route_cost/`.
- **Its own solve loop.** `simulate2` is KIM-195's `simulate` step for step, with the
  Jacobian and the error norm as options.
- **The two other files.** The segment adjoint is in `adjoint.jl` and the
  process-parallel stage in `procs.jl`.
- **The launcher, `levers.sh`.** It submits a group of stages after a precompile job,
  from a detached worktree at a pushed commit: `levers.sh <outdir> <group>`, where the
  group is `baseline`, `reference`, `where`, a lever (`colour`, `vnorm`, `adjoint`,
  `adjoint_a6`), `tol` or `procs`; `SMOKE=1` gives a 300 s plumbing pass. Each stage
  was smoked before its first full run (smoke1–8); later variants of a smoked stage
  (tolerance pairs 7–9, the adjoint's tolerances, `adjoint_a6`) and `where` were not. The smoke outputs are not results and are not quoted here.
- **Launcher settings.** `tol` and `procs` read the levers from `LEVERS` (default
  `none`). The tolerance runs were four launches:
  - pairs 1–6, `LEVERS="none vnorm"` at 2d359f6, whose loop was fixed at 1..6 (run1);
  - pairs 7–8, `LEVERS="none vnorm" TOL_KS="7 8"` at da5b9b0 (run1);
  - the adjoint, `LEVERS=adjoint`, pairs 1–8 by default (run2);
  - pair 9, `LEVERS="adjoint none" TOL_KS=9 TOL_MEM=32G` (run3). The 32 GB was a margin
    for the tight pair's stored dense output; peak use was 3.7–8.2 GB (sacct).
- **Inputs outside the repo, hard-coded in `levers.jl`.** `K195_RUN`
  (`/fred/oz022/tkimpson/infercell-kim195-2026-11-27/run2`: KIM-195's ranking and its
  timing jobs 21842557 and 21842559) and `REF_RUN` (this issue's run1, which holds the
  tight reference). A rerun into a new outdir still reads both from there.
- **Pairing.** Every lever is timed against KIM-195's gradient in the same job,
  interleaved, with 3 repeats after a one-segment warm-up. That pairing is needed:
  - The baseline's node (dave2) was about 15% faster than job 21842557's.
  - Jobs sharing a node made the same KIM-195 gradient take 305–564 s (GE, B = 20).
- **The model and objective are KIM-195's.**
  - 2,661 states and minute segments to 3,150 s, with 52 saves.
  - The Gaussian misfit against `make_data` at θ = 0, evaluated at θ* = 0.05·(−1)^b.
  - Rodas5P with KLU, and duals in chunks of 10.

## 1. Harness and baseline (job 21911127, at 44959e1)

**Timing, B = 20, medians of 3:**

| block | KIM-195's code (s) | this loop (s) | job 21842557 (s) |
|---|---|---|---|
| GE | 305.4 | 303.9 | 358.8 |
| MET | 360.2 | 357.7 | 426.2 |

- **Steps.** Steps per pass equal job 21842557's: [14296, 14187] for GE and
  [17129, 16798] for MET. The primal at θ* takes 16,487 steps, as in KIM-195.
- **Gradient.** This loop's gradient is bit for bit KIM-195's in the same job. Against
  job 21842557's it differs by 4.0e-9 (GE) and 5.8e-14 (MET) of max|g|.
- **A suspended repeat.** One GE repeat of this loop (1,819.9 s) spans a 25-minute Slurm
  suspension during a controller outage. The median is unaffected.
- **The ranking.** The blocks are KIM-195's (`run2/ranking.jls`). The recomputed ranking
  agrees in its top 40, the most any block takes. The first difference in the full
  order is at GE rank 2188 of 2365 in job 21911127 and at rank 2203 in job 21910753,
  between fluxes equal to 14 digits. The first full run (job 21910094) stopped on a check of the whole order.
  That check is now on the top 40 (`results/diag/rankdiff.jl`).
- **Width scan** (one pass of the first W parameters, this loop):

  | W | GE pass (s) | MET pass (s) | GE in primals | MET in primals |
  |---|---|---|---|---|
  | 1 | 36.9 | 46.3 | 1.6 | 2.2 |
  | 2 | 43.8 | 56.6 | | |
  | 5 | 71.8 | 91.0 | | |
  | 10 | 149.7 | 181.3 | 6.5 | 8.5 |

  Width 5 took about an hour to compile on GE.

## 2. Coloured flux Jacobian (jobs 21914276–79, at 6671e14)

- **The colouring.** The flux Jacobian's columns are coloured greedily from the model's
  own read lists (`o.reads`), the structural pattern KIM-195's check found no entry
  outside. That gives 493 non-zeros and 8 colours. One evaluation of the fluxes under 8
  seeded partials replaces the dense nested `ForwardDiff.jacobian`.
- **Check (job 21914276).**
  - Float64, against ForwardDiff's dense Jacobian: 4.0e-15 per row.
  - Under duals (B = 20, pass 1, GE and MET): values and partials equal SegJac's
    exactly.
  - KIM-195's FD check passes on GE, MET and BOTH, worst 1.02e-7 of max|g|.
  - The gradient and steps equal KIM-195's.
- **A fix before the full run.** A first run at 2d359f6 was cancelled. Its seeding
  closure captured the tag type as a runtime `DataType`, so every evaluation was
  dispatched dynamically. Commit 6671e14 fixes it; the arithmetic is unchanged.

| block | B | KIM-195 (s) | lever (s) | speed-up |
|---|---|---|---|---|
| GE | 10 / 20 / 40 | 209.2 / 427.3 / 887.6 | 117.6 / 224.9 / 459.9 | 1.78× / 1.90× / 1.93× |
| MET | 10 / 20 / 40 | 181.7 / 366.6 / 759.5 | 97.7 / 197.8 / 387.1 | 1.86× / 1.85× / 1.96× |
| BOTH | 10 / 20 / 40 | 212.7 / 368.0 / 704.1 | 114.2 / 196.8 / 385.9 | 1.86× / 1.87× / 1.82× |

## 3. Value-only error norm (jobs 21914148–51, at 2d359f6)

- **The change.** DiffEqBase's norm on duals is sqrt(v² + Σp²), in the per-element scale
  and in the error. `value_norm` applies DiffEqBase's default to the values alone. On
  Float64 it is the default, call for call.
- **Steps.** Every dual pass takes exactly the primal's steps at θ*, B = 20, over the
  whole window: (15332, 1155) on GE and (14735, 1088) on MET (job 21914148).
- **Accuracy.** KIM-195's FD check passes, worst 1.06e-7.
- **No speed-up.** KIM-195's GE passes had taken fewer steps than its primal (14,296
  against 16,487), so pinning them to the primal adds steps.

| block | B | KIM-195 (s) | lever (s) | speed-up |
|---|---|---|---|---|
| GE | 10 / 20 / 40 | 201.6 / 522.1 / 962.8 | 234.4 / 636.4 / 909.1 | 0.86× / 0.82× / 1.06× |
| MET | 10 / 20 / 40 | 238.0 / 630.4 / 977.2 | 214.8 / 599.2 / 835.9 | 1.11× / 1.05× / 1.17× |
| BOTH | 10 / 20 / 40 | 232.6 / 451.3 / 774.4 | 219.8 / 454.2 / 820.1 | 1.06× / 0.99× / 0.94× |

## 4. Segment adjoint (`adjoint.jl`; jobs 21916481–84, at 6671e14)

**Why hand-written.** SciMLSensitivity is not in KIM-195's environment, which this issue
keeps unchanged. Its documentation, read first, says nothing on KLU, a user sparse
Jacobian, or segments chained by hand with a reset between them. It also recommends
forward mode below about 100 parameters.

**The method.** It runs backward over each minute segment.

- **λ.** λ̇ = −J(x(t))ᵀλ is solved in reversed time by FBDF with KLU, on the forward
  solve's dense output. The backward right-hand side depends on t through x(t), and
  KIM-195's `seg_tgrad!` is zero. Rodas5P would need the true ∂/∂t, so FBDF is used.
- **μ.** μ = ∫(∂f/∂C)ᵀλ dt over the segment's frozen quantities C = (k, p, c, kode). It
  is integrated by 4-point Gauss–Legendre on each backward step, with p and the block's
  kode coloured.
- **The rebuild.** It is pulled back by ForwardDiff over the 347 state entries it reads.
- **The data term.** It enters as a jump in λ at each save.
- **θ.** It enters only as k = k₀·e^θ (GE) and kode = kode₀·e^θ (MET).

**Speed-ups found by profiling.** These are plumbing, not results.

- Job 21913744 found half the time in building per-node duals that are constant over a
  segment. Hoisting them halved the cost (17ad9c4; job 21913805: 20.8 s → 10.1 s over
  120 s).
- Making the colour seeding type-stable was the 6671e14 fix of §2.

**Check (job 21916481).** The criterion was fixed in the file's header before any
number: tight tolerances, the first 300 s, B = 20 at θ*, and
max|g_adj − g_dual| ≤ 1e-6·max|g_dual|.

| block | 60 s | 120 s | 300 s (gated) |
|---|---|---|---|
| GE | 5.5e-12 | 3.2e-11 | 1.9e-10 |
| MET | 4.2e-13 | 1.1e-11 | 5.4e-11 |
| BOTH | 1.4e-12 | 1.0e-11 | 2.9e-11 |

The rebuild pull-back agrees with a dense ForwardDiff Jacobian to 3.3e-15. **PASS.**

**Timing at the working tolerances:**

| block | B | KIM-195 (s) | adjoint (s) | speed-up | steps, forward / backward |
|---|---|---|---|---|---|
| GE | 10 / 20 / 40 | 265.4 / 564.2 / 1004.9 | 32.1 / 33.6 / 35.0 | 8.3× / 16.8× / 28.7× | 16.5k / 40.6–43.7k |
| MET | 10 / 20 / 40 | 256.1 / 539.8 / 933.7 | 34.3 / 34.6 / 29.6 | 7.5× / 15.6× / 31.6× | 15.3–15.8k / 33.5–34.5k |
| BOTH | 10 / 20 / 40 | 286.0 / 518.6 / 751.6 | 35.7 / 35.1 / 27.8 | 8.0× / 14.8× / 27.0× | 15.8–17.2k / 33.2–35.1k |

At the working tolerances the adjoint differs from KIM-195's dual gradient by up to
3.9e-5 of max|g|. A continuous adjoint is not the derivative of the discrete solve.
Against the tight reference, point by point, its error is 0.5–4.8× the duals' on GE and
15–2,000× on MET (worst points 1.3e-6 against 1.4e-6, and 7.1e-6 against 1.0e-7; §6).

**The MET error is tolerance error, not a floor** (jobs 21939353–4, at 81e5b21). The
check above covers 300 s; the tight reference covers the whole window. At 1e-12/1e-10,
tighter than working, the adjoint's error over the whole window falls to 1.2e-8 (GE) and
4.0e-8 (MET), from 1.3e-6 and 7.1e-6. KIM-195's duals at that pair give 1.6e-8 and
3.0e-9 (jobs 21939355–6). The adjoint took 92 s (GE) and 96 s (MET) there, against 39
and 35 s at the working tolerances in the same jobs.

**The adjoint's gradient is not exactly reproducible** (found in review; cause not found;
`results/diag/determinism.jl`).

- **Within one job.** Tolerance job 21927161 ran the adjoint at the working tolerances
  at θ* twice, with identical inputs: once as its θ* point and once as its paired timing.
  The forward solves took 16,487 steps both times; the backward solves took 42,925 and
  42,772.
- **Across jobs.** The working pair at θ* in the nine GE tolerance jobs, all on the
  same stored data, took 42,641–42,876 backward steps, and the forward step counts never
  changed. The same configuration's gradient differs between a timing job and a
  tolerance job by 1.8e-7 to 1.1e-6 of max|g|: 18–163% of the error at θ* itself, and
  3–37% of the worst-point errors quoted against the tight reference. The timing job
  rebuilds the data, and each job rebuilds the model, so this spread may mix
  call-history dependence with small input differences; only the within-job step
  counts isolate the first. Between such jobs KIM-195's duals differ by
  at most 1.1e-8 (GE) and 5.9e-14 (MET), and within one job they repeat bit for bit
  (§1).
- **What it changes.** The adjoint's two-digit errors are single draws, and differences
  between them below about 1e-6 of max|g| are within this spread. No speed-up and no
  pass or fail changes. NUTS expects a deterministic gradient, so KIM-229 should know it.
  The forward step counts never vary, so the variation shows first in the backward
  FBDF solve; a diagnostic would compare two calls in one fresh process, segment by
  segment.

## 5. Passes on separate processes (`procs.jl`; jobs 21916783–85, at a414875)

**Setup.** 40 Distributed workers on one node, one thread each. A gradient's ceil(B/W)
passes run one per worker, at widths 1, 2, 4 and 10. Width 5 was dropped because it took
63–112 min to compile on the workers (jobs 21913776–78 timed out). Width 4 took 32–79
min.

| block | B | W = 1: wall (s), processes, CPU-s | W = 2: wall (s), CPU-s | W = 10: wall (s), processes | KIM-195 4 threads (job 21842559) |
|---|---|---|---|---|---|
| GE | 20 | 51.1, 20, 874 | 54.8, 502 | 189.3, 2 | 202.8 |
| GE | 40 | 60.8, 40, 1902 | 56.0, 1010 | 200.7, 4 | 246.2 |
| MET | 20 | 58.0, 20, 959 | 60.4, 560 | 189.2, 2 | 242.8 |
| MET | 40 | 61.0, 40, 1963 | 61.6, 1087 | 204.6, 4 | 275.0 |
| BOTH | 20 | 57.6, 20, 953 | 61.5, 524 | 212.8, 2 | 242.4 |
| BOTH | 40 | 62.9, 40, 1986 | 68.9, 1074 | 202.4, 4 | 267.8 |

- **Against the threads.** At width 1 the wall-clock is about a quarter of the 4-thread
  figure (GE, B = 20: 51.1 s against 202.8 s). Width 2 gives the same wall-clock at about
  half the CPU.
- **At equal pass counts** (W = 10), processes beat threads by 1.07–1.34×.
- **Node contention.** With 40 processes on a node, a width-1 pass takes about 1.3×
  its time alone on GE and 1.06× on MET (CPU-s per pass at B = 40 against §1's width-1
  pass, which ran on another node).
- **Caveat.** This lever is not paired in the same job: its own check names KIM-195's
  threaded job, 21842559. The serial and threaded figures ran on other nodes, so these
  ratios are approximate.
- **Against the adjoint.** It takes 28–36 s on one core (§4), so this lever is dominated.

## 6. Tolerance–speed trade-off (no rule set in advance)

**What was run.**

- Nine tolerance pairs, each on GE and MET at B = 20, through three gradient paths:
  KIM-195's duals, duals under the value-only norm, and the adjoint. Pair 9 ran for the
  duals and the adjoint only.
- Each at the five points of the tight reference: θ = 0, θ*, and three points in a
  0.1 box.
- **The reference** (jobs 21905338–9): 1e-14/1e-12, on the reference's data. Its passes
  took 131k steps (GE) and 170–240k (MET).
- **The jobs:**
  - pairs 1–6, duals and value-only norm: 21914161–84, at 2d359f6;
  - pairs 7–8: 21916796–803, at da5b9b0;
  - adjoint: 21927161–76, at 7407081;
  - pair 9, duals and adjoint: 21939353–56, at 81e5b21 (outdir run3).
- **Pairs 7 and 8** loosen abstol alone. They were added after §7's evidence.
- **Pair 9** is tighter than working. It was added to tell the adjoint's MET error from
  a floor (§4).
- **The full table** is `results/tol_summary.md`, from `tol_summary.py`.
- **Reading the errors.**
  - "gradient error" is max|g − g_ref| over max|g_ref|, the worst of the four points
    with a non-zero gradient. At θ = 0 the gradient is near zero (max|g_ref| = 2.9e-5 on
    GE, 4.1e-2 on MET), so only its absolute error means anything; §8 gives it.
  - "steps" are per pass at θ*.

| abstol / reltol | duals: GE steps, error | duals: MET steps, error | value-only: GE error, MET error | adjoint: GE s, error | adjoint: MET s, error |
|---|---|---|---|---|---|
| 1e-10 / 1e-8 (working) | 14.3k, 1.4e-6 | 17.1k, 1.0e-7 | 4.6e-7, 2.7e-7 | 31.3, 1.3e-6 | 29.4, 7.1e-6 |
| 1e-9 / 1e-7 | 9.0k, 8.0e-6 | 10.6k, 8.4e-7 | 3.8e-6, 2.5e-6 | 21.9, 1.0e-5 | 20.4, 8.1e-5 |
| 1e-8 / 1e-6 | 5.2k, 1.1e-4 | 6.1k, 5.7e-6 | 2.8e-5, 2.4e-5 | 15.3, 2.2e-4 | 13.7, 2.4e-3 |
| 1e-7 / 1e-6 | 5.0k, 3.0e-4 | 5.8k, 6.4e-6 | 1.0e-5, 1.5e-5 | 14.2, 9.5e-4 | 12.2, 2.9e-3 |
| 1e-6 / 1e-6 | 4.6k, 3.3e-4 | 5.7k, 5.9e-6 | **fails** at box2, 1.7e-5 | 13.1, **fails** | 11.9, 1.2e-3 |
| 1e-5 / 1e-5 | 3.1k, 9.1e-4 | 3.6k, 8.4e-6 | **fails**, **fails** | 10.0, **fails** | 8.6, **fails** |
| **1e-6 / 1e-8** | 7.5k, 2.2e-6 | 13.3k, 9.0e-8 | 8.0e-7, 9.9e-7 | **25.3, 1.35e-6** | **22.0, 5.4e-6** |
| 1e-3 / 1e-8 | 3.0k, 1.3e-5 | 5.6k, 1.2e-6 | 8.6e-6, **fails** | 22.3, 9.1e-6 | 18.9, **fails** |
| 1e-12 / 1e-10 | 41.4k, 1.6e-8 | 53.6k, 3.0e-9 | not run | 91.9, 1.2e-8 | 96.4, 4.0e-8 |

**What the table shows.**

- **"Fails"** means the primal took another trajectory, seen as a log-density far from
  the reference's. That was judged from the results, not by a rule set in advance:
  - At θ = 0, where the reference's log-density is about −5e-13, every pair marked as
    holding is within 5.8e-6 of it (1.4e-7 with primal step control); the failures are
    off by 2.0e6.
  - At the other points, the failures on GE are off by order one of the log-density's
    value, and the holding points by at most 3e-4 of it. On MET they are off by 1.9e-6 to 1.3e-3 of it, while every point at the
    pairs marked as holding stays at or below 2e-7.
- **The failing points** (with primal step control: the value-only norm and the
  adjoint):
  - at 1e-6/1e-6, GE box2 (−2.7e5 against the reference's −12.2);
  - at 1e-5/1e-5, θ = 0 on both blocks (−2.0e6 against about 0), GE box1 (−1.1e4
    against −23.3), and MET box1 (off by 5.3e4 of 5.4e9); MET box2 and box3 are off by
    about 9e-7 of their values, between the two;
  - at abstol 1e-3, MET θ* (off by 1.4e5 of 1.07e8), box1 and box3.
- **KIM-195's duals hold every point at every pair.** Their norm counts the partials,
  which keeps their steps tighter.
- **Choosing a pair for item 8.** No rule was set in advance, and the one used was
  chosen after these results.
  - Pairs 2, 3 and 4 also hold all five points for the adjoint, and are faster than
    1e-6/1e-8, at larger error. The fastest of them, 1e-7/1e-6, takes 14.2 s (GE) and
    12.2 s (MET) at errors of 9.5e-4 and 2.9e-3.
  - Item 8 takes 1e-6/1e-8: the fastest pair whose error is no larger than the
    working tolerances', within the run-to-run spread (§4; up to 5e-7 of max|g| on GE
    at this pair, measured at θ* only), at 0.77× the time. Its worst error is 1.35e-6 against 1.3e-6 on GE, and
    5.4e-6 against 7.1e-6 on MET.
  - Which error NUTS can bear is not measured, so the looser pairs remain a choice to
    read, not a rejected one.
- **Tightening shrinks the adjoint's error on both blocks** (pair 9): by about 100× on
  GE and 180× on MET, for 100× tighter tolerances. Its pair-9 seconds are from shared
  nodes; the working pair in the same jobs took 35–39 s, against 26.6–35.2 s in §6's
  other adjoint jobs.
- **The adjoint's backward steps do not fall with abstol** (about 43k on GE at pairs
  1, 7 and 8). The backward tolerance follows the pair's reltol alone.
- **Seconds.** The dual and value-only jobs shared nodes, and their seconds are noisy:
  the working-tolerance pair in identical configurations took 322–876 s. Read their
  cost from the steps. The adjoint jobs' pairs held at 26.6–35.2 s.

## 7. Structure, argued (job 21916508, at e3f60d9)

**What couples genes to each other and to the pools inside a minute.** From KIM-177's
inventory (`dev/notes/2026-11-26-kim177-nonclosure/`) and `model.jl`:

1. **The rates are frozen within a minute.** They are rebuilt from the mean state at each
   minute's start. No rate constant depends on the state inside a minute.
2. **No reaction couples two genes directly.** Genes interact only through 3–5 below.
3. **The hook's counters.** It pays 22 of them from the ODE pools at κ = 1 s⁻¹, through
   κ·c·p/(p + 1):
   - 5 ATP/GTP hydrolysis counters (translation, transcription, mRNA degradation,
     replication, translocation);
   - 12 NTP counters (mRNA, tRNA and rRNA synthesis);
   - 4 dNTP counters (`dATP_DNArep`, `dTTP_DNArep`, `dCTP_DNArep`, `dGTP_DNArep`);
   - `FMET_cost`.

   It also credits 4 NMP counters whole. Every gene's transcription and translation
   writes to these shared counters, and the counters drain shared pools.
4. **Second-order CME reactions** on the translation path:
   - 62 tRNA charging reactions;
   - 20 cost payments, residue counter + charged tRNA → uncharged tRNA (`LEU_cost` and
     others).

   Every gene's translation draws on the same charged tRNA pools.
5. **The ODE metabolism** links the pools to each other: 146 species and 175 fluxes.
6. **Replication.** The 491 fork steps take their constants from the dNTP pools at the
   minute's start. Gene copy number steps when a fork passes. Both are frozen within a
   minute.

**Where the steps go.** A norm returns DiffEqBase's default value and records which
species has the largest scaled residual at each error estimate. That species is the one
setting the step. Run over the primal at θ = 0, it leaves the step count unchanged
(16,487 either way) and covers 16,752 estimates (`results/run2/where.md`).

| species | share of error estimates | kind |
|---|---|---|
| `M_datp_c` | 59.2% | ODE pool |
| `dATP_DNArep` | 4.9% | the hook's dNTP counter |
| `M_nadh_c` | 4.3% | ODE pool |
| `M_dadp_c` | 4.1% | ODE pool |
| `M_g3p_c` | 3.5% | ODE pool |
| `M_glyc_c` | 3.2% | ODE pool |
| `LEU_cost` | 2.9% | residue counter |
| `dTTP_DNArep` | 2.3% | the hook's dNTP counter |
| all ODE species | 83.5% | |

- **Replication and dNTP species** (`M_datp_c`, `M_dadp_c`, the dNTP counters,
  `M_thymd_c`, `M_dgdp_c`) set about 71%.
- **The residue counters** set about 8%.
- **Gene-expression species proper** (mRNAs and proteins) appear below 1% each.

**The argument.**

- **The pool sets the step size.** The steps go to holding the dATP pool, which sits
  at fractions of a count (KIM-195: below 10 counts at 20 minute-ends, minimum 0.027),
  to abstol 1e-10. KIM-195 found the same pool near zero in SpeedyCell's cells, so this
  is the model's behaviour, not the closure's.
- **That loop crosses the boundary any split would draw.** The pool (ODE) and its
  counter (CME) are coupled through the hook at κ = 1 s⁻¹, much faster than a minute.
  - Splitting genes from each other leaves it untouched.
  - Splitting gene expression from metabolism cuts through it.
- **A split would not cut the step count.** The most it could save is the share of
  steps set by gene-expression species, which is small, so it was not built. That is
  the test the item names.
- **Cost per step is not examined.** The 146 ODE species set 83.5% of the estimates in a
  2,661-state solve. A multirate scheme might cut the cost of each step, with the fast
  pools on small steps and the CME part on large ones. That is not argued either way
  here.
- **What the evidence points to instead** is the absolute tolerance itself, which §6
  tests as pairs 7 and 8.
  - At abstol 1e-6 (reltol 1e-8) the duals take 7.5k steps a pass instead of 14.3k on
    GE, at a gradient error of 2.2e-6.
  - The adjoint runs at 0.77× the time.

## 8. Best combination (jobs 21932850–52, at ad18e37)

**The combination:** the segment adjoint with the coloured flux Jacobian, at abstol 1e-6
and reltol 1e-8 (the backward solve at reltol 1e-8). It needs no new correctness check:

- The adjoint's check (§4) does not depend on the working tolerances.
- Its error at these tolerances is §6's: 1.35e-6 (GE) and 5.4e-6 (MET) of max|g|, the
  worst of the four points with a non-zero gradient (jobs 21927167, 21927175). It holds
  the same trajectory as the reference at all five.

**At θ = 0.** The data are the model's own output at θ = 0, solved at the working
tolerances. The gradient there is near zero, and only the absolute error,
max|g − g_ref|, means anything:

| block | max\|g_ref\| | KIM-195's duals, working | adjoint, working | combination |
|---|---|---|---|---|
| GE | 2.9e-5 | 1.05e-4 | 2.9e-5 | 6.1e-5 |
| MET | 4.1e-2 | 8.6e-4 | 4.06e-2 | 8.75e-2 |

(Jobs 21914161, 21914167, 21927161, 21927169, 21927167, 21927175.)

- **At the working tolerances the figure is the reference's offset.** The tight
  reference's gradient at θ = 0 (4.1e-2 on MET, 2.9e-5 on GE) comes from the data's own
  tolerance error. A primal that takes the data's steps reproduces the data and gives a
  gradient near zero there: the adjoint at working gives 5.6e-4 (MET) and 2.0e-7 (GE),
  the value-only duals 1.0e-4 (MET). Their "error" is about the reference's gradient,
  by construction.
- **The combination departs from the data itself.** At abstol 1e-6 its primal does not
  take the data's steps. Its own gradient at θ = 0 is 4.6e-2 (MET) and 3.2e-5 (GE),
  pointing opposite to the reference's, so about half its error is the reference's
  offset and half its own departure. The value-only duals at the same pair share it
  (own gradient 4.3e-2 on MET), so it is a primal tolerance error at abstol 1e-6, not an
  adjoint error.
- **What it costs is argued, and only on GE.** There the log-density is close to
  quadratic about θ = 0: θ·g / 2ℓ is 0.94–0.99 at the four other points, where 1 is
  exactly quadratic. Its curvature along those four directions is 238–834. An error of
  6.1e-5 then moves the mode by at most about 3e-7, against a likelihood width
  (1/√curvature) of at least about 0.035. Unsampled directions could be flatter; the
  shift stays below a tenth of the width along any direction whose curvature exceeds
  100‖ε‖₂² ≈ 6e-7 (‖ε‖₂ = 8.0e-5).
- **On MET it is not argued.** θ·g / 2ℓ is 1.65–3.75, so the log-density is far from
  quadratic at |θ| ≈ 0.05, and no curvature at θ = 0 can be read from it. The same
  condition there needs every curvature eigenvalue above 100‖ε‖₂² ≈ 1 (‖ε‖₂ = 9.8e-2).
  That is not checked.

| block | B | KIM-195 in the same job (s), repeats | combination (s), repeats | speed-up | steps, forward / backward | vs KIM-195's gradient |
|---|---|---|---|---|---|---|
| GE | 10 | 236.3 (239.9, 236.3, 231.4) | 25.3 (26.8, 25.3, 24.7) | 9.35× | 7,962 / 40,603 | 6.4e-7 |
| GE | 20 | 462.6 (457.2, 468.2, 462.6) | 25.7 (25.6, 25.7, 26.2) | 18.03× | 7,961 / 42,769 | 7.5e-7 |
| GE | 40 | 968.4 (890.5, 976.4, 968.4) | 27.8 (28.1, 27.8, 26.4) | 34.83× | 7,953 / 43,992 | 1.0e-6 |
| MET | 10 | 288.1 (293.8, 288.1, 270.1) | 21.8 (21.8, 22.2, 21.8) | 13.21× | 7,421 / 34,457 | 3.1e-5 |
| MET | 20 | 562.2 (571.7, 562.2, 551.7) | 22.1 (20.6, 22.2, 22.1) | 25.49× | 7,607 / 33,207 | 4.4e-7 |
| MET | 40 | 1114.3 (1114.3, 1151.5, 828.9) | 22.7 (22.7, 23.1, 19.6) | 49.13× | 7,468 / 33,870 | 4.6e-7 |
| BOTH | 10 | 307.1 (313.0, 307.1, 288.2) | 22.5 (22.9, 22.5, 21.9) | 13.68× | 8,114 / 34,927 | 3.5e-6 |
| BOTH | 20 | 527.4 (527.7, 527.4, 513.9) | 20.9 (20.9, 20.6, 25.9) | 25.25× | 7,476 / 34,932 | 3.5e-5 |
| BOTH | 40 | 1026.2 (1026.2, 1068.5, 859.3) | 22.0 (22.8, 22.0, 20.5) | 46.70× | 7,610 / 33,254 | 3.7e-7 |

The stage files' header line, "abstol 1.0e-10, reltol 1.0e-8", gives KIM-195's side of
the pair; the combination ran at abstol 1e-6, as their "Lever:" line says.

**Caveats on the speed-ups.**

- **Node contention.** The three jobs shared dave22, and KIM-195's gradient there was
  1.5–1.6× slower than on the baseline's clean node (GE B = 20: 462.6 s against
  305.4 s).
- **Against the clean baseline** (job 21911127), the B = 20 speed-ups are 11.9× (GE) and
  16.3× (MET).
- **Why the in-job ratio may be generous.** Contention may weigh less on the adjoint
  than on the duals, so the in-job ratios may overstate the speed-up. The clean-node
  ratios are the conservative ones.

**Where the time goes now.** On GE the backward solve takes 40–44k of the 48–52k steps.
Its tolerance follows reltol alone. Loosening it is the next lever, and is not tried
here.

## Checks

| check | tolerance | result | job |
|---|---|---|---|
| this loop against KIM-195's code, B = 20, GE and MET | bit for bit, same steps | equal | 21911127 |
| baseline against job 21842557 | same steps | equal; gradient 4.0e-9 / 5.8e-14 of max\|g\| | 21911127 |
| coloured Jacobian against ForwardDiff's dense one, per row | 1e-8 | 4.0e-15; under duals 0 | 21914276 |
| coloured Jacobian: KIM-195's FD check (1e-14/1e-12, 300 s) | 1e-6·max\|g\| | worst 1.02e-7, PASS | 21914276 |
| value-only norm: steps against the primal | equal (reported) | equal on GE and MET | 21914148 |
| value-only norm: KIM-195's FD check | 1e-6·max\|g\| | worst 1.06e-7, PASS | 21914148 |
| adjoint: rebuild pull-back against dense ForwardDiff | 1e-10 | 3.3e-15 | 21916481 |
| adjoint against duals (1e-14/1e-12, 300 s, B = 20) | 1e-6·max\|g\| | worst 1.9e-10, PASS | 21916481 |
| adjoint: KIM-195's FD check | 1e-6·max\|g\| | through the coloured duals: within 1.9e-10 of them, and they pass FD at worst 1.02e-7 | 21916481, 21914276 |
| recording norm leaves the steps unchanged | equal | 16,487 = 16,487 | 21916508 |

## Jobs

| stage | jobs | commit | outdir |
|---|---|---|---|
| tight reference, GE and MET | 21905338–9 | d606481 | run1 |
| baseline (first run stopped on the whole-order ranking check) | 21910094; 21911127 | d606481; 44959e1 | run1 |
| ranking diagnostic | 21910753 | (script in `results/diag/`; commit not recorded) | diag |
| coloured Jacobian, check and timing | 21914276–79 | 6671e14 | run2 |
| value-only norm, check and timing | 21914148–51 | 2d359f6 | run1 |
| adjoint plumbing and profiles (not results) | 21913252; 21913744, 21913805 | (scripts in `results/diag/`; commits not recorded) | diag |
| adjoint, check and timing | 21916481–84 | 6671e14 | run2 |
| passes on processes | 21916783–85 | a414875 | run2 |
| where the steps go | 21916508 | e3f60d9 | run2 |
| tolerances, duals and value-only norm, pairs 1–6 | 21914161–84 | 2d359f6 | run1 |
| tolerances, pairs 7–8 | 21916796–803 | da5b9b0 | run1 |
| tolerances, adjoint | 21927161–76 | 7407081 | run2 |
| best combination | 21932850–52 | ad18e37 | run2 |
| tolerances, pair 9 (precompiles 21939351–2) | 21939353–56 | 81e5b21 | run3 |

**Cancelled as stale, with Tom's permission.** Their ids are in `run1/jobs.tsv`, and in
`smoke5/jobs.tsv` in the outdir on /fred (smokes are not copied here):

- 21914143–46: colour at 2d359f6, before the type fix;
- 21913740–43: the adjoint smoke at 2a14c91, before the hoist.

**Smokes** (plumbing, not results): `smoke1`–`smoke8`.

**CPU.** 749 CPU-h in all, smokes and cancelled jobs included (Slurm's elapsed × cores):

| stage | CPU-h |
|---|---|
| process stage | 617: the three production jobs at 41 cores, 544; smoke6 (3 jobs at 11 cores, timed out), 66; smoke8, 6 |
| tolerances | 47 |
| timing | 33 |
| reference | 30 |
| checks | 17 |
| baselines | 4 |
| precompiles and diagnostics | 1 |

Every launch was under the 1,000 CPU-h flag line.

## What this does not settle

- **The 9,000 gradients a chain is KIM-195's figure, argued.** KIM-229 tests the sampler
  levers on it.
- **BOTH has no tight reference.** The adjoint differs from KIM-195's dual gradient by
  3.5–3.9e-5 of max|g| at B = 20, the largest disagreement here, and nothing decides
  between them.
- **abstol 1e-6 rests on five points.** At pairs 5, 6 and 8 the primal jumped to
  another trajectory at one or more of them, on the path the adjoint uses. A chain goes beyond a 0.1
  box. The fallback that does not depend on abstol 1e-6 is §4's adjoint at the working
  tolerances: 28–36 s a gradient, also roughly flat in B.
- **The tight reference exists only at B = 20.** The combination's error at B = 10 and
  40 is not measured against it. At those B it is reported against KIM-195's gradient
  only: up to 3.1e-5 of max|g|.
- **Whether a gradient error of about 5e-6 of max|g| matters for NUTS is not measured.**
  On MET it is 6–1,000× KIM-195's error at the working tolerances, point by point.
  It is tolerance error (§4), so tightening shrinks it: at 1e-12/1e-10 the worst error
  is 4.0e-8, and point by point 0.6–480× the duals' at that pair. That pair took 92–96 s
  a gradient on shared nodes, where the working pair also ran slow. Scaled within each
  block by the working pair (2.3× on GE and 2.7× on MET, times the working pair's
  31.1–35.2 s and 26.6–29.4 s in the other tolerance jobs), it is 73–82 s, or about
  7.6–8.5 days a chain at 9,000 gradients: above the 7-day target on both blocks.
  Pairs between it and working were not run.
- **The adjoint is not exactly reproducible.** Its backward step count varies between
  identical calls in one job, and its gradient between jobs by up to about 1e-6 of
  max|g|; the cause is not found (§4).
- **The transcript factor's gradient (KIM-228) is not in these figures.**
- **The width-4 and width-5 compile times are unexplained.** It takes about an hour to
  compile Rodas5P under DualSparseKLU with those widths. A chain at width 10 or 1 does
  not meet it.

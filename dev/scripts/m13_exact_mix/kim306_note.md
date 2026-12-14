# KIM-306: a gene whose birth rate is 0 at a window's start

## What broke

KIM-245's exact chain ref_3/4 crashed in sweep 35 (job 23061713, at 09cabd1).
Replays from its sweep-34 checkpoint gave the same crash (jobs 23331355 and
23342589). In window [420, 480) s:

- genes 1 and 2 had birth rate `k = k2 = 0.0` at the window's starting constants;
- the reference held births 6 → 7 and 5 → 6, all in the window's last second;
- so `lp60 = lp1_prev = −Inf`, `lp1_new = −9.87` and `met = 8.32`, and the pinned
  particle's weight was `−Inf + finite − (−Inf)`, which is NaN;
- 3 of the 19 fresh particles were at −Inf, and `_categorical` failed on the NaN.

## The target and the proposal

Transcription's rate constants are rebuilt every 60 s:
- `CoreATranscription(; interval = 60.0)`, and `build_m13` keeps the default;
- only charging (`TrnaChargingJump`, 1 s) rebuilds every second.

So the window's target for gene g is the transcript factor of
`docs/src/api/conditional-sampler.md`, `[P_{R_{m−1}}(59) · P_{R_m}(1)](y_{m−1}, y_m)`:
- the first 59 s run at the constants `R_{m−1}`, which were rebuilt at 60(m−1) − 1;
- the last second runs at `R_m`, rebuilt at 60m − 1 from the particle's own pools.

`R_{m−1}` and `R_m` are known only once the path has reached 60m − 1. The
proposal (D16.3; KIM-242 for M13) therefore works in two steps.

1. **The first 59 s.** It bridges each gene over 60 s at `R_{m−1}`, from `y_{m−1}` to
   `y_m`, and keeps the first 59 s. This proposes the count c at 59 s and the path
   to it, with density
   `P_{R_{m−1}}(path₀‥₅₉) · P_{R_{m−1}}(c → y_m; 1) / P_{R_{m−1}}(y_{m−1} → y_m; 60)`.
2. **The last second.** It bridges each gene from c to `y_m` at `R_m`.

Every other reaction is simulated from its own law given the transcripts, so it
cancels against the target. The incremental weight is therefore

    w = P_{R_{m−1}}(y_{m−1} → y_m; 60) · P_{R_m}(c → y_m; 1) / P_{R_{m−1}}(c → y_m; 1) · L_met,

which is `lp60 + lp1_new − lp1_prev + met`.

## The hole

Suppose gene g's birth rate under `R_{m−1}` is 0 over the whole window. This happens
when a pool its rebuild reads is drained to 0 (see the scan below). A bridge at rate
0 can then propose deaths only. The target still allows births in the last second,
at `R_m`. So the proposal misses every path that has a birth in the last second.

- **A rise** (`y_m > y_{m−1}`). Every fresh particle has `lp60 = −Inf` and gets
  weight 0. A reference that holds such a path gets NaN. This is the crash.
- **No rise** (`y_m ≤ y_{m−1}`). The bridge proposes only paths with no births, so it
  misses paths that die below `y_m` and are born back in the last second. Nothing
  fails, and the kernel is biased. The new test shows the size on the toy below.

## The fix: propose such a gene forward

The rule, gene by gene: if `R_{m−1}`'s birth rate is 0 over the whole window, the
gene is proposed forward, not bridged.
- Its births and deaths over the first 59 s join the reactions simulated from the
  composition's own law, given the other genes' bridges.
- Its last second is bridged at `R_m`, as for every gene.

This rule is `_forward_genes` in `src/csmc.jl`: `k == 0 && k2 == 0` from `_birth_pieces`.

**The weight for a forward gene.** Its proposal density over the first 59 s is the
target's own, so it cancels. That leaves `P_{R_m}(c → y_m; 1)` alone: its terms
drop out of `lp60` and `lp1_prev`, and stay in `lp1_new`.

**Why the weight stays exact.**
- **Mode.** The mode is a deterministic function of the particle's own window-start
  state and its walk path. The walk is proposed first, from its own law.
- **Same rule for every particle.** The proposal conditions on both inputs, and the
  reference and fresh particles apply the same rule.
- **Support.** For a forward gene, the proposal covers every path the target allows:
  it is the target's own law on the first 59 s and a bridge at `R_m` in the last
  second. For a bridged gene the birth rate is positive somewhere in the window, so
  the bridge covers every path too.
- **A reference outside the target.** A reference whose zero-rate gene has a birth
  in the first 59 s has target density 0. It gets weight 0, and `csmc_sweep` then
  stops with an error, since a reference must lie in the target's support.

**What it changes.**
- **Other windows.** A window with no zero-rate gene runs exactly as before. Its
  arithmetic, summation order and random stream are unchanged, so M0 is unchanged
  bitwise. The M0 comparison is below.
- **Guard.** `csmc_sweep` now stops on a non-finite reference weight or a NaN weight,
  with the window, rather than failing inside the resampling.

**Why not the issue's two candidates.**
- **A floor ε on the guide's rate.** This needs the path likelihood ratio
  `(k/ε)^n · e^{−(k−ε)·59}` for every gene and window. At k = 0 it wastes almost
  every proposal.
- **A defensive mixture with the forward proposal.** This needs both proposal
  densities on every path.

Forward mode needs neither, and it changes nothing where k > 0.

## Results

Outputs and logs are under `/fred/oz022/tkimpson/infercell-kim306-2026-12-14/`
(`jobs.tsv` lists each job with the commit it ran).

**The cause** (`kim306_scan.jl`, job 23359124, on a copy of the sweep-34
archive). The sweep-34 archive has one cell-window, of 500, with a gene at rate
0 over the window: cell 25, window 8, [420, 480) s, genes 1 and 2.
- The live GTP pool was exactly 0.0 at the rebuild at 419 s, so both genes'
  transcription slots were set to 0.0.
- They stayed at 0.0 to 479 s, while GTP recovered to 0.03–0.55 mM.
- The rebuild at 479 s set them to 0.0062 and 0.0086.
- The reference's births (6→7 and 5→6) all fall in that last second.

**How often** (same script, copies of the 11 running chains' checkpoints, jobs
23359136, 23359139, 23359142). In each chain's current reference, 0 of 500
cell-windows have a gene at rate 0. That is one snapshot per chain. It does not
say how often earlier sweeps, or fresh particles, met one.

**The unit tests** (`test/test_csmc_zero_rate.jl`):
- At main's `src/` (job 23360056), 5 of 15 fail:
  - the reference's log weight is NaN; the exact value is −1.767;
  - on a rise, every fresh particle is at −Inf;
  - the mean weight misses the forward-SSA probability by 0.1665 on the rise
    (tolerance 0.024) and by 0.0555 on the fall (tolerance 0.014). The fall
    raises no error: it is a silent bias.
- At the fix (job 23360057), 15 of 15 pass.

**The full suite** at bfda06f: 40,052 of 40,052 pass (job 23359590).

**M0 is unchanged.** Three exact sweeps on M0 at main's `src/` (job 23360059)
and at the fix (job 23360061) give draws with the same sha256,
`54c209866ba0…0aa811`.

**KIM-242's Geweke check on the scaled-down M13**, 64 chains × 40 steps,
frozen rule every |z| ≤ 3 over 16:
- As run (chains in jobs 23360390–23360446 at b4eb84e, merge job 23379283): PASS, max |z|
  1.61 (k_chg). No gene-window went forward, so this run checks that the bridge
  path is unchanged, not forward mode.
- Forward mode forced on every gene (chains in jobs 23376318–23376343 at e7271b6, merge
  job 23389584): PASS, max |z| 2.51 (k_b). All 163,840 gene-windows of the
  81,920 window proposals went forward (2 genes a window), and 0.534 of windows
  had a fork (0.511 as run), so this run exercises forward mode throughout.
- A first forced run (jobs 23360391–23360450) was not forced: `KIM306_FORCE=1`,
  set on the launcher, did not reach the jobs, and all 16 logged it false. The
  cause was not found. Its merge (job 23376192) gives the same table as the run
  above and is not used. The switch is now an argument (e7271b6).

**The crashed chain's sweep 35** (`kim306_replay.jl`, job 23360507, from a copy
of the sweep-34 archive):
- At [420, 480) s, cell 25's reference has log weight −1.746, where main gave
  NaN. This value is from a call made before the sweep, with every other cell's
  latents at sweep 34. Inside the sweep, cells 1–24 have new latents by then, so
  the bulk term differs. The in-sweep weight was finite too: the sweep completed,
  and `csmc_sweep` now raises an error on a non-finite reference weight.
- The sweep completes in 4,129 s.
- Block 3 made 10,000 window proposals, and 14 gene-windows among them went
  forward. That is more than the reference's 2, so fresh particles went forward
  too. The count is not broken down by cell; it may come only from particles at
  cell 25's window 8 that share the reference's state.

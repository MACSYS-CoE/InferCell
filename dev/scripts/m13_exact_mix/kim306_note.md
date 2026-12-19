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

The rate is a property of each particle's own window-start state, so only the
particles whose state has it are affected. In the crash, 3 of the 19 fresh
particles were.
- **A rise** (`y_m > y_{m−1}`). An affected fresh particle has `lp60 = −Inf` and
  gets weight 0. A reference that holds such a path gets NaN. This is the crash.
- **No rise** (`y_m ≤ y_{m−1}`). The bridge proposes only paths with no births, so it
  misses paths that die below `y_m` and are born back in the last second.
  - For fresh particles nothing fails, and the kernel is biased. The new test shows
    the size on the toy below.
  - A reference that holds such a path has a finite `lp60` and `lp1_prev = −Inf`,
    so its weight is +Inf, and normalising the weights gives NaN: a crash too.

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
  second. A bridged gene needs a positive birth rate under `R_{m−1}` in the last
  second, not just somewhere in the window. In M13 that holds: a gene's rate is
  k·G, and the walk only raises the copy number G (k2 = 2k), so k > 0 means the
  rate is positive throughout. A model whose walk could drop a rate to 0 inside
  the window would need the rule to test the last second.
- **A reference outside the target.** A reference whose zero-rate gene has a birth
  in the first 59 s has target density 0. It gets weight 0, and `csmc_sweep` then
  stops with an error, since a reference must lie in the target's support. Under an
  annealing `schedule` it need not stop: there the reference's own weight does not
  enter. No M13 run anneals; its second-by-second proposal refuses a schedule.

**What it changes.**
- **Other windows.** A window with no zero-rate gene runs exactly as before. Its
  arithmetic, summation order and random stream are unchanged, so M0 is unchanged
  bitwise. The M0 comparison is below.
- **Guard.** `csmc_sweep` now stops on a non-finite reference weight or a NaN weight,
  with the window, rather than failing inside the resampling.

**Why not the issue's two candidates.**
- **A floor ε on the guide's rate.** This needs the path likelihood ratio
  `(k/ε)^n · e^{−(k−ε)·59}` wherever the floor binds. At k = 0 it wastes almost
  every proposal.
- **A defensive mixture with the forward proposal.** This needs both proposal
  densities on every path.

Forward mode needs neither, and it changes nothing where k > 0.

## Results

Outputs and logs are under `/fred/oz022/tkimpson/infercell-kim306-2026-12-14/`
(`$O` below). `jobs.tsv` lists each job by name with the commits it ran: `script@`
is the tree the script came from, `project@` the tree whose `src/` ran. Project
trees are detached worktrees `$O/tree_<commit>`. The scan jobs read `kim306_scan.jl`
from the branch's own worktree; it is unchanged since 04879f4. Jobs went through
this directory's `launch.sh`, except the M0 pair (`dev/scripts/m13_exact/launch.sh`)
and the suite (`sbatch test/run_tests.slurm`).

Inputs outside the repo:
- KIM-245's run directory, `/fred/oz022/tkimpson/infercell-kim245-2026-12-13/run`
  (`data/ref_{1,2,3}.jls`);
- `$O/ckpt/`, copies of KIM-245's checkpoints taken 2026-12-14, checked against
  `$O/ckpt/SHA256SUMS`. `ref3_chain4_sweep34_archive.jls` is the crashed chain's
  sweep-34 archive.

Commands, each `julia --project=<project tree> --threads=<n> <script> <args>`:

| jobs.tsv names | script, threads | arguments |
|---|---|---|
| `k306_scan_archive`, `k306_scan_ref{1,2,3}` | `kim306_scan.jl`, 4 | `<KIM-245 run> $O/scan_<name>.tsv <i>:$O/ckpt/<file> ...` |
| `k306_test_prefix2`, `k306_test_fix2` | `kim306_run_test.jl`, 1 | none; project tree 049be10 (main's `src/`) or b4eb84e |
| `k306_m0_main`, `k306_m0_fix` | `dev/scripts/m13_exact/m0_sweeps.jl`, 5 | `run $O/m0_{main,fix}.jls`; each log prints the draws' sha256 |
| `k306_gw_0`…`k306_gw_15` | `kim306_geweke.jl`, 1 | `chains $O/geweke_m13 <4k+1> 4 40` |
| `k306_gwF_0`…`k306_gwF_15` | `kim306_geweke.jl`, 1 | `force chains $O/geweke_m13_forced2 <4k+1> 4 40` |
| `k306_gw_merge`, `k306_gwF_merge` | `kim306_geweke.jl`, 1 | `merge $O/geweke_m13`, `force merge $O/geweke_m13_forced2` |
| `k306_replay35` | `kim306_replay.jl`, 5 | `<KIM-245 run> $O/ckpt/ref3_chain4_sweep34_archive.jls $O/replay_sweep35.jls` |

Geweke output directories: `geweke_m13` is the run as is; `geweke_m13_forced2` is
the forced run; `geweke_m13_forced` (`k306_gwf_*`) is the attempt that was **not**
forced, kept only as a record.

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
cell-windows have a gene at rate 0. That is one snapshot per chain, and of the
references only. It does not say how often earlier sweeps, or fresh particles, met
one. The replay below shows fresh particles do.

**The unit tests** (`test/test_csmc_zero_rate.jl`):
- At main's `src/` (job 23360056), 5 of 15 fail:
  - the reference's log weight is NaN; the exact value is −1.767;
  - on a rise, every fresh particle is at −Inf;
  - the mean weight misses the forward-SSA probability by 0.1665 on the rise
    (tolerance 0.024) and by 0.0555 on the fall (tolerance 0.014). The fall
    raises no error: it is a silent bias.
- At the fix (job 23360057), 15 of 15 pass.
- Added after review, run in PR #244's CI:
  - on the toy, a reference with a birth at rate 0 in the first 59 s gets −Inf,
    and `csmc_sweep` stops with the new error;
  - on M13's second-by-second proposal (`test/test_m13_exact.jl`), gene 1's
    constant at 0 puts gene 1 forward while gene 2 is bridged. Fresh particles
    replayed as the reference give the same driver and weight; one of them has a
    gene-1 death in the first 59 s; and its weight as the reference equals one
    composed gene by gene without the sampler's masks. On the login node the
    testset fails if the forward gene's reactions are dropped from the proposal
    or the masks are ignored.

**The full suite** at bfda06f: 40,052 of 40,052 pass (job 23359590).

**M0 is unchanged.** Three exact sweeps on M0 at main's `src/` (job 23360059)
and at the fix (job 23360061) give draws with the same sha256,
`54c209866ba0…0aa811`.

**KIM-242's Geweke check on the scaled-down M13**, 64 chains × 40 steps,
frozen rule every |z| ≤ 3 over 16:
- **As run** (chains `k306_gw_0`…`k306_gw_15` at b4eb84e, merge job 23379283 at
  e7271b6): PASS, max |z| 1.61
  (k_chg). No gene-window went forward, so this shows the bridged path still
  passes; it does not test forward mode. KIM-265 ran the same `geweke.jl` at main
  e86f62f with the same seeds (jobs 22368489–22368504; `geweke_result.md`): max
  |z| 1.61 and σ_b's z −0.11 and −0.70, as here.
- **Forward forced on every gene** (`k306_gwF_0`…`k306_gwF_15` and merge job
  23389584, all at e7271b6):
  PASS, max |z| 2.51 (k_b). All 163,840 gene-windows of the 81,920 window
  proposals went forward (2 genes a window), and 0.534 of windows had a fork
  (0.511 as run).
  - Forcing sends every gene forward whatever its rate. So this run tests forward
    mode at positive rates. It never meets a zero rate, never mixes forward and
    bridged genes in one window, and never hits the zero-density rule for a
    reference.
  - Both of k_b's moments are near the limit (z = 2.33 and −2.51), against 0.09 and
    −0.07 as run. It passes the frozen rule; the margin is thin.
- **A first forced attempt** (`k306_gwf_0`…`k306_gwf_15`) was not forced: `KIM306_FORCE=1`, set on
  the launcher, did not reach the jobs, and all 16 logged it false. The cause was
  not found. Its merge (job 23376192) gives the same table as the as-run merge and
  is not used. The switch is now an argument (e7271b6).

**The crashed chain's sweep 35** (`kim306_replay.jl`, job 23360507, from a copy
of the sweep-34 archive):
- At [420, 480) s, cell 25's reference has log weight −1.746, where main gave
  NaN. This value is from a call made before the sweep, with every other cell's
  latents at sweep 34. Inside the sweep, cells 1–24 have new latents by then, so
  the bulk term differs. The in-sweep weight was finite too: the sweep completed,
  and `csmc_sweep` now raises an error on a non-finite reference weight.
- The sweep completes in 4,129 s.
- Block 3 made 10,000 window proposals, and 14 gene-windows among them went
  forward: the reference's 2 and 12 of fresh particles.
- At least one of the 14 lies outside the crash window (cell 25, window 8).
  - KIM-245's debug job 23331355 ran main's `src/` from the same checkpoint and the
    same random state. At that window it had 3 fresh particles at −Inf, and on main
    a fresh particle with a zero-rate gene on a rise is at −Inf. So at most
    2 + 3 × 2 = 8 of the 14 lie there.
  - Either some came earlier in the sweep, which would make the replay diverge
    from main, or none did and at least 6 came later.
  - This assumes the jobs reproduce bitwise across hosts, which is inferred, not
    observed.
- So, within one sweep, fresh particles met zero-rate windows away from the crash.
  On main, each of those was silently mis-weighted (weight 0 on a rise, biased on
  a fall), and the reference scan above cannot see them.

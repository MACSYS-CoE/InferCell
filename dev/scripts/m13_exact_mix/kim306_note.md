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

Filled in from the runs, with job ids; outputs under
`/fred/oz022/tkimpson/infercell-kim306-2026-12-14/`.

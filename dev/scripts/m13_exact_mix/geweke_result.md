# KIM-265: Geweke tests of the joint move

The statistic, the scaling and the frozen rule (every |z| ≤ 3 over 16) are
KIM-242's, in `dev/scripts/m13_exact/geweke_lib.jl`. Runs are from detached
worktrees under `/fred/oz022/tkimpson/infercell-kim265-2026-12-06/`, submitted by
`launch.sh`, which records every job in `jobs.tsv` in each outdir.

## Run 1: FAIL in every mode, from the start draws

At e7a34e7: 64 chains of 40 steps per mode, chain i seeded `265_400_000 + i` in
every mode, as 16 one-core jobs of 4 chains per mode (jobs 22367251–22367299). The
move ran at the pilot's scales (0.01 on ln k_chg, 0.1 on ln k_b), one step per
sweep. The merge was run on the login node against 200,000 prior draws.

| mode | max \|z\| | σ_b z (1st, 2nd moment) | acceptance k_b, k_chg | verdict |
|---|---|---|---|---|
| joint_only | 3.44 | 1.58, −3.44 | 0.935, 0.920 | FAIL |
| joint_block2 | 3.84 | 1.75, −3.84 | 0.924, 0.924 | FAIL |
| sabotage (prior dropped) | 3.13 | 1.41, −3.13 | 0.953, 0.916 | FAIL |

Every failure is on σ_b's second moment. The other 15 tests are within |z| ≤ 2.6
in every mode.

**Main passes at today's stack.** KIM-242's own `geweke.jl`, unchanged, at main
e86f62f with KIM-242's seeds (`242_400_000 + i`): jobs 22368489–22368504, max
|z| = 1.61, σ_b z −0.11 and −0.70. PASS.

**The start draws carry the failure.** The same statistic on each chain's start row
alone gives the following:

| run | σ_b z, start row | σ_b z, steps 2–41 |
|---|---|---|
| KIM-265, seeds 265_400_000 + i | 1.53, −2.99 | 1.58, −3.44 |
| main, seeds 242_400_000 + i | −0.70, −0.14 | −0.08, −0.74 |

The start rows are exact prior draws, made before any sweep, and they already sit
at −2.99. σ_b mixes slowly (corr(start, last) 0.33–0.44), so the chains keep their
starts. The three modes share one set of starts, so they are one observation, not
three.

**What run 1 could not test.**
- **k_chg.** At w = 0.01 its corr(start, last) is 0.997, so the move hardly moves
  it.
- **The sabotage had no power.** Dropping the prior at w = 0.1 shifts ln k_b too
  little to see. Its k_b z were 0.36 and −0.27.

## Run 2: redesigned (post-hoc, Tom's call of 2026-12-07)

The rule is the same. The changes:
- a fresh seed0, `265_500_000`;
- a `control` mode with no joint move;
- the move at 0.5 on ln k_chg and ln k_b, 3 steps per sweep, so both move along a
  chain (invariance holds at any fixed scale);
- the sabotage at that scale.

The control also runs at run 1's seed0, to show the move did not cause run 1's
failure.

Results: below.

## Run 2 results: the joint move PASSES; the sabotage FAILS

At 44502cf: jobs 22375978–22376057 (16 jobs of 4 chains per mode, 5 outdirs) and
22376580. Each outdir was merged on the login node against 200,000 prior draws.
The merge logs are in `$R/gw2_<mode>/merge.log`.

| mode | seed0 | R | max \|z\| | worst test | acceptance k_b, k_chg | verdict |
|---|---|---|---|---|---|---|
| control (no joint move) | 265_500_000 | 63 | 1.28 | krnadeg mean | — | PASS |
| joint_only (block 2 skips k_b, k_chg) | 265_500_000 | 64 | 1.51 | k_chg 2nd moment | 0.730, 0.613 | PASS |
| joint_block2 (joint move and block 2, at the Geweke scales) | 265_500_000 | 64 | 1.34 | S_0607 2nd moment | 0.731, 0.602 | PASS |
| sabotage (prior term dropped) | 265_500_000 | 64 | 3.60 | k_b 2nd moment | 0.955, 0.720 | FAIL |
| control at run 1's seeds | 265_400_000 | 64 | 3.93 | σ_b 2nd moment | — | FAIL |

**The move now moves both targets.** The corr(start, last) for k_chg falls from
0.78 in the control to −0.11 (joint_only) and 0.20 (joint_block2). For k_b it is
0.04–0.16 in every mode. Each target made 7,680 proposals per mode (64 chains ×
40 steps × 3).

**The sabotage has power, but not much.** Without the prior term the move drifts
ln k_b and ln k_chg outwards, and the k_b second moment fails at z = 3.60
(k_chg's is 2.65). This is one failed test out of 16, so the margin is narrow. It
shows that the harness detects a wrong target of this size at this run size. It
does not show that it would detect a much smaller error.

**Run 1's failure came from its starts, not from the move.** The control, with no
joint move at all, fails at run 1's seeds the same way: σ_b's second moment
z = −3.93, and its start rows alone give −2.99. At the fresh seeds the same
control passes (1.28).

**One lost chain.** In control, chain 29 (job `kim265_gw2_control_7`, the first
of its 4 chains) stopped inside block 2's `rate_update`. The update drew a
promoter rate of 154.44, above the guard ceiling `TURNOVER_CEILING/RNAPOL_KCAT`
of 153.08, and the guard threw. That guard is main's code, and the joint move
does not run in control. Chains 30–32 were rerun (job 22376580), and the control
merge has R = 63. Chain 29 completed in all three joint modes, whose chains
follow other paths after step 1. Dropping one chain that reached a tail is
selection on the tail. With one chain of 63 its effect on z is small, but it is
recorded here rather than hidden. Under a prior-scale Geweke run, the guard is a
pre-existing limit of block 2 (KIM-242's run did not reach it).

# KIM-268: Geweke on the wider S

k_chg's move now re-times charging and CoreATranslation_1, _2 and _3 (on the
scaled-down M13 too: `joint_moves(g)` gives those four reactions, and block 2's
k_chg reactions are the charging reaction alone). The design is run 2's, unchanged:
64 chains of 40 steps per mode, chain i seeded `265_500_000 + i`, the move at 0.5 on
ln k_chg and ln k_b with 3 steps per sweep, 16 one-core jobs of 4 chains per mode,
merged on the login node against 200,000 prior draws. The rule is the frozen one:
every |z| ≤ 3 over 16 tests.

The modes are run 2's four and `sabotage_tl`, which scores k_chg's re-timed paths
with KIM-265's narrow target (translation's density counted in time, as if it were
centred). The reading rule, fixed before any chain ran: the three real modes
(control, joint_only, joint_block2) PASS and both sabotages FAIL. Otherwise the
pilot does not run.

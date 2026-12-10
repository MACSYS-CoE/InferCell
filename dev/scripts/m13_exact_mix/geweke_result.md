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

## KIM-268 results: the real modes PASS, but `sabotage_tl` also PASSES, so the pilot does not run

The stop was overridden post hoc on 2026-12-09 and the pilot ran. The R = 64 reading
below is superseded by the R = 128 run: see "Correction and R = 128" at the end.

At aa2de34: jobs 22483593–22483678 (16 jobs of 4 chains per mode, 5 outdirs under
`/fred/oz022/tkimpson/infercell-kim268-2026-12-08/geweke/`) and 22484882. The merge
logs are in `geweke/<mode>/merge.log`, or `merge_r64.log` for the three modes
rerun at R = 128 (below). The run took 203.1 CPU-h by sacct, against the
220 estimate.

| mode | R | max \|z\| | worst test | k_chg z (1st, 2nd) | acceptance k_b, k_chg | k_chg corr(start, last) | verdict |
|---|---|---|---|---|---|---|---|
| control (no joint move) | 63 | 1.28 | krnadeg mean | −0.55, 0.54 | — | 0.779 | PASS |
| joint_only | 64 | 1.95 | S_0779 2nd moment | −0.39, 0.40 | 0.738, 0.570 | −0.224 | PASS |
| joint_block2 | 64 | 2.66 | S_0779 mean | 0.75, −0.75 | 0.737, 0.559 | −0.029 | PASS |
| sabotage (prior term dropped) | 64 | 3.11 | k_chg 2nd moment | −2.57, 3.11 | 0.948, 0.697 | −0.048 | FAIL |
| sabotage_tl (translation scored as centred) | 64 | 2.79 | k_chg mean and 2nd moment | −2.79, 2.79 | 0.732, 0.568 | −0.148 | **PASS** |

**By the rule fixed before the run, this is a stop.** The three real modes pass and
`sabotage` fails, but `sabotage_tl` passes. At this run size the test cannot see the
error that the wider S invites, so the passes of joint_only and joint_block2 do not
show that the k_chg/translation part is right. The pilot was not launched.

**What the numbers show.**
- **The move decorrelates k_chg.** corr(start, last) is 0.779 in the control and −0.224
  and −0.029 with the move.
- **`sabotage_tl` is not told apart from the real move.** Its mean of ln k_chg is
  −18.817, against −18.718 under the prior and −18.732 in joint_only. Each mode's SE
  on that mean is about 0.036 (|SC − MC| / |z|), so the gap to joint_only, −0.085, is
  about 1.7 SE of the difference if the two are taken as independent. Its k_chg
  acceptance, 0.568, is joint_only's (0.570). So either the test has too little power
  at R = 64, or the wrongly scored term is small on the scaled-down M13. More chains
  help only with the first.
- **`sabotage` fails narrowly again** (3.11; KIM-265's run 2 gave 3.60), on k_chg's
  2nd moment this time, not k_b's.
- **S_0779 is the worst test in both real joint modes, with the same sign:** 1.85 and
  1.95 in joint_only, 2.66 and 2.38 in joint_block2, against 1.07 and 0.94 in the
  control. All pass. In KIM-265's run 2, joint_block2's worst test was 1.34. The cause
  is not known.
- **One control chain was lost again.** Chain 29 (job 22483600) threw at block 2's
  promoter-ceiling guard: θ = 154.44 against the ceiling of 153.08, as in KIM-265's
  run 2. Chains 30–32 were rerun (job 22484882), so the control has R = 63.

## KIM-268: how large is sabotage_tl's error? (job 22520413)

**Superseded 2026-12-10.** The shift formula here, −γ s², is low by a factor of 2; see
"Correction and R = 128" at the end. The numbers are kept as they were read, except
that the bootstrap is now job 22526859's and the κ figures, which no script printed,
are cut.

Tom approved 1 CPU-h on 2026-12-09 to choose between more chains and a stronger
sabotage. `sabotage_tl_size.jl` at 98a0888, job 22520413: 32 prior-drawn Geweke
states (seed 268_600_000 + i) × 4 proposals of k_chg's move at w = 0.5. Each
proposal is scored under the correct target and sabotage_tl's. The job ran in
14:15 (0.24 CPU-h), and its output is
`/fred/oz022/tkimpson/infercell-kim268-2026-12-08/size/size.md`.

**Δ = log α_correct − log α_sabotage_tl** (nats, 128 proposals, all finite):

| mean | SD | 5% | 25% | 50% | 75% | 95% | max | P(\|Δ\| > 0.1) | P(\|Δ\| > 1) |
|---|---|---|---|---|---|---|---|---|---|
| 0.184 | 1.065 | −0.018 | −0.000 | 0.000 | 0.000 | 0.082 | 10.03 | 0.05 | 0.05 |

- **The error is rare.** In most states |Δ/δ| < 0.01, so translation's own
  log-density barely changes with k_chg there. All of the effect is in 6 of 128
  proposals (5%), with Δ of 1.2–10 nats, all at δ > 0. sabotage_tl rejects some
  upward moves that the correct move accepts. Mean acceptance is 0.650 (correct)
  against 0.626 (sabotage_tl).
- **The predicted shift of k_chg's mean is small.** The acceptance-weighted drift
  E[δ(α_c − α_s)] / E[δ² α_c] gives an effective tilt γ = 0.114 per unit ln k_chg.
  With the prior SD of 0.693, the predicted shift is −γ s² = −0.055, with a 5–95%
  bootstrap over states of −0.141 to −0.002. Without the 6 large proposals it is
  −0.001. These were first worked out by hand from job 22520413's log. Job 22526859
  (`size2/size.md`, the tl row) prints the shift, the trimmed shift and the
  bootstrap; γ is the shift over s².
  - The Geweke run saw −0.099 against the prior (z −2.79) and −0.085 against
    joint_only. That is within the bootstrap range.
  - The least-squares fit through the origin (γ 0.762, shift −0.366, in size.md) is set by one
    proposal where both log α are below −100. That proposal does not change the
    acceptance, so the slope is not used.
- **Expected |z|.** The SE is 0.036 at R = 64, so −0.055 gives about 1.5 at R = 64 and
  2.2 on a fresh R = 128.
  - Pooled with the 2.79 already seen, the new 64 chains need z > 1.45. If their
    expected z is 1.5, that is a chance of about one half.
- **Reading.** On the scaled-down M13, the error the wider S invites is small and
  rare. Adding chains gives a coin flip at best. A sabotage with
  power has to act on most proposals, not on the rare states where translation's
  density moves with k_chg.

## KIM-268: a stronger translation sabotage, `sabotage_tl2` (Tom's call of 2026-12-09)

`sabotage_tl2` adds one part of translation's re-timed density to k_chg's correct
target. With `:loglam` it adds Σ log λ over translation's firings; with `:exposure` it
subtracts translation's exposure. KIM-265 found these two parts move with k_chg and
nearly cancel, so either alone should be wrong on most proposals. The real modes do
not change.

**Fixed before any tl2 number was read:**
- **Which part.** `sabotage_tl_size.jl` scores both parts on job 22520413's 32 states ×
  4 proposals, with the same seeds. The part with the larger predicted |shift| is
  chosen and set in `SABOTAGE_TL2_PART`.
- **Gate A.** The chosen part goes to Geweke only if all three hold:
  - its predicted |shift| / 0.036 ≥ 4, the expected |z| at R = 64;
  - P(|Δ| > 0.1) ≥ 0.5;
  - the shift with the 5% largest-|Δ| proposals left out has the same sign and at least
    half the size.
- **Gate B.** sabotage_tl2 alone runs at R = 64, L = 40, seed0 265_500_000. It must FAIL
  (max |z| > 3) before the pilot runs.

### Gate A: FAIL, so sabotage_tl2's Geweke and the pilot do not run (job 22526859)

The shift and z columns below are low by 2× (corrected table at the end). The verify
was overridden post hoc on 2026-12-09 and the pilot ran.

`sabotage_tl_size.jl` at d241f63, job 22526859: the same 32 states × 4 proposals as
job 22520413, all 128 finite. It ran in 21:16 (0.35 CPU-h). The output is
`/fred/oz022/tkimpson/infercell-kim268-2026-12-08/size2/size.md`.

| variant | Δ median | Δ 95% | P(\|Δ\| > 0.1) | P(\|Δ\| > 1) | acceptance (correct 0.650) | shift | trimmed | bootstrap 5–95% | z at R = 64 |
|---|---|---|---|---|---|---|---|---|---|
| tl (sabotage_tl) | 0.000 | 0.082 | 0.05 | 0.05 | 0.626 | −0.055 | −0.001 | −0.141 to −0.002 | 1.5 |
| tl2_loglam | 0.000 | 0.269 | 0.09 | 0.05 | 0.627 | −0.048 | +0.001 | −0.124 to −0.000 | 1.3 |
| tl2_exposure | 0.000 | 0.147 | 0.12 | 0.01 | 0.649 | −0.012 | −0.003 | −0.031 to −0.002 | 0.3 |

- **Choice.** `:loglam` has the larger |shift| (0.048 against 0.012), so it is
  `SABOTAGE_TL2_PART`.
- **Gate A fails on all three counts.**
  - Expected |z| is 1.3, not ≥ 4.
  - P(|Δ| > 0.1) is 0.09, not ≥ 0.5.
  - The trimmed shift, +0.001, has the other sign.
- **The tl row reproduces job 22520413** (shift −0.055, the same quantiles), so the
  states and the proposals are the same.
- **Reading.** On this scaled-down M13 translation's re-timed density barely depends on
  k_chg in most states: the median Δ is 0.000 for both of its parts. Any error in the
  translation part therefore lives in the same 5–10% of proposals. On this harness no
  translation sabotage of this kind, and no affordable R, will fail reliably. KIM-265
  saw the two parts nearly cancel on the full M13's ref_3 (job 22367249), not here.

**Overridden post hoc on 2026-12-09** (Decision log (from 2026-12-05), entries
2026-12-09 "KIM-268's second sabotage is replaced by a stronger one" and "KIM-268's
Geweke verify is overridden"). The pilot ran (`pilot_result.md`, jobs
22530507–22530518). The reading above ("no affordable R will fail reliably") rested
on the halved estimate and is superseded by the next section.

## KIM-268: correction and R = 128 (2026-12-10)

Decision log (from 2026-12-05), entry 2026-12-10 "Correction: KIM-268's
sabotage-size estimate was low by 2×". It set the reading rule below before any new
chain ran.

**The correction.** The predicted shift is −2 γ̂ s², not −γ̂ s². To first order the
correct chain's restoring drift on ln k_chg is E[δ² α_c] / (2 s²) per unit, half what
the old formula assumed. For a tilt in a 1-D Gaussian, γ̂/γ = 0.500. `sabotage_tl_size.jl` at 6d8de18,
job 22614863 (the same 32 states × 4 proposals; 0.39 CPU-h), output
`/fred/oz022/tkimpson/infercell-kim268-2026-12-08/size3/size.md`:

| variant | shift | trimmed | bootstrap 5–95% | expected z at R = 64 |
|---|---|---|---|---|
| tl (sabotage_tl) | −0.110 | −0.002 | −0.281 to −0.005 | 3.1 |
| tl2_loglam | −0.096 | +0.003 | −0.248 to −0.001 | 2.7 |
| tl2_exposure | −0.025 | −0.007 | −0.063 to −0.003 | 0.7 |

Gate A for `sabotage_tl2` still fails: 2.7 against the ≥ 4 needed, P(|Δ| > 0.1) 0.09
against ≥ 0.5, and the trimmed shift has the other sign.

**The rule, fixed before the new chains ran.** 64 more chains (i = 65–128) each for
`sabotage_tl`, `joint_only` and `joint_block2`, pooled with the first 64 to R = 128,
read by the frozen rule:
- both real modes PASS and `sabotage_tl` FAILS: item 5 passes, and the override and
  the KIM-245 condition are withdrawn;
- `sabotage_tl` still PASSES: the override and the condition stand;
- a real mode FAILS: stop.

**The run.** At aa2de34: 48 jobs from 22615905 to 22615965 (`jobs.tsv`,
`kim268_gw128_*`), 130.6 CPU-h by sacct. The merge ran on the login node at
aa2de34. For these three modes the R = 64 merge logs are kept as
`geweke/<mode>/merge_r64.log`, and `merge.log` holds R = 128.

| mode | R | max \|z\| | worst test | k_chg z (1st, 2nd) | k_chg mean (prior −18.718) | verdict |
|---|---|---|---|---|---|---|
| joint_only | 128 | 2.45 | S_0779 2nd moment | −0.13, 0.13 | −18.722 | PASS |
| joint_block2 | 128 | 1.76 | S_0779 mean | 0.82, −0.82 | −18.695 | PASS |
| sabotage_tl | 128 | 2.44 | k_chg mean and 2nd moment | −2.44, 2.44 | −18.785 | **PASS** |

**By the rule, the override and the KIM-245 condition stand.**
- sabotage_tl's pooled shift is −0.067. The first 64 chains gave −0.099; the new 64
  alone gave about −0.035 (twice the pooled mean minus the first half's). The
  corrected prediction, −0.110, over-predicted this run. Both observed shifts lie
  inside its bootstrap, −0.281 to −0.005 (job 22614863).
- So the error the wider S invites is real but small on the scaled-down M13. The
  R = 64 value of 2.79 was partly noise. The size table cannot say how many chains
  would make sabotage_tl fail.
- The real modes pass at R = 128, but the run still did not show the planted error in
  the translation part, so those passes do not show that part to be right.
- S_0779 is the worst real-mode test again in joint_only (2.33, 2.45), as at R = 64
  (1.85, 1.95). All pass. S_0779 is the promoter of gene 0779 (ptsG), and
  translocation, which reads that gene's translation product (Pcyto_0779), joined
  k_chg's S in this issue. Whether the two are linked is not known.

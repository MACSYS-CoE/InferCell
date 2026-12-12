# KIM-265: mixing pilot of the exact sampler with the joint move

**Setup.**
- **Runs:** 12 jobs, 22367234–22367248. That is 4 chains × 10 sweeps on each of KIM-245's three reference datasets (seeds 24510001–3).
- **Code and data:** run at e7a34e7 from a detached worktree, on KIM-245's data and start draws.
- **KIM-245's code:** the scripts include `check.jl` from KIM-245's tree at 1b9e203, which is not on main. `pilot.jl` checks that the tree is at that commit before it includes the file.
- **Start check:** each job checked that its start equals KIM-245's `meta.start` bitwise before it ran.
- **The move:** w = 0.01 on ln k_chg and w = 0.1 on ln k_b, with 5 proposals per target per sweep.
- **Resources:** 5 threads, N = 20.
- **Outcome:** all 12 jobs completed, in 9.2–12.1 h wall each.

**Report.** It was made at 7f291b2 with `pilot.jl report`. 7f291b2 fixes the report stage only, not the run code. The full output is in `pilot_projection.md` beside this file.

## Steps per sweep: k_b and k_chg now move

RMS step of ln θ per sweep, KIM-245 (jobs 22330448–59) → this pilot:

| dataset | k_b | k_chg | joint acceptance k_b, k_chg |
|---|---|---|---|
| ref_1 | 0.0122 → 0.149 | 0.0107 → 0.0242 | 124/200, 185/200 |
| ref_2 | 0.00465 → 0.130 | 0.00067 → 0.0243 | 134/200, 197/200 |
| ref_3 | 0.00586 → 0.157 | 0.00050 → 0.0142 | 138/200, 138/200 |

- **k_b.** Its step grew 12–28×. k_b is no longer the bottleneck: the spread over the end-point step gives 2.6–5.5 ballistic sweeps.
- **k_chg.** Its step grew 2–36×, but k_chg is still the bottleneck: 22–68 ballistic sweeps, and 490–4,600 diffusive.
- **What limits k_chg differs by dataset.** The joint move proposes 5 steps of w = 0.01 per sweep, and block 2 also moves k_chg. The observed step is 0.014–0.024.
  - On ref_1 and ref_2 acceptance is 0.93–0.99, so the small scale is the limit there, and a larger w would help.
  - On ref_3 acceptance is 0.69, and the probe showed a rough target there (`probe_result.md`). The diagnosis puts the cause in translation's dependence on charged tRNA (`/fred/oz022/tkimpson/infercell-kim265-2026-12-06/diag/diag_ref3_c1.md`, job 22367249, summarised in `probe_result.md`), so a larger w alone may not fix it.
  - The diffusive projection sums the three datasets. ref_3's k_chg (4,580 sweeps, against 1,940 and 487) is about two thirds of it. ref_1 and ref_2 alone would still be over the cap.
  - This pilot ran at fixed scales: neither the scale nor the non-centred set was tuned here.
- **The other coordinates** step as before.
- **ref_1 chain 3: σ_b.** At sweep 5, ln σ_b reached 13.44, then returned to −1.10 at sweep 6. KIM-245's ref_1 shows the same σ_b step size (19.9 against 19.7 here). So it predates the joint move, which does not touch σ_b.

## Cost

- **Median CPU-h per sweep:** 5.009 over 120 sweeps, against KIM-245's 3.704. That is about 35% more, which is roughly the joint move's cost (wall time also varies by node).
- **The pilot spent:** 624.4 CPU-h. It is billed as wall × 5 cores, over the 120 traced sweeps.

## Against the 12k CPU-h cap (prereg §5)

| line | CPU-h |
|---|---|
| R1 (KIM-245's jobs, projected) | 4,000 |
| data (KIM-245's jobs) | 12.1 |
| exact, ballistic lower bound | 2,681 |
| exact, diffusive | 140,384 |

**Lower bound: 6,693 CPU-h, under the cap. Diffusive: 144,396 CPU-h, over it.**

KIM-245's pilot was OVER even on the lower bound. Now the sampler is under on the lower bound only, and k_chg's diffusive projection is the whole gap. Whether the lower bound is enough to run KIM-245 under a prereg amendment is Tom's call. The other choice is to first widen k_chg's scale, or its non-centred set to include translation.

# KIM-268: the mixing pilot with k_chg's wider S and a scale per dataset

**Setup.**
- **Runs:** 12 jobs, 22530507–22530518 (k1c1 … k3c4). That is 4 chains × 10 sweeps on
  each of KIM-245's three reference datasets (seeds 24510001–3), run at aa2de34 from
  `/fred/oz022/tkimpson/infercell-kim268-2026-12-08/tree_aa2de34`.
- **The move:** k_chg's S is charging plus CoreATranslation_1, _2 and _3. k_chg's scale
  is w = 0.1 on ref_1 and ref_2 and 0.03 on ref_3 (`KCHG_SCALES`, every job's log
  confirms it). k_b's is 0.1. Each target takes 5 proposals per sweep.
- **Resources:** 5 threads, N = 20, and each job checked its start against KIM-245's.
- **Outcome:** all 12 completed 10 sweeps, in 8:34–12:27 wall each. None needed a
  resume.
- **Report:** `pilot.jl report` at aa2de34 on the login node, beside KIM-245's and
  KIM-265's chains. The full output is in `pilot_projection.md`, last section.
- **Override:** the pilot ran under Tom's post-hoc override of item 5's Geweke verify
  (2026-12-09). sabotage_tl passed (2.79), and its stronger replacement failed Gate A
  (`geweke_result.md`).

## Steps per sweep

RMS step of ln θ per sweep, KIM-245 → KIM-265 → KIM-268, with KIM-268's joint
acceptance:

| dataset | k_chg | k_b | acceptance k_chg, k_b |
|---|---|---|---|
| ref_1 | 0.0107 → 0.0242 → **0.201** | 0.0122 → 0.149 → 0.159 | 189/200, 132/200 |
| ref_2 | 0.00067 → 0.0243 → **0.213** | 0.00465 → 0.130 → 0.133 | 167/200, 117/200 |
| ref_3 | 0.00050 → 0.0142 → **0.0614** | 0.00586 → 0.157 → 0.166 | 122/200, 148/200 |

- **k_chg's step grew** 8× on ref_1, 9× on ref_2 and 4× on ref_3 over KIM-265's.
- **Acceptance.** On ref_3 it is 0.61. The probe's estimate at w = 0.03 was 0.325, so
  it came in higher, not lower. On ref_1 and ref_2 it is 0.95 and 0.84.
- **k_chg is still the largest diffusive count on ref_1 (31.7) and ref_3 (129).** On
  ref_2 the largest is now kcatF_R_ENO (48.9), then kcatF_R_FBA (39.2); k_chg is 8.45.
- **k_b** steps as in KIM-265.

## Cost

- **Median CPU-h per sweep:** 4.642 over 120 sweeps, against KIM-265's 5.009 and
  KIM-245's 3.704. Wall time varies by node, so this does not show that the wider S
  is cheaper.
- **The pilot spent** 578.6 CPU-h as wall × 5 cores over the traced sweeps, and
  605.6 CPU-h by sacct, which includes initialisation.

## Against the 12k CPU-h cap (prereg §5)

Per dataset, exact sampler only. Each figure is 4 chains × the largest coordinate's
sweeps × 4.642 CPU-h per sweep:

| dataset | ballistic sweeps (coordinate) | diffusive sweeps (coordinate) | lower bound CPU-h | diffusive CPU-h |
|---|---|---|---|---|
| ref_1 | 5.63 (k_chg) | 31.7 (k_chg) | 105 | 589 |
| ref_2 | 6.99 (kcatF_R_ENO) | 48.9 (kcatF_R_ENO) | 130 | 908 |
| ref_3 | 11.3 (k_chg) | 129 (k_chg) | 210 | 2,395 |
| exact, total (report) | | | 445 | 3,883 |

| line | CPU-h |
|---|---|
| R1 (KIM-245's jobs, projected) | 4,000 |
| data (KIM-245's jobs) | 12.1 |
| exact, ballistic lower bound | 445 |
| exact, diffusive | 3,883 |

**Lower bound: 4,457 CPU-h. Diffusive: 7,895 CPU-h. Both are under the 12,000 cap.**
KIM-265's pilot was 6,693 and 144,396.

**Caveats.**
- The spreads come from 4 chains at sweep 10 from overdispersed starts, so each
  projection rests on one small sample.
- On ref_3, k_chg's spread fell from 0.964 (KIM-265) to 0.696, which lowers its count
  as well as the larger step does.
- The per-dataset rows add to 3,892 diffusive, against the report's 3,883, because
  the table rounds the sweeps.

# KIM-58: the full cell's prior predictive, 10³ draws × 100 cells at three widths

Linear: [KIM-58](https://linear.app/kimpson/issue/KIM-58/stage-1-run-10-prior-draws-100-cells-via-slurm). The design is in `README.md`.

**Verdict.** The run is complete.
- All 3,000 array tasks COMPLETED, and all 300,000 cells have a row, so no resume was needed. The run cost **2,904 CPU-h**.
- At the default width (gSD 1.3), 836 of 1,000 draws keep a healthy cell. Over those draws, the per-draw doubling time T has a median of 112 min and a 5–95% range of 91–150 min.
- The share of healthy cells falls with width:

  | | published values | gSD 1.140 | gSD 1.3 | gSD 1.690 |
  |---|---|---|---|---|
  | healthy cells | 84% | 72.5% | 48.6% | 18.4% |

- **Read post-hoc on this run, gSD 1.3 would not pass its own width rule.** The rule was frozen before a small pilot ran, and the pilot chose gSD 1.3. Measured as the pilot was, at 5 cells per draw, gSD 1.3 fails the rule's draws test clearly (69% of draws against 80%) and its cell test narrowly (48.6 ± 1.2% against 50%). gSD 1.140 passes both (§3). The width stands as frozen.
- This note reads draw-level quantities only. No constant has been related to any outcome. Ranking the constants is KIM-186's job, after its synthetic check (`prereg/kim-180` §5).

## 1. The run of record

- **Commits.** InferCell `16b3696`, run from the detached worktree `.worktrees/kim58-run-16b3696`. The production widths were set at f3b20b9.
- **Environment.** syn3a-ensemble pinned at 2075809, Julia 1.11.9, EPYC 7543 nodes.
- **Every task checked.** All 3,000 task metas name 16b3696 and the pin (`aggregate.py`'s check, 0 mismatches).
- **Archive.** `/fred/oz022/tkimpson/infercell-kim58-2026-11-29/`. Its `SHA256SUMS` covers 12,022 files: the draws, the check, the cell rows, the per-minute records and the summaries. It leaves out the logs and the depot.
- **In the repo.** `results/production/` holds the per-draw summaries, `cost.tsv`, `jobs.tsv`, `SHA256SUMS` and the draws' `meta.txt`. The 300,000 cell rows stay in the archive.
- **Timing.** The three arrays ran from 18:34 to 21:22 (2 h 48 min). The whole run, from the precompile to the last task, took 2 h 50 min.

| job | id | state | CPU-h |
|---|---|---|---|
| precompile | 21917812 | COMPLETED | 0.01 |
| production draws, and the second run of them | 21917813, 21917814 | COMPLETED | 0.01 |
| draws check | 21917815 | COMPLETED, `CHECK PASS` | 0.01 |
| default width, gSD 1.3, 1,000 tasks | 21917816 | 1,000 COMPLETED | 987.2 |
| half width, gSD 1.140, 1,000 tasks | 21917817 | 1,000 COMPLETED | 1,229.5 |
| double width, gSD 1.690, 1,000 tasks | 21917818 | 1,000 COMPLETED | 687.3 |

- Peak MaxRSS was 0.85 GB per task.
- The pilot projected about 3,300 CPU-h (3,000–3,700). The actual 2,904 is below that, which fits the run having fewer healthy cells than the pilot did.
  - A healthy cell costs more per simulated minute than an unhealthy one, though it stops sooner at t_SA2. A collapsed cell fires few CME events.

## 2. How the design got here

Three Decision log entries of 2026-11-29 change `prereg/kim-180` §2 before this run. None of them read any constant against an outcome.

1. **"Each cell stops at its own t_SA2, and each draw takes 100 procids at random."** Made before any draw. Under §1 it leaves T, health, censoring and the collapse share unchanged.
2. **"gSD 2 kills most cells, so the default width is chosen by a frozen rule from a ladder; §1 stays."** Marked **post-hoc**, because it was made after the smoke (jobs 21914334–40) was read: 4 of 50 healthy cells at gSD 2, and 9 of 10 draws with none.
   - **The rule:** the default width is the largest gSD on the ladder (1.05, 1.1, 1.2, 1.3, 1.5; 20 draws × 5 cells per step) that passes two tests:
     1. at least 80% of draws keep a healthy cell;
     2. at least half of all cells are healthy.
3. **"The default width is gSD 1.3."** This applies the rule to the pilot (jobs 21917267–77) mechanically.
   - At gSD 1.3: 16 of 20 draws, and 65 of 100 cells.
   - Half and double are s/2 and 2s around it: gSD 1.140 and 1.690.

**Checks before production.**
- **The smoke check passed** (job 21914337). At `ones(838)`, procids 1–6 give KIM-56's six digests, and KIM-180's t_SA2 and t_short. Each stopped record is an exact prefix of the full run's.
- **The production draws are reproducible.** They were written twice, and job 21917815 found the two byte-identical.
- **The draws have the intended spread.** At every width, the sample mean and SD of u lie within 4 SE of 0 and s_w (`results/production/draws_meta.txt`).
  - Its first line records `s` = ln 2. That is the prior table's base, not the run's width; the per-width `s_w` lines are the widths used.
- **Per-cell flags.** All 299,999 cells that returned a run have `sa0_ok` and `stop_ok` true. The one cell that threw has no run, so it has neither flag.

## 3. Results by width

These come from `aggregate.py`, which applies prereg §1 and §3 with Amendment 1. T is per draw: the ⌈n/2⌉-th smallest t_SA2 over the draw's n healthy cells. A censored draw (more than ⌊n/2⌋ of its healthy cells censored) is set to the window's end.

| | half (gSD 1.140) | **default (gSD 1.3)** | double (gSD 1.690) |
|---|---|---|---|
| healthy cells | 72,517 (72.5%) | **48,594 (48.6%)** | 18,446 (18.4%) |
| cells that complete a cycle (healthy and reach t_SA2) | 72.5% | 48.4% | 16.7% |
| cells ending in an ODE failure | 2,738 | 8,144 | 18,694 |
| cells that threw | 0 | 0 | 1 |
| draws ranked, out of 1,000 | 989 | **836** | 417 |
| draws dropped (no healthy cell) | 11 | 164 | 583 |
| ranked draws with 3 or fewer healthy cells (§6) | 13 | 56 | 68 |
| censored, of ranked draws | 0 | 4 (0.5%) | 46 (11.0%) |
| T over ranked draws: min, 5%, median, 95%, max (min) | 85, 91, 103, 123.6, 163 | **75, 91, 112, 150, 180** | 68, 90, 135, 180, 180 |
| T at the 120-min cut, over the 990 / 839 / 427 draws ranked in that window: min, 5%, median, 95%, max | 85, 91, 103, 120, 120 | 75, 91, 113, 120, 120 | 68, 90, 120, 120, 120 |
| completion fraction per draw: 5%, median, 95% | 0.17, 0.80, 0.98 | **0.00, 0.50, 0.99** | 0.00, 0.00, 0.93 |
| draws with at least half their cells completing | 840 | 502 | 163 |
| cell wall time: median, 95% (s) | 46.6, 55.1 | 40.1, 55.9 | 22.4, 54.2 |

At the published values (KIM-180, job 21839731), 84 of 100 cells are healthy and T is 99 min. A T of 180 (or 120 at the cut) is the censoring value, not an observed doubling time.

**Reading the results on the rule's own terms.**
- **No rank fallback.** At the default width, 0.5% of ranked draws are censored. That is under §3's 10% line, so §4 runs on T itself. At the double width 11.0% are censored, but the fallback is judged at the default width only, as frozen.
- **What KIM-186 has to rank.** The default width leaves 836 draws. The prereg (§3) says the dropped draws' constants show their effect in the collapse share instead. 56 of the ranked draws have 3 or fewer healthy cells, so their v_d is inflated.
- **The tie stage is weaker.** The second stage of §4.5's tie rule reads the half and double widths. At the double width only 417 draws are ranked, so that stage rests on fewer draws.
- **One cell threw.** Draw 984, cell 40, at the double width: `InexactError: Int64(-3.2270543283533597e21)`, a count that diverged. Under Amendment 1 item 4 it counts as returned and unhealthy.

**Read post-hoc on this run, gSD 1.3 would not pass the width rule.** The rule was frozen as two tests on the pilot's 20 draws × 5 cells. `width_check.py` reads this run the same way, at 5 cells per draw (`results/production/width_check.txt`):

| test | pilot at gSD 1.3 | production at gSD 1.3 | production at gSD 1.140 |
|---|---|---|---|
| 1. draws that keep a healthy cell (≥ 80%) | 16 of 20 | 694 of 1,000 for cells j = 1–5 (696.0 expected over all 5-cell subsets) | 950 of 1,000 (946.1 expected) |
| 2. healthy cells (≥ 50%) | 65 of 100 (SE 8.6 points, clustered by draw) | 48.4% of cells j = 1–5; 48.6% of all cells (SE 1.2 points) | 73.7% of cells j = 1–5; 72.5% of all cells |
| resamples of 20 draws × 5 cells that pass both tests | — | 21% | 99.6% |

What the table shows, read after the run:
- **At gSD 1.3,** the draws test fails clearly, about 7 SE under 80%. The cell test fails narrowly, about 1.2 SE under 50%.
- **At gSD 1.140,** both tests pass.
- **So the crossing lies between gSD 1.140 and 1.3.** No step between them was run.

The pilot was small:
- 16 of 20 met the 80% line exactly.
- Its cell share of 65 ± 17 (2 SE) does not exclude 48.6.
- The ladder was not monotone: gSD 1.2 gave 58 of 100 and gSD 1.3 gave 65. Each step had its own random streams.
- Taking the largest passing step favours a step that passed by chance.

The width stands as the frozen rule gave it on the pilot. It is not re-decided after this run. This reading is post-hoc: it says where the rule's tests fall on this run's numbers, and nothing more.

## 4. What this gives F2B

F2B's caption reads: "under the declared priors doubling time spans [a, b] over completing cells; at the published defaults a fraction g ≈ 0.15 of cells never complete a cycle, and the per-draw completion fraction spans [c, d]".

**[a, b].**
- At the default width, the per-draw doubling time T spans 91–150 min (5–95%) over ranked draws. That is the spread of each draw's median t_SA2 over its healthy cells, not of single cells.
- Its maximum of 180 is the censoring value, not an observed doubling time.
- A cell-level span over completing cells would be a different statistic. It is not computed here.

**g.**
- 16 of 100 published-value cells are unhealthy under §1 (KIM-180), so g ≈ 0.16.
- The caption's wording, "never complete a cycle", is not exact for g. 5 of those 16 cells collapse and then still reach t_SA2. Overall, 89 of the 100 reach t_SA2 and 84 are healthy. The story check should reword it.
- At the default width, 5,740 of 100,000 cells (5.7%) collapse and still reach t_SA2. That is 11% of the 51,406 unhealthy cells. At the published values it is 5 of 100 cells, which is 31% of the 16 unhealthy.

**[c, d].**
- At the default width the per-draw completion fraction spans 0.00–0.99 (5–95%).
- The 5% end comes from the 164 draws with no healthy cell.
- The median of 0.50 sits near the width rule's 50% threshold, which the rule selects for. It is not an independent finding.

**Caveat for the story check.**
- "The declared priors" are now gSD 1.3 on every constant, not KIM-57's gSD 2. At gSD 2 almost no cell survives.
- The steep fall in healthy cells with width is a result. Where it belongs, in F2B or in KIM-59, is a question for the story check.

## Reproduce

From a clean detached worktree at `16b3696`:

```bash
TASK_MEM=2G TASK_TIME=06:00:00 THROTTLE=600 \
  dev/scripts/fullcell_prior_predictive/run.sh <new outdir> production default half double
```

A cell depends only on its model, multipliers, procid and seed. A rerun on EPYC 7543 nodes should therefore give the same cell rows, except for their `wall_s` and `host` columns.

These differ on a rerun by design, and so `SHA256SUMS` differs too:
- the `meta_*` and `done_*` files;
- `jobs.tsv` and `cost.tsv`;
- `summary.md`'s outdir line and its cost table;
- the dates and job ids in `draws/meta.txt` and `check/meta.txt`.

The committed summaries come from the `aggregate.py` at this PR's merge commit, not at 16b3696. They differ in reporting only: the ranked count with 3 or fewer healthy cells, the cap at the 120-min cut, and the commit check.

Run both scripts from a checkout of the merge commit:

```bash
python3 -I dev/scripts/fullcell_prior_predictive/aggregate.py <outdir> --sums
python3 -I dev/scripts/fullcell_prior_predictive/width_check.py <outdir>   # §3's width table; §4's collapse counts
```

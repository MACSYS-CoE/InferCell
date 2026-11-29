# KIM-58: the full cell's prior predictive, 10³ draws × 100 cells at three widths

Linear: [KIM-58](https://linear.app/kimpson/issue/KIM-58/stage-1-run-10-prior-draws-100-cells-via-slurm). Design: `README.md`.

**Verdict.** The run is complete.
- All 3,000 array tasks COMPLETED and all 300,000 cells have a row, so no resume was needed. It cost **2,904 CPU-h** over 2 h 48 min of wall time.
- At the default width (gSD 1.3), 836 of 1,000 draws keep a healthy cell. Their doubling time T has a median of 112 min, and its 5–95% range is 91–150 min.
- Under the priors, the published cell sits in a narrow region. The share of healthy cells falls from 72.5% at gSD 1.140 to 48.6% at gSD 1.3, and to 18.4% at gSD 1.690. At the published values it is 84%.
- This note reads draw-level quantities only. No constant has been related to any outcome. Ranking the constants is KIM-186's, after its synthetic check (`prereg/kim-180` §5).

## 1. The run of record

- **Commit and environment.** InferCell at `16b3696`, run from the detached worktree `.worktrees/kim58-run-16b3696`. The production widths were set at f3b20b9. syn3a-ensemble was pinned at 2075809, and the runs used Julia 1.11.9 on EPYC 7543 nodes.
- **The archive** is `/fred/oz022/tkimpson/infercell-kim58-2026-11-29/`. Its `SHA256SUMS` covers 12,022 files: the draws, the check, the cell rows, the per-minute records and the summaries. Logs and the depot are left out.
- **What is committed here.** `results/production/` holds the per-draw summaries, `cost.tsv`, `jobs.tsv`, `SHA256SUMS` and the draws' `meta.txt`. The 300,000 cell rows stay in the archive.

| job | id | state | CPU-h |
|---|---|---|---|
| precompile | 21917812 | COMPLETED | 0.01 |
| production draws, and the second run of them | 21917813, 21917814 | COMPLETED | 0.01 |
| draws check | 21917815 | COMPLETED, `CHECK PASS` | 0.01 |
| default width, gSD 1.3, 1,000 tasks | 21917816 | 1,000 COMPLETED | 987.2 |
| half width, gSD 1.140, 1,000 tasks | 21917817 | 1,000 COMPLETED | 1,229.5 |
| double width, gSD 1.690, 1,000 tasks | 21917818 | 1,000 COMPLETED | 687.3 |

Peak MaxRSS was 0.85 GB per task. The pilot projected about 3,300 CPU-h, in a range of 3,000–3,700. The run came in under that, because more cells died early.

## 2. How the design got here

Three Decision log entries of 2026-11-29 changed `prereg/kim-180` §2 before this run. The first was made before any prior draw. The second and third were made after the smoke (150 cells) and are marked post-hoc. Neither the smoke nor the pilot read any constant against an outcome.

1. **"Each cell stops at its own t_SA2, and each draw takes 100 procids at random"** (before any draw). Under §1, the stop leaves T, health, censoring and the collapse share unchanged.
2. **"gSD 2 kills most cells, so the default width is chosen by a frozen rule from a ladder; §1 stays"** (post-hoc on the smoke).
   - **The smoke** (jobs 21914334–40) gave 4 of 50 healthy cells at gSD 2. Nine of 10 draws had no healthy cell.
   - **The rule:** the default width is the largest gSD on the ladder at which at least 80% of draws keep a healthy cell and at least half of all cells are healthy.
3. **"The default width is gSD 1.3"** (the rule applied to the pilot, jobs 21917267–77). At gSD 1.3 the pilot gave 16 of 20 draws keeping a healthy cell, and 65 of 100 healthy cells. Half and double are s/2 and 2s around it: gSD 1.140 and 1.690.

**The checks before production.**
- The smoke check (job 21914337) passed. At `ones(838)`, procids 1–6 give KIM-56's six digests, and KIM-180's t_SA2 and t_short. Each stopped record is an exact prefix of the full run's.
- The production draws were written twice, and job 21917815 found them byte-identical. At every width the sample mean and SD of u lie within 4 SE of 0 and s_w (`results/production/draws_meta.txt`).
- Every one of the 300,000 cells has `sa0_ok` and `stop_ok` true.

## 3. Results by width

These come from `aggregate.py`, applying prereg §1 and §3 with Amendment 1. T is per draw: the median t_SA2 over its healthy cells, censored at 180.

| | half (gSD 1.140) | **default (gSD 1.3)** | double (gSD 1.690) |
|---|---|---|---|
| healthy cells | 72,517 (72.5%) | **48,594 (48.6%)** | 18,446 (18.4%) |
| cells that complete a cycle | 72.5% | 48.4% | 16.7% |
| cells ending in an ODE failure | 2,738 | 8,144 | 18,694 |
| cells that threw | 0 | 0 | 1 |
| draws ranked, out of 1,000 | 989 | **836** | 417 |
| draws dropped (no healthy cell) | 11 | 164 | 583 |
| draws with 3 or fewer healthy cells | 24 | 220 | 651 |
| censored, of ranked draws | 0 | 4 (0.5%) | 46 (11.0%) |
| T over ranked draws: min, 5%, median, 95%, max (min) | 85, 91, 103, 123.6, 163 | **75, 91, 112, 150, 180** | 68, 90, 135, 180, 180 |
| completion fraction per draw: 5%, median, 95% | 0.17, 0.80, 0.98 | **0.00, 0.50, 0.99** | 0.00, 0.00, 0.93 |
| draws with at least half their cells completing | 840 | 502 | 163 |
| cell wall time: median, 95% (s) | 46.6, 55.1 | 40.1, 55.9 | 22.4, 54.2 |

At the published values (KIM-180, job 21839731), 84 of 100 cells are healthy and T is 99 min.

**Read on the rule's own terms.**
- **No rank fallback.** At the default width 0.5% of ranked draws are censored, under §3's 10% line, so §4 runs on T itself. At the double width 11.0% are censored. The fallback is judged at the default width only, as frozen.
- **The 164 dropped draws** at the default width leave KIM-186 836 to rank. Their constants' effect shows in the collapse share (§3).
- **The 220 draws with 3 or fewer healthy cells** at the default width have inflated v_d. §6 asks for this count.
- **One cell threw.** Draw 984, cell 40, at the double width hit `InexactError: Int64(-3.2270543283533597e21)`, a count that diverged. Under Amendment 1, item 4, it counts as returned and unhealthy.

**The pilot and production disagree on one of the rule's two tests.** The width rule was frozen as two tests on the pilot:
- **Draws keeping a healthy cell, at least 80%:** 16 of 20 in the pilot; 836 of 1,000 (83.6%) in production. It holds.
- **Healthy cells, at least 50%:** 65 of 100 in the pilot; 48.6% in production. It does not hold.

With 20 draws the pilot's estimates were noisy; the 80% pass already had an interval of about 56–94%. The width stands as the frozen rule gave it, and it is not re-decided after this run. If the rule had been read on production numbers, gSD 1.3 would have failed its second test by 1.4 points.

## 4. What this gives F2B

F2B's caption: "under the declared priors doubling time spans [a, b] over completing cells; at the published defaults a fraction g ≈ 0.15 of cells never complete a cycle, and the per-draw completion fraction spans [c, d]".
- **[a, b]:** at the default width (gSD 1.3), T over ranked draws spans 91–150 min (5–95%) and 75–180 min (min–max).
- **g:** 16 of 100 published-value cells are unhealthy (KIM-180). That is g ≈ 0.16, consistent with 0.15.
- **[c, d]:** at the default width, the per-draw completion fraction spans 0.00–0.99 (5–95%), with a median of 0.50.
- **Caveat for the story check:** "the declared priors" are now gSD 1.3 on every constant, not KIM-57's gSD 2. At gSD 2 almost no cell survives.

## Reproduce

From a clean detached worktree at `16b3696`:

```bash
TASK_MEM=2G TASK_TIME=06:00:00 THROTTLE=600 \
  dev/scripts/fullcell_prior_predictive/run.sh <new outdir> production default half double
python3 -I dev/scripts/fullcell_prior_predictive/aggregate.py <outdir> --sums
```

The cells are deterministic in their model, multipliers, procid and seed. A rerun on EPYC 7543 nodes should therefore reproduce `cells/` exactly. The `meta_*` files, the `done_*` files and the `wall_s` and `host` columns differ by design.

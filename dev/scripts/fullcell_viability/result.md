# KIM-59: viability under the priors, which draws complete a cell cycle

Linear: [KIM-59](https://linear.app/kimpson/issue/KIM-59/viability-under-the-priors-which-draws-complete-a-cell-cycle). The definitions are in the Decision log entry of 2026-11-30.

**Verdict.** Viability falls steeply as the prior widens, and a recount of KIM-58's archive gives the same counts as KIM-58, draw for draw.
- At the published values, 84% of cells complete a cycle (84 of 100; KIM-180, job 21839731).
- Under the priors, the share of cells that complete is 72.5% at gSD 1.140, **48.4%** at the default gSD 1.3, and 16.7% at gSD 1.690.
- The share of draws that keep a healthy cell (viable draws) is 98.9%, **83.6%** and 41.7%.
- The outcome is mostly fixed per draw. At the default width, 166 draws complete no cell at all and 211 complete at least 90%; the middle of the range is thin.
- Nothing here relates a constant to an outcome. Which constants separate viable from non-viable draws is KIM-231, after KIM-186 has applied its frozen rule.

## 1. The run of record

- **Slurm job** 21999193 at InferCell `12c31f2`, on one core. It replaces job 21977015 at `6951562`, whose histogram put draws at exactly 30, 60 and 70 of 100 completing cells one bin low; every other number is the same in both runs. The job log is in `/fred/oz022/tkimpson/infercell-kim59-2026-11-30/logs/`.
- **Input.** KIM-58's archive, `/fred/oz022/tkimpson/infercell-kim58-2026-11-29/`, read-only. `viability.py` hashes each of the 3,006 files it reads (3,000 per-draw cell files, 3 draw lists, 3 per-draw summaries) and stops if any is missing from `SHA256SUMS` or does not match. All 3,006 matched. `results/meta.txt` records the SHA-256 of `SHA256SUMS` itself.
- **The recount.** Cells and draws are recounted from the cell rows by `prereg/kim-180` §1 and §3, with Amendment 1 item 4. The script then compares every draw with KIM-58's `summary/draws_<width>.csv`: returned, healthy and completing cells, whether the draw is ranked, T and censoring. **All 3,000 draws agree.** This is the checklist item's check.
- **Intervals.** The completing-cell and healthy-cell shares have 95% percentile intervals from a bootstrap that resamples whole draws (B = 10,000, seed 59), because a draw's cells share its constants. The draw shares have 95% Wilson intervals. numpy 2.2.6, matplotlib 3.10.5, Python 3.10.16 (`/fred/oz022/tkimpson/miniconda3/bin/python3`).
- **Outputs**, in `results/`: `summary.md` and `summary.tsv` (the table below), `draws_viability.csv` (one row per width and draw, for KIM-231), and `viability.pdf`/`.png` (a diagnostic figure, not F2B).

## 2. Definitions

These are KIM-59's, fixed in the Decision log entry of 2026-11-30 before the recount, and they are `prereg/kim-180`'s own.
- **A cell completes a cycle** if it is healthy under §1 and reaches t_SA2 inside the 180-minute window. A healthy cell can be censored (it never collapses and never doubles), so the completing share sits slightly below the healthy share.
- **A draw is viable** if it keeps at least one healthy cell. That makes it ranked under §3, so it enters KIM-186.

F2B moved from draws to cells on 2026-11-27 because a draw-level "never completes" mixes a draw that cannot complete with the cell-to-cell collapse that every draw has. Both levels are reported here, and the per-draw completion fraction joins them.

## 3. Results

| | published values | gSD 1.140 (half) | **gSD 1.3 (default)** | gSD 1.690 (double) |
|---|---|---|---|---|
| cells that complete a cycle | 84 of 100 (84.0%; 75.6–89.9%) | 72,517 of 100,000 (72.5%; 71.0–74.0%) | **48,384 (48.4%; 46.1–50.7%)** | 16,656 (16.7%; 14.8–18.5%) |
| healthy cells | 84 of 100 | 72,517 (72.5%; 71.0–74.0%) | 48,594 (48.6%; 46.3–50.9%) | 18,446 (18.4%; 16.5–20.5%) |
| viable draws (at least one healthy cell) | — | 989 of 1,000 (98.9%; 98.0–99.4%) | **836 (83.6%; 81.2–85.8%)** | 417 (41.7%; 38.7–44.8%) |
| draws with at least half their cells completing | — | 840 (84.0%; 81.6–86.1%) | 502 (50.2%; 47.1–53.3%) | 163 (16.3%; 14.1–18.7%) |
| draws in which no cell completes | — | 11 | 166 | 613 |
| draws in which every cell completes | — | 16 | 25 | 20 |
| per-draw completion fraction: 5%, 25%, median, 75%, 95% | — | 0.17, 0.63, 0.80, 0.90, 0.98 | 0.00, 0.06, 0.50, 0.87, 0.99 | 0.00, 0.00, 0.00, 0.16, 0.93 |

The published-value interval is a Wilson interval on 84 of 100. Its cells share one set of constants, so it holds cell-to-cell noise only.

**Draws per bin of the completion fraction** (0–0.1, 0.1–0.2, …, 0.9–1.0):
- gSD 1.140: 39, 18, 24, 32, 47, 65, 99, 156, 255, 265
- gSD 1.3: 277, 60, 43, 64, 54, 53, 50, 78, 110, 211
- gSD 1.690: 723, 39, 37, 12, 26, 27, 21, 19, 23, 73

**What the table shows.**
- **Viability is mostly a property of the draw.** At the default width the completion fraction piles up at both ends: 277 draws below 0.1 and 211 at 0.9 or above. At the double width 723 of 1,000 draws are below 0.1. A draw's constants decide whether its cells live more than the cells' own noise does. That is what KIM-231 will rank.
- **The default width loses about two fifths of the published cell's completing share,** from 84% to 48.4%. The half width loses about a seventh, to 72.5%.
- **Two counts differ by definition, not by error.** At the default width 166 draws complete no cell but only 164 are not viable: 2 draws keep healthy cells that are all censored. Likewise, healthy cells exceed completing cells by 210 at the default width and by 1,790 at the double width.
- **The default width's healthy share sits near 50% by selection.** The width rule (Decision log 2026-11-29) picks the largest gSD on its ladder at which, among other tests, at least half of the pilot's cells are healthy. On this run the healthy share at gSD 1.3 is 48.6%.

**The figure** (`results/viability.png`). Left: the distribution over draws of the per-draw completion fraction at each width, with the published values' 0.84 marked. Right: the per-draw doubling time T over viable draws, with the published values' 99 min and Thornburg et al.'s mean of 97 min as reference lines. No draw is conditioned on either.

## 4. What this gives F2B

F2B's caption, as it stands: "under the declared priors doubling time spans [a, b] over completing cells; at the published defaults a fraction g ≈ 0.15 of cells never complete a cycle, and the per-draw completion fraction spans [c, d]".
- **[c, d].** At the default width the per-draw completion fraction spans 0.00–0.99 (5–95%), as KIM-58 found. The interquartile range, 0.06–0.87, says more: the draws split into those that mostly live and those that mostly die.
- **g.** 16 of 100 cells at the published values do not complete (Wilson 10.1–24.4%). KIM-58's story check proposed g ≈ 0.16, with a reworded definition. That rewording is still Tom's call.
- **The fall with width** (84% → 72.5% → 48.4% → 16.7% of cells completing) has no line in F2B's caption yet. KIM-58's story check offered it to F2B or to this issue. It is reported here, and whether F2B shows it is part of the same caption decision.

## Reproduce

From a clean checkout of this PR's merge commit:

```bash
sbatch -o <logdir>/%j.out dev/scripts/fullcell_viability/viability.slurm
# or, on the login node (numpy and matplotlib come from miniconda):
/fred/oz022/tkimpson/miniconda3/bin/python3 -I dev/scripts/fullcell_viability/viability.py /fred/oz022/tkimpson/infercell-kim58-2026-11-29 <results dir>
```

The output is deterministic. `summary.md`, `summary.tsv` and `draws_viability.csv` reproduce byte for byte. So do `viability.png` and `viability.pdf`. Only `meta.txt` differs: it records the commit, job, host and date.

# KIM-239: gate 4 passes

Run 2026-12-11 at 164252d, the commit `prereg/kim-239` tags. The rule is `spec/prereg/kim-239.md` and the code is `dev/scripts/syn3a_gate4/`.

**InferCell's native engine gave SpeedyCell's output bit for bit in all 5,400 cells compared, so gate 4 passes.** The fallback test was not needed and was not run.

| part | check | result | jobs |
|---|---|---|---|
| 4(a) | components against SpeedyCell, to 1e-12 | 54 of 54 tests pass | 22723078 |
| 4(a) | whole cycles, rest of the gated group | 52 of 52 tests pass | 22723078 |
| 4(b) | 50 prior draws × 100 cells | 5,000 of 5,000 digests equal | 22723074, against KIM-58's 21917816 |
| 4(b) | published defaults, 200 procids × 2 seeds | 400 of 400 digests equal | 22723076 and 22723077 |
| 4(b) | control: seed + 1 | digest differs, as it must | 22723075 |
| 4(b) | control: `PGI.kcatF` × 2 | digest differs, as it must | 22723075 |

SpeedyCell is syn3a-ensemble's, at 2075809. A digest covers the counts of every species at every recorded minute, every hook's ODE span, the event count and any early end.

## What the cells cover

- **Prior draws.** Of the 5,000 cells, 2,178 complete a cycle and 2,822 collapse. 475 of the collapsing cells also end in an ODE failure. In 8 of the 50 draws no cell completes. The engines agree in all of these (`results/paired_by_theta.csv`).
- **Draws were not selected.** They are KIM-58's draws 0–49 at the default width (gSD 1.3), in order.
- **No cell was lost.** Every task finished at its first submission.

Two checks outside `compare.py` agree with it. The sorted (procid, seed, digest) lists of the prior draws are identical, with 5,000 distinct digests. The per-minute summary files of the two engines at the defaults are identical.

## F2A's data

At the defaults, followed to minute 121. Both engines give the same numbers, because they give the same cells (jobs 22723076 and 22723077).

| | seed 1 | seed 2 |
|---|---|---|
| cells | 200 | 200 |
| complete a cycle by minute 121 | 170 | 167 |
| collapse | 30 | 30 |
| median doubling time, completing cells (min) | 99 | 98 |
| 5th to 95th percentile (min) | 92.5–111 | 91–109.7 |

`results/f2a_spread.csv` gives each summary's two-sample statistic. It is 0 between the engines at equal seeds for all 13 summaries. Between SpeedyCell's seed 1 and its seed 2 it is 0 to 0.09.

## What this says about F2A's caption

The caption says that every compared summary lies inside the published model's own seed-to-seed spread. That holds, with a difference of 0. The result is stronger: the same seed gives the same cell. A change to the caption is Tom's call.

## Limits

- One CPU type (EPYC 7543), one thread, Julia 1.11.9. Under `--check-bounds=yes` the ODE step differs at roundoff (KIM-261).
- 51 θ at one prior width.
- The change from a two-sample test to the paired check was post-hoc: KIM-261's matching digests had been read.
- The comparison is with SpeedyCell, not the authors' own code. InferCell's engine follows SpeedyCell's algorithm and shares its documented departures from the published model, so this check cannot see an error common to both.

## Cost and files

62 CPU-h: 46.8 for the draws, 6.9 for each engine at the defaults, 0.1 for the controls and 1.6 for gate 4(a).

- **Archive:** `/fred/oz022/tkimpson/infercell-kim239-archive-2026-12-11/`, read-only, 374 files under `SHA256SUMS`. It holds the cell rows, the per-minute records, the logs and `summary/f2a_defaults_minutes.csv` (the per-minute percentiles for F2A, not in the repo).
- **SpeedyCell at the prior draws:** KIM-58's archive, `/fred/oz022/tkimpson/infercell-kim58-2026-11-29/`.
- **To rerun:** `dev/scripts/syn3a_gate4/README.md`.

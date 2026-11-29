# KIM-58: the full cell's prior predictive

Linear: [KIM-58](https://linear.app/kimpson/issue/KIM-58/stage-1-run-10-prior-draws-100-cells-via-slurm).

The run is 10³ prior draws × 100 cells of the full syn3A model, at three prior widths. The block-selection rule it serves is frozen in `spec/prereg/kim-180.md`, with its Amendment 1.

- KIM-186 reads the run to rank the constants.
- KIM-59 reads it for viability.
- It feeds F2B.

The design is the prereg's §2, amended by three Decision log entries of 2026-11-29:

1. "KIM-58: each cell stops at its own t_SA2, and each draw takes 100 procids at random". Made before any prior draw was run.
2. "gSD 2 kills most cells, so the default width is chosen by a frozen rule from a ladder; §1 stays". Post-hoc: made after the smoke had been read.
3. "The default width is gSD 1.3". The rule applied to the pilot.

## Design

**The simulator.**
- syn3a-ensemble's SpeedyCell, pinned at `../fullcell_params_kim56/SYN3A_PIN` (2075809), with code and data clean.
- It runs under Julia 1.11.9 in this directory's environment, which is KIM-56's environment plus the `Random` stdlib.
- **Hidden inputs.** They are why a fresh clone of InferCell cannot build this environment by itself:
  - syn3a-ensemble is a private repository, and `Manifest.toml` develops its `code/SpeedyCell` by path from `/fred/oz022/tkimpson/syn3a-ensemble`.
  - SpeedyCell depends on `LowPrecSSA`, which is unregistered and comes from a private SSH remote (`tomkimpson/wcm-rdme-lowprec` at cb0abb6).
  - There is no `Pkg.instantiate` step. The jobs run with `JULIA_PKG_OFFLINE=true` on a stack of depots: the run's own `<outdir>/depot`, then KIM-183's `/fred/oz022/tkimpson/infercell-kim183-2026-11-26/depot`, then the shared `/fred/oz022/tkimpson/julia_depot`, which holds LowPrecSSA. That stack is set in `prior_predictive.slurm`.
- It goes through KIM-56's `adapter.jl`, reused unchanged. The adapter checks the pin and the 838 names when it loads.

**The prior.**
- Constant i is multiplied by m_i = exp(u_i), with u_i = s_w·z_i and z_i ~ N(0, 1) independent.
- **Production:** s_w = ln 1.3 × {½, 1, 2}, for the widths `half`, `default` and `double` (gSD 1.140, 1.3 and 1.690).
  - gSD 1.3 is the output of the width rule. The rule was frozen before the pilot ran, but it was itself made after the smoke had been read, so it is post-hoc (Decision log 2026-11-29: "gSD 2 kills most cells…", and "the default width is gSD 1.3…").
  - Read post-hoc on the production run, measured as the pilot was at 5 cells per draw, gSD 1.3 fails the rule's draws test clearly and its cell test narrowly. gSD 1.140 passes both. The width stands as frozen (`result.md` §3, `width_check.py`).
  - `draws/meta.txt` records `s` = ln 2, the table's base. The `s_w` lines below it are the widths used.
  - It replaces prereg §2's gSD 2. At gSD 2 only 4 of the smoke's 50 cells were healthy.
- **Smoke:** gSD √2, 2 and 4, as §2 first had it.
- **Pilot:** gSD 1.05, 1.1, 1.2, 1.3 and 1.5, plus gSD 2 on the ODE constants only and on the CME constants only.
- The centre is the published value (KIM-57's `prior_table.tsv`, SHA eff755a9). `design.jl` checks that, the table's SHA, and its IDs against `param_names.csv`, in order.
  - The table's `GeometricStdUsed` column still reads 2. That is KIM-57's record of the earlier decision. Production uses the width above.

**Draws and cells.**
- `draws.jl` writes each width's draws once into the archive. It draws z from `Xoshiro(58_100 + w)` and the procids from `Xoshiro(58_200 + w)`, where w = 1, 2 or 3 for `half`, `default` and `double`.
- **Procids.** Each draw takes 100 distinct procids from 1–1000 (the model's initial states), without replacement.
- **Cell seeds:** 58,000,000 + 1,000,000·w + 100·d + j, for draw d = 0 … 999 and cell j = 1 … 100. These span 59,000,001 to 61,100,000.
- The seeds are disjoint from seed 1, which every default run used, and from syn3a-ensemble's reserved blocks:
  - below 1,000;
  - 10⁶ to 1,036,095;
  - 2,000,000 + 16·draw + j (`prereg/demo.md`).
- The smoke set has streams of its own (58,910 + w and 58,920 + w) and seeds 58,900,000 + 10,000·w + 100·d + j. No smoke cell enters a result.
- The pilot set has streams 58,810 + w and 58,820 + w (w = 1 … 7, in the order of its widths), and seeds 58,800,000 + 10,000·w + 100·d + j, which span 58,810,001 to 58,871,905. No pilot cell enters a result.

**One cell** (`cellrun.jl`).
- The call is `run_cell(m, procid; seed, minutes=181, params, ode_failure=:record, stop)`.
- `stop` ends the run after the first minute at which `CellSA` is at least twice its minute-0 value: the cell's t_SA2. A cell that never reaches t_SA2 runs to minute 180, unless an ODE failure ends it first.
- The stop keeps the record a prefix of the full run's, bit for bit (`run_cell`'s docstring; `check.jl` tests it).
- **What the stop costs the archive:** anything after a cell's t_SA2, such as a collapse after division or a completing cell's state at minute 180.
- Under §1 none of that matters. A collapse after t_SA2 is healthy, and an ODE failure counts only at or before t_SA2. So T, health, censoring, the collapse share and the 120-minute cut are all unchanged.
- **The readouts** are syn3a-ensemble's `events.py` definitions, as in KIM-183's driver: t_SA2, t_Vcap (CellV ≥ 670) and t_short (hooks < 59).
- **Two flags per cell:**
  - `sa0_ok`: the minute-0 CellSA in the record is the initial count the stop was built from;
  - `stop_ok`: the run stopped exactly at its t_SA2, or never reached t_SA2 and never stopped.

**One task** (`run_draw.jl`). A task is one draw, run on one core as one Slurm array task.
- Its cells run one after another on one thread. Threads roughly double the CPU time per cell (KIM-183 §5, against job 21839731).
- Each cell's row is appended and flushed as the cell ends.
- When the task finishes, its per-minute record (CellSA, CellV, hooks) is gzipped, and the done file is written last.

## Failure rule

This rule is fixed before the first production job.

- **A task that ends in any state other than COMPLETED** (node failure, out of memory, time limit, a non-EPYC-7543 node) is resubmitted **once**:
  - with `run.sh <outdir> resume <width> <array ids>`;
  - at the run's commit;
  - with `TASK_TIME` at twice the original limit.

  The resumed task skips every cell that already has a row. A cell depends only on its model, multipliers, procid and seed, so a resumed task writes what an uninterrupted one would have.
- **A cell still without a row after that is missing.** Under §3 (Amendment 1, item 4), a draw with fewer than 90 rows is dropped and counted.
- **A cell that throws** has a row with `status=error`. It counts as returned and as unhealthy.
- **No task is resubmitted for its results**, and no cell is replaced.

## Checks before any prior draw is read

`run.sh <outdir> smoke` runs these, and the issue records them.

**1. The draws.** Two runs of `draws.jl` write the same bytes. Each width's u has a sample mean within 4 SE of 0 and an SD within 4 SE of s_w.

**2. The cells, at the published values.** These run on procids 1–6, seed 1, 181 minutes and `ones(838)`, through the production path.
- With no stop, each digest equals KIM-56's (`../fullcell_params_kim56/results/check.csv`, job 21873324).
- With the stop:
  - t_SA2 equals KIM-180's (`../fullcell_doubling_kim180/results/ensemble/ensemble_cells.csv`, job 21839731);
  - t_short matches where the collapse is at or before t_SA2;
  - the record and the hooks are a prefix of the full run's;
  - `sa0_ok` and `stop_ok` hold.

**3. The smoke.** 10 draws × 5 cells at each width, from the smoke set. It measures the wall time, the events, MaxRSS, errors and failures by width. At gSD 2 it found most cells dead, which led to the pilot.

## The pilot, after the smoke

`run.sh <outdir> pilot` runs it. Unlike the checks above, its prior-draw outcomes were read, at the level of the cell and the draw, to choose the width.
- It covers 20 draws × 5 cells at gSD 1.05, 1.1, 1.2, 1.3 and 1.5, plus gSD 2 on the ODE constants only and on the CME constants only.
- It applies the width rule, which was frozen before it ran.
- It measures the production cost (`results/pilot/summary.md`).

## Running

From a clean detached worktree at a pushed commit, at the repo root:

```bash
dev/scripts/fullcell_prior_predictive/run.sh /fred/oz022/tkimpson/infercell-kim58-smoke-<date> smoke    # at dac4d11
dev/scripts/fullcell_prior_predictive/run.sh /fred/oz022/tkimpson/infercell-kim58-pilot-<date> pilot    # at d2dffcb
TASK_MEM=2G TASK_TIME=06:00:00 THROTTLE=600 \
  dev/scripts/fullcell_prior_predictive/run.sh /fred/oz022/tkimpson/infercell-kim58-<date> production default half double   # at 16b3696
dev/scripts/fullcell_prior_predictive/progress.sh <outdir>
python3 -I dev/scripts/fullcell_prior_predictive/aggregate.py <outdir> [--sums]
python3 -I dev/scripts/fullcell_prior_predictive/width_check.py <production outdir>
```

- Production waits on a draws check (two runs, the same bytes).
- Each width is one array of 1,000 tasks, throttled to `THROTTLE` at once (default 600), so the three widths stay under the 3,072-CPU cap shared with other jobs.
- `TASK_TIME` and `TASK_MEM` for production come from the pilot: peak MaxRSS 0.83 GB, and a slowest cell of 74 s. Without them, `run.sh`'s defaults are 8G and 08:00:00.
- `results/{smoke,pilot}/cells_all.csv` are the archives' cell rows, concatenated: the header, then every `cells/*/cells_d*.csv` without its header, in glob order. They were made with `cat <outdir>/cells/*/cells_d*.csv | awk 'NR==1 || !/^set,/'`. Production's 300,000 rows stay in the archive.

**`aggregate.py`** applies §1 and §3 (Amendment 1, items 3 and 4) per draw. It gives:
- the returned and healthy cells, the completion fraction and the collapse share;
- T, and whether the draw is censored;
- the same at the 120-minute cut;
- whether the draw is dropped, and why;
- the ranked draws with 3 or fewer healthy cells (Amendment 1, item 1);
- the cost from sacct.

It also checks that every task's meta names the run's commit (the first line of `COMMIT`) and the syn3a-ensemble pin. On a mismatch it exits non-zero after writing its outputs.

**`width_check.py`** reads the production run as the pilot was read, at 5 cells per draw. It reports the width rule's two tests and a resampled pass rate at the half and default widths, the collapse-then-double counts, and KIM-180's baseline. Its output for the run of record is `results/production/width_check.txt`.

It computes nothing per constant. Ranking the constants is KIM-186's, after its synthetic check (§5).

## Archive layout

`<outdir>` = `/fred/oz022/tkimpson/infercell-kim58-<date>/`:

```
COMMIT  jobs.tsv  SHA256SUMS
draws/<width>/{u.csv,cells.csv}  draws/meta.txt     (draws_rerun/: the second run)
check/{check.csv,meta.txt}
cells/<width>/{cells,minutes,meta,done}_d<dddd>.*
summary/{draws_<width>.csv,cost.tsv,summary.md}
logs/  depot/                                        (not in SHA256SUMS)
```

# KIM-259: one full syn3A cell on InferCell's own SSA kernel

Linear: [KIM-259](https://linear.app/kimpson/issue/KIM-259/native-engine-spike-one-full-syn3a-cell-on-infercells-ssa-kernel-timed).
Rule: `spec/prereg/kim-259.md`, frozen at tag `prereg/kim-259` (5f2c7e9) before any
engine code was written or any job submitted.

## Verdict

**PASS.** The spike runs one full syn3A cell to simulated minute 105 in a median of
**46.16 s** on one EPYC 7543 core. Gate 1's line is 120 s.

- **Job of record:** Slurm 22312920, dave10 (AMD EPYC 7543), one CPU, `-t 1`, one BLAS
  thread, at commit 9d023ea.
- **The cells,** frozen in the prereg: seed 1, procids 1, 3 and 5. These are the first
  three procids that reach t_SA2 in KIM-183's run.
- **The projection.** T is 105 minutes, timed directly, so SpeedyCell's ratio of cycle time
  to T-minute time is 1. The projected cycle time is the measured time to minute 105.

| procid | InferCell to minute 105 (s) | SpeedyCell, same job (s) | KIM-183's SpeedyCell (s, job 21664418) | t_SA2 (min) |
|---|---|---|---|---|
| 1 | 47.64 | 50.35 | 51.7 | 102 |
| 3 | 46.16 | 49.01 | 50.4 | 96 |
| 5 | 44.20 | 52.01 | 48.3 | 92 |
| **median** | **46.16** | 50.35 | 50.4 | |

No cell collapsed, and no ODE step failed. SpeedyCell's times are context: they cannot move
the verdict (prereg §3). In this job the spike was 4.2 s faster at the median. Between
KIM-183's job and this one, SpeedyCell's own times for the same cells moved by up to
3.7 s. So one job does not show that either engine is faster.

## What was built

`dev/scripts/syn3a_engine_spike/engine.jl` (844 lines with comments; SpeedyCell's `src/`
is 1,869) runs the published hybrid CME–ODE model. It reads the vendored tables
(`src/organisms/syn3a/data/model/`, KIM-232), and runs the CME on `InferCell.SSA`
(KIM-237). It sits outside `src/` and outside `Pkg.test`.

- **The CME** uses SSA's CSR `Network`, as `load_lm_export` builds it, with
  `with_precision` giving each cell its own rate vector. Each cell has its own Philox key,
  `rng_key(seed, procid)`. The event loop is the spike's own, on SpeedyCell's `advance!`
  design (`CME/segment.jl` at the pin). It uses SSA's `propensity`, `fire!`, `block_sum`,
  `affected_blocks` and `next_time`.
- **Each minute** the clock restarts at 0. All 2,365 rate constants are then rebuilt from
  the counts, through `nodes.csv`'s DAG from `cme/rate_rules.csv`. The `rate` column of
  `cme/reactions.csv` is never read; it differs from the rebuilt rates in 1,435 reactions.
- **Each second** the hook fires at the first event at or after the second, as LM does
  (1e-9 slack). Then:
  1. p (79 enzyme concentrations) and y0 (146 species) are rebuilt through the DAG;
  2. the 146-species ODE, generated from `ode/`, is integrated over SpeedyCell's
     `ode_span` by FBDF with KLU (rtol 1e-8, atol 1e-12);
  3. the writeback runs: rounding to counts, CellV, the clamped cost payments and
     calcLipidToSA. Its constants are copied from `Cell/writeback.jl`.
- **The DAG** is compiled once into a flat program over the nodes the rates (23,500 slots)
  or the hook (727 slots) need. It runs with Python's semantics: int op int stays an exact
  integer, every other combination is Float64, and float `**` calls the C library's `pow`.
  Each cell has its own registers.

The brief cited SpeedyCell by line ranges that do not fit the pin (`segment.jl` has 196
lines, `writeback.jl` 164). The spike followed the functions by name: `advance!`,
`run_to_hook!`, `restart_clock!`, `run_cell!`, `ode_span` and `writeback!`.

## Correctness

**At x0, against KIM-195's `model.jl`** (item 2; job 22312903, dave10, at 78341bd;
`results/check_x0.txt`). `model.jl` was included read-only and unmodified, and the rule is
prereg §8. Every `.csv` under the vendored tables equals syn3a-ensemble's, which
`model.jl` reads.

| compared at procid 1's x0 | entries | max relative error |
|---|---|---|
| rate constants | 2,365 | 2.2e-16 |
| p, against `model.jl`'s DAG | 79 | 3.5e-16 |
| y0 (`init_node`s), against `model.jl`'s DAG | 146 | 3.5e-16 |
| fluxes, at the reference's y0 and p | 175 | 0 |
| right-hand side, against Σ_j \|S_ij V_j\| | 146 | 2.2e-16 |
| right-hand side, plain \|a − b\| / \|b\| (not gated) | 146 | 5.6e-16 |

The tolerance is 1e-12, so the check passes.

**Over 105 minutes, against SpeedyCell's same cells.** The prereg (§7) asked for this
record, reported and not gated. In job 22312920 the spike's three cells equal SpeedyCell's
same cells **bit for bit** in the four simulation columns that SpeedyCell's run in the job records:
- the CME events, the hooks, `CellSA` and `CellV` in every one of the 105 minutes;
- 159,986,206, 148,917,920 and 149,267,645 events in all;
- 6,195 hooks each, so 59 a minute and no collapse.

That run records no other species. The other three summaries are checked against
SpeedyCell's published-path run, syn3a-ensemble's `port_minutes_cycle.csv` at 2075809.
SpeedyCell's run in this job equals that file in the four columns above. The spike equals
it in those four and in `M_pep_c`, `genes_total` and `agg_ATP`, in every minute from 0 to
105 (`summarise.py` checks both; `summary.md` §3). So on this CPU the spike computes what
SpeedyCell computes: the rate rebuild, the exchange, the ODE and the writeback.

This match is strong evidence, but it has limits:
- It covers three cells and seven per-minute columns: four in this job, and three more
  against `port_minutes_cycle.csv`. The other 2,656 species were not compared.
- SpeedyCell's output is bit-exact only on an EPYC 7543 (KIM-183).
- The spike's ODE stack is InferCell's root Manifest: OrdinaryDiffEqBDF 2.4.12,
  LinearSolve 5.18.2, SciMLBase 3.57.0, the versions SpeedyCell's compat names. A
  different solver version could break the bit match without breaking the model.

## Where the time goes, and what it allocates

From the spike's own timers, per cell to minute 105 (`results/summary.md`):

| procid | CME event loop | hook's ODE solve | p, y0 and the ODE problem | rest of hook | rate rebuilds | GiB allocated | GC |
|---|---|---|---|---|---|---|---|
| 1 | 28.88 s (61%) | 18.42 s (39%) | 0.31 s | 0.01 s | 0.02 s | 1.74 | 0.29 s |
| 3 | 27.34 s (59%) | 18.51 s (40%) | 0.28 s | 0.01 s | 0.02 s | 1.75 | 0.07 s |
| 5 | 26.91 s (61%) | 17.00 s (38%) | 0.26 s | 0.01 s | 0.02 s | 1.74 | 0.07 s |

- **The split is SpeedyCell's.** KIM-183 measured 59.8% CME and 38.9% ODE. In this job
  SpeedyCell's ODE took 18.3–19.0 s a cell and its CME loop 29.9–32.5 s.
- **The ODE costs about 3.0 ms a hook** (18.42 s over 6,195 hooks for procid 1).
- **Bytes allocated per cell: 1.74 GiB** (the change in `Base.gc_bytes()`). That is about
  17 MiB a simulated minute, or 0.29 MiB a hook. A fresh `ODEProblem` and `solve` run at
  every hook, as in SpeedyCell. Where the bytes go was not measured.
- **GC took 0.07–0.29 s a cell** on one thread. The job's peak RSS was 932,876 KiB
  (`sacct`, the larger of the two arms).
- **SpeedyCell's allocation was not measured:** `timing_cycle.jl` does not record it.

## Which SpeedyCell techniques the spike used

The spike copied SpeedyCell's design whole, and no technique was ablated. So this note
can say which techniques were **used** and what each does. It cannot say which were
**needed**: the spike has nothing to compare against for that.

| technique | used | what it is for |
|---|---|---|
| Blocked two-level selection (blocks of 48), resumming only the blocks a firing affects | yes (SSA's `affected_blocks`, `block_sum`) | the CME loop, 60% of the time |
| Restartable segments: keep the pending draw, discard it on any change to counts or rates | yes | exact SSA across hooks and minute restarts: across a hook the pending draw is kept when nothing changed and discarded when counts or rates did, and every minute restart discards it; every segment still recomputes all 2,365 propensities |
| The DAG compiled to a flat program of the reachable nodes, per-cell registers | yes (and for the hook too, where SpeedyCell walks the node table) | the minute's 2,365 rates; the hook's p and y0 in 0.26–0.31 s a cell (SpeedyCell 0.44–0.65 s) |
| Right-hand side and fluxes generated from the tables as straight-line code | yes | no interpretation per call |
| ∂V/∂u by coloured sparse forward-mode AD, mapped through S into a fixed Jacobian pattern with the diagonal | yes (DifferentiationInterface, SparseConnectivityTracer, SparseMatrixColorings) | FBDF's Jacobian; KLU needs the pattern fixed |
| FBDF with KLU | yes | the 146-species stiff solve |
| A prepared Jacobian, one copy per cell | yes | `jacobian!` writes into its preparation |
| Preallocated per-cell state | yes (CME arrays, registers, p, y0, the record) | |
| Integrator reuse (`reinit!`) across hooks | no; neither engine does this | |
| Threads, reduced precision | no | not part of gate 1 |

## Five summaries at minute 105

These are syn3a-ensemble's five cycle columns, set beside SpeedyCell's spread over
procids 1–200 at each of seeds 1 and 2: its published-path runs, `results/port_minutes_cycle.csv` and
`_seed2.csv` at 2075809. They are reported, not gated. The spike's three cells equal
SpeedyCell's same cells in that file exactly, so the spread says only where those three
cells sit.

| summary | spike, procids 1 / 3 / 5 | SpeedyCell, procids 1 / 3 / 5 (`port_minutes_cycle.csv`) | SpeedyCell seed 1: median [5%, 95%] (range) | seed 2 | both (400 cells) |
|---|---|---|---|---|---|
| CellV | 670 / 670 / 670 | 670 / 670 / 670 | 670 [670, 670] (586–670) | 670 [670, 670] (609–670) | 670 [670, 670] (586–670) |
| CellSA | 1032576 / 1063974 / 1090519 | same | 1041306 [827633, 1094354] (729203–1145582) | 1044689 [832440, 1104071] (748394–1142899) | 1042896 [828829, 1101203] (729203–1145582) |
| M_pep_c | 59362 / 1413 / 16435 | same | 1256 [0, 33292] (0–76692) | 1358 [0, 37242] (0–66258) | 1296 [0, 36414] (0–76692) |
| genes_total | 1193 / 1423 / 986 | same | 1126 [858, 1446] (781–1746) | 1152 [891, 1501] (792–1593) | 1133 [872, 1486] (781–1746) |
| agg_ATP | 1410541 / 296316 / 1756248 | same | 645724 [23927, 1693751] (0–2100057) | 621958 [28562, 1484591] (0–2120574) | 638372 [25374, 1632354] (0–2120574) |

All three cells lie within SpeedyCell's 5–95% range at both seeds, except two values
above the 95th percentile at both seeds: procid 1's `M_pep_c` and procid 5's `agg_ATP`.
Both are inside the range. They were chosen as cells that complete a cycle, so they are
healthier than a typical cell.

## What this does not show

- **One job, one node, three cells.** The verdict is the prereg's. Other procids, seeds
  and nodes were not timed.
- **The published path only.** A parameter draw changes the event rate and the collapse
  rate, so the cost per cell changes too (KIM-183). The spike has no override hook like
  SpeedyCell's `params=`. KIM-261's engine needs one, and it was not timed here.
- **One cell on one core.** KIM-183 measured a threaded ensemble at 1.60× the one-core
  time per cell. The spike was not run threaded. Each cell owns its CME state, registers
  and Jacobian preparation, so nothing in it is shared and written.
- **The spike is not the `src/` engine.** KIM-260 decides what follows. KIM-261's engine
  will read the model definition, not this spike's fixed tables.

## Reproduce

From the worktree root at a pushed commit (the runs of record were at 78341bd for the
check and 9d023ea for the timing), with outputs in a new directory `L`:

```bash
source test/julia_env.sh      # Julia 1.11.9 and InferCell's depot
julia --project=dev/scripts/syn3a_engine_spike -e 'using Pkg; Pkg.instantiate()'
L=/fred/oz022/tkimpson/infercell-kim259-rerun-$(date +%F); mkdir -p $L/logs
X="gina[1-18,301-305],dave148,dave149"; S=dev/scripts/syn3a_engine_spike/spike.slurm
sbatch --partition=milan --exclude="$X" --cpus-per-task=1 --mem=8G --time=00:45:00 \
  --job-name=kim259-check --output=$L/logs/%x_%j.log --export=ALL,SPIKE_MODE=check,OUT=$L/check $S
sbatch --partition=milan --exclude="$X" --cpus-per-task=1 --mem=8G --time=01:30:00 \
  --job-name=kim259-timing --output=$L/logs/%x_%j.log --export=ALL,SPIKE_MODE=timing,OUT=$L/timing $S
/fred/oz022/tkimpson/miniconda3/bin/python3 -I dev/scripts/syn3a_engine_spike/summarise.py \
  $L/timing /fred/oz022/tkimpson/syn3a-ensemble/results
```

The SpeedyCell arm runs KIM-183's `timing_cycle.jl` unchanged, in KIM-183's environment
and depot (`dev/scripts/fullcell_timing_cycle/fullcell_timing_cycle_result.md`,
Reproduce). The spike's environment (`dev/scripts/syn3a_engine_spike/Project.toml` and
`Manifest.toml`) is InferCell's root Manifest with InferCell developed by path. Wall times
vary with the node and its load. The cells' output is bit-exact only on an EPYC 7543.

**Files.** `dev/scripts/syn3a_engine_spike/`:
- `engine.jl`, the engine;
- `check_x0.jl`, item 2's check;
- `timing.jl`, the spike's timing driver;
- `spike.slurm`, both jobs;
- `summarise.py`, the tables above;
- `results/`: `check_x0.txt` (job 22312903); each arm's `*_cells.csv`, `*_minutes.csv`
  and `*_meta.txt` (job 22312920); and `summary.md`. The meta files record the host, the
  CPU, the threads, the commit, `versioninfo()` and the sha256 of every vendored table.

The Slurm logs are in `/fred/oz022/tkimpson/infercell-kim259-2026-12-05/logs/`.

# KIM-239: gate 4, InferCell's native engine against SpeedyCell at the pin

Linear: [KIM-239](https://linear.app/kimpson/issue/KIM-239/gate-4-infercells-native-engine-against-speedycell-at-the-pin). The rule is frozen in `spec/prereg/kim-239.md`. The result note is in `dev/notes/`.

Both engines give a 64-bit digest of everything a cell outputs: the counts of all 2,661 species at every recorded minute, every hook's ODE span, the hooks per minute, the event count, the smallest count and any early end. Gate 4(b) asks whether the two digests are equal, cell by cell.

| file | what it does |
|---|---|
| `design.jl` | which cells each task runs and at which θ, and the summaries kept |
| `cells.jl` | runs one task's cells on one engine |
| `engine_infercell.jl`, `engine_speedycell.jl` | the two engines behind the same four functions |
| `compare.py` | the paired check and its verdict; with `--smoke`, the smoke |
| `fallback.py` | the two-sample test, used only if a digest differs; `--selftest` checks it on synthetic data |
| `f2a.py` | F2A's tables |
| `run.sh`, `gate4.slurm` | the launcher and the job |

**Inputs outside the repo.**
- KIM-58's archive, `/fred/oz022/tkimpson/infercell-kim58-2026-11-29/`, for the draws and SpeedyCell's digests at them. `compare.py` checks the files against its `SHA256SUMS`.
- syn3a-ensemble at 2075809, a private repository, for SpeedyCell. It runs in KIM-58's environment (`dev/scripts/fullcell_prior_predictive/`) through KIM-56's adapter, which refuses any other commit.
- KIM-58's pilot, `/fred/oz022/tkimpson/infercell-kim58-pilot-2026-11-29/`, for the smoke only.
- Two package depots for SpeedyCell, named in `gate4.slurm`: KIM-183's (`infercell-kim183-2026-11-26/depot`) and `julia_depot`, both under `/fred/oz022/tkimpson/`.

## Running

From a clean detached worktree at a pushed commit, at its root:

```bash
dev/scripts/syn3a_gate4/run.sh <smoke outdir> smoke
python3 dev/scripts/syn3a_gate4/compare.py <smoke outdir> --smoke
dev/scripts/syn3a_gate4/run.sh <outdir> production        # refuses without prereg/kim-239 on origin
sbatch test/run_syn3a_tests.slurm                         # gate 4(a)
python3 dev/scripts/syn3a_gate4/compare.py <outdir>
python3 dev/scripts/syn3a_gate4/f2a.py <outdir>
```

`run.sh` does not submit gate 4(a). Add its job id to `<outdir>/jobs.tsv` and copy its log to `<outdir>/logs/` by hand. To archive, copy everything in the outdir but `depot/`, then write `SHA256SUMS`.

`compare.py` gained three checks in review, after the run. Each task must have its meta file with the right engine line. The controls must be the named cells. The seed control's event count must differ, which is stricter than the frozen rule. The run's verdict and summary files are the same under both versions.

Production takes about 62 CPU-h. The Python scripts need numpy.

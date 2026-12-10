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

Production takes about 65 CPU-h. The Python scripts need numpy.

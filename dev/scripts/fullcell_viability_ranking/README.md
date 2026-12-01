# KIM-231: which constants separate the viable draws

Linear: [KIM-231](https://linear.app/kimpson/issue/KIM-231/which-constants-separate-the-draws-that-keep-a-healthy-cell-from-those).
The design is frozen in `design.md`, and the result is in `result.md`.

| file | reads | writes |
|---|---|---|
| `ranking.py` | KIM-58's `draws/<width>/u.csv` (checksummed); KIM-59's `draws_viability.csv`; KIM-186's `modules.tsv`, `indices.tsv` and `rule.md` | `results/ranking_<width>.tsv`, `scores.md`, `comparison.md`, `versions.txt` |
| `smoke.py` | the default width's u, with synthetic labels only | stdout |
| `ranking.slurm` | | runs `ranking.py` and writes `results/meta.txt` |
| `posthoc_beta_null.py` | as `ranking.py`, plus `results/ranking_<width>.tsv` (asserted) | `results/posthoc_beta_null.md`: post-hoc (PR #223 review), a permutation null on the all-draws \|beta\| at fixed C |
| `posthoc.slurm` | | runs `posthoc_beta_null.py`, then `smoke.py` into `results/smoke.out`, and writes `results/posthoc_meta.txt` |

```bash
mkdir -p /fred/oz022/tkimpson/infercell-kim231-2026-12-01/logs
sbatch -o /fred/oz022/tkimpson/infercell-kim231-2026-12-01/logs/%j.out \
  dev/scripts/fullcell_viability_ranking/ranking.slurm
```

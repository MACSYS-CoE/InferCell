# KIM-186: the variance decomposition of doubling time, and the inferred block

Linear: [KIM-186](https://linear.app/kimpson/issue/KIM-186/variance-decomposition-of-doubling-time-and-the-inferred-block).
The rule is frozen at `prereg/kim-180` (`spec/prereg/kim-180.md`, with its Amendment 1).
The readings this code makes of it, and Tom's calls of 2026-11-30 (the modules, the
module estimator, the check's N, then the sparse clause, its constants and the module
intervals), are in two Decision log entries of 2026-11-30. The result is `result.md`.

| file | stage | reads | writes |
|---|---|---|---|
| `modules.py` | the module map | the prior table | `results/modules.tsv` (committed) |
| `vd.py` | 1, draw level | KIM-58's cell rows, never u | `vd_<width>.csv`: T, v_d |
| `synthetic_check.jl` | 3, prereg §5 | Var(T), the v_d, the module map | `synthetic_check.md`, or `synthetic_pilot_<kind>_<job id>.md` |
| `rule.jl` | 4, prereg §4 | u, T, v_d, the module map, KIM-58's committed `draws_<width>.csv` (the censored flag) | `rule.md`, `indices.tsv` |
| `common.jl` | shared | | |
| `run.sh` | the launcher | | |

The estimators are in `src/predict_variance.jl` (`first_order_indices`,
`first_order_bootstrap`, `permutation_threshold`, `linear_indices`, `select_block`) and
are tested in `test/test_predict_variance.jl`. The check and the rule call the same
`analyse` in `common.jl`, so the check runs the rule's code path.

The stages run in order, each read before the next: `vd`, `pilot`, `check`, then `rule`.
`rule.jl` refuses to run unless the check's PASS is on disk.

# M16: Out-of-Sample Forward Prediction & Large Intervention on the Full JCVI-syn3A Cell (`KIM-192`)

**Outcome:** M15's archived NUTS posterior (`50` cells × `52 min`, 17 bulk pools + 455 mRNAs) generalizes accurately out-of-sample on InferCell's native full-cell stochastic engine (`Syn3AModel`, `2,661` species):
- **Held-out `53–105 min` trajectories (F4C):** Across the `17` bulk metabolite pools (`SYN3A_M15_PANEL`), posterior predictive trajectories achieve median per-species CRPS skill **`0.943`** (IQR `[0.804, 0.973]`, `93%` / `98%` empirical coverage at 90%/95% levels) on latent 50-cell means and **`0.964`** (`[0.951, 0.998]`, `92%` / `96%` coverage) on noisy bulk observations against the realized `ds.seeds` continuation, with `7.8×` narrower 90% intervals (`width90` ratio `0.128`). Morphology trajectories reach **`0.988`** (`CellSA`) and **`0.996`** (`CellV`), and `455` single-cell mRNAs achieve **`0.975`** (`[0.892, 1.070]`, `93%` / `96%` coverage) against `ds.seeds` (`0.575`, IQR `[0.399, 0.698]`, against the 2,500-cell population mean).
- **Large intervention & uncertainty budget (F4D):** Under `Knockdown(:var"CHOLt.Const1", 0.55)` (`180 min` horizon, `0.0%` posterior censoring, `0` ODE failures), the posterior predicts baseline `T_base = 100.51 min` (oracle `99.74 ± 0.05 min`), intervened `T_int = 127.94 min` (oracle `126.05 ± 0.13 min`), and paired shift **`ΔT = +27.47 min`** (`90% PI [+25.05, +29.87]`, oracle **`+26.32 ± 0.15 min`**), with zero survivorship bias (`+27.43 min` unpaired). Parameter uncertainty contracts by **`VRF_θ = 0.989`** (`87.1×`) for `T_base`, **`0.998`** (`558.6×`) for `T_int`, and **`0.954`** (`21.8×`) for `ΔT`, leaving intrinsic single-cell stochasticity (`σ²_int = 10.18 / 39.24 / 46.85 min²`, matching oracle `10.23 / 40.09 / 46.60 min²`) as the dominant remaining variance (`83–99%` of total predictive variance).

**Artifacts & Integrity:**
- **Confirmatory freeze:** `dev/scripts/m16_forward_prediction/freeze.md` (locked and committed at `83d740d` prior to any reading/simulation of held-out `52–105 min` or oracle comparisons).
- **Figures:** `dev/scripts/m16_forward_prediction/figures/f4c_forward_prediction.{pdf,png}`, `f4d_uncertainty_budget.{pdf,png}`, and supplementary `f4c_all_pools.{pdf,png}`.
- **Production outputs & TSVs:** `/fred/oz022/tkimpson/infercell-m16-2026-12-21/` (`f4c_overall.tsv`, `f4c_pools_summary.tsv`, `f4c_mrna_summary.tsv`, `f4c_trajectories.tsv`, `f4d_summary.tsv`, `f4d_draws.tsv`, `score_summary.md`, compact `.jls` blocks, `jobs.tsv`, `logs/`).
- **Bitwise replay & seed checks:** Replaying M15's `50` `ds.seeds` cells via `simulate_cells(m, θ_true_vec, jobs; minutes = 106, threaded = true)` reproduced `ds.latent` and `ds.transcripts` **bit-for-bit (`==`)** over `0–52 min`, and `Z_1_52 = randn(Xoshiro(ds.bulk_seed), 17, 52)` reproduced `ds.bulk` **bit-for-bit (`==`)** before continuing `53–105 min`. All `35,050` cell seeds across M15 `ds.seeds` and all 6 M4 seed pools (`16_610_*`–`16_660_*`) passed `allunique`. Zero ODE failures occurred across all `52,550` production cell runs.

---

## 1. Frozen Design & Ensembles (`freeze.md`)

Using M15's archived dataset and 4 NUTS chains (`/fred/oz022/tkimpson/infercell-m15-archive-2026-12-20/`):
- **Prior (`N_prior = 100`, `n_cells = 50`):** `syn3a_prior_draws(Xoshiro(16_600_001), 100; scope = :block)` (`log θ_block ~ N(0, (ln 1.3)²)` on `SYN3A_M15_BLOCK`, all other 832 constants at `1.0`, `σ_b ~ SIGMA_MET_PRIOR`).
- **Posterior (`N_post = 200`, `n_cells = 50`):** `draws = 1:6:1200` (`50` evenly thinned draws per chain) loaded via `syn3a_m15_posterior_draws`.
- **Oracle (`θ_true`):** `50` replayed `ds.seeds` cells (`0–105 min`) + `B_oracle = 50` fresh 50-cell batches (`2,500` cells) @ `105 min` for F4C (`oracle_traj`), and `50 × 50 = 2,500` paired cells @ `180 min` for F4D (`oracle_int`).
- **Intervention (`do(a)`):** `Knockdown(:var"CHOLt.Const1", 0.55)` selected from M2's scan (`scan_result.md`) for clean `~+27%` shift inside the `15–40%` target band, low collapse (`11.4%` posterior), zero `180 min` censoring, and zero survivorship bias.

---

## 2. F4C: Out-of-Sample `53–105 min` Trajectory Prediction

Scored over all `53` held-out minutes (`t = 53..105 min`) across `474` recorded species (`17` bulk pools, `CellSA`, `CellV`, `455` mRNAs) against both the **realized 50-cell `ds.seeds` continuation** (`CRPS_oracle > 0` from the `50` oracle batches) and the **2,500-cell population mean `μ(θ_true)`** (`CRPS_oracle = 0.0`). Per-species time-aggregated `Skill_species(s)` (median & IQR across species):

| Family (Stream / Scale) | Target | `N` (`N_skill`) | Skill Median (IQR) | Prior Cov `50/90/95%` | Post Cov `50/90/95%` | Mean PIT | `Width90` Ratio |
|---|---|---:|---|---|---|---|---:|
| `17` Bulk pools (latent, linear) | `ds.seeds` | 17 (17) | **`0.943`** (`[0.804, 0.973]`) | `56 / 93 / 93%` | `32 / 93 / 98%` | `0.565` | `0.128` |
| `17` Bulk pools (latent, linear) | `μ(θ_true)` | 17 (17) | **`0.878`** (`[0.762, 0.945]`) | `56 / 92 / 94%` | `40 / 97 / 99%` | `0.620` | `0.128` |
| `17` Bulk pools (latent, log) | `ds.seeds` | 17 (17) | **`0.949`** (`[0.881, 0.977]`) | `56 / 93 / 93%` | `32 / 93 / 98%` | `0.565` | `0.054` |
| `17` Bulk pools (latent, log) | `μ(θ_true)` | 17 (17) | **`0.887`** (`[0.837, 0.915]`) | `56 / 92 / 94%` | `40 / 97 / 99%` | `0.620` | `0.054` |
| `17` Bulk pools (noisy bulk, linear) | `Y_dataset` | 17 (17) | **`0.964`** (`[0.951, 0.998]`) | `56 / 97 / 99%` | `46 / 92 / 96%` | `0.526` | `0.239` |
| `17` Bulk pools (noisy bulk, log) | `Y_dataset` | 17 (17) | **`0.971`** (`[0.919, 0.999]`) | `56 / 97 / 99%` | `46 / 92 / 96%` | `0.526` | `0.094` |
| `CellSA` (latent, linear) | `ds.seeds` / `μ` | 1 (1) | **`0.988`** / **`0.928`** | `26 / 100 / 100%` | `100 / 100 / 100%` | `0.558` / `0.683` | `0.073` |
| `CellV` (latent, linear) | `ds.seeds` / `μ` | 1 (1) | **`0.996`** / **`0.971`** | `28 / 75 / 85%` | `100 / 100 / 100%` | `0.868` / `0.848` | `0.000` |
| `455` mRNAs (latent 50-cell mean) | `ds.seeds` | 455 (423) | **`0.975`** (`[0.892, 1.070]`) | `90 / 99 / 100%` | `61 / 93 / 96%` | `0.590` | `0.446` |
| `455` mRNAs (latent 50-cell mean) | `μ(θ_true)` | 455 (455) | **`0.575`** (`[0.399, 0.698]`) | `99 / 100 / 100%` | `99 / 100 / 100%` | `0.591` | `0.446` |

- **Interpretation of calibration & `CellV`:** On noisy bulk observations (`Y_dataset`), empirical coverage closely tracks nominal (`46% / 92% / 96%` at `50 / 90 / 95%`, mean PIT `0.526`), showing well-calibrated out-of-sample predictive uncertainty. On noiseless 50-cell latent pool means, `90%/95%` coverage is well-calibrated (`93% / 98%`), while `50%` coverage (`32%`) is slightly conservative/narrow because `50`-cell intrinsic variance dominates the very tight posterior parameter spread, and slight `1–2%` posterior offsets on `rnaPolKcat` / `riboKcat` shift the latent mean without widening the 50% band. `CellV` hits the model's `6.70e-17 L` volume cap around `~67 min`, causing posterior 90% width to collapse to zero once all cells saturate (`width90` ratio `0.000`). For 32 low-copy mRNAs against `ds.seeds`, `CRPS_prior <= CRPS_oracle` (so `Skill_ds` is `NaN` per `freeze.md`), whereas all `455 / 455` mRNAs have finite skill against `μ(θ_true)` (`0.575` median).

---

## 3. F4D: Doubling Time & `CHOLt.Const1@0.55` Uncertainty Decomposition

Evaluated at `horizon = 180 min` (`10,800 s`, early-stop enabled) with `0` ODE failures across all `17,500` paired cell runs (`35,000` total single-arm simulations):

### 3.1 Summary & Survivorship Bias Audit

| Ensemble | Base mean (min) | Int mean (min) | Unpaired `μ_int - μ_base` | Paired `ΔT` | Base Coll | Int Coll | `n_failed_int` | Cens `180 min` (B / I) | ODE fails |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| Prior (`100 × 50`) | `102.94` | `114.25` | `+11.30` | `+12.09` | `37.1%` | `39.5%` | `676` | `0.0% / 0.1%` | `0 / 0` |
| Posterior (`200 × 50`) | `100.51` | `127.93` | **`+27.43`** | **`+27.48`** | `2.7%` | `11.4%` | `1,114` | `0.0% / 0.0%` | `0 / 0` |
| Oracle (`50 × 50` @ `θ_true`) | `99.74` | `126.05` | **`+26.31`** | **`+26.32`** | `2.3%` | `9.6%` | `238` | `0.0% / 0.0%` | `0 / 0` |

*Note: Table 3.1 reports cell-pooled means (`127.93` / `+27.48` posterior; `102.94 / 114.25 / +12.09` prior), whereas `f4d_summary.tsv`, the headline, and F4D report unweighted draw-means (`127.94` / `+27.47` posterior; `102.27 / 114.76 / +12.06` prior), differing slightly due to varying healthy cell counts `n_d` under collapse.*

### 3.2 Variance Decomposition, VRF & Predictive Accuracy (`min²` / `min`)

| Outcome | Oracle `μ_pop ± SE` | Prior `V_θ ± SE` / `σ²_int` | Post `V_θ ± SE` / `σ²_int` | Oracle `σ²_int ± SE` | `VRF_θ` | `VRF_total` | `R_V` | `Skill_pop` | `Skill_batch` | Post `50/90/95%` (pop / batch) |
|---|---|---|---|---|---:|---:|---:|---:|---:|---|
| `T_base` | `99.74 ± 0.05` | `177.30 ± 34.98` / `30.38` | `2.04 ± 0.20` / `10.18` | `10.23 ± 0.30` | **`0.989`** | **`0.941`** | `87.1×` | `0.829` | `0.882` | `in/in/in` / `82/100/100%` |
| `T_int` | `126.05 ± 0.13` | `259.82 ± 45.85` / `62.02` | `0.47 ± 0.15` / `39.24` | `40.09 ± 1.26` | **`0.998`** | **`0.877`** | `558.6×` | `0.843` | `0.887` | `out/out/in` / `8/48/62%` |
| `ΔT` | `+26.32 ± 0.15` | `17.69 ± 4.95` / `84.77` | `0.81 ± 0.19` / `46.85` | `46.60 ± 1.43` | **`0.954`** | **`0.535`** | `21.8×` | `0.939` | `0.973` | `out/in/in` / `32/92/94%` |

- **Secondary `prereg/kim-180` `T_med` / `s²` estimand (`B = 200` paired bootstrap):**
  - `T_base`: `s²` drops from `136.27` (prior) to `1.98 min²` (posterior; oracle `0.00`).
  - `T_int`: `s²` drops from `198.62` (prior) to `0.30 min²` (posterior; oracle `0.00`).
  - `ΔT`: prior `s² = 0.00` (bootstrap MC variance exceeds raw prior draw variance across collapsing prior draws), posterior `s² = 0.70 min²` (oracle `0.08`).
- **Scientific takeaways:**
  1. **Intrinsic noise dominates post-inference uncertainty:** Posterior `σ²_int` (`10.18 / 39.24 / 46.85 min²`) recovers the true single-cell stochasticity at `θ_true` (`10.23 / 40.09 / 46.60 min²`) to within `~2%`, whereas parameter variance `V_θ` shrinks to just `0.47–2.04 min²` (`mc_share = 0.093 / 0.656 / 0.574` at `n_cells = 50`).
  2. **Slight `T_int` location offset (`+1.89 min`, `z = +1.63`):** Posterior `T_int` 90% PI (`[126.11, 129.88]`) narrowly misses `126.05 min` at the lower edge (`95%` PI hits) because M15 inferred `riboKcat` (`z = -1.82`) and `rnaPolKcat` (`z = -3.79`) slightly slower than truth while recovering `CHOLt` accurately (`z = +0.19`). Paired `ΔT` (`+27.47 min`, `90% PI [+25.05, +29.87]`, `z = +0.83`) cancels the baseline offset and covers oracle `+26.32 min` cleanly at both 90% population and 50-cell batch levels (`92%` batch coverage, `Skill_batch = 0.973`).

---

## 4. Measured Slurm Compute Ledger (`sacct`, All M4 Production Jobs)

All 13 production jobs ran on Milan Zen3 (`--partition=milan --exclude=dave148,dave149,gina18,...`, commit `cc71647`), peaking at **`54.19` active CPU-h** per job (`<= 75` CPU-h guard and `<< 1,000` CPU-h limit):

| Stage | Slurm Job ID | Cores | Wall time | Active CPU-h (`TotalCPU`) | Alloc CPU-h (`CPUTime`) | Peak RAM |
|---|---|---:|---:|---:|---:|---:|
| `precompile` | `24970030` | 1 | `00:00:16` | `0.00` | `0.00` | `0.00 GB` |
| `oracle_traj` (`50` + `2,500` cells @ `105 min`) | `24970031` | 32 | `01:03:06` | `26.65` | `33.65` | `2.81 GB` |
| `oracle_int` (`2,500 × 2` paired @ `180 min`) | `24970032` | 32 | `02:05:58` | `54.19` | `67.18` | `1.76 GB` |
| `prior_traj` (`100 × 50` @ `105 min`) | `24970033` | 64 | `01:50:51` | `53.86` | `118.24` | `3.26 GB` |
| `post_traj_b1` (`100 × 50` @ `105 min`) | `24970034` | 64 | `01:29:02` | `50.79` | `94.97` | `3.05 GB` |
| `post_traj_b2` (`100 × 50` @ `105 min`) | `24970035` | 64 | `01:29:38` | `50.39` | `95.61` | `3.03 GB` |
| `prior_int_b1` (`50 × 50 × 2` @ `180 min`) | `24970036` | 32 | `01:51:35` | `48.11` | `59.51` | `2.06 GB` |
| `prior_int_b2` (`50 × 50 × 2` @ `180 min`) | `24970037` | 32 | `01:48:23` | `49.02` | `57.80` | `1.81 GB` |
| `post_int_b1` (`50 × 50 × 2` @ `180 min`) | `24970038` | 32 | `01:59:32` | `50.77` | `63.75` | `1.88 GB` |
| `post_int_b2` (`50 × 50 × 2` @ `180 min`) | `24970039` | 32 | `01:55:08` | `50.30` | `61.40` | `1.92 GB` |
| `post_int_b3` (`50 × 50 × 2` @ `180 min`) | `24970040` | 32 | `01:56:42` | `51.11` | `62.24` | `1.98 GB` |
| `post_int_b4` (`50 × 50 × 2` @ `180 min`) | `24970041` | 32 | `01:58:09` | `51.23` | `63.01` | `1.66 GB` |
| `score` (`score.jl`) | `24970042` | 4 | `00:03:26` | `0.01` | `0.23` | `0.99 GB` |
| **Total M4 Production** | **13 jobs** | — | **~2.1 h wall** | **`536.42`** | **`777.61`** | — |

*(Combined with M2's `209.91` active CPU-h across 22 exploratory scan jobs and M1's `~10.5` CPU-h test suite, total M16 active compute is `~756.8` CPU-h.)*

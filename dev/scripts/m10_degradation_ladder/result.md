# M10: Five-Rung Observation-Degradation Ladder on the Full JCVI-syn3A Cell (`KIM-97`)

**Outcome:** Across five progressive observation-degradation rungs on InferCell's native full-cell stochastic engine (`Syn3AModel`, `2,661` species, `50` cells × `52 min` from M15's archived dataset), full Bayesian inference (`NUTS` and `Laplace`) degrades systematically from near-exact recovery on live single-cell tracking (Rung 1) through destructive snapshot marginalization (Rung 2), `15%` capture dropout (Rung 3), `10 min` temporal sparsity (Rung 4), to bulk-only `11`-pool metabolomics (Rung 5):
- **Inference convergence & sampling integrity:** All `20` production NUTS chains (`5 rungs × 4 chains × 300 draws = 6,000` draws) converged cleanly (`Max R̂ = 1.0049–1.0086`, `Min Bulk ESS = 641–1,513`, `Min Tail ESS = 465–780`, **`0` post-warmup divergences** across all `20` chains; `nfloor = 0` on all 5 Hessians; `n_clamped = 0` across all `6,000` Laplace draws).
- **Where Laplace breaks vs NUTS:** Laplace matches NUTS tightly on dense-timepoint regimes Rungs 1–3 (`D_KL(Lap‖NUTS) = 0.049–0.128` nats, `PSIS k̂ = 0.391–0.553`, median `W₁ = 0.0006–0.0019`), crosses the PSIS reliability threshold under sparse `10 min` sampling on Rung 4 (**`PSIS k̂ = 0.730`**, `ESS = 327/2,000`, `D_KL(Lap‖NUTS) = 0.586`, `D_KL(NUTS‖Lap) = 1.334`), and diverges markedly on bulk-only Rung 5 (`D_KL(Lap‖NUTS) = 0.747`, `D_KL(NUTS‖Lap) = 1.918`, `PSIS k̂ = 0.681`, median `W₁ = 0.0273`, skewed `FBA` `+0.65`, `D² = 685.4` Laplace vs `159.1` NUTS).
- **Where scientific utility collapses:** Held-out `53–105 min` trajectory skill and `180 min` `CHOLt.Const1@0.55` intervention prediction remain high through Rung 3 (`VRF_θ = 96.8–98.2%`, `ΔT = +26.45` to `+27.53 min` vs oracle `+26.32 ± 0.15 min`), halve in precision under `10 min` temporal sparsity on Rung 4 (`VRF_θ = 51.5%` NUTS / `60.8%` Laplace, `ΔT = +24.13 [+18.85, +27.96] min`), and fail catastrophically when single-cell transcriptomics and lipid pools are dropped on Rung 5 (`CHOLt` contraction `-7.3%` NUTS / `+10.6%` Laplace, `Pools Skill_ds = 0.413 / 0.351`, `455 mRNAs = 0.218 / 0.391`, **`ΔT = +16.54 [+10.34, +22.48] min`**, **`VRF_θ = 23.1% / 13.9%`**, `VRF_tot = -27.9% / -30.9%`).

**Artifacts & Integrity:**
- **Figure 5:** `dev/scripts/m10_degradation_ladder/figures/f5_degradation_ladder.{pdf,png}` (and archived in `/fred/oz022/tkimpson/infercell-m10-archive-2026-12-22/figures/`).
- **Production archive & verified checksums:** `/fred/oz022/tkimpson/infercell-m10-archive-2026-12-22/` containing `f5_*.tsv` (`f5_parameter_recovery.tsv`, `f5_laplace_vs_nuts.tsv`, `f5_ppc_summary.tsv`, `f5_forward_prediction.tsv`, `f5_intervention_summary.tsv`), `ladder_summary.md`, `thinned_transcripts.jls`, per-rung `pass1.{jls,md}`, `laplace.{jls,md}`, `chain_{1..4}.jls`, `pred_traj_*.jls`, `pred_int_*_b{1,2}.jls`, `jobs.tsv`, `logs/`, and `SHA256SUMS` (`80/80` files `OK` via `sha256sum -c SHA256SUMS`).
- **Seed & test verification:** `allunique` verified across **`122,202` cell seeds** (M15 `ds.seeds`, M16 archived oracle/prior ensembles, and M10 `pass1`, `pred_traj`, `pred_int`). Full repository test suite (`test/run_tests.slurm`, Slurm job `25032011`) passed **`40,937 / 40,937`**.

---

## 1. Experimental Setup & Five-Rung Ladder

All five rungs share M15's archived `50`-cell × `52 min` dataset (`/fred/oz022/tkimpson/infercell-m15-archive-2026-12-20/dataset.jls`, `SYN3A_M15_BLOCK` 6 parameters + `log_sigma_b`, prior `gSD = 1.3`, `prior_sd = 0.262364`, `x_true = [-0.378173, +0.617743, +0.302416, +0.649280, +0.158963, -0.029835, -1.609438]`) and are scored against M16's archived `oracle_traj.jls`, `oracle_int.jls`, `prior_traj.jls`, and `prior_int_b{1,2}.jls` (`/fred/oz022/tkimpson/infercell-m16-2026-12-21/`). Rungs 3 and 4 share the identical Binomial capture-thinned transcript realization (`thinned_transcripts.jls`, `syn3a_thin_transcripts(Xoshiro(10_20261222), d.ds.transcripts, 0.15)`, `320,886 -> 48,026` total counts, ratio `0.1497`).

| Rung | Key | `tx_mode` | `p_cap` | `tx_obs_minutes` | `bulk_obs_minutes` | Bulk Panel | Streams | Description |
|---:|---|---|---:|---|---|---|---|---|
| 1 | `rung1_live` | `:transition` | `1.00` | `2:52` | `1:52` | `17` (`SYN3A_M15_PANEL`) | `(:tx, :bulk)` | Live single-cell tracking (M15 baseline) |
| 2 | `rung2_snapshot` | `:marginal` | `1.00` | `1:52` | `1:52` | `17` (`SYN3A_M15_PANEL`) | `(:tx, :bulk)` | Destructive snapshot scRNA-seq (1,000-procid `y0` mixture) |
| 3 | `rung3_dropout` | `:marginal` | `0.15` | `1:52` | `1:52` | `17` (`SYN3A_M15_PANEL`) | `(:tx, :bulk)` | Capture dropout (`p_cap = 0.15`) |
| 4 | `rung4_sparse` | `:marginal` | `0.15` | `[10, 20, 30, 40, 50]` | `[10, 20, 30, 40, 50]` | `17` (`SYN3A_M15_PANEL`) | `(:tx, :bulk)` | Sparser timepoints (every `10 min`) |
| 5 | `rung5_bulk_panel` | `(:marginal)` | `(0.15)` | `(none)` | `[10, 20, 30, 40, 50]` | `11` (`SYN3A_M10_SUBSET_PANEL`) | `(:bulk,)` | Bulk-only, `11`-pool core LC-MS panel (drops lipids & trace pools) |

**Truth-blind Pass 1 basin sweep (`r >= 2`):** Pre-production diagnostics on `:marginal` Rungs 2–3 revealed that `δ=0, R=1` `Pass 1a` starting from `0` slides into a spurious secondary mode (`lp = -630,608.6` on Rung 2) due to unmodeled `M_gmp_c` mean-field offset (`+5.25`) pulling `rnaPolKcat` negative. Evaluating three self-consistent `(δ, S, R)`-centered candidates per rung (`std`, `ribo=-0.4`, `ribo=+0.4`) cleanly selected the global mode (`ribo=-0.4` on Rungs 2–4: `-628,785.8` vs `-629,483.4` (`+697.6` nats on R2), `-177,452.5` vs `-177,458.3` (R3), `-17,098.1` vs `-17,103.1` (R4); `std` on Rung 5: `+4.973` vs `+0.328`) before running the `4`-step fixed-point loop and `400`-cell final reference ensemble.

---

## 2. Inference Diagnostics, Parameter Recovery & Laplace vs NUTS

For each rung, Laplace draws (`1,200` samples from `N(x_map, Σ)`, `n_clamped = 0`, `nfloor = 0`) and NUTS chains (`4` chains × `300` post-warmup draws = `1,200` pooled; `N_ADAPT = 50` with fixed `lap.Σ` on Rungs 1–3, `N_ADAPT = 200` with `adapt_metric = true` on Rungs 4–5 and on Rung 1–3 if `k̂ >= 0.4` — Rungs 1–2 both had `k̂ >= 0.4` (`0.553`, `0.419`) so Rungs 1, 2, 4, 5 all ran `N_ADAPT = 200` metric adaptation while Rung 3 ran `N_ADAPT = 50`) are compared below:

| Rung | Max `R̂` | Min Bulk / Tail ESS | Div | PSIS `k̂` (ESS) | `D_KL(Lap‖NUTS)` / `D_KL(NUTS‖Lap)` | Med / Max `W₁` | Med Contr (NUTS / Lap) | `D²` (NUTS / Lap) | `RMS \|z\|` (NUTS / Lap) |
|---:|---:|---|---:|---|---|---|---:|---|---|
| 1 | `1.0071` | `698` / `656` | `0` | `0.553` (`1819.3`) | `0.0715` / `0.0755` | `0.0006` / `0.0030` | `99.9%` / `99.8%` | `148.88` / `141.22` | `1.76` / `1.74` |
| 2 | `1.0049` | `641` / `598` | `0` | `0.419` (`1838.3`) | `0.0487` / `0.0493` | `0.0012` / `0.0015` | `99.3%` / `99.2%` | `210.66` / `220.42` | `7.44` / `7.39` |
| 3 | `1.0086` | `1513` / `780` | `0` | `0.391` (`1594.2`) | `0.1275` / `0.1203` | `0.0019` / `0.0028` | `97.6%` / `97.8%` | `30.57` / `30.63` | `1.94` / `2.00` |
| 4 | `1.0070` | `687` / `600` | `0` | **`0.730`** (`327.0`) | `0.5856` / `1.3340` | `0.0113` / `0.0303` | `82.3%` / `83.1%` | `10.68` / `15.24` | `1.05` / `1.01` |
| 5 | `1.0068` | `711` / `465` | `0` | `0.681` (`312.2`) | `0.7469` / `1.9179` | `0.0273` / `0.0385` | `47.3%` / `37.5%` | `159.11` / `685.44` | `2.44` / `2.40` |

### Key Parameter-Level Mechanisms

1. **Rung 2 snapshot marginalization pseudo-true shift:** Removing within-cell temporal conditioning (`Y(t-1) -> Y(t)`) and marginalizing over the 1,000-procid initial distribution causes exact NUTS and Laplace to agree (`D_KL = 0.0487`, `med W₁ = 0.0012`), yet both shift cleanly off `x_true` along the coupled transcription–decay–translation manifold (`mRNA_deg`: `+0.296` vs `+0.618`, `z = -10.94`; `rnaPolKcat`: `-0.047` vs `+0.302`, `z = -11.54`; `riboKcat`: `-0.290` vs `-0.378`, `z = +7.62`; `CHOLt`: `+0.821` vs `+0.649`, `z = +4.60`). Under fixed 400-cell `(δ, S, R)` at `θ_ref` and a factorized marginal composite likelihood over 455 genes × 52 minutes, slight mean-field/Poisson-variance misspecification at `p_cap = 1.0` amplifies small structural residuals into tight pseudo-true shifts (`D² = 210.7 / 220.4`).
2. **Rung 3 `p_cap = 0.15` capture-dropout resilience:** Binomial capture thinning adds genuine measurement noise (`320,886 -> 48,026` transcript counts), which relaxes the over-concentrated marginal likelihood: contraction stays high (`97.6%` median; `94.5–99.9%` across all 6 block parameters), while the pseudo-true shifts shrink sharply (`mRNA_deg` `z = -2.46`, `rnaPolKcat` `z = -2.80`, `riboKcat` `z = +2.74`, `CHOLt` `z = +0.26`; `D²` drops from `210.7` to **`30.57`**).
3. **Rung 4 temporal sparsity (`[10, 20, 30, 40, 50]` min) & non-Gaussian onset:** Dropping `52 -> 5` observation minutes reduces bulk observations (`884 -> 85`) and transcript snapshots by `>10×`, lowering contraction on `CHOLt` (`55.2%` NUTS / `60.1%` Laplace), `rnaPolKcat` (`68.2% / 69.7%`), and `mRNA_deg` (`69.8% / 71.1%`). Posterior curvature becomes skewed (`riboKcat` skew `-0.30`, `mRNA_deg` `-0.25`, `FBA` excess kurtosis `+0.61`), pushing PSIS **`k̂ = 0.730`** above the `0.697` diagnostic threshold (`ESS = 327.0`) and opening `D_KL(NUTS‖Lap) = 1.334` nats. All `7/7` parameters fall inside the `95%` NUTS CI (`D² = 10.68`).
4. **Rung 5 bulk-only `11`-pool collapse:** Eliminating scRNA-seq and the `6` lipid/trace pools (`M_chsterol_c`, `M_fa_c`, `M_g3p_c`, `M_dhap_c`, `M_2pg_c`, `M_gmp_c`) leaves `CHOLt` (`-7.3%` NUTS / `10.6%` Laplace contraction; `post_sd = 0.272 > prior_sd = 0.262` due to non-Gaussian tail) and `FAt` (`15.7% / 19.0%`) essentially unidentifiable, while biasing `riboKcat` (`-0.025`, `z = +4.13`), `FBA` (`+0.186`, `z = +2.68`, skew `+0.65`, excess kurtosis `+0.55`), and `log_sigma_b` (`-1.393`, `z = +2.01`). Laplace misestimates the curved bulk-only manifold badly (`D² = 685.4` Laplace vs `159.1` NUTS; `D_KL(NUTS‖Lap) = 1.918` nats).

---

## 3. Native-Engine `0–52 min` PPC, `53–105 min` Forward Prediction & `180 min` Intervention

Each of the `10` posteriors (`5` rungs × `{laplace, nuts}`) was propagated through `N_PRED_DRAWS = 100` evenly-thinned draws × `50` cells @ `105 min` (`pred_traj`, serving both native `0–52 min` PPC and `53–105 min` F4C) and `100` draws × `50` paired cells (`CHOLt.Const1@0.55`) @ `180 min` (`pred_int`). Only **1** ODE failure occurred across `200,000` single-arm cell runs (`0.02%` on Rung 5 Laplace intervened arm; **`0`** ODE failures on all trajectories and all NUTS runs).

### 3.1 Native-Engine `0–52 min` PPC & Held-Out `53–105 min` CRPS Skill (`Skill_ds` Median)

*(Note: at `N_PRED_DRAWS = 100`, finite-sample quantile clipping near the 1st/100th order statistic gives an expected baseline `99%` PPC exceedance of `2 / (100 + 1) ≈ 1.98%`.)*

| Rung | Method | PPC Bulk `>99%` (all 17 / obs) | PPC mRNA `>99%` (true / obs) | `17` Pools Lat | `11` Obs Pools | `6` Unobs Pools | `455` mRNAs | `CellSA` | `CellV` |
|---:|---|---|---|---|---|---|---|---|---|
| 1 | `laplace` | `2.26%` / `2.26%` | `2.54%` / `2.54%` | `0.936` | `0.932` | `0.956` | `0.979` | `0.989` | `0.997` |
| 1 | `nuts` | `2.38%` / `2.38%` | `2.57%` / `2.57%` | `0.960` | `0.954` | `0.966` | `0.984` | `0.978` | `0.993` |
| 2 | `laplace` | `2.49%` / `2.49%` | `2.73%` / `2.73%` | `0.640` | `0.671` | `0.596` | `0.917` | **`-0.128`** | `0.680` |
| 2 | `nuts` | `1.92%` / `1.92%` | `2.74%` / `2.74%` | `0.559` | `0.603` | `0.546` | `0.889` | **`-0.099`** | `0.686` |
| 3 | `laplace` | `2.60%` / `2.60%` | `2.54%` / `1.14%` | `0.822` | `0.767` | `0.897` | `0.942` | `0.887` | `0.962` |
| 3 | `nuts` | `2.60%` / `2.60%` | `2.70%` / `1.15%` | `0.760` | `0.696` | `0.858` | `0.927` | `0.881` | `0.960` |
| 4 | `laplace` | `2.71%` / `2.35%` | `2.48%` / `0.97%` | `0.950` | `0.975` | `0.879` | `0.948` | `0.844` | `0.951` |
| 4 | `nuts` | `2.38%` / `1.18%` | `2.47%` / `0.88%` | `0.944` | `0.946` | `0.868` | `0.921` | `0.857` | `0.949` |
| 5 | `laplace` | `2.04%` / `0.00%` | `2.37%` / `0.62%` | `0.351` | `0.454` | `0.285` | `0.391` | `0.031` | `0.587` |
| 5 | `nuts` | `2.15%` / `1.82%` | `2.57%` / `1.05%` | `0.413` | `0.543` | `0.325` | `0.218` | `0.174` | `0.644` |

### 3.2 `180 min` `CHOLt.Const1@0.55` Intervention (`Oracle ΔT = +26.32 ± 0.15 min`)

| Rung | Method | `T_base` (min) | `T_int` (min) | `ΔT` [90% PI] (min) | `VRF_θ` (`ΔT`) | `VRF_tot` (`ΔT`) | `Skill_pop` | `Skill_batch` | `n_kept` | Base / Int Coll |
|---:|---|---:|---:|---|---:|---:|---:|---:|---:|---|
| 1 | `laplace` | `100.61` | `127.85` | `+27.27 [+25.57, +29.15]` | `96.7%` | `52.6%` | `0.955` | `0.983` | `100/100` | `2.3%` / `11.9%` |
| 1 | `nuts` | `100.72` | `127.89` | `+27.19 [+24.98, +29.18]` | `97.0%` | `51.4%` | `0.955` | `0.985` | `100/100` | `2.6%` / `10.9%` |
| 2 | `laplace` | `92.52` | `120.37` | `+27.86 [+25.40, +29.77]` | `96.7%` | `52.3%` | `0.913` | `0.950` | `100/100` | `2.6%` / `13.1%` |
| 2 | `nuts` | `92.55` | `120.05` | `+27.53 [+25.36, +29.28]` | `98.2%` | `55.8%` | `0.938` | `0.969` | `100/100` | `2.3%` / `12.6%` |
| 3 | `laplace` | `98.52` | `124.87` | `+26.34 [+24.23, +28.43]` | `97.4%` | `48.1%` | `0.976` | `1.001` | `100/100` | `2.6%` / `12.8%` |
| 3 | `nuts` | `98.64` | `125.04` | `+26.45 [+24.24, +28.45]` | `96.8%` | `46.9%` | `0.970` | `0.999` | `100/100` | `2.3%` / `12.8%` |
| 4 | `laplace` | `99.25` | `123.69` | `+24.46 [+18.54, +28.86]` | `60.8%` | `45.0%` | `0.913` | `0.950` | `100/100` | `3.6%` / `8.8%` |
| 4 | `nuts` | `100.17` | `124.27` | `+24.13 [+18.85, +27.96]` | `51.5%` | `39.0%` | `0.904` | `0.938` | `100/100` | `3.4%` / `10.3%` |
| 5 | `laplace` | `110.92` | `127.59` | `+16.77 [+9.50, +24.11]` | `13.9%` | `-30.9%` | `0.389` | `0.409` | `100/100` | `14.0%` / `24.3%` |
| 5 | `nuts` | `110.00` | `126.32` | `+16.54 [+10.34, +22.48]` | `23.1%` | `-27.9%` | `0.368` | `0.386` | `100/100` | `14.0%` / `23.6%` |

*(Oracle `T_base = 99.74 ± 0.05 min`, `T_int = 126.05 ± 0.13 min`, `ΔT = +26.32 ± 0.15 min`.)*

---

## 4. Operational Provenance, Rung 2 Continuation & Compute Ledger (`sacct`)

- **Rung 2 `resume_chain.jl` continuation provenance:** Rung 2's initial 4 NUTS chains (`25062078..81`, `N_ADAPT = 200` + `N_DRAW = 300`) hit the 72 h Slurm wall limit at `ckpt.iter = 410, 340, 420, 460 / 500` (`n_done = 210, 140, 220, 260 / 300` post-warmup draws). Each chain was resumed cleanly via standalone `dev/scripts/m10_degradation_ladder/resume_chain.jl` (jobs `25589944..47`, fresh disjoint seeds `10_040_201..204`, `50` metric-adapted warmup steps from `0.5 * cov(prev) + 0.5 * lap.Σ` + `90, 160, 80, 40` draws = `300` draws/chain, `0` post-warmup divergences), followed by Rung 2 NUTS prediction (`25589948..50`) and final scoring (`25589951`).
- **Rung 4 chain 4 recovery:** Initial `r4_chain_4` (`25062105`) failed at `12:30:42`; `r4_chain_4_v3` (`25175601`), downstream Rung 4 NUTS predictions (`25175690..92`), and scoring (`25589951`) completed cleanly.
- **Measured `sacct` compute across all `87` logged jobs (`63` `COMPLETED`, `4` `TIMEOUT`, `1` `FAILED`, `19` `CANCELLED`, jobs `25062062..25062124`, `25175601`, `25175690..92`, `25589944..51`):**

| Stage | Jobs (`Completed / Total`) | Active CPU-h (`TotalCPU`) | Alloc CPU-h (`CPUTime`) | Max Job Active / Alloc CPU-h |
|---|---:|---:|---:|---:|
| `precompile` + `prep` | `2 / 2` | `0.03` | `0.14` | `0.02` / `0.08` |
| `pass1` (5 rungs) | `5 / 5` | `60.18` | `342.69` | `13.34` / `78.36` |
| `laplace` (5 rungs) | `5 / 5` | `20.75` | `71.54` | `4.37` / `15.55` |
| `nuts_chains` (incl. R2 resume & R4 retry) | `20 / 28` | `1,121.69` | `1,917.71` | `71.39` / `274.63` |
| `pred_traj` (`100 × 50` @ `105 min`, 10 arms) | `10 / 14` | `525.51` | `986.92` | `56.63` / `105.12` |
| `pred_int` (`100 × 50 × 2` @ `180 min`, 20 blocks) | `20 / 28` | `1,076.02` | `1,354.08` | `62.83` / `79.48` |
| `score` (`score.jl`) | `1 / 5` | `0.02` | `0.36` | `0.02` / `0.36` |
| **Total M10 Production** | **`63 / 87`** | **`2,804.20`** | **`4,673.44`** | **`71.39` / `274.63`** |

*(Every individual Slurm job remained `<< 1,000` CPU-h; Gate 1 full repository test suite `25032011` passed `40,937 / 40,937` tests including `test/syn3a/inference/test_m10_ladder.jl`, `test/syn3a/inference/test_syn3a_mixed.jl`, and `test/syn3a/inference/test_m16_scoring.jl`.)*

# M17: Differentiable Surrogate Module Swap on the Full JCVI-syn3A Cell

**Milestone:** M17 (`KIM-190`, flagship paper §4.2 & Figure 6)
**Branch:** `tomkimpson/kim-190-m17-surrogate-module-swap` (worktree `.worktrees/m17`)
**Production archive:** `/fred/oz022/tkimpson/infercell-m17-2026-12-22/` (with `SHA256SUMS`)
**Figure 6:** `dev/scripts/m17_surrogate_swap/figures/f6_surrogate_swap.{pdf,png}`
**Reference baselines:** M15 mechanistic NUTS (`/fred/oz022/tkimpson/infercell-m15-archive-2026-12-20/`) and M16 forward/intervention oracle (`/fred/oz022/tkimpson/infercell-m16-2026-12-21/`)

---

## 1. Executive Verdict

**Plug-and-play module swap verified on the full JCVI-syn3A whole-cell model.** Replacing the mechanistic `Syn3AMeanField` ODE + segment-adjoint inside `Syn3AMixedSetup` with a differentiable learned surrogate (`Syn3AMeanFieldSurrogate <: AbstractSyn3AMeanField`) leaves the exact 60 s Binomial–Poisson transcript factor, bulk Gaussian likelihood, `(δ, S, R)` Jensen/covariance reference, L-BFGS MAP, NUTS sampler, and native-engine PPC/M16 forward scoring unchanged, while appending an explicit `ReductionLabel(:surrogate, ...)` to `route_declarations`.

- **Posterior fidelity (`active_gp`, 2-round truth-blind active GP, `N = 152` local viable draws, 0% truth peeking):**
  - `max |Δμ / SD_M15| = 0.066` across all 7 parameters (`SD` ratio `[0.893, 1.061]`, `max W1/SD = 0.107`, Mahalanobis mean shift `0.107`; `max R̂ = 1.0102`, `min bulk ESS = 1,397`, `0` divergences).
  - Architecture comparison (`active_mlp`, 2-layer `tanh` `(64, 64)` MLP on the same `N = 152` set): `max |Δμ / SD_M15| = 0.246`, `SD` ratio `[0.924, 1.079]`, `max R̂ = 1.0079`, `min ESS = 1,602`, `0` divergences. Both GP and Neural MLP plug into the identical contract; GP is ~5× tighter in held-out RMSE and ~3.7× tighter in posterior shift.
- **Measured speedup `S×`:**
  - **Per-gradient:** **`1,700×`** on Skylake (`22.15 ms` vs `37.66 s`) and **`1,691×`** on Milan `dave1` (`16.42 ms` vs `27.78 s`; `active_mlp` `20.09 ms` = `1,382×`).
  - **Online 4-chain NUTS:** **`553×`** (`531.8 CPU-s = 0.148 CPU-h` vs M15's `81.64 CPU-h`; `active_mlp` `233.1 CPU-s = 0.065 CPU-h` = **`1,261×`**).
  - **End-to-end amortized (incl. all 821 ODE solves + fitting + 4 NUTS chains):** **`33×`** (`2.463 CPU-h` vs `81.64 CPU-h`; `active_mlp` `2.380 CPU-h` = **`34×`**).
- **Held-out forward prediction & intervention parity (M16 F4C / F4D metrics, paired seeds, `0` ODE failures):**
  - 53–105 min trajectories (`200 × 50` cells, `474` species): noisy bulk skill `0.9602` vs mechanistic `0.9645` (`Δ = -0.0043`), `CellSA` `0.9926` vs `0.9881`, `CellV` `0.9985` vs `0.9965`, 455 mRNAs `0.9733` vs `0.9750` (vs `ds`) and `0.5755` vs `0.5753` (vs population mean).
  - 180 min `CHOLt.Const1@0.55` intervention (`200 × 50 × 2` paired cells): paired doubling-time shift `ΔT = +27.48 min [25.25, 29.57]` (`VRF_θ = 0.9651`, `Skill_batch = 0.9709`) vs mechanistic `+27.47 min [25.05, 29.87]` (`VRF_θ = 0.9542`, `Skill_batch = 0.9705`; oracle `+26.33 min`).
- **Structural misspecification audit (`misspec_narrow`, OOD box `|u_j| ≤ 1.2 σ_0`, `N = 60`):**
  - Surrogate bias shifts `CHOLt` (`-10.93 SD`), `FAt` (`-13.55 SD`), and `mRNA_deg` (`-3.37 SD`) and inflates observation noise `σ_b` by **`+14.41 SD`** (`0.20 → 0.29`).
  - Because `σ_b` absorbs the surrogate error, noisy bulk PPC looks deceptively clean (`1.70%` >99%, overdispersed at `6.67%` >90%), whereas **latent bulk PPC explodes 17×** (`2.04% → 34.39%` >99%), **455-mRNA PPC jumps 2.7×** (`1.64% → 4.48%`), **`syn3a_surrogate_diagnostics` flags `in_train_box = false`, `box_overshoot = 0.429`, `epistemic_var = 0.894`**, and **`route_declarations` explicitly traces the error to `:surrogate`**.

---

## 2. Interface Contract & Code Changes

All changes live in `src/` with zero new `Project.toml` dependencies and zero new exports (matching M15/M16 Documenter convention):

- `src/labels.jl`: added `:surrogate` to `REDUCTION_CATEGORIES`.
- `src/organisms/syn3a/mean_field/whole_cell.jl`: introduced `abstract type AbstractSyn3AMeanField end` with `Syn3AMeanField{F} <: AbstractSyn3AMeanField`.
- `src/organisms/syn3a/inference/mixed.jl`:
  - Generalized `Syn3AMixedSetup{MF <: AbstractSyn3AMeanField, A}` with plug-in dispatch (`_syn3a_setup_mf`, `_syn3a_eval_loglik`, `_syn3a_eval_logdensity_and_grad`, `_syn3a_ref_mf_outputs`) and `route_declarations(s::Syn3AMixedSetup) = route_declarations(s.mf)`.
  - Cached the exact spectral decomposition `eigen(Symmetric(S))` (`S_vecs`, `S_vals`) inside `Syn3AMixedSetup`, accelerating `_syn3a_bulk_loglik` and `_syn3a_bulk_loglik_and_grad` from `O(n³)` (`~75 ms`) to `O(n²)` (`~0.3 ms`) with `1e-13` exactness (removing the `884×884` Cholesky bottleneck that otherwise dominates surrogate gradient time).
- `src/organisms/syn3a/inference/surrogate.jl`:
  - `Syn3AMeanFieldSurrogate{R} <: AbstractSyn3AMeanField` holding dedicated per-stream regressors (`reg_bulk`, `reg_tx`, `reg_deg`), per-stream OLS linear skip + optional row-standardized residual SVD (`_SurrogateStreamBlock`), strict `validate_surrogate_contract`, `syn3a_surrogate_diagnostics` (OOD box overshoot + GP epistemic variance), `syn3a_surrogate_viable_mask`, and `fit_syn3a_surrogate`.
  - Two pure-Julia differentiable regressor heads: `KernelRegressor` (anisotropic C² Matérn-5/2 GP with GLS degree-2 polynomial mean, LOO-CV ARD tuning, singularity-free analytic derivative at `r = 0`, conditioning guard, and epistemic variance) and `MLPRegressor` (2-hidden-layer `tanh` MLP trained by L-BFGS with exact analytic Jacobian).
  - `route_declarations(mf::Syn3AMeanFieldSurrogate)` emits `ReductionLabel(:surrogate, :syn3a_mean_field_surrogate, ...)` ahead of all inherited mechanistic `Syn3AMeanField` reductions.
- `test/syn3a/inference/test_syn3a_surrogate.jl` (wired into `test/runtests.jl` Group 2): 52 unit tests covering contract validation, exact analytic vs central-FD gradients (`< 1e-8`) for both GP and MLP, `r = 0` knot smoothness, OOD diagnostics, `:surrogate` label propagation, and end-to-end `Syn3AMixedSetup` swap. Verified on Slurm:
  - Job `25024766`: `test_labels.jl` (27/27) + `test_syn3a_surrogate.jl` (52/52) = **79/79 PASS**.
  - Job `25025236`: `test_syn3a_surrogate.jl` (52/52) + `test_syn3a_mixed.jl` (64/64, adjoint vs FD `2.67e-9`) = **116/116 PASS**.

---

## 3. Why Naive Global Surrogates Fail on Full JCVI-syn3A (M12 → M17)

Sampling `N = 601` global space-filling training points (and `100` held-out validation points) across M15's 6D prior box (`gSD = 1.3`, `±3 σ_0`) exposes two physical obstacles intrinsic to whole-cell kinetics:

1. **Metabolic collapse cliff (connecting M12 to M17):** `251 / 601` (`41.8%`) of global prior-box trajectories cross a sharp metabolic collapse cliff (`min(log_bulk) ≤ 0.5`, plunging `-13.56` log units onto `floor = 1.0`). Fitting a smooth global surrogate across the cliff (`misspec_cliff`) yields `val RMSE = 1.30 / 1.44` (`bulk / tx`) and `25.1 SD` posterior bias.
2. **29× cross-pool dynamic-range imbalance:** Even across the `350 / 601` viable trajectories, pool log-SDs span `29×` (`M_g3p_c` SD `2.46` vs `M_chsterol_c` SD `0.085`). Unstandardized SVD spends its basis modes on `M_g3p_c` and starves low-variance pools like cholesterol (`M_chsterol_c`).

Applying `syn3a_surrogate_viable_mask`, row-standardized bulk SVD (`standardize_bulk = true`), and dedicated per-stream ARD drops global `M_chsterol_c` RMSE `5.6×` (`0.0146 → 0.0026`) and puts all 7 parameters of `viable_global` (`max |Δμ/SD| = 6.61`) and `mlp_viable` (`5.78`) inside the true posterior basin. Starting strictly from `viable_global`'s own MAP (zero access to `x_true` or M15's posterior), 2 rounds of truth-blind active trust-region refinement (`80` ODE solves around the Round-0 MAP + `70` ODE solves around the Round-1 MAP, `N = 152` local viable points) collapses held-out local validation RMSE to `0.00074` (`bulk`) / `0.00008` (`tx`) and recovers M15's exact MAP to `Δ = 0.21 nats` (`-439,905.49` vs `-439,905.28`).

---

## 4. Stage 2: Surrogate Training, NUTS Inference & Speedup

All 6 arms were sampled on M15's exact archived `dataset.jls` and `(δ, S, R)` (`pass1.jls`) using 4 NUTS chains × (50 warmup + 300 draws = 1,200 draws) on Skylake `john19` (job `25025235`), plus a single-core Milan benchmark on `dave1` (job `25030536`).

### 4.1 Six-Arm Summary

| Arm | Kind | `N_train` | Val RMSE (`bulk / tx / deg`) | `t_grad` (Skylake) | Speedup (grad) | Online NUTS (CPU-s) | Amort (CPU-h) | `max R̂` | `min ESS` | Divs | `max \|Δμ/SD\|` | `SD` ratio | `max W1/SD` | OOD (`in_box` / `ep_var`) |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---|
| `active_gp` | `kernel` | 152 | `0.00074 / 0.00008 / 0.00000` | `22.15 ms` | **`1,700×`** | `531.8` (`553×`) | `2.463` (`33×`) | `1.0102` | `1,397` | 0 | **`0.066`** | `[0.893, 1.061]` | `0.107` | `true / 0.000` |
| `active_mlp` | `mlp` | 152 | `0.00398 / 0.00045 / 0.00000` | `23.17 ms` | **`1,626×`** | `233.1` (`1,261×`) | `2.380` (`34×`) | `1.0079` | `1,602` | 0 | **`0.246`** | `[0.924, 1.079]` | `0.250` | `true / NaN` |
| `viable_global` | `kernel` | 350 | `0.29931 / 0.10571 / 0.00000` | `20.76 ms` | `1,814×` | `242.8` | `1.572` | `1.0091` | `1,923` | 0 | `6.610` | `[0.450, 1.363]` | `6.610` | `true / 0.485` |
| `mlp_viable` | `mlp` | 350 | `0.17423 / 0.10395 / 0.00000` | `23.00 ms` | `1,638×` | `236.4` | `1.568` | `1.0096` | `1,234` | 0 | `5.778` | `[0.651, 1.142]` | `5.778` | `true / NaN` |
| `misspec_narrow` | `kernel` | 60 | `0.72538 / 0.19458 / 0.00000` | `20.05 ms` | `1,878×` | `411.1` | `0.252` | `1.0090` | `1,534` | 0 | **`14.415`** | `[0.360, 1.059]` | `14.415` | **`false / 0.894`** |
| `misspec_cliff` | `kernel` | 601 | `1.30036 / 1.43730 / 0.00000` | `22.72 ms` | `1,657×` | `240.4` | `1.572` | `1.0108` | `1,996` | 0 | **`25.111`** | `[0.282, 1.314]` | `25.111` | `true / 0.109` |

*Same-hardware Milan benchmark (`dave1`, job `25030536`):* Mechanistic `Syn3AMeanField` + segment adjoint = `27.78 s`/grad; `active_gp` = `16.42 ms`/grad (**`1,691×`**); `active_mlp` = `20.09 ms`/grad (**`1,382×`**). Skylake `john19` mechanistic = `37.66 s`/grad (`10.85 s` forward).

### 4.2 Per-Parameter Posterior Comparison (`active_gp` and `active_mlp` vs M15 Mechanistic NUTS)

| Parameter | `x_true` | M15 Mean ± SD | `active_gp` Shift (SD) | `active_gp` SD Ratio | `active_gp` W1/SD | `active_mlp` Shift (SD) | `active_mlp` SD Ratio |
|---|---:|---|---:|---:|---:|---:|---:|
| `riboKcat` | `-0.3782` | `-0.4053 ± 0.0149` | `-0.011` | `1.053` | `0.056` | `-0.178` | `0.975` |
| `mRNA_deg` | `+0.6177` | `+0.6148 ± 0.0037` | `-0.066` | `0.893` | `0.107` | `+0.016` | `1.003` |
| `rnaPolKcat` | `+0.3024` | `+0.2836 ± 0.0050` | `-0.008` | `0.972` | `0.045` | `+0.246` | `0.924` |
| `CHOLt` | `+0.6493` | `+0.6572 ± 0.0425` | `-0.001` | `1.033` | `0.035` | `+0.009` | `1.020` |
| `FAt` | `+0.1590` | `+0.1631 ± 0.0112` | `-0.030` | `1.050` | `0.080` | `+0.071` | `0.985` |
| `FBA` | `-0.0298` | `-0.0201 ± 0.0088` | `+0.065` | `1.061` | `0.085` | `+0.004` | `1.079` |
| `log_sigma_b` | `-1.6094` | `-1.5985 ± 0.0253` | `-0.015` | `0.895` | `0.071` | `+0.011` | `0.996` |

---

## 5. Stage 3: Native-Engine Forward Prediction, Intervention & Misspecification Audit

All Stage 3 simulations ran on the **native mechanistic CME+ODE simulator** (`simulate_cells`) using M16's exact paired seeds (`SEED_POST_TRAJ_BASE`, `SEED_POST_INT_BASE`) and scored against M16's archived `oracle_traj`, `prior_traj`, `oracle_int`, and `prior_int` ensembles (`0` ODE failures across all `32,500` cells simulated).

### 5.1 Native-Engine 0–52 min PPC & Structural Misspecification Audit

| Arm | Draws × Cells | Bulk >99% (`n/884`) | Bulk >95% | Bulk >90% | Latent Bulk >99% | 455-mRNA >99% | 455-mRNA >90% |
|---|---:|---:|---:|---:|---:|---:|---:|
| `mechanistic_m15` | `200 × 50` | **`2.15%`** (19) | `4.07%` | `10.41%` | **`2.49%`** | **`1.71%`** | `7.76%` |
| `surrogate_active_gp` | `200 × 50` | **`1.92%`** (17) | `4.75%` | `10.29%` | **`2.04%`** | **`1.64%`** | `7.70%` |
| `misspec_narrow` (OOD) | `50 × 50` | **`1.70%`** (15) | `3.62%` | `6.67%` | **`34.39%`** | **`4.48%`** | `10.67%` |

**Audit mechanism:** Under OOD misspecification (`misspec_narrow`), `log_sigma_b` shifts `+14.41 SD` (`-1.599 → -1.234`, i.e., `σ_b` `0.202 → 0.291`), widening the noisy observation band enough to hide the bulk bias in noisy PPC (`6.67%` outside 90% = overdispersed). However, three independent safeguards catch the misspecification immediately:
1. Native-engine **latent bulk PPC** jumps 17× (`2.04% → 34.39%` >99%, `50.34%` >90%), and **455-mRNA PPC** (unprotected by `σ_b`) jumps 2.7× (`1.64% → 4.48%` >99%).
2. **`syn3a_surrogate_diagnostics`** flags OOD extrapolation (`in_train_box = false`, `box_overshoot = 0.4295`, `epistemic_var = 0.8942` vs `0.00001` for `active_gp`).
3. **`route_declarations(setup)`** explicitly carries `ReductionLabel(:surrogate, :syn3a_mean_field_surrogate, ...)` so the failure is auditable to the surrogate swap rather than mistaken for mechanistic model error.

### 5.2 Held-Out 53–105 min Forward Prediction (F4C Metric, `200 × 50` cells, `474` species)

| Family | Target | Mech Skill (IQR) | Surr Skill (IQR) | Δ Skill | Mech Cov90 | Surr Cov90 |
|---|---|---:|---:|---:|---:|---:|
| `pools_latent` (17) | `ds` | `0.9433` (`[0.804, 0.973]`) | `0.9202` (`[0.787, 0.971]`) | `-0.0232` | `93.5%` | `86.0%` |
| `pools_noisy` (17) | `ds` | `0.9645` (`[0.951, 0.998]`) | `0.9602` (`[0.938, 0.987]`) | `-0.0043` | `91.9%` | `90.2%` |
| `CellSA` | `ds` | `0.9881` | `0.9926` | `+0.0046` | `100.0%` | `100.0%` |
| `CellV` | `ds` | `0.9965` | `0.9985` | `+0.0020` | `100.0%` | `100.0%` |
| `mrnas_latent` (455) | `ds` | `0.9750` (`[0.892, 1.070]`) | `0.9733` (`[0.885, 1.083]`) | `-0.0017` | `92.6%` | `92.5%` |
| `mrnas_latent` (455) | `pop` | `0.5753` (`[0.400, 0.698]`) | `0.5755` (`[0.395, 0.697]`) | `+0.0001` | `100.0%` | `100.0%` |

### 5.3 180 min Doubling Time & `CHOLt.Const1@0.55` Intervention (F4D Metric, `200 × 50 × 2` paired cells)

| Outcome | Oracle | Mech Mean `[90% PI]` | Surr Mean `[90% PI]` | Mech `VRF_θ` | Surr `VRF_θ` | Mech `Skill_batch` | Surr `Skill_batch` | `n_ode` |
|---|---:|---|---|---:|---:|---:|---:|---:|
| `T_base` | `99.74` | `100.51 [98.24, 103.19]` | `100.39 [97.86, 102.92]` | `0.9885` | `0.9878` | `0.8791` | `0.8804` | `0` |
| `T_int` | `126.05` | `127.94 [126.11, 129.88]` | `127.84 [125.81, 130.12]` | `0.9982` | `0.9961` | `0.8851` | `0.9041` | `0` |
| `DeltaT` | `+26.33` | `+27.47 [25.05, 29.87]` | **`+27.48 [25.25, 29.57]`** | `0.9542` | `0.9651` | `0.9705` | `0.9709` | `0` |

Posterior single-cell intrinsic stochasticity (`σ²_int`) matches both mechanistic M15 (`10.03 / 38.96 / 47.77` vs `10.18 / 39.24 / 46.85 min²`) and M16's oracle (`10.23 / 40.09 / 46.60 min²`), and collapse rates match (`2.25% / 11.58%` vs `2.67% / 11.41%`).

---

## 6. Measured Slurm Compute Ledger (`sacct`, 11 Production Jobs)

All 11 production jobs exited `COMPLETED (0:0)` with total active spend **`319.02 CPU-h`** (`473.28` allocated CPU-h) — well below the 1,000 CPU-h budget threshold. Only **`2.96` active CPU-h** were spent on Stage 1–2 surrogate training and all 6 NUTS arms combined; `316.06` active CPU-h were Stage 3 native-engine verification (`32,500` stochastic whole-cell trajectories).

| Stage / Job | Job ID | Partition (CPUs) | Wall | Active CPU-h | Alloc CPU-h | MaxRSS |
|---|---|---|---:|---:|---:|---:|
| Stage 1 `train_data` (`601 + 100` ODEs) | `25021828` | `milan` (32) | `00:05:36` | `1.41` | `2.99` | `37.0 GB` |
| Stage 2 `fit_infer` (6 arms + 220 active ODEs) | `25025235` | `skylake` (16) | `00:24:48` | `1.49` | `6.61` | `13.0 GB` |
| Milan 1c speedup benchmark (`dave1`) | `25030536` | `milan` (1) | `00:04:41` | `0.06` | `0.08` | — |
| **Subtotal Stage 1–2 (surrogate + NUTS)** | — | — | — | **`2.96`** | **`9.68`** | — |
| Stage 3 `surr_traj_b1` (`100 × 50` @ 105 m) | `25029684` | `milan` (64) | `01:27:13` | `49.81` | `93.03` | — |
| Stage 3 `surr_traj_b2` (`100 × 50` @ 105 m) | `25029685` | `milan` (64) | `01:27:14` | `49.69` | `93.05` | — |
| Stage 3 `surr_int_b1` (`50 × 100` @ 180 m) | `25029686` | `milan` (32) | `01:58:26` | `49.86` | `63.16` | — |
| Stage 3 `surr_int_b2` (`50 × 100` @ 180 m) | `25029687` | `milan` (32) | `02:02:50` | `50.98` | `65.51` | — |
| Stage 3 `surr_int_b3` (`50 × 100` @ 180 m) | `25029688` | `milan` (32) | `02:04:10` | `51.98` | `66.22` | — |
| Stage 3 `surr_int_b4` (`50 × 100` @ 180 m) | `25029689` | `milan` (32) | `02:00:24` | `51.53` | `64.21` | — |
| Stage 3 `misspec_ppc` (`50 × 50` @ 52 m) | `25029690` | `milan` (32) | `00:33:54` | `12.20` | `18.08` | — |
| Stage 3 `score_m17` | `25029691` | `milan` (4) | `00:05:06` | `0.01` | `0.34` | — |
| **Subtotal Stage 3 (native verification)** | — | — | — | **`316.06`** | **`463.60`** | — |
| **Grand Total M17** | **11 jobs** | — | — | **`319.02`** | **`473.28`** | — |

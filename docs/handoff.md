# Handoff

## Latest: M18, Flagship full-cell manuscript drafted and compiled in `paper/` (2026-12-28)

**State:** branch `tomkimpson/kim-193-m18-paper` (uncommitted working tree ready for review/commit). **Flagship manuscript (`paper/main.pdf`, 26 pages) compiles cleanly via `latexmk -pdf main.tex`** with 0 errors, 0 undefined references/citations, 0 table overflows, and 0 buzzword/placeholder flags (~5,775 main-text words, median sentence length 21 words, plain active prose).

- **Main manuscript (`paper/main.tex`):**
  - `paper/sections/00-abstract.tex` — full-cell abstract covering forward validation, M12 prior predictive/6-param block, 3-tier verification, M15 inference, M16 scored prediction/intervention, M10 ladder, M17 surrogate swap, and honest limits.
  - `paper/sections/01-intro.tex` — gap, five structural barriers, updated `tab:frameworks`, thesis & roadmap.
  - `paper/sections/02-infercell.tex` — five organism-agnostic framework primitives separated from syn3A instances (Fig. 1, `tab:edges`).
  - `paper/sections/03-fullcell.tex` — §3.1 forward validation (Fig. 2), §3.2 prior predictive & variance decomposition (Fig. 3), §3.3 three-tier verification (Fig. 4), §3.4 full-cell targeted inference (Fig. 5, `paper/tables/t1_cost.tex`), §3.5 scored out-of-sample prediction & `CHOLt.Const1@0.55` knockdown (Fig. 6).
  - `paper/sections/04-capabilities.tex` — §4.1 five-rung assay-degradation ladder (Fig. 7), §4.2 differentiable surrogate module swap & misspecification audit (Fig. 8).
  - `paper/sections/05-discussion.tex` — synthesis, comparison with related paradigms, structured limits, outlook.
  - `paper/sections/09-availability.tex` — updated software/archive provenance.
- **Appendices & tables:**
  - `paper/sections/app_fullcell_methods.tex` (App. A: native engine, mean field, live dNTP saturation, segment adjoint, exact 60 s birth–death transcript factor, KIM-225 $R(\theta_{\mathrm{ref}})$, M10 marginal factor, M17 GP/MLP surrogate, scoring metrics).
  - `paper/sections/app_m12.tex` (App. B: 838-constant provenance, width ladder & viability, module shares, width sensitivity).
  - `paper/sections/app_verification.tex` (App. C: M0, reduced syn3A + 10 replicates, M13 dosage-shear SBC).
  - `paper/sections/app_fullcell_tables.tex` (App. D: M15, M16, M10, M17 numerical summary tables).
  - `paper/sections/app_fullcell_reductions.tex` + updated `paper/tables/t2_fullcell_reductions.tex` (App. E: T2 refreshed with M15 `:live_dntp_saturation`, M17 `:surrogate`, and dropped CA arm note).
  - `paper/tables/t1_cost.tex` (Table T1 across all model tiers and routes).
- **Composite figures built (`paper/scripts/build_figures.py`):**
  - `paper/figures/f2a_forward_validation.{pdf,png}`, `paper/figures/f2bc_prior_variance.{pdf,png}`, `paper/figures/f3_verification.{pdf,png}` generated from verified archives/TSVs and visually verified alongside existing F1, F4A–D, F5, and F6 PDFs.
- **Next:** Tom's review of `paper/main.pdf`, any final prose/figure polish (e.g., updating Fig. 1 schematic to show the surrogate swap), commit & PR on `tomkimpson/kim-193-m18-paper`, and update Linear `KIM-193`.

## Earlier: M10, Observation-Degradation Ladder on the full JCVI-syn3A cell (2026-12-28)

**State:** branch `tomkimpson/kim-97-m10-degradation-ladder`, worktree `.worktrees/m10` (synced with `main` `5a61e64`, PR open for merge, Linear `KIM-97` updated). **M10 (`KIM-97`) complete.** Result note: `dev/scripts/m10_degradation_ladder/result.md`; Figure 5: `dev/scripts/m10_degradation_ladder/figures/f5_degradation_ladder.{pdf,png}`; production archive with verified `SHA256SUMS` (`80/80` `OK`): `/fred/oz022/tkimpson/infercell-m10-archive-2026-12-22/`.

- **Proposed `KIM-97` decomposition:**
  - **M10-M1 (`src/`):** `src/organisms/syn3a/inference/degradation.jl` & `mixed.jl` (unexported per `docs/make.jl` `:exports` rule) — exact multi-minute Binomial–Poisson marginal snapshot factor over the 1,000-procid `y0` distribution (`_syn3a_bp_logp`, `_syn3a_tx_eval_marginal`), Binomial capture thinning (`syn3a_thin_transcripts`), sparse `tx_obs_minutes`/`bulk_obs_minutes`, subsetted `panel`, `:bulk`-only stream, 5-rung ladder builders (`syn3a_ladder_rung_config`, `syn3a_degradation_setup`), `syn3a_laplace_draws`, and `syn3a_compare_posteriors` (`wasserstein_1d`, `gaussian_kl`).
  - **M10-M2 (`test/`):** `test/syn3a/inference/test_m10_ladder.jl` (plus `test/runtests.jl` & `test/run_tests.slurm`). Full Gate 1 Slurm suite (`25032011`): **`40,937 / 40,937` PASS**.
  - **M10-M3 (`dev/scripts/m10_degradation_ladder/`):** `pipeline.jl` (incl. truth-blind 3-candidate Pass 1 basin sweep on `r >= 2`), `resume_chain.jl` (Rung 2 continuation from 72 h timeouts), `score.jl`, `launch.sh`, `plot_m10.py`, `result.md`, and `figures/f5_degradation_ladder.{pdf,png}`.
- **Convergence, seed disjointness & compute (`sacct`, jobs `25062062..25062124`, `25175601`, `25175690..92`, `25589944..51`):**
  - All `20` production NUTS chains (`5` rungs × `4` chains × `300` draws) converged (`Max R̂ = 1.0049–1.0086`, `Min Bulk ESS = 641–1,513`, **`0` post-warmup divergences**); `nfloor = 0` and `n_clamped = 0` across all `5` Laplace fits.
  - `allunique` verified across **`122,202` cell seeds** (M15 `ds.seeds`, M16 oracle/prior, and M10 `pass1`/`pred_traj`/`pred_int`).
  - Total M10 `sacct` compute across `87` logged jobs (`63` `COMPLETED`, incl. R2 `resume_chain.jl` and R4 chain-4 recovery): **`2,804.20` active / `4,673.44` allocated CPU-h** (max `71.39` active / `274.63` alloc CPU-h/job, `<< 1,000` CPU-h).
- **Key scientific findings across Rungs 1–5 (`Laplace` vs `NUTS`):**
  - **Rung 1 (Live, baseline):** Reproduces M15 (`99.9%` median contraction, `D_KL(Lap‖NUTS) = 0.072`, `53–105 min` `Pools Skill_ds = 0.960`, `455 mRNAs = 0.984`, `ΔT = +27.19 min`, `VRF_θ = 97.0%`).
  - **Rung 2 (Snapshot, `p_cap = 1.0`):** Destructive marginalization creates a tight composite-likelihood pseudo-true shift (`mRNA_deg z = -10.94`, `rnaPolKcat z = -11.54`, `riboKcat z = +7.62`, `CHOLt z = +4.60`; `D_KL = 0.049`, `D² = 210.7`), pulling `CellSA Skill_ds` to `-0.099` (`T_base = 92.55 min`) while paired `ΔT = +27.53 min` (`VRF_θ = 98.2%`) cancels the baseline bias.
  - **Rung 3 (Dropout, `p_cap = 0.15`):** Capture shot noise relaxes the over-concentrated marginal likelihood, shrinking pseudo-true shifts (`D² = 30.57`) and restoring `CellSA Skill_ds = 0.881` and best intervention accuracy (`ΔT = +26.45 min` vs oracle `+26.32 ± 0.15 min`, `VRF_θ = 96.8%`, `Skill_pop = 0.970`).
  - **Rung 4 (Sparse `10 min` grid):** Contraction drops to `82.3%` (`CHOLt` `55.2%`), non-Gaussianity pushes **`PSIS k̂ = 0.730`** (`ESS = 327/2,000`, `D_KL(Lap‖NUTS) = 0.586`, `D_KL(NUTS‖Lap) = 1.334`), and intervention **`VRF_θ` halves to `51.5%`** (`60.8%` Laplace) with `ΔT = +24.13 [+18.85, +27.96] min`.
  - **Rung 5 (Bulk-only `11`-pool LC-MS):** Dropping scRNA-seq and lipid/trace pools collapses `CHOLt` (`-7.3%` NUTS contraction) and `FAt` (`15.7%`), breaks Laplace (`D_KL(Lap‖NUTS) = 0.747`, `D_KL(NUTS‖Lap) = 1.918`, `D² = 685.4` Laplace vs `159.1` NUTS), degrades `53–105 min` skill (`Pools = 0.413`, `455 mRNAs = 0.218`, `CellSA = 0.174`), and fails intervention prediction (`ΔT = +16.54 [+10.34, +22.48] min`, **`VRF_θ = 23.1%` / `13.9%`**, `VRF_tot = -27.9%`).

## Earlier: M17, differentiable surrogate module swap on the full JCVI-syn3A cell (2026-12-22)

**State:** branch `tomkimpson/kim-190-m17-surrogate-module-swap`, worktree `.worktrees/m17` (PR #252 merged to `main`). **M17 (`KIM-190`) complete.** Result note: `dev/scripts/m17_surrogate_swap/result.md`; Figure 6: `dev/scripts/m17_surrogate_swap/figures/f6_surrogate_swap.{pdf,png}`; production archive with `SHA256SUMS`: `/fred/oz022/tkimpson/infercell-m17-2026-12-22/`.

- **In `src/` & `test/` (zero new deps, zero new exports):**
  - `src/labels.jl`: added `:surrogate` to `REDUCTION_CATEGORIES`.
  - `src/organisms/syn3a/mean_field/whole_cell.jl` & `src/organisms/syn3a/inference/mixed.jl`: introduced `AbstractSyn3AMeanField` and generalized `Syn3AMixedSetup{MF <: AbstractSyn3AMeanField, A}` with plug-in dispatch and `route_declarations(s::Syn3AMixedSetup) = route_declarations(s.mf)`. Added cached exact spectral factorization of bulk covariance `S` (`eigen(Symmetric(S))`), cutting bulk log-likelihood/gradient from `O(n³)` (`~75 ms`) to `O(n²)` (`~0.3 ms`, `1e-13` exact).
  - `src/organisms/syn3a/inference/surrogate.jl`: `Syn3AMeanFieldSurrogate{R} <: AbstractSyn3AMeanField` with per-stream OLS skip + row-standardized residual SVD, viability filter (`syn3a_surrogate_viable_mask`), OOD diagnostics (`syn3a_surrogate_diagnostics`), contract validator, explicit `ReductionLabel(:surrogate, ...)` propagation, and two pure-Julia differentiable heads (`KernelRegressor` anisotropic C² Matérn-5/2 GP with GLS polynomial mean + LOO-CV ARD; `MLPRegressor` 2-layer `tanh` L-BFGS MLP with exact Jacobian).
  - Tests: `test/syn3a/inference/test_syn3a_surrogate.jl` (52/52) + `test_labels.jl` (27/27) + `test_syn3a_mixed.jl` (64/64) all pass on Slurm (jobs `25024766`, `25025236`).
- **Stage 1–2 surrogate inference & speedup (`2.96` active CPU-h across all 6 arms, jobs `25021828`, `25025235`, `25030536`):**
  - `41.8%` (`251/601`) of global prior-box trajectories cross M12's metabolic collapse cliff (`misspec_cliff`: `25.1 SD` bias); viability filtering + row-standardized bulk SVD + per-stream ARD yields a truth-blind launchpad (`viable_global` `6.61 SD`, `mlp_viable` `5.78 SD`) for 2-round active trust-region refinement (`N = 152` local viable draws, 0% truth peeking).
  - **`active_gp` (primary F6 arm):** local val RMSE `0.00074 / 0.00008 / 0.00000` (`bulk/tx/deg`), `max R̂ = 1.0102`, `min bulk ESS = 1,397`, `0` divergences, **`max |Δμ/SD_M15| = 0.066`**, `SD` ratio `[0.893, 1.061]`, `max W1/SD = 0.107`. **`active_mlp`:** `max |Δμ/SD_M15| = 0.246`, `SD` ratio `[0.924, 1.079]`, `max R̂ = 1.0079`, `min ESS = 1,602`, `0` divergences.
  - **Measured speedup `S×`:** per-gradient **`1,700×`** Skylake (`22.15 ms` vs `37.66 s`) / **`1,691×`** Milan (`16.42 ms` vs `27.78 s`; `active_mlp` `1,382×`); online 4-chain NUTS **`553×`** (`0.148` vs `81.64` CPU-h; `active_mlp` **`1,261×`**); end-to-end amortized **`33×`** (`2.463` vs `81.64` CPU-h; `active_mlp` **`34×`**).
- **Stage 3 native-engine forward parity & misspecification audit (`316.06` active CPU-h, jobs `25029684`–`25029691`, `0` ODE failures):**
  - **53–105 min trajectories (F4C, `200 × 50` cells, `474` species):** noisy bulk skill `0.9602` vs mech `0.9645`, `CellSA` `0.9926` vs `0.9881`, `CellV` `0.9985` vs `0.9965`, 455 mRNAs `0.9733` vs `0.9750` (vs `ds`) and `0.5755` vs `0.5753` (vs pop).
  - **180 min `CHOLt.Const1@0.55` intervention (F4D, `200 × 50 × 2` paired cells):** paired `ΔT = +27.48 min [25.25, 29.57]` (`VRF_θ = 0.9651`, `Skill_batch = 0.9709`) vs mech `+27.47 [25.05, 29.87]` (`VRF_θ = 0.9542`, `Skill_batch = 0.9705`; oracle `+26.33`).
  - **Structural misspecification (`misspec_narrow`, OOD `|u_j| ≤ 1.2 σ_0`):** `σ_b` inflates `+14.41 SD` (`0.20 → 0.29`), masking noisy bulk PPC (`1.70%` >99%, overdispersed at `6.67%` >90%), while **latent bulk PPC jumps 17× (`2.04% → 34.39%`)**, **455-mRNA PPC jumps 2.7× (`1.64% → 4.48%`)**, `syn3a_surrogate_diagnostics` flags `in_train_box = false, box_overshoot = 0.429, epistemic_var = 0.894`, and `route_declarations` points explicitly to `:surrogate`.
- **Total measured M17 compute (`sacct`, 11 jobs):** `319.02` active / `473.28` allocated CPU-h.

## Earlier: M16, out-of-sample forward prediction & intervention on the full JCVI-syn3A cell (2026-12-22)

**State:** branch `tomkimpson/kim-192-m16-forward-prediction`, worktree `.worktrees/m16` (`git push` + Linear `KIM-192` / PR remain for final wrap-up after review). **M16 (`KIM-192`) complete.** Result note: `dev/scripts/m16_forward_prediction/result.md`; confirmatory freeze: `dev/scripts/m16_forward_prediction/freeze.md`; exploratory scan: `dev/scripts/m16_forward_prediction/scan_result.md`; figures: `dev/scripts/m16_forward_prediction/figures/f4{c_forward_prediction,c_all_pools,d_uncertainty_budget}.{pdf,png}`; production archive: `/fred/oz022/tkimpson/infercell-m16-2026-12-21/`.

- **In `src/` & `test/` (M1):**
  - `src/organisms/syn3a/prediction_scoring.jl`: `syn3a_m15_posterior_draws` (handles M15's log-scale chain schema), `syn3a_prior_draws` (`:block` 6D & `:full838` 838D), `crps_fair`, `crps_skill`, `interval_coverage`, `doubling_variance_decomposition`, and `variance_reduction_factor` (none exported; called via `InferCell.<fn>`). Fast unit tests in `test/syn3a/inference/test_m16_scoring.jl`.
- **Exploratory scan & confirmatory freeze (M2–M3, `209.9` active CPU-h):**
  - Selected `Knockdown(:var"CHOLt.Const1", 0.55)` (`CHOLt.Const1@0.55`), `horizon = 180 min`, `n_cells = 50`, `N_prior = 100`, `N_post = 200` (`1:6:1200`), `B_oracle = 50` (`freeze.md` locked before reading held-out `52–105 min`).
- **Held-out `53–105 min` forward prediction (F4C, `474` species, `0` ODE failures):**
  - Replaying M15's `50` `ds.seeds` cells via `simulate_cells` matched `ds.latent` and `ds.transcripts` bitwise (`==`) over `0–52 min`, and `Z_1_52 = randn(Xoshiro(ds.bulk_seed), 17, 52)` matched `ds.bulk` bitwise (`==`). All `35,050` cell seeds across M15 `ds.seeds` and M4 passed `allunique`.
  - Median per-species `Skill_species` (IQR) vs `ds.seeds` (`CRPS_oracle > 0`): **`0.943` (`[0.804, 0.973]`)** for `17` latent bulk pools (`93%`/`98%` 90/95% coverage, `7.8×` narrower 90% bands), **`0.964` (`[0.951, 0.998]`)** for `17` noisy bulk pools (`46%/92%/96%` coverage, mean PIT `0.526`), **`0.988`** (`CellSA`), **`0.996`** (`CellV`), and **`0.975` (`[0.892, 1.070]`)** for `455` single-cell mRNAs (`0.575`, IQR `[0.399, 0.698]`, vs 2,500-cell population mean `μ(θ_true)`).
- **Doubling-time & `CHOLt.Const1@0.55` uncertainty budget (F4D, `180 min`, `0` ODE failures, `0.0%` post/oracle censoring):**
  - Posterior predicts `T_base = 100.51 min` (oracle `99.74 ± 0.05`), `T_int = 127.94 min` (oracle `126.05 ± 0.13`), and paired `ΔT = +27.47 min` (`90% PI [+25.05, +29.87]`, oracle `+26.32 ± 0.15 min`; zero survivorship bias).
  - Parameter variance contracts by **`VRF_θ = 0.989` (`87.1×`)** on `T_base`, **`0.998` (`558.6×`)** on `T_int`, and **`0.954` (`21.8×`)** on `ΔT`, with `Skill_pop = 0.829 / 0.843 / 0.939` (`Skill_batch = 0.882 / 0.887 / 0.973`). Posterior `σ²_int` (`10.18 / 39.24 / 46.85 min²`) matches oracle single-cell stochasticity (`10.23 / 40.09 / 46.60 min²`), leaving intrinsic noise as `83–99%` of total predictive variance.
- **Measured M4 Slurm compute (`sacct`, 13 jobs, max `54.19` active CPU-h/job):** **`536.42`** active / **`777.61`** allocated CPU-h (`~2.1 h` wall).
- **Remaining:** `git push`, Linear `KIM-192` update, and PR for `tomkimpson/kim-192-m16-forward-prediction`.

## Earlier: M15, targeted Bayesian inference on the full JCVI-syn3A cell (2026-12-21)

**State:** branch `tomkimpson/m15-full-cell-inference`, worktree `.worktrees/m15`, PR open (ready for review). **Gate 5 PASS.** KIM-191, KIM-307, KIM-308, KIM-309 done; KIM-192 (M16 forward prediction & intervention) unblocked. Result note: `dev/scripts/m15_fullcell_inference/result.md`; figures: `dev/scripts/m15_fullcell_inference/figures/f4{a_posterior,b_ppc_bulk}.{pdf,png}`; archive with verified `SHA256SUMS` (30 files): `/fred/oz022/tkimpson/infercell-m15-archive-2026-12-20/`.

- **In `src/`:**
  - `src/organisms/syn3a/inference/mixed.jl` (KIM-307): full-cell route R1 composite likelihood (`syn3a_mixed_setup`, `syn3a_mixed_logdensity`, `syn3a_mixed_logdensity_and_gradient`), exact closed-form 60 s Binomial–Poisson birth-death transcript factor over collapsed `(a, y, count)` sufficient statistics (~5 ms across 455 genes × 50 cells × 51 transitions), native-engine reference `(δ, S, R)` (`syn3a_reference_ensemble`, `syn3a_delta_S_R`), parallel line-search L-BFGS MAP (`syn3a_map_optimize`), exact threaded central-FD Hessian (`syn3a_laplace_hessian`), and dense-metric `AdvancedHMC` NUTS (`syn3a_sample_nuts`).
  - `src/organisms/syn3a/mean_field/{whole_cell,adjoint}.jl` (KIM-308): opt-in live intra-minute dNTP saturation (`dntp_throttle_K = 50.0` in `syn3a_mixed_setup`, default `0.0` keeps KIM-233/KIM-234 bitwise unchanged; declared as `:live_dntp_saturation` in `route_declarations`) with exact analytic Jacobian and `inv_s0` segment-adjoint pullback, eliminating a chaotic 60 s `M_dttp_c` Nyquist sawtooth (`max_all_sens` `1.66e+07 → 2.55e+02`, ~35% faster ODE solves).
- **Tests:** `test/syn3a/mean_field/test_syn3a_mean_field.jl` 98/98 (bitwise unchanged), `test/syn3a/mean_field/test_syn3a_mean_field_adjoint.jl` 14/14, and `test/syn3a/inference/test_syn3a_mixed.jl` 64/64 (adjoint vs central FD `2.10e-9–2.97e-9`) all pass on final code (job `24933649`); 52-min full-cell adjoint vs FD `6.76e-7` at `x_true` and `1.56e-6` at dNTP-throttled `x_bad` (job `24697402`).
- **Posterior of record & Gate 5 (50 cells × 52 min, 17 bulk pools + 455 mRNAs, `gSD = 1.3`, 4 NUTS chains × (50 warmup + 300 draws), jobs `24667675`, `24716436`–`37`, `24757642`–`47`):**
  - **Convergence:** max `R̂ = 1.0079` (≤ 1.02), min bulk ESS `= 1,855` (≥ 100), min tail ESS `= 721`, **0** post-warmup divergences, `6.25` leapfrog steps/draw.
  - **Native-engine PPC (`200 × 50 = 10,000` cells, 0 ODE failures):** `17 / 884` (`1.92%`, ≤ 5%) bulk rows outside 99% band (`4.41%` outside 95%, `10.41%` outside 90%); `1.23%` of 455-gene mRNA means outside 99% band.
  - **Recovery, calibration & cross-check:** all 6 block point estimates within `~3%` of truth, `97.4%–100.0%` prior variance contraction, `6/7` marginals inside 95% CI (`5/7` inside 90% CI). Jointly, $D^2 = 159.7$ on 7 dof (`137.4` on the `0.17%`-SD `rnaPolKcat`/`mRNA_deg` birth-death ratio ridge and `18.9` on the second `0.45%`-SD transcription direction vs. `3.3` combined across the other 5 directions) due to composite-likelihood independence across 455 genes × 50 cells under fixed 400-cell `R(θ_ref)` (single synthetic truth; no full-cell SBC). PSIS Laplace-IS (`k̂ = 0.105`, `ESS = 1,893.5 / 2,000`) agrees with NUTS to `≤ 0.053` SD on every parameter.
  - **KIM-225 Jensen `R(θ_ref)` ablation:** essential on the full cell (`noR` `RMS |z| = 8.48` vs `withR` `1.74`, `+508` nats).
  - **Measured T1 final-run compute (`sacct`):** `81.6` active / `199.6` allocated CPU-h for full NUTS inference (`12.8` active / `60.8` allocated CPU-h for Laplace + PSIS-IS); `130.4` active / `298.8` allocated CPU-h end-to-end including 10,000-cell native PPC (`launch.sh` updated to `--cpus-per-task=1` for single-threaded NUTS chains).
- **Next:** KIM-192 (M16 out-of-sample doubling-time & intervention prediction using M15's archived posterior on held-out `52–105 min`).

## Earlier: KIM-234, the full-cell block gradient in `src/` (2026-12-20)

**State:** branch `tomkimpson/kim-234-gradients-for-the-full-cell-block-in-src`, worktree
`.worktrees/kim-234`, PR #249, merged with a merge commit after Tom closed (e2) on
2026-12-20 (/check-PR waived). KIM-234 done; KIM-191 (plan M15) unblocked. The result note is `dev/scripts/kim234_gradient/result.md`;
outputs and job ids are in `dev/scripts/kim234_gradient/results/`.

- **In `src/`:**
  - `src/organisms/syn3a/mean_field/adjoint.jl` is KIM-227's segment adjoint with the
    coloured Jacobian, on `Syn3AMeanField` and the 838 named constants
    (`syn3a_forward_store`, `syn3a_mean_field_vjp`, `syn3a_adjoint_setup`, `syn3a_block`).
    It adds the rebuild's pull-back in θ through both DAGs.
  - `src/transcript_factor.jl` gains `transcript_rate_gradient` and
    `transcript_pool_gradient`.
  - Neither is exported. The objective is left to M15.
- **Tests:** the new testsets pass (job 24576967); KIM-233's 98/98 pass after the
  Jacobian refactor. Full suite job 24581082: 40,141/40,141 in 2:38:16, 88% of the
  3-hour limit, so the next addition may need the limit raised or a split.
- **Checks (19.9 CPU-h, all at a pushed commit):**
  - (e1) dual, 3.1e-11: PASS.
  - (f) against KIM-227's script, 0.0: PASS.
  - (g) factor against KIM-185/228: PASS, after a post-hoc amendment that adds
    KIM-185's `log_prior` to the density identity.
  - Timing: median 25.02 s against 25.4 s ± 20%: PASS.
  - **(e2) FD: 39/40 by its rule.** The failing row is FBA.kcatF at the published θ
    (6.0e-6 against 1e-6). Post hoc, the error falls as h², the h² extrapolation agrees
    to 1.9e-10, and a width-1 dual at that point agrees to 1.2e-11. Tom closed it as FD
    truncation (Decision log 2026-12-20 (later)).
- **Next:** KIM-191 (plan M15). The suite's runtime (2:38 of 3:00 h) is to be handled
  when the next tests are added.
- **Open:**
  - Two orphaned `kim234_time` jobs, 24578840 and 24581062, are pending on dependencies
    that can never be met. The auto-mode rules blocked cancelling them, so
    `scancel 24578840 24581062` is needed.
  - Carried over: the F3(c) caption.

## Earlier: KIM-245, gate 3 passes — PM with dosage-shear sampler (2026-12-19)

**Verdict: PASS.** Under the prereg amendment of 2026-12-18 (`c693175`, Decision log 2026-12-18), gate 3 is PM's rule (a) alone (50 M13 datasets, `L = 100`, simultaneous binomial bands at `α = 0.05/8`, `nsim = 50,000`, `Xoshiro(24599999)`), read together with the `diag_sbc.jl` diagnosis (`f60df93`). All 8 coordinates lie inside their bands on all 50 datasets and in both the initiating (31) and non-initiating (19) splits. **The full cell runs PM with the dosage-shear reparameterised sampler.**

- **Result note:** `dev/scripts/m13_exact_check/result.md` (from `/fred/oz022/tkimpson/infercell-kim245-2026-12-18/sbc.md` and `ranks_pm.tsv`, commit `da8753b`, jobs `24061358`–`24061513`, 151/151 completed).
- **Calibration:** all 8 coordinates within bands; max `|ECDF − z|` is `0.175` (`sigma_b`) overall, `0.234` (`S_JCVISYN3A_0779`) in initiating (31), and `0.275` (`kcatF_R_FBA`) in non-initiating (19).
- **Convergence (reported, not gated):** 41 of 50 datasets meet `R̂ ≤ 1.02` and `ESS ≥ 100`; worst `R̂ = 1.0527` and smallest ESS `58.3` (`sbc_48`); 28 divergent transitions across 8 datasets; median switch crossings per chain `6.0` (initiating, up to 181 on `sbc_15`) and `0.0` (non-initiating, up to 165 on `sbc_22`).
- **Exception (`sbc_43`):** initiates at truth, but the two-sided MAP placed `θ_ref` in the non-initiating mode (`−907.59` vs `−914.04`, +6.45 nats), and both chains stayed there (`0` crossings, ranks `0` for `S_0607` and `100` for `k_b`). Ambiguous between an honest tail event and stuck chains; bands pass regardless.
- **Spend:** `1,665.2` CPU-h for the rerun (`sacct` over all 151 jobs), bringing total KIM-245 spend to ~9.8k of the 12k CPU-h cap (`7,747 + 119 + 229 + 1,665 = 9,760` CPU-h).
- **Merge:** use a merge commit (not squash), because tag `prereg/kim-245` and the production jobs cite branch commits.

**Open (Tom's calls):**
- Cancel KIM-263 (CA arm dropped).
- Update F3(c)'s caption (no longer claims agreement with the exact reference).

## Earlier: KIM-194 / KIM-227 fixes — segment adjoint determinism and transcript-factor GC slowdown (2026-12-18)

**State:** branch `tomkimpson/kim-194-227-adjoint-and-transcript-factor`, worktree
`.worktrees/kim-194-227-fixes`. Both KIM-194 / KIM-227 issues are root-caused, fixed,
and benchmarked on clean Milan nodes (`dave8`, `dave80`, `dave124`).

- **Bug 1 — Segment adjoint run-to-run nondeterminism (KIM-227 / KIM-194, 4.9e-5 / 8.7e-4):**
  - **Root cause:** KIM-227 and KIM-194 ran on the pinned stack (`OrdinaryDiffEq 6.107.0` /
    `OrdinaryDiffEqDifferentiation 1.22.0` / `LinearSolve 3.87.0`). There, `build_J_W`
    allocated `J = similar(f.jac_prototype); W = similar(J)` with uninitialized `nzval`
    (upstream `SciML/OrdinaryDiffEq.jl#4992`), and `LinearSolve 3.87.0`'s
    `init_sparse_reduction(W, OperatorAssumptions(true))` (`NonstructuralZeros.Auto`)
    inspected `count(iszero, nonzeros(W)) / length(nonzeros(W)) >= 0.1` on that
    uninitialized buffer. Depending on whether recycled heap pages had ≥10% zero bits,
    sparse zero-dropping toggled on/off with a garbage-dependent mask, altering KLU's
    ordering/factorization and amplifying 1-ULP differences into ~100–250 backward FBDF
    step differences and `1e-6`–`4.9e-5` (`8.7e-4` per coordinate) gradient spread.
  - **Status on `main`'s stack (`OrdinaryDiffEq 7.8.1`, `OrdinaryDiffEqDifferentiation 3.12.4`,
    `LinearSolve 5.18.2`):** `build_J_W` now fills sparse `J` and `W` with `1.0`
    (`set_all_nzval!`), and `LinearSolve` defers `Auto` on all-zero prototypes.
  - **Verification (strict bitwise equality, `maxrel = 0.0`):**
    - `adj_stress` (job `24071115`, `dave8`): `GE` (`1e-10/1e-8`) and `BOTH` (`1e-6/1e-8`)
      bitwise identical across NaN/garbage heap scrambling + solving `box1` in between
      (`44,715 == 44,715` and `36,699 == 36,699` backward steps).
    - `adj_det_full` (job `24075413`, `dave80`): exact KIM-227 `tol_adjoint_GE_1` and
      `tol_adjoint_MET_1` 5-point + pair sequences bitwise identical (`44,760 == 44,760`,
      `34,874 == 34,874`); KIM-194 17-thread composite adjoint `1w == 16w == repeat`
      bitwise identical at `B = 6` and `B = 20`; two fresh processes on `dave80` match
      `dave8`'s gradient SHA-256 (`1f765814352e6dfd`) bit for bit.
  - **Defense-in-depth & regression guard:** filled sparse prototype nonzeros with `1.0`
    instead of `0.0` in `dev/scripts/fullcell_chain_cost/meanfield/adjoint.jl` (`PT`) and
    `src/organisms/syn3a/mean_field/whole_cell.jl` (`proto`), and added a bitwise
    determinism + `sparse_reduction.active == false` regression testset for forward
    `Rodas5P`+KLU and backward `FBDF`+KLU in `test/syn3a/mean_field/test_syn3a_mean_field.jl`.

- **Bug 2 — 2.9× transcript-factor slowdown (21.4 s vs 7.3 s in KIM-228):**
  - **Profiling (clean `dave124`, jobs `24071187` and `24077207`):**
    - `--threads=17 --gcthreads=8,1` (standalone): W=1 `67.84 s` (**30.82 s / 45.4% GC**,
      1,695 pauses, 105.03 GiB), W=16 `17.72 s` (**12.20 s / 68.8% GC**, 714 pauses,
      105.05 GiB). Non-GC compute on 16 workers (`5.52 s`) matches KIM-228's Julia 1.10.5
      compute (`5.63 s`); GC time grew 4.5× on 16 workers and 8.2× on 1 worker under Julia
      1.11's `GenericMemory` array model on the 105 GiB of temporary vectors.
    - `--gcthreads` ruled out as a fix: `--threads=17 --gcthreads=16,1` slowed W=16 to
      `20.09 s` (`14.54 s` / 72.4% GC); `--threads=32 --gcthreads=16,1` gave `19.15 s`
      (`13.52 s` / 70.6% GC).
    - Shared heap with `Syn3AMeanField` loaded & solved added ~1.3 s (`19.02 s` at `8,1`,
      `20.90 s` at `16,1`), accounting for KIM-194's ~21 s.
  - **Fix:** refactored `src/transcript_factor.jl` (`_propagate!`, `_uniform_step!`,
    scratch-buffer overload `_window_distribution(..., buf1, buf2)`, buffer reuse in
    `_cell_loglik`) to eliminate all heap allocations inside the uniformisation loop and
    hoist `inv(Λ)`, `k/Λ`, `μ/Λ`, `1 - k/Λ`, and `log(λ)`. Updated
    `dev/scripts/fullcell_chain_cost/transcript/pool_gradient.jl` (`gene_pool_gradient`)
    to reuse per-gene scratch buffers.
  - **Post-fix benchmark (clean `dave124`, `--threads=17 --gcthreads=8,1`, job `24080687`):**
    - Standalone `pool_gradient`: W=1 **`12.48 s`** (0.67 s GC, 1.48 GiB; **5.4×** faster
      than pre-fix 67.84 s, 4.3× faster than KIM-228's 52.6–54.6 s); W=16 **`1.18 s`**
      (0.32 s GC, 1.48 GiB; **15.0×** faster than pre-fix 17.72 s, **18.1×** faster than
      KIM-194's 21.4 s, **6.2×** faster than KIM-228's 7.3 s).
    - Accuracy: KIM-185 density `-1557198.882524` (`2.10e-13` rel); vs KIM-228 archived
      `pool_gradient.tsv` `max|Δ|/max|ref| = 2.31e-15`; Check (c) 1w == 16w bitwise `true`;
      Check (b) contraction vs width-10 `1.81e-14` (`PASS`).
    - **Full-cell composite adjoint (16 workers):**
      - `B = 6`: **`19.90 s`** median (`fwd 6.33 s / factor 1.33 s / bwd 12.22 s`), down
        from KIM-194's `42.51 s` (**2.14×** faster; ~2.07 days/chain at 9,000 gradients vs
        4.4 days). Single worker (`W = 1`): `30.98 s` (down from `108.02 s`). Bitwise
        deterministic (`1w == 16w[1] == 16w[2] == 16w[3]`, `steps = (8140, 28410)`).
      - `B = 20`: **`25.43 s`** median (`fwd 6.18 s / factor 1.33 s / bwd 17.92 s`), down
        from KIM-194's `45.95 s` (**1.81×** faster; ~2.65 days/chain vs 4.8 days). Single
        worker (`W = 1`): `37.60 s` (down from `113.78 s`). Bitwise deterministic
        (`1w == 16w[1] == 16w[2] == 16w[3]`, `steps = (7476, 36762)`).

- **Tests:** `test/test_transcript_factor.jl` 38/38 pass (including new edge cases and
  exact 0-byte allocation check on `_propagate!`); `test/syn3a/mean_field/test_syn3a_mean_field.jl`
  98/98 pass in 99.7 s (including new forward + backward segment adjoint determinism testset);
  full CI unit test suite and Documenter build pass on PR #246.

## Earlier: KIM-245, gate 3 closes on PM's rule (a), rerun with a dosage-shear sampler (2026-12-18)

**Tom's call (post-hoc):** gate 3 is now PM's rule (a) alone, read together with the diagnosis, in which the other seven coordinates recover once k_b is fixed at its truth. The CA arm (KIM-263 to be Canceled), rule (b) and the exact reference are dropped, and the exact chains are not restarted. The record:
- prereg amendment c693175;
- the Decision log (from 2026-12-05) entry 2026-12-18;
- the project description, Gates 3 (patched);
- KIM-245 comment a21b45e9.

**How it got here:**
- **`diag_sbc.jl`** (f60df93, jobs 23710463–74): the posterior is bimodal across a switch in log k_b near −2.5 to −2.1, and θ_ref sat in the wrong mode on non-initiating datasets.
- **`reparam.jl`** (c45820b, jobs 23755830–63, report in `infercell-kim245-2026-12-13/reparam/report.md`) tested the fix on 6 datasets:
  - NUTS in ũ_S = u_S + h_g(u_kb), a PCHIP shear;
  - a two-sided θ_ref.
  - It mixed for the chains started about θ_ref.

**Ran:** `sbc_pm.jl` and `sbc_pm.sh` at da8753b, jobs 24061358–24061513, in `/fred/oz022/tkimpson/infercell-kim245-2026-12-18` (`jobs.tsv`, `logs/`).

## Earlier: KIM-245, rule (a) FAILS in both arms, so neither arm passes gate 3 (2026-12-16)

**The verdict.** The SBC was job 23691861 at 09cabd1, written to `run/sbc.md`.
- CA: 5 of 8 coordinates within the band. PM: 5 of 8.
- Both arms fall outside on the same three: S_0607, S_0779 and k_b.
- An arm must pass both (a) and (b) (prereg §1), so neither arm can pass. §1 sends that case to "a discussion with Tom".
- The levers of 2026-12-15 (comment 640c5aa6) are overtaken: none of them can produce a pass. The restart at 7719b5d and its prereg amendment are not started.
- The full read, with a post-hoc diagnosis, is KIM-245 comment a02b0941.

**The diagnosis so far** (information only):
- **Not a convergence artefact.** Fits that meet the floor show at least as many extreme ranks as fits that miss it.
- **Same failure in both arms.** In 19 non-initiating datasets, the promoters sit below the truth and k_b above it. sbc_13, 17, 21 and 35 give ranks 100/100/0 in both arms, with R̂ ≤ 1.02 and ESS ≥ 198.
- **A second failure in CA only.** In the initiating datasets CA is off with the opposite sign. PM is within on all 8 coordinates there.
- **One hypothesis, untested:** the mean-dosage transcript factor, which both arms share (KIM-243).

**Spend:** 7,747 CPU-h by sacct over `run/jobs.tsv`, or about 8.8k including KIM-268's pilot and the exact pilot of 2026-12-06. No compute is running.

**Next:** stop for Tom. He decides whether to diagnose (the cheapest check is R1's likelihood against the simulator on sbc_13/17/21/35) and how the plan changes. Make no Decision log entry until he has decided.

## Earlier: KIM-245, gate 3 resumes, stage 1 running (2026-12-13)

**State:** branch `tomkimpson/kim-245-gate-3-r1-against-the-exact-reference-on`.
- It includes main as 27a5c2d.
- Commits:
  - bd4e052 gives `check.jl` k_chg's scale for each dataset and adds the `diagnose` stage;
  - fdb9b8a is the prereg amendment of 2026-12-13;
  - 09cabd1 is `stage1.sh`.
- Merge with a merge commit, because the tag `prereg/kim-245` and the jobs cite branch commits.
- The issue stays In Progress (compute).
- Tom's calls are recorded in the Decision log entry of 2026-12-13:
  - KIM-268's pilot is §5's re-pilot;
  - its sweep-10 chains continue;
  - the exact chains go to 60 sweeps, with R1's SBC and reference fits run in parallel;
  - `exact_length:` is fixed only after τ is measured.

- **Run dir:** `/fred/oz022/tkimpson/infercell-kim245-2026-12-13/run`.
  - Jobs are listed in `jobs.tsv`.
  - The inputs were copied from the 2026-12-06 run and from KIM-268's pilot. The `inputs_from_*.sha256` files verify them; the originals stay in place.
  - Jobs are submitted from the detached tree `../tree` at 09cabd1.
- **Smoke:** job 23049014 resumed ref_3 chain 1 from sweep 10 with k_chg's scale at 0.03. Sweep 11 took 4,469 s. Its files are in `../smoke`.
- **Exact chains, 10 → 60 sweeps:** jobs 23061697–23061713, about 2.8k CPU-h, roughly 2.6 days of wall time.
- **R1:** 366 jobs from 23049025 (data sbc_3..50, then prep and 2 chains per arm, plus reference fits), about 3.85k CPU-h.
- **Budget:** about 1.23k CPU-h spent before stage 1. With stage 1, about 7.9k is committed against the 12k cap.

**2026-12-14: ref_3 chain 4 crashed in sweep 35 (job 23061713). KIM-306 now blocks KIM-245.**
- The crash comes from a hole in the exact sampler's support.
  - The second-by-second proposal freezes each gene's birth rate at the window's start. There the rate was 0, but the reference has births in that window.
  - So the pinned particle's weight is NaN. Replay jobs 23331355 and 23342589 reproduced the crash exactly.
- What was kept:
  - the checkpoint, archived at `../chain_4_sweep34_archive.jls`;
  - the replays, in `../debug_3_4/`.
- The other 11 chains and R1 keep running, per Tom's call (Decision log 2026-12-14).
- `compare` waits for KIM-306. Its fix says whether sweeps 1–60 are reused or rerun, and the exact chains then restart at its commit, under a further prereg amendment.

**2026-12-15: a stop for Tom (§5's running rule). Supersedes "Next, at sweep 60" below.**
- **Tom's calls:** option (b) from KIM-306's hand-over (restart at 7719b5d, counting sweeps 1–60 as warm-up), and cancelling the 11 exact jobs. They were cancelled at 07:21.
- **Archive:** `/fred/oz022/tkimpson/infercell-kim245-archive-2026-12-15/exact_prefix_09cabd1/`, with SHA256SUMS.
- **Pre-fix `diagnose`** (`run/diagnose_b10.md`, `run/diagnose_b20.md`):
  - R̂ 1.5–2.8 on most coordinates, so the chains have not converged.
  - Exact CPU-h still to run to ESS 100: 15.9k at burn 20, 30.9k at burn 10.
- **Budget:** about 8.4k committed (sacct, including the R1 still running). So the total is ≫ 12k, and the restart is held.
- **Still running:** R1, which rule (a) needs.
- **Next:** Tom picks a lever (KIM-245 comment 640c5aa6). They are: rule (a) alone, a smaller reference, the lower bound only, or a higher cap.

## Earlier: KIM-306, the exact sampler covers a gene whose birth rate is 0 over a window (2026-12-14)

**State:** branch `tomkimpson/kim-306-exact-sampler-cover-paths-with-births`; fix 7e07e1a
in `src/csmc.jl`. Note with derivation and results:
`dev/scripts/m13_exact_mix/kim306_note.md`. Outputs: `/fred/oz022/tkimpson/infercell-kim306-2026-12-14/`. Merge with a merge commit:
the jobs cite branch commits, and KIM-245 restarts from one.

- **Cause:** in KIM-245's crashed chain ref_3/4, the live GTP pool was exactly 0.0 at the
  rebuild at 419 s. Transcription's rate constants rebuild every 60 s, not every second,
  so genes 1 and 2 had birth rate 0 until the rebuild at 479 s. The bridge proposed at
  that rate cannot place the reference's births, which fall in the last second (job
  23359124).
- **Fix (Tom's call): per-gene forward mode.** A gene whose rate is 0 over the whole
  window is simulated from the model's own law for 59 s, which cancels in the weight,
  and bridged at the new rate for its last second. Its weight factor is that second's
  transition probability. Windows with no such gene are unchanged bitwise.
- **Also new:** `csmc_sweep` raises a clear error when the reference's weight is not
  finite or any weight is NaN, instead of crashing in `_categorical`.
- **Checks:**
  - New `test/test_csmc_zero_rate.jl` fails 5 of 15 at main (NaN, and a silent bias of
    0.0555 when the count falls; job 23360056) and passes 15 of 15 at the fix (job
    23360057).
  - Added after review, run in CI: a reference with a birth at rate 0 gets −Inf and
    stops the sweep; on M13's stepwise proposal, one gene forward and one bridged,
    with the weight checked against one composed gene by gene.
  - Suite 40,052 / 40,052 (job 23359590). M0 draws sha256 equal at main and fix (jobs
    23360059, 23360061).
  - KIM-242's Geweke as run: PASS, max |z| 1.61 on k_chg, no gene-window forward (merge
    23379283), the same max |z| and σ_b z as KIM-265's run at main.
  - Forced forward on every gene (163,840 gene-windows): PASS, max |z| 2.51 on k_b (merge
    23389584). Both k_b moments are near the limit (2.33, −2.51). Forcing never meets a
    zero rate or mixes modes; the new M13 test covers the mix on one window.
- **Replay:** the crashed chain's sweep 35 completes at the fix (job 23360507). The
  reference's log weight at [420, 480) s is finite: −1.746 in a call before the sweep,
  with the other cells' latents at sweep 34. 14 gene-windows went forward among 10,000
  window proposals, 12 of them fresh particles'. At most 8 can lie in the crash window
  (main's debug job 23331355 had 3 fresh particles at −Inf there), so fresh particles
  met zero rates elsewhere in one sweep, assuming the jobs reproduce bitwise across
  hosts.
- **How often:** 0 of 500 cell-windows in each of KIM-245's 11 running chains' current
  references (jobs 23359136, 23359139, 23359142). One snapshot each, of references only:
  it cannot see fresh particles and cannot certify sweeps 1–60.
- **Follow-ups (not done):** near-zero rates (k ≈ ε) are exact but can make windows
  sticky, and a threshold rule would be equally exact; measure near-zero rebuilds
  first. `docs/src/api/conditional-sampler.md` still describes every gene as bridged.
- **Open, Tom's call:** whether KIM-245 reuses or reruns its sweeps 1–60 (comment on
  KIM-245). Its restart needs a prereg amendment naming this sampler, in KIM-245.

## Earlier: KIM-286, the translation part of k_chg's joint move is validated (2026-12-12)

**State:** branch `tomkimpson/kim-286-exact-sampler-validate-the-translation`. Rule frozen
at tag `prereg/kim-286` (7645ec7); every production job ran at that commit. Note:
`dev/scripts/m13_exact_mix/testbed_result.md`. Merge with a merge commit, because the tag
and the jobs cite branch commits.

- **Test bed:** KIM-268's scaled-down M13 with k_chg centred at 0.03 × D14 and 4 windows
  (`testbed_setup(0.03, 4)`). There the planted translation error (`sabotage_tl`) changes
  log α by more than 0.1 in 95% of proposals, against 5% on KIM-268's bed.
- **The planted error fails both checks:** before/after max |z| 6.43 (jobs
  22813518–22813535), Geweke max |z| 5.49 on k_chg (jobs 22816867–22816898).
- **The real move passes both:** before/after max |z| 1.02, Geweke max |z| 1.65 (jobs
  22850796–22850849). S_0779: −0.10, −0.02.
- **By the frozen rule: VALIDATED**, so KIM-245's condition on gate 3 is withdrawn.
- **Cost:** 388.3 CPU-h of the 650 approved, 109 jobs, none lost.
- **Limits:** only 7.7% of k_chg proposals are accepted and k_chg's corr(start, last) is
  0.81 on this bed, so the pass rules out errors as large as the planted one, not small
  ones. `joint_block2` was not run here.
- **Code:** `testbed_run.jl` (run and read the three steps). `geweke_joint.jl`'s
  `run_chains` and `merge_chains` take a test bed by keyword, with the default unchanged.
  No file under `src/` or `test/` changed.

## Earlier: KIM-262, `simulate` and `predict` on the full cell (2026-12-11)

**State:** PR #240, reviewed and fixed. One model object, `syn3a_model()`, now makes the
data and the predictions; `infer` on the full cell comes with KIM-234 and M15.

- **`simulate(M, θ; design, seed)`** (`src/organisms/syn3a/api.jl`) returns a dataset
  with `corea_dataset`'s names: exact transcripts per cell and a noisy bulk panel.
  `Syn3ADesign`'s defaults are all 455 mRNAs and the 15 of M0's 17 panel pools that the
  full ODE holds. M15 sets the real design.
- **θ is named multipliers** on the published constants, here and in a full-cell
  posterior (Decision log, 2026-12-11). Unnamed constants stay at 1.
- **`predict(M, posterior; horizon)`** has one forward, `:native`. `syn3a_cell(seed)`
  maps a seed to the engine's procid and 32-bit seed, so `p.seeds` replays a cell.
  Seeds come from 0 to 1000 · 2³² − 1, one per cell.
- **A cell that breaks is a failed run** (`:ode_failure`, or `:engine_error` when the
  engine throws) and does not stop the call. For the doubling time, `prereg/kim-180`'s
  rule holds: a cell that had already doubled counts, and one that had already collapsed
  is `:collapsed`. Every `CellRun`'s `accounts` holds its doubling time and health.
- **Early end:** with the doubling time as Q and no `trajectory`, a cell stops once it has
  doubled or collapsed.
- **The Spec's point-mass check holds:** at a truth away from the published values, all
  2,661 species at every minute of 2 cells × 10 minutes are equal (`==`) to a direct
  `simulate`, at baseline and under a knockdown (`test/syn3a/api/test_syn3a_predict.jl`).
- **Doubling time, the default Q,** matches KIM-180's table on procids 1–8 over whole
  cycles (job 22742701, 26 of 26, at 7d92a07; `sbatch test/syn3a/api/doubling.slurm`).

**For M16 (KIM-192) to settle**
- `summary.mean` is a mean over the cells that doubled; `prereg/kim-180`'s T is a median
  over healthy cells, with one that does not double in 10,800 s as +∞. An intervention
  that slows growth loses its slowest pairs at a short horizon.
- None of the 838 constants is one gene's promoter strength. An intervention on one gene
  needs a new parameter in the engine and a new `Intervention` type.

**Left as is:** the header of `src/organisms/syn3a/model/model.jl` still says nothing is
exported. It is outside this issue's Touches.

## Earlier: KIM-239, gate 4 passes (2026-12-11)

**State.** Branch `tomkimpson/kim-239-gate-4-infercells-native-engine-against`; run at
164252d, the commit `prereg/kim-239` tags. Merge with a merge commit, because the tag and
the run name branch commits. Note: `dev/notes/2026-12-11-kim-239-gate4/README.md`.

- **The gate was changed before the run** (Tom's call, 2026-12-11; Decision log,
  post-hoc). 4(b) is now a paired digest check, because KIM-261 had matched SpeedyCell bit
  for bit. The two-sample test became the fallback, and was not run.
- **4(a) passes:** 54 of 54 component tests and 52 of 52 gated tests (job 22723078).
- **4(b) passes:** 5,400 of 5,400 digests equal SpeedyCell's. That is 5,000 cells at
  KIM-58's draws 0–49 (job 22723074, against 21917816) and 400 at the defaults (jobs
  22723076 and 22723077). Both controls differ (job 22723075). The cells include
  2,822 collapses and 475 ODE failures. Cost: 62 CPU-h.
- **Archive, with F2A's data:** `/fred/oz022/tkimpson/infercell-kim239-archive-2026-12-11/`.
- **What it does not show:** agreement between independent implementations. The engines
  share the SSA kernel (LowPrecSSA cb0abb6) and the model tables (syn3a-ensemble 2075809),
  so an error there would pass.
- No file under `src/` or `test/` changed.

**Next.** F2A's caption could now say that the same seed gives the same cell; that is Tom's
call. This was a blocker of KIM-191 (plan M15), KIM-192 (plan M16) and KIM-240.

## Earlier: KIM-268, translation re-timed with charging in k_chg's joint move (2026-12-08/10)

**State: closing out (2026-12-10).** Tom said close it out. The branch has origin/main
merged in (b7ea213, a merge so the cited commits stay reachable), and the PR follows
with /check-PR under the merge guard.
- **Two post-hoc overrides.** The probe gate (2026-12-08) and item 5's Geweke verify
  (2026-12-09), each with its Decision log entry.
- **Review correction (2026-12-10).** The size estimator was low by 2× (fixed at
  6d8de18; job 22614863: sabotage_tl's predicted shift −0.110, expected |z| 3.1 at
  R = 64). By the rule in the Decision log entry of 2026-12-10, item 5 was rerun at
  R = 128 (jobs 22615905–22615965, 130.6 CPU-h). joint_only 2.45 and joint_block2 1.76
  PASS, but **sabotage_tl still PASSES (2.44)**. So the overrides and the condition
  stand.
- **The limit.** The R = 128 run still did not show the planted error in the
  translation part: the pooled shift was −0.067, against a predicted −0.110 (job
  22614863, bootstrap −0.281 to −0.005). So the real modes' passes do not show that
  part to be right.
- **The pilot** (jobs 22530507–22530518, at aa2de34). Prereg §5 projects 4,457 CPU-h on
  the lower bound and 7,895 diffusive, both under the 12k cap.
- **Condition.** KIM-245 may not read gate 3 until a separate validation issue, which
  the manager files, passes on a test bed where translation depends strongly on k_chg.

**Item 4: k_chg's scale per dataset** (aa2de34, from probe jobs 22445741/2).
- w = 0.1 on ref_1 and ref_2, 0.03 on ref_3; 5 proposals per sweep; k_b keeps 0.1.
- `scale_from_probe.jl` gives the expected acceptance from the Δ tables: 0.978 at
  0.1 on ref_1, 0.325 at 0.03 on ref_3. Record: `probe_result.md`, last section.
- `pilot.jl` holds them as `KCHG_SCALES`, writes `kchg_scales.tsv` at setup, and sets
  `JOINT_SCALES[:k_chg]` before KIM-245's `run_exact`. A login-node smoke showed
  `joint_moves(g)` carries the set w on each dataset, and a changed file is refused.

**Item 5: Geweke** (jobs 22483593–22483678 and 22484882, at aa2de34; 203.1 CPU-h).
- Run 2's design: 5 modes × 64 chains × L = 40, seed0 265_500_000. Outdirs
  `/fred/oz022/tkimpson/infercell-kim268-2026-12-08/geweke/<mode>`, each with a
  `merge.log` (`merge_r64.log` for the three modes rerun at R = 128). Table:
  `geweke_result.md`, "KIM-268 results".
- control 1.28 PASS (R = 63; chain 29 hit block 2's promoter-ceiling guard again);
  joint_only 1.95 PASS; joint_block2 2.66 PASS (S_0779 mean); sabotage 3.11 FAIL;
  **sabotage_tl 2.79 PASS** (k_chg mean −18.817 against the prior's −18.718).
- The move decorrelates k_chg: corr(start, last) is 0.779 in the control and −0.224
  in joint_only. sabotage_tl's k_chg mean is about 1.7 SE from joint_only's, and its
  acceptance is the same (0.568 against 0.570): too little power, or a small term.

**Tom's calls after Geweke (2026-12-09).** First, measure sabotage_tl's size. Then
try a stronger sabotage, sabotage_tl2. When that failed its Gate A, accept the real
modes' passes post hoc and run the pilot (Decision log, entry 2026-12-09).

**sabotage_tl's size** (job 22520413, at 98a0888; 0.24 CPU-h; `geweke_result.md`,
"how large is sabotage_tl's error?"). Over 128 proposals at w = 0.5, Δ log α is 0 in most states and is
1.2–10 nats in 5% of proposals. The predicted shift read then (−0.055) was low by 2×;
see the correction above.

**sabotage_tl2 (Tom's call of 2026-12-09): Gate A FAILS** (job 22526859, at d241f63;
0.35 CPU-h; `geweke_result.md`). Of the two parts, Σ log λ has the larger predicted
shift: −0.048, expected |z| 1.3 at R = 64. Only 9% of proposals have |Δ| > 0.1, and the
shift without the top 5% is +0.001. The exposure part gives −0.012 (both low by 2×;
corrected −0.096 and −0.025, still failing). So its Geweke run did not launch; the
pilot ran under the override.

**Item 6: pilot** (jobs 22530507–22530518, at aa2de34; 605.6 CPU-h by sacct).
- k_chg's step per sweep is 0.201, 0.213 and 0.0614 on ref_1, ref_2 and ref_3, against
  KIM-265's 0.0242, 0.0243 and 0.0142. k_b's is 0.159, 0.133 and 0.166.
- k_chg's acceptance is 189, 167 and 122 of 200.
- Median 4.642 CPU-h per sweep.
- Exact alone: lower bound 445 and diffusive 3,883 (ref_3 2,395, ref_2 908 led by
  kcatF_R_ENO, ref_1 589). With R1's 4,000 and the data's 12.1, the totals are 4,457
  and 7,895, both UNDER.
- This rests on 4 chains × 10 sweeps per dataset. ref_3's k_chg spread also fell
  (0.964 → 0.696).

**Next.**
- **Here:** the PR, /check-PR, the merge and the story check.
- **Then:** the translation-part validation issue.
- **After it passes:** KIM-245 re-pilots under its prereg amendment and reads gate 3.

**Earlier on this issue.** Probe gate failed (jobs 22445741/2, at 3e36ba0): ref_3's
target is far wider (Δ −30.3 at −0.3 against KIM-265's −1767.6) but rough within
±0.03, and the roughness moved to CoreATranscription. The δ = 0 check (job 22453598)
showed the re-timing gives back the path at δ = 0 (it cannot see a defect at δ ≠ 0). Full suite at 3e557b2: job 22458098,
39801/39801 in 2:37:49 under a 4.5 h limit.

## KIM-261, InferCell's native full-cell engine (2026-12-08)

**State.** Branch `tomkimpson/kim-261-infercells-native-full-cell-engine`, PR #238. Items
1–5 are done. Item 6 (the docs quick start) is not done: `docs/` is outside the issue's
Touches, so it is a divergence, and the PR proposes moving it to KIM-262. The PR merges
under the night manager's rules with a merge commit, because the fixtures name 5179f61.
Outputs and logs are in `/fred/oz022/tkimpson/infercell-kim261-2026-12-08/` (`jobs.tsv`).

**What landed.**
- `src/organisms/syn3a/model/blocks.jl`: nine process blocks (transcription 486 CME
  reactions, translation 455, mRNA degradation 455, translocation 93, replication with
  DnaA 772, tRNA charging 84, amino-acid cost payment 20, metabolism 175 ODE fluxes and
  805 constants, growth none). A reaction's block is its cost counter, or else a name rule
  on the species it moves; an unmatched or doubly matched reaction is an error. The edges
  declare rate-constant reads, counters, shared moved species, enzyme levels and the
  membrane proteins (on their owner); not a propensity's reads of another block's species. The published model has no division: the volume stops
  at 6.70e-17 L. Relation to KIM-186's modules: `cme_replication` (8 constants) is the
  replication block, `cme_gene_expression` (25) is the other six CME blocks, and the four
  `ode_*` modules partition metabolism's 805.
- `src/organisms/syn3a/engine/`: the spike (KIM-259) in `src/`, on the parameterised
  path. `InferCell.simulate(M, θ; seed, procid, minutes = 106, stop, ode_failure)`,
  `InferCell.simulate_cells` (threads), `syn3a_output_digest` (SpeedyCell's
  `output_digest`). FBDF with KLU and a hand-coloured ForwardDiff Jacobian: no new
  dependency. `route_declarations(::Syn3AEngine)` gives three labels: SpeedyCell's
  documented departures from the published model (the SSA kernel, FBDF for lsoda,
  signed counts). The list of departures from SpeedyCell is empty.
- `dev/scripts/syn3a_reference_dump/engine_dump.jl` (+ `run_engine.sh`): SpeedyCell's
  values at fixed states (job 22455712 at 5179f61; fixtures in
  `test/syn3a/engine/fixtures/`).

**Results (cite the job ids).**
- Components against SpeedyCell (rates after a rebuild, propensities, p, y0, RHS,
  Jacobian, the ODE step, writeback, at m1/m2 at the defaults and θ, plus a clamp and a
  volume-cap state): every error 0.0, so bit for bit (`test_syn3a_engine.jl`, 54 of 54;
  gated job 22472391 on dave108 at 4843219).
- Bounds checks. `Pkg.test` forces `--check-bounds=yes`, which changes FBDF's roundoff:
  under it the ODE step at m1 differs by 2.4e-8 (suites 22456064, 22460586). The suite
  therefore compares the ODE step only where bounds checks are at their default
  (Decision log, 2026-12-08). Every other component is still compared under the suite.
- Full suite at 4843219: job 22484657, 4 h wall, result on PR #238 (22472392 hit the
  3 h limit on dave1; 22456064 and 22460586 took 2 h 39 and 2 h 16). CI at 4843219:
  unit groups 1 and 2 pass.
- Timing (prereg/kim-259's cells, measure, statistic and node rule; its SpeedyCell
  context arm replaced by the comparison with job 22312920): job 22456063 on dave8 at
  cc7018e, procids 1/3/5 to minute 105 in 53.03/51.54/49.17 s, median 51.54 s against
  120 s, PASS. 318 of 318 per-minute records equal the spike's. The loop has not changed
  since cc7018e; later commits change the block edges, the declarations' text and add
  an ODE-table guard at load.
- Gated group (`test/run_syn3a_tests.slurm`, 8 threads), 52 of 52 pass in each of jobs
  22456062 (cc7018e), 22460128, 22460585 and 22472391 (dave108, 4843219): the golden
  digest (5,168,483 events, 0x4eec80217dcaa9cb); the 3-minute runs at the defaults and
  at θ equal SpeedyCell's digests; equal seeds; an early stop is a prefix; KIM-56's six
  181-minute cells equal SpeedyCell's digests threaded (116.9 s on 8 threads) and
  serially (481.4 s), and serial == threaded.

**Next.** Tom's call on item 6 (PR #238 proposes KIM-262). Review findings deferred
under the merge guard are in one PR comment, "Deferred review findings". KIM-262
(simulate and predict on one model object) shares `src/InferCell.jl` and
`test/runtests.jl`, so it follows this merge.

## Earlier: KIM-265, a joint rate–path move for k_b and k_chg in M13's exact sampler (2026-12-07)

**State.** The move is in `src/organisms/coreA/noncentred.jl`, wired into
`gibbs_sweep!`. Geweke run 2 passed, and the mixing pilot has run. The full suite is
job 22384235. The PR and `/check-PR` follow.

**What the move is.** A partially non-centred MH step on ln θ (Papaspiliopoulos,
Roberts and Sköld):
- **The non-centred set.** The clocks of the non-centred set S are unit-rate and are
  held fixed while θ moves:
  - for k_chg, S is `:TrnaChargingJump_1`;
  - for k_b, S is the whole DnaAOriginWalk (54 channels).
- **The target.** Prior + centred path log-density + the bulk term, over all 50 cells
  at once.
- **The settings.** Scales are fixed: `JOINT_SCALES` = 0.01 for k_chg and 0.1 for k_b.
  `JOINT_PROPOSALS` = 5.
- **Switches.** `gibbs_sweep!(…; joint = false)` turns the move off. `block2_skip`
  removes targets from block 2, for Geweke tests.

**Results.**
- **Geweke run 2** (jobs 22375978–22376057 and 22376580; 64 chains of 40 steps per mode).
  `dev/scripts/m13_exact_mix/geweke_result.md` has the full table.
  - joint_only: 1.51, PASS.
  - joint + block 2: 1.34, PASS.
  - control: 1.28, PASS.
  - sabotage: 3.60, FAIL, as it should. The margin is narrow.
  - Run 1's failure came from its seeds' starts. The control fails there too (3.93).
  - One control chain was lost to block 2's promoter-ceiling guard, which is main's
    code.
- **Pilot** (jobs 22367234–48; `pilot_result.md`).
  - **Steps per sweep:** k_b grew 12–28×, to about 0.15. k_chg grew 2–36×, to
    0.014–0.024.
  - **Cost:** 5.0 CPU-h per sweep.
  - **Prereg §5:** 6,693 CPU-h on the lower bound, under the 12k cap. 144,396 on the
    diffusive projection, over it.

**Next.**
- **k_chg is the gap.** On ref_1 and ref_2 its acceptance is 0.93–0.99, so the
  small scale (w = 0.01) limits it. On ref_3 acceptance is 0.69 on a rough target,
  and ref_3 is the slowest (4,580 diffusive sweeps), about two thirds of the
  diffusive projection. ref_1 and ref_2 alone would still be over the cap.
- **Tom's call:** re-pilot KIM-245 under a prereg amendment on the lower bound, or
  first widen k_chg. The ways to widen it are:
  - a larger w on ref_1 and ref_2;
  - a non-centred set that includes translation, which the ref_3 diagnosis points at.
- **The move is on by default** (`gibbs_sweep!(...; joint = true)`). KIM-242's
  `geweke_chain` turns it off, so its Geweke run is unchanged, but KIM-242's
  `m13_sweeps.jl` and KIM-245's runs reproduce only at their own commits.
- **KIM-245's code:** the probe, diagnosis and pilot include `check.jl` from KIM-245's
  tree at 1b9e203, which is not on main.
- **Outputs:** `/fred/oz022/tkimpson/infercell-kim265-2026-12-06/`. Detached
  worktrees `wt-<sha>` are there for every commit that ran.
## Earlier: KIM-245, gate 3's pilot is OVER the cap, so it stops for Tom (2026-12-06)

**State.** Item 1 is done. The prereg and the code are frozen at the tag
`prereg/kim-245` (1b9e203). The pilot (prereg §5) ran at 1b9e203 as jobs
22330431–22330473 and was read on 2026-12-06: **OVER**. The exact sampler's lower bound
alone is 41,822 CPU-h, against the 12,000 cap. k_b and k_chg move 0.0005–0.012 in log per
sweep and never left their prior-drawn starts, and a sweep costs 3.70 CPU-h. The note is
`dev/scripts/m13_exact_check/pilot_result.md`, with the numbers also commented on
KIM-245. Nothing new is launched. The issue stays In Progress, with no PR.

- **Branch:** `tomkimpson/kim-245-gate-3-r1-against-the-exact-reference-on`, in worktree
  `.claude/worktrees/kim-245`.
- **Run:** `/fred/oz022/tkimpson/infercell-kim245-2026-12-06/`. `tree/` is the detached
  worktree at 1b9e203, and `run/` is the outdir, with `jobs.tsv`, `logs/`,
  `projection.md`, the exact checkpoints and the R1 preps.
- **R1 cost pilot, done 2026-12-07.** All 8 chains completed, in 7–21 h each. R1 in all projects to 4,000 CPU-h. They are SBC fits 1 and 2 at the frozen configuration; their ranks have not been computed.
- **Smoke:** `/fred/oz022/tkimpson/infercell-kim245-2026-12-05/`, plumbing only.

**Tom's call (2026-12-06, Decision log entry of that date):**
- **A joint rate–path move for k_b and k_chg comes first.** It is the new issue KIM-265 (M13, Todo), which now blocks KIM-245.
- **The 8 R1 chains run on.**

**Next.**
1. KIM-265: build the move, test it for invariance, and pilot it on seeds 24510001–3.
2. Back on KIM-245, add a dated prereg amendment naming the new sampler, then re-pilot by the same §5 rule.

## Earlier: KIM-233, the whole-cell mean field in src/ (2026-12-05)

**State.** Every checklist item has run and is ticked on KIM-233. PR #236's
`/check-PR` round 1 gave DO NOT MERGE on two findings: the docs build (a docstring on
the exported `route_declarations`) and login-node numbers in this section. Both were
fixed in one round; the Phase 5 gate found nothing new, the docs build passes, and
the gate suite passed. READY TO MERGE, awaiting the manager. The deferred findings are
a comment on KIM-233.

- **Branch:** `tomkimpson/kim-233-the-whole-cell-mean-field-in-src-checked`, in worktree
  `.claude/worktrees/KIM-233`.
- **Outputs:** `/fred/oz022/tkimpson/infercell-kim233-2026-12-05/`. The reference jobs'
  outputs are in `refs/`: `jobs.tsv`, logs, both one-minute states, and the dumps. The
  SpeedyCell depot is `depot/`. `probe_*.jl` and `scratch/` are login-node plumbing, not
  results.

**What is where.**
- `src/organisms/syn3a/model/` is the model definition (KIM-261 builds on it):
  - the vendored tables, read by `syn3a_model()`;
  - the rate DAG `params/nodes.csv`, whose 33 CME constants are `param` leaves;
  - the hook DAG, the published `nodes.csv`, which gives p and y0;
  - the hook's constants and payments;
  - θ, which is 838 multipliers in `prior_table.tsv`'s order (`syn3a_param_names`,
    `syn3a_multipliers`);
  - the per-minute rebuild, `syn3a_rebuild!`.
- `src/organisms/syn3a/mean_field/` holds the mean field:
  - `fluxes.jl` generates `syn3a_flux!` at precompile time, with `include_dependency`
    on the tables;
  - `whole_cell.jl` holds `build_syn3a_mean_field`, `Syn3ASegRHS`, `Syn3ASegJac`,
    `solve_syn3a_mean_field` (Rodas5P with KLU, abstol 1e-10, reltol 1e-8) and
    `route_declarations`, which gives 5 `ReductionLabel`s.
- **Nothing is exported.** The docs build fails on any export that no API page
  documents (`checkdocs = :exports`), and `docs/` is outside this issue's Touches. An
  `@autodocs` page also matches its files by suffix, which is why the file is
  `whole_cell.jl` and not `mean_field.jl`. Call the API as `InferCell.syn3a_model()`
  and so on.

**Results.** Every number here comes from a cited Slurm job; the host is named.
- **Port against KIM-195.** In group 2, at θ = 1, the rates equal the published rules'
  bitwise and the RHS equals the one built from the published literal fluxes bitwise,
  at x0 and x1. A login-node comparison against KIM-195's `model.jl` itself (rates, p,
  V, RHS, Jacobian) also matched bitwise; it is not a test and its output was not kept.
- **Item 1.** The reference is KIM-195's script, run unchanged except that lines
  104–173 are left out: KIM-184's dual-only DualSparseKLU block, whose line 109 fails
  on LinearSolve 5. That was Tom's call: Decision log (from 2026-12-05), "KIM-233: the
  one-minute reference leaves out KIM-195's dual-only block". The driver checks both
  files' sha256 against 680d534 and matches the cut's boundary lines.
  - Fixture: job 22312984 (dave8, EPYC 7543, root stack, at ddf10bc), 866 steps.
  - Pinned stack (LinearSolve 3.87.0, OrdinaryDiffEq 6.107.0): job 22312985 (dave10,
    EPYC 7543), 866 steps. It ran at 37dd55a, not ddf10bc (the branch moved while it
    ran); its inputs are byte-identical. `stack_gap.jl` in job 22313279 (john7):
    1,889 of the 2,661 entries differ, the largest by 1.1e-13 on the gate's measure,
    |Δ|/max(|pinned|, 1). Reported, not gated.
  - The port against the fixture: 6.0e-14 (5.99e-14), 866 steps, in the gate suite,
    job 22315243 (dave3, milan), and the same in the pre-fix suite, job 22313063 (dave17).
- **Item 4.** SpeedyCell's dumps come from job 22312986 (dave17), at the defaults and
  at a seeded θ (Xoshiro(233), 838 distinct multipliers in [0.5, 2]).
- **Item 5**, gate suite job 22315243 at fa1f923 (dave3, milan; 39,641 tests pass in
  127 min; the pre-fix suite 22313063 on dave17 gave the same maxima): against
  SpeedyCell at both θ the rates, p, y0, fluxes and V are within 3.6e-16 (the largest
  is p, 3.50e-16; the surface areas are gated at 1 nm² instead, since SpeedyCell rounds
  them); the RHS against BigFloat within 1.2e-14 (1.11e-14); the Jacobian rows against
  ForwardDiff within 8.5e-15 (8.42e-15). The test file takes 79.5 s, include to end,
  under the 2 min limit.

**Next.** The merge, with a merge commit (the fixtures name ddf10bc), on the
manager's word; then the story check on KIM-233. Later:
- the docs page and the exports (a `Pages` entry of "mean_field.jl" matches any file of
  that name, so the fix belongs in `docs/`);
- KIM-263, the conservation-aware closure;
- KIM-234, gradients. Porting KIM-184's `DualSparseKLU` to LinearSolve 5 (which has no
  `LinearSolveSparseArraysExt`) is believed to be for speed only: a login-node check in
  the review suggested stock KLU differentiates a two-segment solve. Unverified.

## KIM-259, the native-engine spike against gate 1's line (2026-12-05)

**State.** Every checklist item has run, and the note is written
(`dev/notes/2026-12-05-kim-259-engine-spike/README.md`). The PR goes through `/check-PR`.

- **Branch:** `tomkimpson/kim-259-native-engine-spike-one-full-syn3a-cell`, in worktree
  `.claude/worktrees/KIM-259`.
- **Outputs:** `/fred/oz022/tkimpson/infercell-kim259-2026-12-05/` (`check/`, `timing/`,
  `logs/`, and the login-node `smoke*` runs). The committed copies are in
  `dev/scripts/syn3a_engine_spike/results/`.
- **The rule** is frozen at tag `prereg/kim-259` (5f2c7e9), pushed before any engine code
  or job: one cell to simulated minute 105 on one EPYC 7543 core, seed 1, procids 1, 3
  and 5, the median of three, a pass at 120 s or less.
- **The result: PASS.** Job 22312920 (dave10, at 9d023ea) gives 47.64, 46.16 and 44.20 s,
  so the median is 46.16 s. SpeedyCell's same cells in the same job take 50.35, 49.01 and
  52.01 s. Each cell allocates 1.74 GiB.
- **The spike equals SpeedyCell bit for bit** on the EPYC 7543 over all 105 minutes: CME
  events, hooks, CellSA and CellV against SpeedyCell in the same job, and M_pep_c,
  genes_total and agg_ATP against SpeedyCell's published run (`port_minutes_cycle.csv`),
  which the job's SpeedyCell run equals. The x0 check
  against KIM-195's `model.jl` passes at 3.5e-16 at most (job 22312903).
- **What was built.** `dev/scripts/syn3a_engine_spike/engine.jl`, outside `src/` and
  `Pkg.test`. It runs the CME on `InferCell.SSA` with SpeedyCell's event-loop design,
  compiles the DAG to a flat program with Python's semantics, and generates the ODE from
  `ode/`, solved by FBDF with KLU and a coloured sparse AD Jacobian. Every SpeedyCell
  technique was used and none was ablated, so the note says which were used, not which
  were needed.

**Next.** KIM-260 decides between building the native engine in `src/` (KIM-261) and the
SpeedyCell port (KIM-238). Not timed here: the parameterised path (no `params=` hook in
the spike), threads, and other procids and seeds.

## Earlier: KIM-194, the full-cell chain's wall-clock (2026-12-04)

**State.** Every run is in and the note is written
(`dev/notes/2026-12-03-kim194-chain-wall-clock/README.md`). PR #234: `/check-PR` gave
MERGE AFTER FIXES (four text findings, all fixed on 2026-12-05); merged after the fixes.

- **Branch:** `tomkimpson/kim-194-bring-the-full-cell-chains-wall-clock`, in worktree
  `.claude/worktrees/kim-194`. Run worktrees are `.worktrees/kim194-run-<sha>`.
- **Outputs:** `/fred/oz022/tkimpson/infercell-kim194-2026-12-03/` (`run/`, `smoke1`–`smoke5`).
- **The result.** The composite adjoint (KIM-227's adjoint + KIM-228's pool gradient on 16
  workers, 17 threads) takes 42.5 s a gradient at B = 6 and 46.0 s at B = 20 (job
  22258327): 4.4 and 4.8 days a chain at KIM-195's argued 9,000 gradients, under the
  7-day target, which holds to 14,200. R1's stop condition 1 is not met. Checks (a)–(d)
  pass at full size (job 22258326).
- **Check (c) was amended after smoke job 22224466** (Decision log 2026-12-03): each term
  at its own FD step. The full run would also have passed the original rule.
- **Open.** The factor takes 21.4 s on 16 workers here against KIM-228's 7.3 s; the post-hoc
  `factor` stage (job 22286407) rules out the pools. The candidates, none measured: Julia
  1.11; the GC threads (9 here, 17 in KIM-228's 32-thread jobs; cheapest to test); the
  shared heap. The adjoint's 1- vs 16-worker spread is 4.9e-5 of max|g| at B = 20 (8.7e-4
  on coordinate 18). The real block's terms are argued in the note's §6a; the
  mRNA-degradation kcat's extra factor partial is the largest, bounded by the 24.7 s
  headroom a gradient.
- **Reproduce** at d5bb156 (check, time, cells) and de793f3 (factor): the branch merges
  main's KIM-236; at the head the combined environment loads InferCell with a warning but
  would mix the two stacks.

**Next.** Record the result on KIM-194 and story-check it against T1; the route call
(KIM-187, R1 provisionally) is Tom's. Untimed: main's stack (ForwardDiff 1, SciMLBase 3)
and 4 chains of 17 cores sharing a node.

## Earlier: KIM-236, InferCell onto Julia 1.11 and the pin's SciML generation (2026-12-04)

**State.** Every checklist item has run. PR #233 went through `/check-PR` (MERGE AFTER
FIXES); the fixes are in, and the fix gate, CI and the final suite at the PR's head are
next.

- **Branch:** `tomkimpson/kim-236-infercell-onto-julia-111-and-the-pins`, in worktree
  `.claude/worktrees/kim-236`. Run worktrees are `.worktrees/kim236-{old,new}-<sha>`.
- **Outputs:** `/fred/oz022/tkimpson/infercell-kim236-2026-12-02/`. The old-stack
  baselines are in `old/`, the hashes, suite and gradient timing at 64766ab in `final/`,
  and the tolerance and seed sweeps in `tol/`.

**The stack.**
- InferCell now runs on Julia 1.11.9 with SciMLBase 3, ForwardDiff 1, OrdinaryDiffEq 7
  and Turing 0.49.0.
- The cluster has no 1.11 module, so every Slurm script sources `test/julia_env.sh`.
  That file puts `/fred/oz022/tkimpson/julia-1.11.9` and the depot
  `/fred/oz022/tkimpson/infercell-depot-1.11` on the path.
- Historical `dev/scripts/*` that name `julia/1.10.5` stay as they are. They record past
  runs.
- SciMLSensitivity is dropped. `sensealg` now defaults to `nothing`, so ForwardDiff's
  duals run straight through the solve.
- With SciMLSensitivity gone, Enzyme is gone too, and every package InferCell shares
  with the pin is at the pin's version (`dev/scripts/kim236_stack/results/pin_diff.txt`).

**What moved, and why** (Decision log, 2026-12-03 and 2026-12-04):
- **Fixtures.** `txl_reference` moved because Tsit5 now takes 23 steps where it took
  24. `ssa_reference` moved in BGE only, by one changed `randexp` draw (Julia 1.11's
  `randexp` differs in its tail). Both were regenerated at 473c276.
- **Dataset hashes.** `m0_dataset` and `corea_dataset` reproduce within one Julia
  version and Manifest, but not across them. The Spec's check was scoped to match.
- **Tolerances**, all five post-hoc:
  - 7.7's flat ulp bound went from 100 to 1,000.
  - 14.2 check 1b's slack went from 1e-3 to 1e-2 particles. It failed in 14 of 160
    replays on both stacks.
  - 14.2 check 1b no longer bounds the partition's carriers to one particle. CI's runner
    failed it (run 47200109545); over 40 replays a clamp moved a carrier by whole,
    booked particles in 5 on 1.10 and 11 on 1.11 (jobs 22219161, 22219162).
  - 14.9 check 6 is now seeded with B_SEED. Unseeded, it failed at 27 of 500 seeds on
    both stacks.
  - KIM-99's density bound is 1e-8 on every machine. Its 1e-10 branch was gated on Julia
    1.10.5, and on 1.11.9 the fixture's CPU differs by 2.5e-10 to 4.1e-10 (job
    22259235).

**Timing.** A reduced-model gradient now takes 28.7 s at the truth, against 37.2 s on
the old stack (0.77×). At the prior median it takes 23.0 s against 26.9 s. Both were
timed on dave303 (jobs 22225741 and 22192210). The unit suite got slower, though: 144
min of tests on one Slurm core against 104 (jobs 22225739 and 22192208), about 1.4×,
not yet diagnosed. CI's per-group ceiling went from 90 to 150 min.

**Next.**
- PR #233: `/check-PR` said MERGE AFTER FIXES; the fixes and the fix gate's own are
  in. Merge (a merge commit: the fixtures name 473c276) once CI and the final suite at
  the PR's head pass, then the story check.
- After the merge, change CLAUDE.md's conventions line to Julia 1.11 via
  `test/julia_env.sh`. CLAUDE.md is gitignored, so that is a local edit.
- KIM-250 (StableRNGs) waits in Backlog. The handshake driver's randomness comes
  from the global stream (the SSA's `JumpProblem` and `round_to_counts!`'s `rand()`),
  so a version-stable RNG has to be threaded through `build_problem` to reach it.
- `launcher_guard.sh`'s `run` picks the stack from the tree the job runs in. A launcher
  that points `--project` at another tree (`dev/scripts/m13_exact/launch.sh`) gets the
  wrong one for a project from before KIM-236. Mind it if KIM-244 reruns that step.
- Scripts written for Turing 0.39 break on 0.49 and were left as records. One is
  still in use: `dev/scripts/m13_route/smoke.jl:81` passes a vector
  `initial_params`, which 0.49 refuses. Port it to `InitFromParams((; x = …))`
  before KIM-244 reuses it.
- KIM-235 suggests rerunning its spike's digests on this environment, before KIM-238's
  port.

## Earlier: KIM-229, fewer serial gradients per posterior (2026-12-03)

**State.** Every run is complete. PR #232 is through `/check-PR` (MERGE AFTER FIXES on
2026-12-03); the review's fixes are in and await the fix gate. The result note is
`dev/scripts/fullcell_chain_cost/sampler/result.md`.

- **Branch:** `tomkimpson/kim-229-fewer-serial-gradients-per-posterior-a`, in worktree
  `.claude/worktrees/kim-229`. The merge fixes were made on
  `tomkimpson/kim-229-merge-fixes` (from 43b08ea) and merged in.
- **Run worktrees:** `.worktrees/kim229-run-{bcda86d,9e1cf9e,43b08ea,c3a457d,745321a,91f0236,00324f4}`.
- **Code:** every arm ran at 9e1cf9e. The summary is merge 22208553 at 00324f4, and the
  Gaussian check is 22192531 at 745321a. The saved states do not deserialise at the PR
  head (main's src/ changes renamed closures they hold), so reruns use those commits.
- **Outputs:** `/fred/oz022/tkimpson/infercell-kim229-2026-11-30`, archived with
  `SHA256SUMS` in `infercell-kim229-archive-2026-12-02` and, for the review's merges,
  `infercell-kim229-archive-2026-12-03`. About 448 CPU-h in all.

**The result** (all on the reduced model; KIM-92's 1,600 draws are the reference):

- **Laplace IS with PSIS** (jobs 22026444 and 22026448):
  - k̂ 0.230 and PSIS ESS 3,929 of 4,000;
  - SD ratios 0.952–1.033;
  - 2.38 CPU-h of densities, 0.21 h on 16 tasks;
  - about 2.2 h of wall-clock with the MAP and −H. The chain schemes need 28.5–40.9 h
    of serial gradients to their first bulk ESS ≥ 100, before setup (job 22208553).
- **The dense Laplace metric** (jobs 22026445 and 22026446) halves the steps per kept
  draw: 6.99 against 13.48 in arm B on the same starts, and 14.24 in arm 0.
- **Serial gradients to ESS ≥ 100 are mostly warm-up and do not rank the schemes**
  (job 22208553): A 3,525, B 2,895 and arm 0 4,155, with warm-ups of 3,455, 2,761 and
  3,780. KIM-92's four warm-ups alone span 2,761–3,780. No crossing is at R̂ ≤ 1.02
  (1.24, 1.26, 1.13), and arm A's is the ESS estimator's cap (152.2).
- **Five of arm A's six deep warm-up trees** came at step sizes where NUTS on a
  whitened Gaussian also builds long trees (job 22192531, post hoc).
- **R̂ ≤ 1.02** was not reached by arms A or B within 16 × 100 (max 1.034 and 1.022,
  all tail R̂). At 4 × 100 max R̂ is A 1.039, B 1.030 and arm 0 1.063; arm 0 reached
  1.02 at 4 × 220. Longer short chains were not run.

**Next.** The `/check-PR` fix gate on PR #232, then merge on a clean verdict and the
story check against T1. KIM-194 takes these numbers into its projection. Whether R̂ ≤
1.02 governs (gate 5's draft) is Tom's call.

## Earlier: KIM-231, which constants separate the viable draws (2026-12-01)

**State.** KIM-231's run is complete, and its result note is
`dev/scripts/fullcell_viability_ranking/result.md`.
- **Branch.** `tomkimpson/kim-231-which-constants-separate-the-draws-that`, in worktree
  `.claude/worktrees/kim-231`.
- **The freeze.** The design was frozen at 1ca8a93 (`design.md`; Decision log
  2026-12-01), before any fit.
- **The run.** Slurm job 22093964 ran at the freeze commit, from `.worktrees/kim231-run-1ca8a93`.
  The outdir, with a `SHA256SUMS`, is `/fred/oz022/tkimpson/infercell-kim231-2026-12-01`.
- **Post-hoc, after PR #223's review.** Slurm job 22105305 at 20a4840 (from
  `.worktrees/kim231-posthoc-20a4840`) ran a permutation null on the all-draws |β| and
  reran the smoke (Decision log 2026-12-01). Tom waived a second `/check-PR` round on the
  fixes.

**The result.**
- **The constants separate viable from non-viable draws above chance, but weakly.** The
  held-out AUC of an L1 logistic regression on the 838 log-multipliers is:
  - 0.604 at the default width, against a null 95th percentile of 0.552;
  - 0.635 at the double width, against 0.530;
  - p = 0.005 at both.
  - The half width, with 11 non-viable draws, gives 0.547 and is not read.
- **The top constants.** The penalty is chosen mainly through the intercept, so permuted
  labels keep as many constants (220 to 278 against 230 at the default width). Only these
  clear the post-hoc |β| null on their own:
  - default width: FBA.kcatF (p_max 0.005) and RNDR1.kcatF (0.010); ranks 1 to 7 exceed
    the null together;
  - double width: riboKcat (0.035), and PIabc.kcatF only just (0.055); ranks 1 to 27
    exceed the null together.
  - At the default width, the top 5 of each training fold score 0.644.
- **Against KIM-186's collapse-share ranking** (default width):
  - the top 4 share 2 constants, where chance gives 0.02;
  - the top 10 share 4, where chance gives 0.12;
  - the top 50 share 5, where chance gives 2.98; it is not read, as it lies past the
    ranks that exceed the null.
  - PIabc.kcatF, the collapse ranking's first, is not selected at the default width.
- **Doubling time's block.** The fit selects 3 of its 6 constants at the default width and
  5 at the double width. One clears the |β| null at each: FBA.kcatF at the default width,
  riboKcat at the double width.
- **Known flaws, disclosed in the note; the code is not changed after the fit.**
  - `ranking_<width>.tsv`'s `sign_agreement` is undefined for constants the all-draws fit
    does not select. It prints 0.000 or a blank.
  - sklearn 1.7.1's `LogisticRegressionCV` refit drops `intercept_scaling`. So C was chosen
    at 10, but every reported fit ran at 1. No number changes.
  - A future design should weight the inner log loss, or leave the intercept unpenalised.

**Next.**
- Merge PR #223, then the story check against F2B, F2C and the §3.2 text.
- Whether a nonlinear classifier would separate the groups better is untested. It would
  be a new design, and is not filed.

## Earlier: KIM-226, the emulated synthetic likelihood (R4) on M0 (2026-11-30)

**State.** KIM-226's runs are complete and its result note is
`dev/scripts/m0_emulated_sl/result.md`.
- Branch `tomkimpson/kim-226-m0-pilot-of-the-emulated-synthetic`, worktree
  `.claude/worktrees/kim-226`.
- The design, the emulator and the reading rules were frozen at tag `prereg/kim-226`
  (dbe98dc) before any design point ran. Every stage ran at the tag except the
  preflight (6362e71, before the freeze) and the m0_v6 convergence read (18e8161,
  after the merge).
- The outdir is `/fred/oz022/tkimpson/infercell-kim226-run-2026-11-30`. It is archived,
  with the smoke, in `infercell-kim226-archive-2026-11-30` (SHA256SUMS).
- Merge of record: job 22008621. The m0_v6 convergence read is job 22048718.

**The result.**
- **SBC passes 6 of 6** over V7's 50 datasets, as AV6's did.
- **On m0_v6, R4 closes two of KIM-90's three gaps.**
  - S_0779 goes from −0.468 to −0.029 V6 SD, and krnadeg from +0.564 to +0.046.
  - ENO is still resolved, at +0.317.
- **R4 opens a gap on S_0607** (−0.362, resolved), and σ_b's W1 doubles. Of the six
  marginals, AV6 resolves 5 and R4 resolves 3.
- **Most of the shift toward V6 is already in the frozen arm**, which holds the
  emulator at θ_ref. By the rule the frozen arm is still resolved on S_0779 and
  krnadeg, but by about 0.003 each, too little to say which step closes either gap.
- **Moves clear of chain noise:** R4's total moves from AV6 on S_0779, krnadeg,
  S_0607 and σ_b (6.6, 7.8, 3.7 and 3.7 SE), the frozen steps on S_0779 and krnadeg
  (4.7 and 5.6 SE), and S_0607's step from frozen to R4 (4.1 SE).
- **What moves the frozen arm is open.** It could be the emulator's S, the direction
  of its δ change, or less Monte Carlo noise. This run does not separate them
  (result §5).
- **Over V7's 50, R4 is no closer to the exact posterior than AV6.** The paired
  difference is within 1.4 SE except on σ_b (−0.041 ± 0.015, a smaller mean d but
  the same mean |d|), and the |d| > 3 MCSE counts are 91 and 91. Against the 50,
  m0_v6's move is 3.4 paired SD on S_0779 (0 of 50 move as far), 2.2 on σ_b (4),
  1.5 on krnadeg (2) and 1.3 on S_0607 (5). The units differ, and on S_0779 and
  krnadeg regression to the mean may play a part (result §6).
- **Cost:** 346.8 CPU-h, of which the design is 125.4 and the 51 posteriors' chains
  213.0. With the design spread over them, that is 6.5 CPU-h at the median posterior
  and 6.6 on average.

**Next.**
- PR #222 and its `/check-PR` fix round, then the story check on KIM-226 against the
  KIM-187 fallback.
- The smoke merge 21979673 is still queued and can never run. Cancel it with
  `scancel 21979673`.
- Whether R4 changes the route is Tom's call. By the rule it closes m0_v6's two
  largest gaps (S_0779 by a margin of 0.017), but it opens S_0607 and is no better
  on the 50.
- A follow-up that could separate the frozen step, not filed: hold δ at the emulator
  and S at the archive, and the reverse.

## Earlier: KIM-186, the variance decomposition and the inferred block (2026-11-30)

**State.** KIM-186's runs are complete and its result note is
`dev/scripts/fullcell_variance/result.md`.
- Branch `tomkimpson/kim-186-variance-decomposition-of-doubling-time`, worktree
  `.claude/worktrees/kim-186`.
- The archive is `/fred/oz022/tkimpson/infercell-kim186-2026-11-30/`.
- The check of record is job 21999171 (bfb4b2d).
- The rule of record is job 22004544 (cf5a59e), a rerun of job 22000171 after /check-PR. It
  adds §3's censored-share assertion and leaves every index identical.
- No new simulation was run.

**The block.** `prereg/kim-180` §4, at the default width (gSD 1.3, 836 ranked draws), names
**6 constants in 3 modules**:
- riboKcat, the mRNA degradation kcat and the RNAP kcat (CME gene expression);
- CHOLt.Const1 and FAt.Const1 (transport);
- FBA.kcatF (central).

Their S sum to 0.755 of V, 0.045 short of 0.80. All 6 eligible constants enter the block.
- **Module shares.** Summed L as shares of V, with a 90% joint interval:
  - gene expression 0.526 (0.418, 0.634);
  - transport 0.201 (0.104, 0.299);
  - replication 0.052 (0.005, 0.099).
- **What is resolved.** Only gene expression is resolved as leading. Tom read call 2 this way
  on 2026-11-30, after seeing the result, so there is no stop.
  - The other three ODE modules are not resolved from zero.
  - The residual 1 − ΣL is 0.237 (SE 0.112).
- **The shares depend on 56 draws.** Those draws, with 3 or fewer healthy cells, supply 91% of
  mean(v_d). With their v_d at 0, every S_i, L_i and module share would be 0.85 times its
  value here, and the residual would rise to 0.35. The block would not change.
- **Width dependence.** At double width, cholesterol transport leads (S 0.365), and RNAP kcat
  and the mRNA degradation kcat drop out. FBA.kcatF is in the block at the default width
  only, 0.4 SE above c.

**How the check changed before §4 was read** (two Decision log entries of 2026-11-30, Tom's
calls).
- **The sparse clause.** "Each S_i within 2 SE" became 2.576 SE, family-wise over the 5,
  because a correct estimator failed the 2-SE clause about 20% of the time.
- **The constants** are (0.40, 0.29, 0.22, 0.07, 0.02).
- **Module intervals** come from summed L, 90% joint over the 6 modules. Summed L's SE is
  conservative, 1.1–1.7× its spread in the pilots. Summed binned S's bootstrap SE is about
  7× too large in big modules.

The gate passed (job 21990473), and its re-run (job 21999171) gave identical estimates.

**Next.**
- The PR, `/check-PR`, then the story check against F2C on KIM-186.
- KIM-231 (the viability ranking) waits on KIM-186's merge.
- M15 infers this block. Its width dependence is worth Tom's eye before M15 is planned.

## KIM-59, viability under the priors (2026-11-30)

**State.** KIM-59 is on branch `tomkimpson/kim-59-viability-under-the-priors-which-draws`, in worktree `.claude/worktrees/kim-59`. The result note is `dev/scripts/fullcell_viability/result.md`, from Slurm job 21999193 at 12c31f2 (it replaced job 21977015 after the review of PR #219 found the histogram bins wrong).
- KIM-55, the parent of KIM-56, KIM-57 and KIM-58, was closed on 2026-11-30, citing PRs #213, #215 and #217.

**The amendment** (Decision log 2026-11-30).
- KIM-59's item 2, ranking constants by viability, moved to the new issue KIM-231. KIM-231 is blocked by KIM-59 and KIM-186, so no constant is related to any outcome before KIM-186 applies its frozen rule.
- "Completes a cycle" now uses `prereg/kim-180`'s definitions:
  - a cell completes if it is healthy under §1 and reaches t_SA2;
  - a draw is viable if it keeps a healthy cell, which makes it ranked under §3.

**The result.** It is a recount of KIM-58's archive. Each of the 3,006 files read was checked against `SHA256SUMS`, and all 3,000 draws agree with KIM-58's per-draw summaries.

| | published values | gSD 1.140 | gSD 1.3 | gSD 1.690 |
|---|---|---|---|---|
| cells that complete | 84% | 72.5% (71.0–74.0) | 48.4% (46.1–50.7) | 16.7% (14.8–18.5) |
| viable draws | — | 98.9% | 83.6% | 41.7% |

Viability is mostly fixed per draw. At the default width, 277 draws complete fewer than 10% of their cells and 211 complete at least 90%.

**Next.**
- KIM-59's PR, #219, passed `/check-PR` after one fix round: the histogram bins were wrong and were regenerated by job 21999193. Three minor findings stay listed in the review (a stronger censored check in the crosscheck, two wording points).
- KIM-186 has its own worktree at `.claude/worktrees/kim-186`, with KIM-186's branch.
- KIM-231 waits on both.
- F2B's caption rewording (KIM-58's story check) is still Tom's call.

## Earlier: KIM-227, the mean-field gradient levers (2026-11-30)

KIM-194 was split into three sub-issues on 2026-11-29 (Decision log). Its wall-clock target
is 7 days a chain, with no core cap and no preset fidelity rule. This branch is KIM-227, the
mean-field levers; KIM-228 (the transcript factor) and KIM-229 (the sampler) run in their
own worktrees. The result is `dev/scripts/fullcell_chain_cost/meanfield/result.md`.

- **Best combination.** The segment adjoint (`adjoint.jl`, hand-written) with the
  coloured flux Jacobian, at abstol 1e-6 and reltol 1e-8.
  - 21–28 s a gradient on one core, roughly flat over B = 10–40, against 305–360 s for
    KIM-195's at B = 20 on a clean node (12–16×). In the same job, where KIM-195's ran
    slower on a shared node: 18–25× at B = 20 and 35–49× at B = 40.
  - Gradient error at B = 20 against a tight reference: 1.35e-6 (GE) and 5.4e-6 (MET)
    of max|g|, the worst of four points. KIM-195's duals give 1.4e-6 and 1.0e-7. Point by
    point that is 0.6–3.1× theirs on GE and 6–1,000× on MET. Its effect on NUTS is not
    measured. The fallback, if abstol 1e-6 fails on the chain's path, is the adjoint at
    the working tolerances (28–36 s).
  - The MET gap is tolerance error: at 1e-12/1e-10 the adjoint's MET error is 4.0e-8
    (job 21939354), 0.6–480× the duals' point by point. It costs 2.3–2.7× the working
    pair: about 73–82 s a gradient off shared nodes, or 7.6–8.5 days a chain.
  - Faster, looser pairs also hold: 1e-7/1e-6 takes 12–14 s at errors of 9.5e-4 (GE)
    and 2.9e-3 (MET). 1e-6/1e-8 was taken by a rule chosen after the results: the
    fastest pair whose error is no larger than working's, within the adjoint's run-to-run
    spread.
- **The other levers.**
  - The coloured Jacobian alone: 1.8–2.0×.
  - The value-only error norm: no gain.
  - Passes on separate processes: about 4× faster than KIM-195's threads, at B cores.
- **The tolerances.** On the adjoint's path (primal step control), 1e-6/1e-6 sends the
  primal onto another trajectory at one GE point, 1e-5/1e-5 at θ = 0 and further points
  on both blocks, and abstol 1e-3 does so at three MET points. Pairs 2–4 (to 1e-7/1e-6) and abstol 1e-6 with
  reltol 1e-8 hold all five points. The dATP pool sets 59% of the primal's error
  estimates, so no structural split was built.
- **Not reproducible.** The adjoint's backward step count varies between identical calls
  in one job, and its gradient between jobs by up to about 1e-6 of max|g|; the forward
  step counts do not vary. Cause
  not found (result.md §4). KIM-229 should know before running NUTS on it.
- **Next.** The PR, `/check-PR`, merge; then KIM-194's projection once KIM-228 and
  KIM-229 land. The backward tolerance of the adjoint is the next untried lever.

## Earlier: KIM-58, the full cell's prior predictive, run (2026-11-29)

**State.** KIM-58's production run is complete, and its PR is #217. Branch `tomkimpson/kim-58-stage-1-run-10-prior-draws-×-100-cells-via`, worktree `.claude/worktrees/kim-58`.
- The result note is `dev/scripts/fullcell_prior_predictive/result.md`.
- The archive is `/fred/oz022/tkimpson/infercell-kim58-2026-11-29/`, with `SHA256SUMS` over 12,022 files.

**How the design changed.** Three Decision log entries of 2026-11-29 amend `prereg/kim-180` §2:
- each cell stops at its own t_SA2, and each draw takes random procids;
- gSD 2 left only 4 of 50 smoke cells healthy, so the default width is chosen by a rule frozen before a pilot ladder ran. The rule itself was made after the smoke had been read, so it is post-hoc;
- the pilot gave gSD 1.3, with half and double at gSD 1.140 and 1.690.

§1's collapse flag is unchanged.

**The run.** Jobs 21917812–18, at 16b3696, cost 2,904 CPU-h.
- **Default width.** 836 of 1,000 draws are ranked. T's 5–95% range is 91–150 min, with a median of 112, and 48.6% of cells are healthy.
- **The rule on production numbers, read post-hoc.** Measured as the pilot was, at 5 cells per draw (`width_check.py`):
  - at gSD 1.3, the draws test fails clearly: 694 of 1,000 draws keep a healthy cell, against 80%;
  - at gSD 1.3, the cell test fails narrowly: 48.6 ± 1.2% against 50%;
  - gSD 1.140 passes both, so the crossing lies between 1.140 and 1.3.

  The pilot was small: 65 ± 17 of 100 cells (2 SE), and its ladder was not monotone. The width was not re-decided (`result.md` §3). Tom should know this before KIM-186 reads §4.
- **v_d.** 56 ranked draws at the default width have 3 or fewer healthy cells, so their v_d is inflated.
- **Censoring and fallback.** 0.5% of ranked draws are censored, so there is no rank fallback.
- **The other widths.** Ranked draws: 989 at half, 417 at double.

**Next.**
- PR #217 is merged after `/check-PR` (clean at round 3); the story check against F2B is on KIM-58. The caption's "declared priors" are now gSD 1.3, not gSD 2.
- KIM-186 (the variance decomposition) is unblocked once the PR merges. It runs its synthetic check before reading any ranking.

## Also 2026-11-29: KIM-225, the transcript-only fits on 005 and 011 (2026-11-29)

**What it is.** It is stop condition 3 of KIM-187's R1 (Decision log 2026-11-29). It asks
whether the promoter offset KIM-178 found on some truths comes from the transcript factor's
mean-field rates. The result note is `dev/scripts/corea_replicates_transcript_only/result.md`.
The reading rule was frozen in that directory's README.md (ef18bb4) before any job ran. The
archive is `infercell-kim225-archive-2026-11-29`, and the run of record ran at 54e5678 and
took 16.3 CPU-h.

**The verdict as frozen is "not read".** The rule's precondition, that `frozen_mf` matches
the cut within 1 SE, fails on both replicates: by 0.42 and 0.75, against an SE of 0.25.
The cut leaves ENO and FBA at their priors, since the transcripts carry no information on
them. The frozen arms hold the pools at θ_ref, the δ = S = 0 MAP, so the precondition compared
prior-median kinetics with θ_ref's. It says nothing about R1's fitted MAP. Tom closed it as
frozen on 2026-11-29.

**Descriptive, and post hoc.**
- The cells' mean-rate arm moves e by 83–106% of the frozen offset. On 005 it overshoots.
- The mean-pool arm worsens the offset by about 50%.
- Across the ten replicates, the mean-rate Δ log k at θ_ref tracks KIM-178's offset at
  r = 0.94 (n = 10; Fisher 95% interval 0.77–0.99). These two points are one piece of
  evidence, both resting on the same Δ log k.
- An inference, not measured: spread in ATP and/or GTP across cells lowers the cells' mean
  rate under the concave rate law. The spread is not computed, and ATP and GTP are not
  separated.
- A candidate correction (rates scaled by the ensemble's R) is untested with free pools.

**What R1 does with this is Tom's call.** The note's "What this means for R1" section sets
it out.

## Earlier: the single paper on the full syn3A model, and where M11 stands (2026-11-28)

*Superseded for KIM-58.* Lines below that describe KIM-58's prior as gSD 2 (`log m ~ N(0, (ln 2)^2)`), or KIM-58 as blocked or not yet run, date from before 2026-11-29. KIM-58 ran at gSD 1.3 (see above).

**Scope.** Tom decided on 2026-11-26 that there is one paper, on the full syn3A model. This
reopens the decision of 2026-11-25 (Decision log, "One paper, on the full syn3A model; the
reduced-model preprint is held"). M0 and the reduced model are its verification tier. The
reduced-model manuscript in `paper/` is complete (KIM-50) and is not posted. It is the source for
the new paper's §2 and §3.3. Tom decided to tag v0.3.0 now as software only, with no Zenodo
deposit (M7, KIM-51 to KIM-54, not yet done). Real data is optional. A failed gate stops the
work and opens a discussion with Tom. The old decision's reasoning is kept in
`paper/framing_decision.md`, under a note saying it was reopened.

**Where the plan lives.** Linear, project InferCell. The project description holds the claim,
the figure table and gates 1–5, and the Decision log holds every change since. The outline is the
document "Flagship paper: proposed structure (2026-11-26)". Milestones M11 to M18 and M10 are
the paper. M7 is the release. M13 to M18 and M10 each hold a single `Plan Mn` placeholder until
KIM-187 is decided.

**M11, the feasibility gate.**
- Done: KIM-176 (thresholds, Decision log only), KIM-177 (non-closure inventory, #204), KIM-183
  (one cycle 49.5 s, #205), KIM-185 (transcript factor, #206), KIM-184 (first-order mean field
  1.277 s a 20-parameter gradient, serial, on the first-order surrogate: a lower bound, #207),
  KIM-178 (gate 2 passes as frozen, 7 of 10 negative, t = −2.50, with overdispersion stated beside
  it, #210), KIM-180 (block rule frozen at `prereg/kim-180` plus Amendment 1, #211) and KIM-181
  (eigen-spectrum, #212). The sections below have KIM-180 and KIM-181 in detail.
- The overnight results (KIM-177, 183, 184 and 185, from PR #208, which this section replaces):
  - KIM-183: about 15% of cells at the published defaults do not reach t_SA2 by minute 120.
  - KIM-185: the plug-in's 539 CPU-h (sensitivity 787–1,800) holds only with a per-gene gradient.
    It is stage 1 alone, on KIM-185's promoter block rather than the frame's. With stage 2 for
    metabolism added, the plug-in totals 2,662–4,801 CPU-h serial; stage 2 is an argued upper
    bound (KIM-195's note, §5.2).
  - KIM-177: 363 second-order reactions, of which M13's model covers the 99 DnaA bindings to a 0/1
    site. One charging reaction was added to M13's model afterwards (Decision log 2026-11-27).
  - The manager's log is `/fred/oz022/tkimpson/infercell-overnight-2026-11-26/REPORT.md`.
  - F2B, F3(c) and T1 were amended from these results (Decision log 2026-11-27).
- Done: **KIM-195** (PR #209, merged 6af2291), the route comparison. Its note is
  `dev/notes/2026-11-27-route-comparison/README.md`. On 2026-11-28 the counter clamp changed to
  κ·c·p/(p + 1) and every timing was rerun.
  - The mean field with NUTS (R1) projects to 3,700–4,200 CPU-h a posterior serial at B = 10, and
    7,500–8,100 at B = 20.
  - R1, R3 (the surrogate, conditional on M17) and R4 (the emulator) stay in contention. R2 (the
    plug-in) is a fallback only.
- Next: **KIM-187**, Tom's call on the inference route and the forward engine. Every blocker is
  Done. KIM-194 (wall-clock) waits behind KIM-187.
- Since this section was written, KIM-187 has been decided (Linear and its Decision log only),
  so the ready set below is a snapshot of 2026-11-28; Linear is current.

**M12.** KIM-56, the parameter-override hook, is done (#213, 09a8906): 838 named constants, and the
bitwise check passes. The section below has it in detail. KIM-57, the prior table, came next
(PR #215, 2026-11-29), and has its own section below.

**Ready set (Linear, 2026-11-28, after KIM-179).**
- Strictly ready, with disjoint Touches, so they can run in parallel:
  - **KIM-187** (Touches: none, a decision with no repo writes).
  - **KIM-57**, the prior table. It has since been worked (PR #215), with its Touches amended on
    2026-11-29 to `src/organisms/syn3a/data/`, `dev/scripts/fullcell_priors_kim57/`, its test,
    `test/runtests.jl` and this file.
- Held back only by a missing Touches line: KIM-51 (release prep) and KIM-52 (release gate), both
  in M7. They have no blockers. Add their Touches lines to make them ready.
- In flight: none.
- Blocked:
  - KIM-58 (prior draws) by KIM-57, until PR #215 merges.
  - KIM-186 by KIM-58. KIM-59 by KIM-58 and KIM-55 (the M12 parent, in Backlog).
  - KIM-53 by KIM-51 and KIM-52. KIM-54 by KIM-53.
  - The `Plan Mn` placeholders, and KIM-194, by KIM-187, directly or transitively.
- Not counted: KIM-55, M12's parent issue (Backlog). It has no blockers, but its Touches line
  reads "see the sub-issues", so it overlaps everything. It closes with KIM-56 to KIM-59 and is
  not separate work.

**Open for Tom.**
- The contribution sentence (⚠️ DRAFT in the description).
- Which count Fig. 3b shows (KIM-181).
- Whether to file an M0 pilot of the emulated likelihood (KIM-195).
- What to do with KIM-178's overdispersion (four replicates 5.9 to 10.9 SE below zero; a
  transcript-only fit on 005 and 011 would test it).
- The per-gene gradient that KIM-185's plug-in cost depends on has no owner.

**Below this section**, the section dated 2026-11-25 and every section older than it predate the
decision of 2026-11-26. Where they speak of paper 1, the preprint or paper 2, read them as history.

## Earlier: KIM-57, the full cell's prior table (2026-11-29)

- **Tom's calls** (Decision log 2026-11-29):
  - The priors centre on the published values, so the median draw is the published cell.
  - The width stays a geometric SD of 2 on all 838 constants. `prereg/kim-180` §2 is not
    amended.
  - The SBtab widths and classes are recorded as information only. 224 of the 698
    recorded widths are 10 or more, up to about 2e102 (the 89 prior_default rows reach
    about 5e32). For 204 rows the width belongs to a
    Mode the published model does not run. The README has the reasons.
- **The table.** `src/organisms/syn3a/data/prior_table.tsv` has 838 rows in `param_names()`
  order.
  - It is written by `dev/scripts/fullcell_priors_kim57/extract_prior_table.jl`, which is
    Base and the SHA stdlib only and refuses syn3a-ensemble off 2075809 and Minimal_Cell off db048ac.
  - Its SHA-256 is `eff755a9…`, the same on both runs.
  - The README beside it carries the rule and every count.
  - `test/test_syn3a_prior_table.jl` checks the names and order, the three class totals, the
    glycolysis match and that every row has a source.
- **The counts.** 392 balanced, 89 prior_default and 357 asserted.
  - A row is informed only where the published value is the governing file's balanced
    Mode. The governing file follows `defMetRxns.py`: central first, so PGK and PYK read
    the central file.
  - Every row has a value source: 328 trace to a Minimal_Cell program line and 510 to an
    SBtab entry.
- **Findings worth carrying:**
  - The published model departs from the reduced model's glycolysis on 21 constants, not
    8. Only 5 come from the `Quantity` layer. `PPP_patch.py` sets the other 16 after the
    file is read, overwriting 3 of the 8 (FBA.KmSub1, FBA.KmProd2, PGM.KmProd1). So the
    documents that say the reduced model departs from "what runs" on 8 Kms are stale:
    the count is 21, and 3 of the 8 values do not run. The "227×" for FBA's g3p Km is
    about 11× against the 0.05 that runs. KIM-230 tracks the correction.
  - `defMetRxns.py`'s `editRxnsDict` sets 11 nucleotide kcats from a scaling of `pykRate`
    and `pgkRate`.
  - The base-count swap is not one of the 838 constants.
- **Next.** KIM-58 draws `log m ~ N(0, (ln 2)^2)` on all 838 multipliers, as frozen. The table
  does not change the draw. It is what F2B's "under the declared priors" points at.

## Earlier: KIM-56, the parameter-override hook (2026-11-28)

- The hook already existed in syn3a-ensemble (lane 10a, c141e78). Nothing in syn3a-ensemble was edited.
  KIM-56's Touches moved into InferCell (Decision log 2026-11-28, with a correction entry the same day),
  and syn3a-ensemble is pinned at 2075809 (`SYN3A_PIN`).
- `dev/scripts/fullcell_params_kim56/` holds:
  - `adapter.jl`, with `params_from_vector(m, v)`: one multiplier per constant, in `param_names()` order.
    Loading it checks the pin and that `param_names()` equals `results/param_names.csv`.
  - `check.jl`, the Spec's bitwise check, with an ODE and a CME control;
  - `table.jl`, the name table;
  - `params_check.sh`, the launcher (per-run depot, launcher_guard), and `params_check.slurm`.
- **Results** (run of record at 4d3e0ce, jobs 21873322–21873324, archive `infercell-kim56-fix-2026-11-28`).
  - The bitwise check passes (job 21873324). Over 181 min, 6 cells were each run three ways (published,
    `Params(m)`, `ones(838)`) with 0 mismatches, and both controls (PGI.kcatF and riboKcat × 2) differ.
  - There are 838 named constants, 805 ODE and 33 CME, with no zero defaults (job 21873323).
  - Both outputs are byte-identical to the first run at c4f62ee (jobs 21853118–21853120).
  - The first run wrote one file into KIM-183's archive depot (`logs/manifest_usage.toml`; its
    `SHA256SUMS` does not cover the depot). The launcher now puts that file in a depot per run. Loading
    KIM-183's 254 compile caches updated their mtimes, as Julia does whenever it loads a cache. No
    cache was created there: their birth times are 2026-11-26/27.
- **Next:**
  - KIM-57's inventory must match 838.
  - The classes that are not named (geometry, copy numbers, media and others, listed in the note's §4) have
    no multiplier. Giving any of them a prior needs a new named constant in syn3a-ensemble's export.
  - KIM-58 includes `adapter.jl` and copies `params_check.sh`'s pattern.

## Earlier: KIM-181, the Hessian spectrum with a wider metabolic block (2026-11-28)

- At KIM-92's dataset, the reduced model was refitted with all ten glycolytic forward constants free (29
  coordinates). At the MAP (job 21842933, 49f345c) the data reach 24 of 29 directions beyond the prior,
  and 5 of 10 in the metabolic block (KIM-178's narrow block: 2 of 2). The note is
  `dev/scripts/corea_eigenspectrum/corea_eigenspectrum_result.md`; the archive is
  `infercell-kim181-archive-2026-11-28`.
- The likelihood alone, at a common geometric SD of 2, reaches 28 of 29 and 9 of 10. The gap is the tight
  glycolytic prior table (SD 0.05 on five constants). Only LDH_L is flat in both.
- **Open for Tom:** which count Fig. 3b shows. The new constants' truth equals their prior median, so the
  run measures curvature at the prior's centre, not recovery.
- Follow-up (not filed): `hessian_fd` now exists in three scripts; hoist it into `pilot_common.jl`.

## Earlier: KIM-180's block rule is frozen (2026-11-28)

- `spec/prereg/kim-180.md` is frozen at tag `prereg/kim-180`. It fixes doubling time as the median t_SA2
  over healthy cells in a 180-min window, and the rule that picks the inferred block from first-order
  indices: a permutation-max-null eligibility threshold, the smallest top k reaching 0.80, and a cap of 25.
  Tom approved the six drafting choices in PR #211 on 2026-11-28.
- **Amendment 1** (same day, after the tag, before any prior draw) closes the gaps PR #211's review found:
  v_d near censoring and on the rank scale, the tie rule's SE and what a swap changes, and §5's sparse
  check. Tom chose the v_d and tie rules. The Decision log has the entry.
- The default-run check holds: 99 min on syn3a-ensemble's 10,000 cells, and on job 21839731's 100 cells to
  minute 180, against 88–112. Those 100 cells repeat syn3a-ensemble's and KIM-183's procids 1–100 exactly
  to minute 120, so the second check tests determinism and minutes 120–180. The per-cell table is tracked
  in `dev/scripts/fullcell_doubling_kim180/results/`.
- **Next (as of KIM-180's merge; KIM-186 now waits on KIM-58, see the top section):** KIM-186
  implements §4. Its first item is §5's synthetic sparse and diffuse checks. KIM-57 may narrow the
  eligible set, but only by a Decision log amendment before KIM-58 runs.
- KIM-181 was running in parallel then (jobs 21842932/21842933). It has since merged as #212.

## Earlier: paper 1's framing was decided (2026-11-25), superseded 2026-11-26

> **Reopened on 2026-11-26.** The Decision log entry of 2026-11-26 ("One paper, on the full syn3A
> model; the reduced-model preprint is held") reopens this decision. The current plan is in the
> top section. The text below is unchanged from 2026-11-25.

**Do not reopen this.** Decision log entry 2026-11-25 (Linear) is the record, and
`paper/framing_decision.md` holds the reasoning, the links and what would reopen it.

- Paper 1 stays on the reduced syn3A model. The full syn3A model is not in it.
- Its job is to claim the space: the arXiv preprint and the v0.3.0 release, not a flagship venue.
- The degradation ladder (M10) leaves paper 1. The release and preprint follow KIM-116 and do not
  wait for M10. The parked release-vs-M10 question is settled.
- The full cell, real data, the ladder, a wider metabolic block and a second intervention go to a
  later flagship paper.

**Where the plan lives (updated 2026-11-26):** Linear. The project description states the scope,
milestone M6 holds what is left for the paper (KIM-160 to KIM-169, then KIM-50), and the document
"Paper 2: deferred scope" holds everything moved out. `paper/checklist.md` opens with the map from
its items to the issues. The local `CLAUDE.md` carries the scope too.

**Next:**
1. Tom sets a submission date (not set).
2. Start on the issues with no dependency: KIM-160 (merge main, M0 gap todos), KIM-161 (§5
   promoter and MAP paragraphs, needs a tracked script), KIM-163 (remove the ladder), KIM-164 to
   KIM-169. No manuscript edit has been made yet.
3. When KIM-116 merges, KIM-162: fill the modular arm, read the plug-in's promoter errors against
   the truth, and fix the framing sentence (`paper/framing_decision.md` §4).
4. Tom's calls: KIM-170 (replicate truths, optional); whether the review notes in `paper/` go
   into the public repository; the older paper issues KIM-45 to KIM-49, KIM-61 and KIM-85, still
   "In Review" from the M0 draft.

`paper/reply_to_response.md` is the reviewer's reply to the response below; the decision answers it.

## Earlier: review checklist for paper 1 (2026-11-25, uncommitted)

`paper/checklist.md` turns `paper/manuscript_review.md` into 35 items, each with what the
repository shows, a verdict and a tier (A fix regardless, B compute, C direction). Nothing in it is
done, and the manuscript, Linear and the Decision log are unchanged. Its top section lists where it
disagrees with the review (chiefly: do not drop the reduced model for the full cell), the review's
stale facts (KIM-90 is merged), and six decisions that are Tom's: venue, M10, replicate truths, a
second intervention, Point A's reframing, Point B. Two findings in it are login-node reads of
`pilot_draws.tsv` and need a tracked script before they are quoted: the promoter shift is 3.1 SE
with the posterior's correlations, and θ_ref is the MAP at δ = S = 0, not of the fitted likelihood.

`paper/response_to_review.md` records the discussion that followed: Tom is leaning towards one paper
on the full syn3A model (not decided), with a line-by-line compute scope scaled from the reduced
model, a recommendation to keep the reduced model as a middle tier, and three measurements to take
before committing (not started).

## Earlier: KIM-98, paper 1 drafted around the reduced model (branch `tomkimpson/kim-98-plan-the-paper-1-rewrite-m6-around-reduced`, 2026-11-23)

**State: Stages 0–6 of `/write-paper` are done, committed locally and NOT pushed.** The
worktree is `.worktrees/kim-98-paper`, branched from origin/main at 24273c7. The paper builds
and `check_paper.py` passes; `check_invariants.py` reports no drops across the edit and joins
passes. The story file `paper/story.md` (signed off 2026-11-23, with its amendment log) is local only: it is in `.git/info/exclude` and not in the repository. The paper's
own status is `paper/STATUS.md`. Decision log entry 2026-11-23 (Linear) records drafting ahead
of M10.
- **Structure:** §1 intro, §2 InferCell, §3 test system, §4 M0 check, §5 reduced-model inference
  (F4, T1), §6 scored prediction (F5, F6), §7 ladder (all red todo), §8 discussion; appendices
  methods (with the reduced-model design), M0 in detail, M0 predictions, declared reductions,
  modular arm (todo), ladder (todo).
- **Numbers:** `scripts/paper_numbers.py` now generates `paper/numbers.tex` (literal put()s, each
  naming its result note and job id). Old values unchanged.
- **Figures:** F4–F6 are new, each with its own script in `paper/figures/` and TSVs copied into
  `paper/figures/data/` (checked against SHA256SUMS). Previews in `paper/figure-review/`.
- **Red `\todo{}`** marks what waits on M10 (§7, F7, abstract/intro/discussion ladder clauses),
  KIM-116 (§5 paragraph, T1 row, §6 line, app_modular) and KIM-90 (M0 gap leads).

**Next:**
1. Tom reads the draft; push the branch and open a PR when ready (not done).
2. Fill the todos as KIM-116, KIM-90 and M10 land; then Stages 7–8 (references with
   `/check-refs`, `[CITE NEEDED: CRPS]`, arXiv compliance, cold read, `--final` checks). Pangram deferred.
3. Open questions for Tom are in `paper/STATUS.md` ("Open from the KIM-98 draft").

## Earlier: KIM-92, the reduced-model pilot (branch `tomkimpson/kim-92-pilot-cost-and-one-posterior-on-the`, 2026-11-17)

**State: the kill check passes. PR #185 is reviewed, its fixes are applied, and it merges
with a merge commit so the cited commits stay reachable.** The record is
`dev/scripts/corea_pilot_kim92_result.md`. Its derived numbers come from
`dev/scripts/corea_pilot_kim92_reads.jl`, run against the archive. The jobs and results
are also on KIM-92's comments.
- **Convergence:** check 20660937 failed on 200 draws per chain (2 of 21 coordinates on R̂).
  Check 20968978 passed after the one extension: worst R̂ 1.0102, smallest ESS 2302.
- **PPC:** 21052424, with 11 of 884 rows outside the band (limit 44).
- **Recovery:** the truth falls in the 90% interval for 20 of 21 coordinates. The 17
  promoter strengths sit low, with a mean (mean − truth)/sd of −0.81, and the MAP shares the
  shift. That is for KIM-93 to weigh.
- **Cost:** about 492 CPU-h.
- **Archive:** `/fred/oz022/tkimpson/infercell-kim92-archive-2026-11-17/`. `SHA256SUMS`
  covers 48 files and starts `9ec9675e31a30aed`.

**Next:**
1. **Story check** against the kill criteria, then a project status update. M8 closes if
   KIM-92 is its last open issue.
2. **KIM-93,** the post-pilot decision, which this unblocks.
3. **Left for a follow-up** (`/check-PR` on #185, minor and simplification findings):
   - write checkpoints atomically, through a temp file and `mv`;
   - have merge check that the extension agrees with gate_200's verdict, and that no
     extension is partial;
   - move the helpers copied a third time (envint, truth_x, timed, sacct_cpuh,
     diagnostics) into `pilot_common.jl`;
   - sample with AdvancedHMC directly, which removes warm_state and fresh_state;
   - add a Laplace-metric option to `_infer_mixed` in src.

## Earlier: KIM-92, before the chains (2026-11-12)

**State: prep done, chains not started; the sizing decision is made.** The record of
what ran is on KIM-92's comments, and the outdir is
`/fred/oz022/tkimpson/infercell-kim92-posterior-2026-11-10`. Checklist items 1–3 are
ticked.
- **Prep:** job 20545098, at `16cc1a7`. θ_ref is in `prep.jls`.
- **Depth probe:** job 20545099, which wrote `probe.md` and `probe.tsv`. It covered 38
  iterations in 24 h, all with the unit metric: about 51 gradient steps an iteration at
  about 42 s each, median depth 4–5, maximum 8. A frozen 200 + 200 chain projects to
  about 10–11 days (38 iterations in 24.22 h, setup included), against milan's 7-day
  limit.
- **Tom's call:** option 3, a warm-start diagonal metric from the inverse Hessian at
  θ_ref, plus checkpoints. The design stays at 200 + 200 and the gates do not change.

**Next:**
1. **Decision log entry** for option 3, before any chain starts.
2. **Driver change** in `dev/scripts/corea_pilot_kim92.jl`:
   - a `metric` stage computes the Hessian by finite differences of the gradient (about
     42 gradients) and stores diag(H⁻¹), with a floor wherever H is not positive definite;
   - `run_chain` drives AdvancedHMC directly, as `run_extend` does, starting from that
     metric and keeping the Stan windowed adaptation;
   - each chain checkpoints its state every N iterations and resumes from it.
3. **Parse-check, then a smoke** of the new stages.
4. **Submit** the `chains` mode from a run worktree at the pushed commit. Then `check`,
   `extend` if the gate fails, `ppc` and `merge`; then the result note, the PR and
   `/check-PR`.

**Non-obvious:**
- Turing's `sample(… NUTS …)` takes no initial metric.
- AdvancedHMC 0.8.3's StanHMCAdaptor uses init_buffer 75, window 25 and term_buffer 50,
  so with NADAPT 200 the metric updates at iterations 100 and 150.
- `profile.md`'s projection table assumes one depth for the whole chain, so it is stale.
- Pass `-u tkimpson` to `squeue`. The worktree hook refuses compound git commands.

## Earlier: KIM-43, the evidence archive (branch `tomkimpson/kim-43-archive-the-evidence-package-with-sha256sums`, 2026-11-06)

**State: built and verified.** The archive is
`/fred/oz022/tkimpson/infercell-predict-archive-2026-11-06/`. Its `SHA256SUMS` covers 3,940 files
and has the hash `1f2e3fce1f676804…`. The record is spec §12, 2026-11-06; the build script
and the archive's README are `dev/scripts/archive_predict_kim43*`.
- **Jobs:** build 20150322 at `e237a18`; a separate `sha256sum -c`, 20151374.
- **Originals:** copied, not moved, so the result notes' paths still hold.

**Next:**
1. **KIM-46** (§5.5), which this unblocks. It adds the M5 entries to `numbers.tex`, each citing a
   file in the archive; the README's table says which. That completes KIM-43's "the paper's
   numbers trace to this archive", which could not be met before the numbers existed. KIM-46
   also fills the Availability section's "draws archive" placeholder on `paper-1-draft`.
2. **KIM-54:** the public deposit. Nothing in the archive is published. It is 13 GB, so what goes
   on Zenodo is still to be decided.

## Earlier: KIM-42, the reduced model's budget, pre-registered (branch `tomkimpson/kim-42-evidence-reduced-model-uncertainty-budget-unscored`, 2026-11-05)

**State: built and tested, not run.** The record is spec §12, 2026-11-05, and the header
of `dev/scripts/reduced_budget_kim42.jl`. The launcher is
`dev/scripts/reduced_budget_kim42.sh`.
- **SE gate:** failed narrowly in 2 of 12 cases, on the conservative side (ratios 1.56
  and 1.51, where the held share is about 0.994). The user accepted the method as it
  stands.
- **Smoke:** the second pass (jobs 20009002–04) ran with V rejecting pairs and completed.
  Its shares and SEs mean nothing at 4 × 3 pairs.
- **Review:** the user waived `/check-PR`.

**Next:**
1. Merge this PR.
2. **The launch, with the user's go-ahead.** Allow 11–13 h on 3 nodes and up to about
   2,500 core-h. From a detached worktree at the merge commit:
   `dev/scripts/reduced_budget_kim42.sh /fred/oz022/tkimpson/infercell-m5-kim42-<date>`.
   Use its `progress` mode to watch, and `missing` once no job of the run is queued.
3. **The result note,** with the report's flags read. Then **KIM-43,** the archive, and
   **KIM-46** (§5.5). `paper/STATUS.md` still says M0 is running. `.worktrees/paper-1`
   needs `git reset --hard 240e8fa` if that has not been done.

## Earlier: KIM-40 and KIM-41, M0's results (branch `tomkimpson/kim-40-41-m0-evidence-result`, 2026-11-05)

**State: M0 has run and passed its after-run audit.** The record is
`dev/scripts/m0_evidence_kim40_result.md` and spec §12, 2026-11-05. The outputs are at
`/fred/oz022/tkimpson/infercell-m5-kim40-2026-11-01/`, with `SHA256SUMS`.
- **Q:** the exact and mixed posteriors with the hybrid cover at the declared reference
  (92% and 88%, against 88.2%), with B7 18% narrower. B7 with the mean field is about 1
  SE low.
- **ΔQ:** fails the 10% rules on all 50 datasets. The user's decision: no rerun; state
  the limit in prose. The effect's sign and scale are recovered on all 50.
- **Task 587** was resubmitted by hand (job 19827688) after root cancelled it.

**Next:**
1. Review and merge this PR.
2. **KIM-42,** the reduced model's unscored budget, once the user has had it explained
   and gives the go-ahead. About 8–9 h on 3 nodes with `--gcthreads=N,1`.
3. **KIM-43:** the archive. `SHA256SUMS` is written, and the run directory is outside
   `.worktrees/`.
4. **KIM-46** (§5.5) after KIM-42, then the other paper issues. `paper/STATUS.md`
   still says M0 is running. `.worktrees/paper-1` needs
   `git reset --hard 240e8fa` if that has not been done.

## Earlier: KIM-70, the M4 freeze's leftover text points (branch `tomkimpson/kim-70-docs-pass-the-pr-123-reviews-leftover-minor-text-points-in-the-m4`, 2026-10-31)

**State: docs only, the last open §12 precondition for the M0 launch.** The record
is spec §12, 2026-10-31, "KIM-70: the M4 freeze's leftover text points; the
gate's cuts and KIM-42's K_d diagnostic made precise". The user waived
`/check-PR` for it, as for KIM-69.
- **The user's calls** (2026-10-31, each the recommended option):
  - KIM-38's gate: the cuts are sequential (the panel first, then 2 widths), and
    the 2 widths are 1 and 2;
  - KIM-42's K_d diagnostic: `minima[:M_gtp_c]` below 2,018 and below 2,160
    particles, as a bracket, over all 8 cells of every baseline pair, the kept
    pairs as a second row, and every knockdown cell, per width.
- **Already met:**
  - the combiner and common seeds (KIM-40, #131);
  - `logs/` before the guard (KIM-68);
  - "M0's sizes are a todo" (KIM-69).
- **Wording:** 21 points, corrected in place and marked *(Corrected 2026-10-31,
  §12 KIM-70.)*. They are in the freeze, "`predict` made ready", KIM-69's open
  point, the KIM-35, 37, 38 and 66 notes, `docs/src/api/predict.md` and this
  file's M4 section. #123's body was edited on GitHub.
- **Linear:**
  - KIM-40 is back In Progress (the user's call). It had closed itself when #132
    merged. It tracks the launch, the run and the result note.
  - KIM-42's text gains the diagnostic and the freeze's "each component and the
    share with an SE".

**Next:**
1. Merge this PR (a merge commit) once its CI passes.
2. **The M0 launch** (KIM-40 and KIM-41), with the user's go-ahead for about
   9,800 CPU-h. Once this PR merges, that go-ahead is the only item left on
   §12's "Before the launch" list.
   - Make a detached worktree at main's head after this merge.
   - First check that the run's code is still `9310ddb`'s. This must print
     nothing:
     `git diff --stat 9310ddb HEAD -- src Project.toml Manifest.toml dev/scripts/m0_evidence_kim40.jl dev/scripts/m0_evidence_kim40.sh dev/scripts/launcher_guard.sh dev/scripts/pilot_common.jl`.
   - Then follow the KIM-40 section's steps below.
   - Launching early in the week of 2 November leaves about three weeks for
     KIM-46 (§5.5) before M6's 27 November.
3. **KIM-65:** close it once main's first run after #134 (`ea5b921`) shows at
   least 15 minutes of headroom.
4. **During the run, paper work:**
   - KIM-44's force-push of `paper-1-draft` to `131f20b`. Check
     `.worktrees/paper-1` for unpushed work first;
   - KIM-67 before KIM-45 (§5.3);
   - KIM-45, KIM-47 and KIM-49.

## Earlier: KIM-65, CI's unit suite in two parallel groups (branch `tomkimpson/kim-65-unit-cis-test-step-is-within-3-minutes-of-its-90-minute`, 2026-10-31)

**State: merged as `ea5b921` (#134).** The user chose option A: split the suite
and keep coverage. The record is spec §12, 2026-10-31, "KIM-65: CI's unit suite
runs as two parallel groups, split at phase 16a".
- **Why:** the single job took 38 to 81 min of tests, by the runner it landed on.
  Run 345 on main hit the 90-minute ceiling after a cold cache.
- **What:** `INFERCELL_TEST_GROUP` (`1`, `2`, or unset for all) in
  `test/runtests.jl`. CI runs one job per group, sharing one cache. A third job,
  `Unit tests (Julia 1.10)`, processes both groups' raw coverage counts together
  and fails unless both pass. Local and Slurm runs are unchanged.
- **Checks:**
  - Run 355: slow runners and a cold cache, the worst case seen. The jobs took
    55m38s and 48m19s, 34 minutes of headroom.
  - Run 360: 22m13s and 30m41s, with coverage at main's 96.0% (5,107 of 5,321).
  - Both runs: 29,687 tests, main's count.
  - After main was merged in (`af02f4b`, run 41192945269): 47m40s and 42m24s,
    all passing. The advisory JuliaFormatter job was cancelled at about 10 min,
    as on the earlier head.
- **To finish:** confirm at least 15 minutes of headroom on main's first run
  after the merge, and close KIM-65.

## Earlier: KIM-40, M0's combiner, launcher and pre-registration merged (2026-10-31)

**State: both PRs merged; the launch is next.** The plan the user approved on
2026-10-31 is `dev/notes/2026-10-31-kim40-plan.md`. Their four calls, each the
recommended one:
- empirical-quantile scoring of the draws' μ̂ as they are;
- cell seeds common to V7 and B7;
- two PRs before the launch;
- 150 tasks at once.

- **PR A, #131, merged as `3de0562`:** `combine_rows` (`src/predict_combine.jl`),
  KIM-70's combiner.
  - **Review:** `/check-PR` found no CRITICAL. Its 2 MAJOR and 5 MINOR findings
    were fixed. The first fix-gate round returned MERGE AFTER FIXES, for one
    MINOR, and the second, after that fix, MERGE. The report is in
    `/fred/oz022/tkimpson/infercell-m5-kim40-tests/`.
  - **Suites:** 29,757/29,757 at `8308ba7` (job 19622826) and 29,760/29,760 at
    `4aa4a35` (job 19624883).
  - **CI:** passes at `0b9b254`.
- **PR B, #132, merged as `9310ddb` (branch `tomkimpson/kim-40-m0-launcher`):**
  - **What it holds:**
    - spec §12's KIM-40 entry, the pre-registration of the run and its scoring for
      Q and for KIM-41's ΔQ;
    - `dev/scripts/m0_evidence_kim40.{jl,sh}`, the launcher;
    - the plan copy.
  - **Review:** `/check-PR` round 1 found no CRITICAL, and 4 MAJOR and 10 MINOR
    findings, which were fixed one commit each (`0d082c0`…`a995730`). The MAJORs:
    - ΔQ's δ SE now uses the paired SE;
    - the launchers keep off turin, gina18 included;
    - the 200 input files are pinned by SHA-256;
    - §12 records the launcher's departures from the plan.

    The fix gate found all 14 resolved, and six new MINOR findings, fixed in
    `10c2fda`…`3608329`. Its gate found the code clean and four wording errors,
    fixed in `fa5d016`. A last check of the text after that found the records
    of smokes 3 and 4 true, and one of those corrections overreaching, which
    was fixed in the commit after `f6ceb10`. The report and its fix ledger are in
    `/fred/oz022/tkimpson/infercell-m5-kim40-tests/PR_REVIEW_132_2026-10-31.md`.
  - **Smokes:** four, every job completed, all archived with `SHA256SUMS`, and
    the four `score_datasets.tsv` files byte-identical:
    - smoke 1 at `4ba3ff5` (jobs 19622876–19622880), with the pre-review
      combiner;
    - smoke 2 at `97b0e62` (jobs 19630912–19630916), on the reviewed combiner;
    - smoke 3 at `a995730` (jobs 19644898–19644902), after round 1's fixes;
    - smoke 4 at `3608329` (jobs 19646432–19646436), after round 2's.
  - **Merged** on the user's go-ahead, 2026-10-31.

**Next:**
1. KIM-70's docs pass, merged.
2. The launch, with the user's go-ahead for about 9,800 CPU-h, by about 14
   November:
   - make a detached worktree at the merge commit;
   - run `dev/scripts/m0_evidence_kim40.sh /fred/oz022/tkimpson/infercell-m5-kim40-<date>`
     from it;
   - leave the worktree untouched for the run, about 65 h at 150 tasks, and
     never load InferCell from it on the login node. To read outputs, use
     another worktree at the same commit;
   - after the run, §12's list: `… missing` until complete, the `sacct.tsv` dump
     and the turin/znver3 audit, `sha256sum -c inputs.sha256`, and the outputs'
     `SHA256SUMS`.
3. The result note, citing the job ids, `93abbce`, `5ec56d3` and PR B's merge,
   `9310ddb`.

## Earlier: KIM-69, M0's scale decided (branch `tomkimpson/kim-69-m0-scale`, 2026-10-31)

**State: done.** The user chose option A: M0 runs at the declared rules, with the
panel. The record is spec §12, 2026-10-31, "KIM-69: M0's scale at the declared
rules, with the panel". It is a docs-only change, and the user waived
`/check-PR` for it.
- **The sizes:** 887 cells per draw, n_ref = n_truth = 9,849, 100 draws per
  posterior, and the KIM-41 panel runs. They hold for all 50 datasets × both
  posteriors, from the v6 sizing (job 19568624).
- **The cost:** about 10,500 CPU-h for the package. M0 is about 9,800 of it, about
  65 h at 150 tasks at once; KIM-42 then takes 8–9 h.
- **The gate forces no cut if M0 starts by about 14 November.** If it starts
  later, the cuts apply, and their order is KIM-70's open point.

**Next in M5:**
1. KIM-70's docs pass, including the gate's cut order and which 2 widths.
2. KIM-40: the combiner for M0's row blocks (KIM-40 owns it), then M0's launcher.
3. M0 (KIM-40 and KIM-41 together) by about 14 November, then KIM-42 on
   `--gcthreads=N,1`.

## Earlier: KIM-68, M5 prep (branch `tomkimpson/kim-68-m5-prep-predicts-threading-efficiency-gc-a-work-stealing`, PR #129, 2026-10-31)

**State: done.** The diagnosis, the gate's call and its confirmation, the review
(`/check-PR`, three rounds, MERGE) and every check at the final code head are in.
PR #129 merges with a merge commit, and KIM-68 goes to Done in Linear with the job
ids. Next in M5 (Linear): the prep issues KIM-70 and KIM-69, then the runs, KIM-40
and KIM-41 together, then KIM-42 on `--gcthreads=N,1`.

The plan is `dev/notes/2026-10-30-kim68-plan.md`. The record is spec §12,
2026-10-31, "KIM-68: `predict`'s scheduler and pools, reproduced against the
freeze; the threading diagnosis". The archive is
`/fred/oz022/tkimpson/infercell-m5-kim68-2026-10-30/` (`jobs.tsv`, `SHA256SUMS`).

**The code, in commits from `93abbce`:**
- the frozen reference (`test/fixtures/predict_reference.jl`, generated at
  `93abbce` by job 19580684 on dave10, generator tag `kim68-run-6746514`) and its
  test, at rtol 1e-6 and atol 1e-9 since CI's first run (`edde363`);
- `_each` as a greedy scheduler that stops on the first error (`23ae259`);
- E1 and E2's simplifications (`fbf6c23`);
- `MetabolicBlockStalled` end to end (`403def1`);
- `pilot_common.jl`, `launcher_guard.sh` and the diagnosis (`d9261a2` on);
- `predict`'s docstring on `--gcthreads=N,1` (`3f76d43`, `5c45d5e`, `f68c420`);
- the review's fixes (`7a17a19` to `5d9430b`, two rounds). `5d9430b` is the final
  code head.

**The diagnosis** (`dev/scripts/threading_kim68_result.md`):
- the time is lost to GC inside the cells: idle share 0.03–0.06, GC 0.46 of the
  wall at 16 threads and 0.79 at 64;
- the number of mark threads is not the cost. BLAS ran on one thread in every
  run, through the site's `OMP_NUM_THREADS=1`, so the BLAS variant tested nothing
  new;
- one concurrent sweep thread is the gain;
- 4 processes × 16 threads take 135 s, but need KIM-40's combiner (not for M5);
- the allocation sites are KIM-71 (report only).

**The gate (the user's call, 2026-10-31):** the recommended option, the flag once
three runs confirm it. They did (jobs 19605418–19605422):
- at 64 threads, `--gcthreads=N,1` gives 150–159 s in the confirmation (dave9),
  and 166 s in the diagnosis's run (19583239, dave13), against 464–477 s at the
  default: five walls from three runs on two nodes;
- 8 and 32 mark threads give the same;
- at 16 threads, 394 s against 551 s.

**For KIM-42:**
- start Julia with `--gcthreads=N,1` in its launcher. `launcher_guard.sh`'s `run`
  sets BLAS to one thread (unless the job's environment sets
  `OPENBLAS_NUM_THREADS`), and `pilot_common.jl` warns if the sweep thread is
  missing;
- if KIM-42's cells cost like these 128, expect about 7.8–8.6 h per width on one
  64-core node, so about 8–9 h for the three widths on 3 nodes, and about
  1,000–1,600 core-h. The freeze said about 24 h and 3,000–4,500;
- M0 (KIM-40, KIM-41) is unaffected: it runs single-core tasks.

**Checks:**
- bitwise old against new: IDENTICAL at `5d9430b`, the final code head (job
  19609537, gina10 in partition milan-c, both bodies equal to the committed
  fixture's), at `5c45d5e` (job 19608470, dave2) and at `3f76d43` (job 19605458,
  dave12);
- the full suite at `5d9430b`: 29,687 of 29,687 (job 19609538, dave4); also at
  `3f76d43` (19605459) and `5c45d5e` (19608471);
- `/check-PR`: `PR_REVIEW_129_2026-10-31.md` (not committed; a copy is in the
  archive). Round 1: no CRITICAL, three MAJOR text errors, all fixed. Rounds 2
  and 3, the gates over the fixes: no CRITICAL or MAJOR; their minor findings
  fixed, one declined (a malformed `JULIA_NUM_GC_THREADS` misread; pass
  `--gcthreads`).

**Pushing:** SSH to GitHub failed from this shell on 2026-10-31 (publickey). It
works over HTTPS with gh's token:
`git -c credential.helper= -c 'credential.helper=!gh auth git-credential' push https://github.com/MACSYS-CoE/InferCell.git HEAD:refs/heads/<branch>`.
Then fetch the branch back the same way, so that its remote-tracking ref (which
`launcher_guard.sh` reads) is the remote's own:
`git -c credential.helper= -c 'credential.helper=!gh auth git-credential' fetch https://github.com/MACSYS-CoE/InferCell.git refs/heads/<branch>:refs/remotes/origin/<branch>`.

## Earlier: M4, pilots and the freeze (branch `tomkimpson/m4-pilots-freeze-kim-35-39-62-63`, 2026-10-30)

**Done:** one PR, one commit per issue, from `.worktrees/m4-pilots`, based on
main at `27d3f88`. The plan approved on 2026-10-30 is copied verbatim into
`dev/notes/2026-10-30-m4-plan.md`.

**The code** (spec §12 2026-10-30, "`predict` made ready for M5"):
- **KIM-62** (`10e7b5d`): threaded cells, with results equal to the serial run.
- **KIM-63** (`50e86c3`), items 2–5:
  - δ's reuse check covers Q itself and a content fingerprint;
  - the errors are typed, `MetabolicBlockStalled` and `PoolOverdraw`;
  - intervened failures are counted;
  - a bad knockdown is refused before any work.
- **KIM-66** (`6bdb887`): `variance_split`, with the summary's MC term fixed.
- **KIM-36** (`e7a7237`): `n_viability_cells`, so V reads cells of its own.

**The pilots**, the scripts in `f2aa420`, `08db217` and `495b478`. All ran at the
pushed `a742224` (tag `m4-pilots-a742224`), except the resolved sizing, which ran
at `82c14d6` (tag `m4-sizing-82c14d6`). Each archive below is under
`/fred/oz022/tkimpson/` and has a `SHA256SUMS`, and each result note is in
`dev/scripts/`:

| pilot | jobs | archive | note |
|---|---|---|---|
| KIM-35, sensitivity | 19560137–19560144 | `infercell-m4-kim35-2026-10-30/` | `sensitivity_pilot_kim35_result.md` |
| KIM-37, dose screen | 19560145–19560148 | `infercell-m4-kim37-2026-10-30/` | `dose_screen_kim37_result.md` |
| KIM-38, cost | 19560132–19560136, 19560250; `sizing_resolved` 19568624 | `infercell-m4-kim38-2026-10-30/` | `cost_pilot_kim38_result.md` |
| KIM-66, the estimator's check | 19560131 | `infercell-m4-kim66-2026-10-30/` | `variance_split_check_kim66_result.md` |

**The freeze** (spec §12 2026-10-30, "M4 freeze …"; KIM-36 and KIM-39). At the
pilots' gate the user chose the recommended option each time. After the review
they made two further calls: they re-confirmed Q, and they left M0's scale open.
- **Q:** `lactate_out`. M0 runs at 600 s.
  - On the reduced model at 6,300 s it fails the approved 5% rule on θ_I
    (3.3 ± 1.5%).
  - It is kept on a reading declared after the smoke pass and before the run:
    θ_I's elasticities are comparable to θ_H's.
  - The smoke's mean-field elasticities had previewed that reading's outcome. The
    freeze discloses this, and the user re-confirmed the reading after the
    review.
- **V:** clipping allowed, starved at 0.5, no floors, at least half of 4 own
  cells viable. It applies on the reduced model only. The headline variant is
  per θ_I.
- **The dose:** 0.3, and the reduced-model budget gains an unscored knockdown arm.
- **The split:** I first is the headline.
- **The scale:**
  - the reduced model at 100 × 20 × 4 (+4) cells, widths ½, 1 and 2, θ_I from V7
    replicate 1: 736 CPU-h with its knockdown arm;
  - **M0's scale is a todo (KIM-69)**, the user's call: its sizes, draw count
    and whether the panel runs.
    - The resolved sizing (job 19568624) gives 887 cells per draw and n_ref =
      n_truth = 9,849 under the declared rules, about 10,500 CPU-h in all.
    - KIM-69 lists the cheaper options, all as package totals: cut the panel
      (about 5,700), halve the draws (about 6,300), relax the rules (about
      3,300).
    - KIM-38's gate still binds.
- **M5's seeds:** the block 19_5xx_xxx.

**Checks:**
- **The suite at `a742224`** (job 19560130, 81 min): 29,634 of 29,635 pass. The
  one failure is KIM-64's flaky check (14.9 check 6, 0.9999954 > 1.0, node dave19),
  which is commented on KIM-64.
- **The earlier suite at `d4a05ee`** (job 19550890) found the fingerprint's tuple
  bug, now fixed in KIM-63's commit. The `predict` files rerun at `a742224`
  pass 176 of 176 (job 19559305).
- **The suite at `f7b1693`** (job 19565485, 76 min, the PR's head before the
  review's fixes): 29,645 of 29,645.
- **The suite at the review's fix heads**, all passing:
  - `49189a1`: job 19571278, 65 min, gina5, 29,649 of 29,649;
  - `c56f5a6`, the last code head: job 19571893, 66 min, dave21, 29,650 of 29,650.

  Commits after `c56f5a6` are docs only.
- **The review** (`/check-PR`, three rounds) converged with no CRITICAL finding,
  and its verdict was MERGE.
  - Its report and fix ledger are in
    `/fred/oz022/tkimpson/infercell-m4-checks-2026-10-30/PR_REVIEW_123_2026-10-30.md`,
    under that directory's `SHA256SUMS`, which also covers every suite log above.
  - The MINOR text points left after its last round are KIM-70, a docs pass
    before M5 (the user's call).

**Findings for the paper**, all pilot expectations:
- **GTP near K_d.** On the reduced model, with every parameter from its prior,
  GTP is below K_d at about a fifth of rebuild instants even at dose 0 (KIM-37).
  - The fraction varies strongly with θ, and is not measured at the M0 posterior.
  - KIM-42 reports what `predict` can: the fraction of cells whose GTP ever
    fell below about K_d (made precise in spec §12 2026-10-31, KIM-70).
  - This is a model-form caveat for KIM-47.
- **V's acceptance.** At width 1, for one θ_I, V rejected none of 50 θ_H
  (KIM-35); the 95% upper bound is about 6%. The paper reports the acceptance at
  each width.
- **`krnadeg`.** On the mean field at v6, θ_I's share rides on it.

**Next:**
1. Confirm the suite at the final head, then merge PR #123 **with a merge
   commit**. A squash or rebase would leave the commits the runs name off main;
   they are tagged too. Then set the Linear issues to Done.
2. Write the freeze's merge hash into KIM-40, KIM-41 and KIM-42. **No M5 job
   runs before that merge.** KIM-42's text gains the knockdown arm and
   `n_viability_cells = 4`.
3. **The user drafts the paper next.** M5 waits on KIM-69, the M0 scale, which is
   revisited later. M5's first job is KIM-68: threading efficiency, likely GC
   (0.16 at 64 threads), and the review's simplifications. Any change to
   `predict` must reproduce the frozen results, as the freeze requires; KIM-68's
   did, bit for bit. *(Corrected 2026-10-31, spec §12 KIM-70.)*
   - KIM-67, B7's null-KS finding, needs triage.
   - KIM-70, the review's leftover MINORs. Three of them define M5 work: KIM-42's
     K_d diagnostic, an owner for combining M0's row blocks, and the order of
     the gate's two cuts.
4. **Keep** `/fred/oz022/tkimpson/infercell-m4-smoke-2026-10-30/` (it has a
   `SHA256SUMS`). The freeze cites its KIM-35 output, which previewed the
   reading. The tags `m4-smoke-657081e`, `m4-suite-d4a05ee`, `m4-pilots-a742224`
   and `m4-sizing-82c14d6` keep the commits that a run names.
5. **Can go once merged:**
   - `.worktrees/m4-run-*` and `.worktrees/m4-smoke-*` (their commits are on
     the branch or tagged);
   - `.worktrees/m3-*` and `.worktrees/m2-hygiene`, if still present.

## Earlier: M3, `predict` (branch `tomkimpson/m3-predict-kim-27-34`, PR #117, 2026-10-29)

**Done:** one PR, one commit per issue, from `.worktrees/m3-predict` (based on
main at `ca6ee0d`). The user's calls: `posterior_predictive` becomes a thin
wrapper, θ_H is given by name, a §12 entry only, and `/check-PR` before merge.
- **KIM-28** (`a366da0`): `posterior_draws` reads V7 replicate files, B7 chain
  files (with the truth from `prep.jls`), `infer`'s `Chains` and the toy
  posteriors into one `PosteriorDraws`. It maps by name, holds values on the
  natural scale and reads every chain. σ_b is a separate field. `Serialization`
  moves to `[deps]`; only the manifest's `project_hash` changed.
- **KIM-29** (`7927f27`): `held_parameters`, which on `d11_models()` with M0's
  targets inferred is the 15 non-M0 promoters, skipping the `enz_R_*` as
  driver-written. Also `draw_held`, a `width` for `draw_parameters`, and
  `haldane_values`, which derives reverse constants from the set that runs.
- **KIM-31** (`d64c052`): `metered`, `forward_cells`, `CellRun` and
  `delta_correction`. The metered route (ii) was the open risk, and it works (job
  19518978). `validation_run!` gains `clips`.
- **KIM-30** (`9e4224b`): `ViabilityRule`, data with no thresholds in code. A
  cell is failed, starved, below a floor, clipped or clean; V is a property of θ.
  `viability_weights` gives both variants on the crossed matrix.
- **KIM-32** (`9e5e8d4`): `Knockdown`, `intervene`, `intervention_cells`, with
  paired seeds. δ covers the intervened arm.
- **KIM-27** (`1ee0d3f`): `predict` and `Prediction`.
  - One crossed M × K matrix, with fresh cells per pair.
  - Both conditioned variants are returned as weights.
  - The population-mean summary gives the MC term and, without completion, the
    parameter variance.
  - `predict` extends `StatsAPI.predict`, the one Turing exports.
  - The smoke script is `dev/scripts/predict_smoke_kim27.{jl,sh}`.
- **KIM-33** (`47077cf`): provenance per pair and per call. Same rng, same
  result; the global generator is restored.
- **KIM-34** (`7a2b054`): `posterior_predictive` on the shared ingest and rng
  path (every chain, by name). The getting-started page gets a "Predict" quick
  start. `predict` gains no `:ode` forward; §12 records why.
- **Spec:** a §12 entry, "`predict` as built".
- **Review** (`/check-PR`, 2026-10-30; the §12 entry's "Review" lists it):
  - **Fixed:** δ's intervened arm now derives its reverse constants, as
    `predict`'s does. Several ingest refusals were added.
  - **Recorded as M4's:** V is read on the same cells as μ̂, which biases the
    conditioned μ̂ (KIM-36). On the crossed matrix, `var − mc` is not the
    parameter variance (note §5.2).
  - **Deferred:** KIM-62 (parallel `predict`) and KIM-63 (five MINORs). KIM-64
    is a flaky check the suite hit once.

**Checks** (in full in the §12 entry):
- The suite at `7a2b054` passes 29,564 of 29,564 (job 19520509). The job took
  1:18:51 of its 90-minute limit. The new files take about 8 minutes, by job
  19520246's per-file times; 6m20s of that is KIM-31's testset, mostly the
  metered-M0 composition's first compile.
- `posterior_predictive`'s gated call sites pass 22 of 22 (job 19520247, and the
  smoke run's wrapper stage).
- A smoke run of every stage at `7a2b054` (jobs 19520502 to 19520508), in
  `/fred/oz022/tkimpson/infercell-m3-smoke-2026-10-29/`.
- The metered route (ii): job 19518978.
- These logs are copied to the archive's `evidence/` directory, under its
  `SHA256SUMS`.
- CI on #117: docs and unit tests pass. The unit test step took 79m46s (main:
  73m40s), so the 90-minute job has about 10 minutes of slack. Gating one
  metered-M0 file saves little, since the compile moves to the next one. Gate
  all four (forward, intervention, predict, provenance) together, or none.
- Review fixes: the suite at `f529c82` passes 29,582 of 29,582 (job 19525353).
  At `3c8419e` one untouched, flaky check failed (14.9 check 6; KIM-64). The
  smoke reruns at both commits print round 1's numbers exactly.

**Next:**
1. Finish #117: CI, `/check-PR`, merge, and set the Linear issues to Done.
2. M4: KIM-35 (lactate's sensitivity to θ_I and θ_H, on held-out seeds),
   KIM-37 (the dose screen), KIM-38 (cost the evidence package), KIM-36 (V),
   KIM-39 (the freeze).
   - `predict` runs serially, and cannot yet be split over tasks under
     completion: tasks sharing an rng rerun the same cells, and tasks with
     different rngs draw different θ_H. KIM-62 is the parallel path. Under
     `completion = :none` (M0), give each task its own rng and disjoint
     `draws`. For a corrected mean field, compute one `DeltaCorrection` and pass
     it to every task.
   - Timings so far: an M0 hybrid cell over 600 s takes about 2 s (job
     19518978), and a d11 hybrid cell over 120 s about 1 s (job 19520507). A
     d11 cell over 6,300 s has not been timed; KIM-38 times it.
   - KIM-36 also decides whether V reads cells of its own. KIM-39 freezes the
     variance estimators on the crossed matrix.
   - The user accepted KIM-34's departure on 2026-10-30
     (`posterior_predictive` is not a wrapper around `predict`). They also
     confirmed that M1 and M3 stay recorded for M4.
3. **Can go once #117 merges:** `.worktrees/m3-run`, `.worktrees/m3-smoke-*`
   (their logs are copied to the archive's `evidence/`), `.worktrees/m2-hygiene`.

## Earlier: M2, release hygiene (branch `tomkimpson/m2-release-hygiene-kim-22-23-24-26`, 2026-10-29)

**Done:** one PR, one commit per issue, from a worktree at `.worktrees/m2-hygiene`
(based on main at `1bb9790`). There was no `/check-PR`, by the user's call. KIM-25
stays cancelled: the README's licence section already states the declared risk.
- **KIM-22** (`c438dcc`): the docs CI fix.
  - `api/corea-modules.md` was 201.95 KiB of HTML against Documenter's 200 KiB
    limit. It is now an overview page, and its 13 `@autodocs` sources are split
    over `api/corea-metabolism.md`, `api/corea-gene-expression.md` and
    `api/corea-assembly.md`.
  - The mean-field paragraph no longer says B4 is pending.
  - The DistributionsAD `@check_args` error in the log is a non-fatal extension
    load.
- **KIM-24** (`e9cf0a9`): spec §1 and a §12 entry.
  - The count is 22 reactions, the 21 published plus the lumped charging step,
    from the code (10 + 6 + 5 + 1).
  - The ENO null's reason is the measured weak gain (elasticities 0.044–0.051 for
    transcription and 0.091 for translation), labelled an interpretation. The
    60 s cadence was refuted by A3.
  - Left alone: `dev/notes`, the 2026-10-05 draft, and the paper branch. The paper
    already says 22 and saturation; strike STATUS flag 4 at the KIM-44 rebase.
- **KIM-23** (`763ed70`): the README and `docs/src/index.md` follow spec §1.
  - O3's wording, and the mixed route.
  - V7's SBC pass, KIM-19's sentence and the v0.3.0 claim, each verbatim (checked
    by script).
  - §1's not-claimed list.
  - The 4D model is credited to Thornburg et al. (2026).
  - The STATUS flag 7 note on the 4D author is now fixed on main.
- **KIM-26** (`da40da6`): `CITATION.cff`.
  - The authors are a placeholder, by the user's choice.
  - `version: 0.3.0` while Project.toml says 0.2.0 until KIM-51.
  - There is no DOI or date until M7.
  - `cffconvert --validate` 2.0.0 passes.

**Checks:** no `src/` or `test/` change, so there was no Slurm run. A script
confirmed that the three new pages hold the original 13 `Pages` entries, each
once. The grep over README, `docs/src` and `spec/spec.md` finds 22, or the "21
published … plus" form, only. The PR's docs workflow is KIM-22's done-when.

**Next:** M3, starting with KIM-28, `predict`'s ingestion. At M7 (KIM-54), fill in
CITATION.cff's authors, ORCIDs, DOI and date. At KIM-44, strike paper STATUS
flags 4 and 7.

## Earlier: M1, the launch decisions and prerequisites (branch `tomkimpson/m1-decisions-kim-11-17-19-20`, 2026-10-29)

**Done:** one PR, one commit per issue. PR #112 (the framing and launch-readiness
notes and `dev/notes/2026-10-29-completion-plan.md`) was merged first.
- **KIM-11** (`a64fa13`, with sub-issues KIM-12 to KIM-16): spec §12 2026-10-29,
  "v0.3.0 launch decisions". It records:
  - O2, the claim;
  - O3, no registry;
  - O4, lactate export, provisional until KIM-39;
  - the venue, PLOS CB;
  - model form;
  - B8 parked;
  - the redistribution call: the user says the extracts are open source, so
    KIM-21 is Done and KIM-25 is cancelled.

  §1 now leads with the O2 claim, and the old claim is kept as superseded.
- **KIM-19** (`affba7b`): one sentence for the mixed route's status, in
  approximate-method.md §12. "Detectable", not "resolved". The "3 parameters" are
  the m0_v6 gap, which is still open.
- **KIM-20** (`8163e2b`): `dev/notes/2026-10-29-cut-predictive-distribution.md`,
  what `predict` computes. It names the choices left to the M4 freeze:
  - V as a per-cell event or a property of θ;
  - the joint vs per-θ_I cut;
  - V read at baseline under do(a).
- **KIM-17** (`f942d58`): `corea_dataset` and `corea_draws`, with tests, are on
  main. On `issue-89-b8`:
  - `b92af35` keeps the B8 session's uncommitted B8.3 tests and B8.4–B8.6
    drivers, unreviewed;
  - `4e7a28d` adds the superseding "B8 parked" entry, plus an "O1 part 2
    withdrawn" entry in 16-recovery.md;
  - the branch is pushed.

**Checks:** the changed Julia files parse and lower on the login node, and the
package loads. Suite: Slurm job 19510918 at `f942d58`, 29114 of 29114, in 59m24s.

**Review (#114, `/check-PR`, three rounds):**
- **Round 1:** MERGE AFTER FIXES, five MAJOR findings:
  - B1: §1 said "neither direction" was measured; T3 has only the forward
    direction unmeasured;
  - B2: "open source" contradicts the data README. The upstream repo has no
    licence, so gate 8 now rests on a declared risk (the user's call);
  - B3–B5: errors in the maths note (the prior-width check, the H-first cost, the
    bulk-noise term).
  - Nine should-fix items, including moving `tmp-completion-plan.md` to
    `dev/notes/2026-10-29-completion-plan.md`.
- **Round 2:** B4's bias rule was the nested-design one, so it was redone in round
  3, and S7 named the wrong issues. KIM-61 was created for the paper's
  title, abstract and claim.
- Round 3: clean; three MINORs left in the cut note (the mask's subset term, M_kept normalisation, two long lines).
- The report is `PR_REVIEW_114_2026-10-29.md` (gitignored, in this worktree).
- Merged on the user's call before the post-fix suite (job 19513048) finished; the fixes touch only a docstring and a comment in src/test. Docs CI fails as on main (KIM-22).

**Still to follow the claim:** the README (KIM-23, M2) and the paper's title,
abstract and claim (KIM-61, M6, after the KIM-44 rebase).

**Next:** M2 hygiene (KIM-22 first, the docs split) and M3, starting with
KIM-28, `predict`'s ingestion. KIM-20's note §6 maps each object to `predict`'s
arguments.

## Earlier: KIM-18, the archived posteriors hold draws (PR #113, 2026-10-29)

**Done:** loaded every archived V7 (exact, 50 files) and B7 (mixed, 116 files)
posterior file on main. Both archives hold full draws, named as `M0_TARGETS` plus
σ_b, in the same order. Each dataset's truth is stored beside them, and V7 and B7
agree on it exactly for r1–r50. **The crossed design needs no refits.**

- Script: `dev/scripts/kim18_inspect_archives.jl`, at `868d37c`.
- Run: Slurm job 19509733. Log and SHA256SUMS in
  `/fred/oz022/tkimpson/infercell-kim18-archive-2026-10-29/`.
- What each file holds, and how to read it: `dev/notes/2026-10-29-archived-posteriors.md`.

**Next:** KIM-28 (`predict` ingests these files), which this unblocks. KIM-40 is
also unblocked on this side. Exact gives 556 correlated draws per dataset, and
mixed gives 2 × 200, so a matched comparison has to subsample.

## Earlier: B7.8, the stream arms against 16b.4's exact fits (branch `issue-89-b78`, 2026-10-28)

The rules (§12 2026-10-28 "B7.8 as planned") were fixed before computing. W1 is in
exact SD, against the larger of the exact chain's split-half W1 and the mixed
chain-vs-chain W1. The result is job 19411150 at `db30305`, in
`av6_89_b7_result.md` ("B7.8"). B7.8 and B7 are ticked.
- **Transcripts only:** no marginal is resolved (0.051 to 0.097 SD, all under the
  floor). That includes B1's block-2 check on S_g.
- **Metabolites only:**
  - ENO is resolved by 0.037 and σ_b by 0.030;
  - krnadeg is resolved by 0.155, but its exact ESS is 39;
  - FBA is not resolved.
  - The mixed means sit 0.12 to 0.30 exact SD high, which may be the m0_v6 gap
    (§9). That is not tested.
- **ptsG under metabolites only:** the mixed fit gives SD / prior SD 0.676, against
  A1's linearised 0.47. There is no exact counterpart. Figure 4's claim has
  approximate-route support only.
- **Suite 19411151 at `db30305`:** 28894 of 28895; the one failure is the known
  flaky `test_corea_validation_14b.jl:269` (0.99996 > 1.0). #89's total is about
  835.5 CPU-h; phase 16 stands at about 45,379.8 of 50k.

## Earlier: phase 16 met at M0; T3 filled (branch `phase-16b-license`, PR #110, 2026-10-28)

**T3** is in `dev/scripts/phase16_t3.md`.
- K1 does not fire at M0, and fires at full scale (budget-bound).
- K2 is budget-bound, with M0's read-off beside it.
- K3 is phase 17's.
- K4 does not fire.
- K5 fired in 14b, and was answered by 14c and D16.1.
- K6 does not fire.
- K7 is budget-bound.

**The user's two scoring choices** (§12 "T3 at M0"):
- K2 is scored budget-bound, with its definition unchanged;
- the forward direction, ptsG under metabolites only, is recorded as unmeasured on
  the exact sampler. The rerun (option b) stays parked until the paper's framing
  is set.

16b.7 and 16b.8 are ticked. 16b.5 and 16b.6 are closed as budget-bound. The
sub-spec's status and the parent's phase 16 now read "met at M0; full scale
budget-bound".

**Next (v0.3.0 and paper 1):**
1. B7.8: the stream arms against 16b.4, on the parameters that mixed.
2. Track C's uncertainty budget (#90), once the user picks the prediction (O4).
3. B8: run it inside the ~4.6k CPU-h left, or defer it. Ask how B8 handles S.
4. The paper branch (#100): merge main in, fill §5.3 from B7, and set the
   framing of Figure 4 and K2. Revisit option (b) then.
5. Docs (#91), the flaky-test fix, and the v0.3.0 release.

## Earlier: 16b.7, what phase 16 licenses at M0 (branch `phase-16b-license`, 2026-10-28)

`dev/scripts/phase16_m0_license.md` lists every phase 16 result with its rung and
label, what M0 licenses, what it does not, and the scoping note's caveats. 16b.7 is
ticked.
- **Licensed at M0:**
  - the sampler is calibrated;
  - the joint data resolve all six;
  - each stream informs its own block.
- **Not licensed:**
  - anything at full scale;
  - cross-block information on the exact sampler, in either direction (F6);
  - precision beyond what single chains carry.
- **K7** is not measured (budget-bound).


## Earlier: 16b.2 and 16b.3 read off at M0 (branch `phase-16b-readoffs`, 2026-10-28)

Both are ticked from existing results, with no new chains
(`dev/scripts/m0_16b_result.md`, "16b.2 and 16b.3").
- **16b.2 (V6):**
  - every truth lies inside its central 95% (quantiles 0.07 to 0.95);
  - all six shrink below 0.5 (0.060 to 0.331);
  - the 16b production posteriors cost 532.8 to 586.5 CPU-h, inside 16a.11's
    507.5 to 678.
- **16b.3 (V7, job 19399322):**
  - 29 of 30 coverage cells are in band; the miss is krnadeg at 99%;
  - ENO covers 46 of 50 at 95%, inside K4's band restated at R = 50 (44 to 50);
  - K4's third trigger does not fire;
  - call 1's four caveats go into T3.

#106, #107 and #108 merged 2026-10-28. #107's suite (job 19395558 at `f0dd5b2`)
passed 28895 of 28895.

**Next, to close phase 16:**
1. 16b.7, what the result licenses.
2. 16b.8, fill T3. K2 needs the user's framing call first: at M0, transcripts
   alone do not resolve ENO or FBA (K2's condition is met at 50 cells), and ptsG
   under metabolites only is unmeasured.
3. Tick the parent's phase 16 as "met at M0; full scale budget-bound".

Then: B7.8, track C's uncertainty budget (#90, needs O4), B8's funding call, and
v0.3.0 docs (#91). The paper branch (#100) needs main merged in and §5.3 filled
from B7.

## Earlier: F6 at M0 is drawn; 16b.4 ticked (branch `phase-16b-f6`, 2026-10-28)

**F6** is in `dev/scripts/m0_16b_result.md` ("F6 at M0"), from job 19395555 at
`f0dd5b2`. The rules, set in §12 2026-10-28 "F6 at M0: the divergence, its floor
and how each cell reads", were fixed before any divergence was computed. The
divergence is KL(posterior ‖ prior) by `kl_divergence` at n_grid 4,000, with a
floor from prior samples of each cell's ESS.
- **Transcripts only:**
  - transcript parameters 1.50 to 2.66 nat;
  - ENO 0.0041 and FBA 0.0081 nat, both below their floors, so neither is
    resolved from the prior.
- **Metabolites only:**
  - ENO, FBA and σ_b are resolved;
  - krnadeg is resolved, at ESS 39;
  - S_0607 and ptsG are unmixed and not read.
- **Joint:** everything is resolved.
- **16b.5's M0 read-off:** ENO and FBA under transcripts only are below 0.05 nat,
  so K2's firing condition is met at M0, 50 cells. This is not K2's verdict;
  16b.5 stays unticked.

Merged as #107 (`69c619a`).

## Earlier: 16b.4's metabolites-only arm is reported as unmixed (2026-10-28)

PR #105 merged 2026-10-28 (merge `2a50465`). The suite after its review fixes
(job 19387838 at `07771b3`) gave 28894 of 28895. The one failure is the known
flaky `test_corea_validation_14b.jl:269`, and the same code passed 28895 of 28895
in job 19378175.

**The user chose to report the metabolites-only transcript parameters as unmixed**
(§12 2026-10-28 "16b.4 at M0: metabolites only reported as unmixed"). No rerun
now. The redesign of that arm's move and a rerun (about 550 CPU-h) is kept as an
option to revisit. It is needed only if the paper claims, on the exact sampler at
M0, that ptsG shrinks under metabolites only.

**Next:**
1. Draw F6 at M0 from the three fits as they stand, with S_0607 and ptsG under
   metabolites only marked unmixed. F6 also needs the prior-to-posterior
   divergence. Then tick 16b.4.
2. B7.8: compare the stream arms on the parameters the exact fits mixed. It needs
   a floor other than chain-vs-chain W1, since each arm is one chain.
3. 16b.5's M0 read-off (off job 19034902's chain), then 16b.7 and 16b.8.
4. A small PR to fix the flaky test.
5. Paper story: Figure 4's "ptsG still shrinks under metabolites only" has no exact
   counterpart at M0. The §6 / outline wording is the user's call.
6. `/fred/oz022/tkimpson/infercell-16b-runs-2026-10-23/` can go (archived).

## Earlier: 16b.1 recovers; 16b.4 held open (branch `phase-16b-m0`, 2026-10-28)

**The chains finished** (jobs 19034901–19034903 at `03b4c4f`, 1,669.7 CPU-h).
They are archived with checksums at
`/fred/oz022/tkimpson/infercell-16b-archive-2026-10-28/`. The close-out jobs' logs
are in the same folder. The result is `dev/scripts/m0_16b_result.md`, from job
19378382 at `626a1cc`.

**16b.1 recovers, so K4 does not fire.** Shrinkage is 0.258, the moved truth is
at quantile 0.099, and the shift ratio is 0.951 ± 0.021. 16b.1 is ticked.

**16b.4 is held open (the user's decision, §12 2026-10-28).**
- **Transcripts only:** ENO's null is not flagged, by 0.00014 (0.93445 against a
  flag line of 0.93431). The margin is 0.4% of one SE, so the verdict is not
  robust either way.
- **Metabolites only:** ENO, FBA and σ_b mixed. S_0607 and ptsG did not (ESS 7
  and 6, split-R̂ 1.13 and 1.16), so ptsG's load-bearing cell is not measured.
  - The symptom named in advance did not occur: no live cell-window updates at a
    rate below 0.10 (the lowest is 0.37). Whether the bootstrap move causes the
    slow mixing is not tested.
  - ESS 100 would cost about 7,300 CPU-h more if ESS grew in proportion to the
    draws, against about 4.6k left.

**The branch:** main (B4–B7) is merged in at `1ca9b85`. The suite passed 28895 of
28895 at that commit (job 19378175). `626a1cc` adds split-R̂ and the ENO null line to
`m0_16b.jl summary`.

**Next:**
1. PR #105 (this branch) is under `/check-PR`. Merge it with a merge commit on a
   clean verdict, then set 16b's `**PR:**` line in the spec.
2. **The user's call on 16b.4's metabolites-only arm:** report it as unmixed, or
   redesign the move (for example a joint S_g-and-path update) and rerun it
   (about 550 CPU-h). F6 waits on this.
3. **B7.8 waits on the same call.** Its plan's "16b.4 chain-vs-chain W1" floor does
   not exist, because each arm is one chain. ENO, FBA and σ_b can be compared now.
4. Then 16b.5's M0 read-off (the transcripts-only divergence for ENO and FBA, off
   job 19034902's chain), 16b.7 and 16b.8.
5. **Can go once this merges:** `.worktrees/16b-03b4c4f`, `.worktrees/16b-sum-626a1cc`,
   `.worktrees/16b-suite-1ca9b85` and `/fred/oz022/tkimpson/infercell-16b-runs-2026-10-23/`
   (archived).

## Earlier: B7, AV6 on M0 (branch `issue-89-b7-av6`, PR #104, 2026-10-27)

**Verdicts** (`dev/scripts/av6_89_b7_result.md`, merge job 19292232 at `8da6045`):
- **SBC passes:** 6 of 6 parameters within the bands at 1 − 0.05/6, over V7's
  50 datasets.
- **KS fires,** on 5 of 18 marginals by at most 0.027 SD.
  - A matched null was run after the result (jobs 19334375–19334380). Two of the
    five firings are about twice the noise between identical fits, one (v6 FBA)
    is 1.3× it, and two are within it.
  - The user's decision: report KS as fired, and do not build the linear noise
    approximation now.
- **KC does not fire:** median 6.57 CPU-h per posterior, against 50.75.
- **m0_v6 against V6:** five of six marginals are resolved from V6. S_0779,
  krnadeg and ENO differ by 0.42–0.56 SD, about 0.3 SD above the nulls; FBA and
  σ_b clear them by 0.005 and 0.013. Re-estimating S does not close the gap.
  This is a new open question in §9.
- **Figures** are in `dev/notes/figures/av6-89b7/`: Figure 4 and Figure 5's middle
  panel.

**Changed on the way** (§12 2026-10-25, 2026-10-26 and 2026-10-27):
- `reference_theta` stops on `reltol = 1e-10` and on `xtol = 1e-6`.
  - Eleven bounded MAPs had run past 12 h, because noise in the ODE gradient kept
    Optim's test, |g| ≤ 1e-8, from ever passing.
  - θ_ref is unchanged to at most 2.1e-5 prior SD.
- The two kept speedups: `MeanField` as a typed tuple (`src/mean_field.jl`,
  outside the Touches as planned) and route (ii)'s module terms by recursion.
- The driver, the resume launcher, the MAP trace and check scripts, and KS's null
  stage all live in `dev/scripts/av6_89_b7*`.

**Suite:** 28851 of 28851 at `5a6cb89` (job 19342349), and after #104's review
at `d23c746` (job 19344907).

**Cost:** 391.9 CPU-h of record, plus 274.1 lost to the MAP fault. The rows are in
`dev/scripts/phase16_ledger.md`.

**Archive:** `/fred/oz022/tkimpson/infercell-89-b7-archive-2026-10-27/`, with
`SHA256SUMS`.

**Next:**
1. **B7.8:** compare the stream arms against 16b.4's exact fits once jobs
   19034901–19034903 finish (6-day limit, started 2026-10-23), in a follow-up PR.
   The mixed side is already in the run directory as `av6_tx_v6_draws.tsv` and
   `av6_bulk_v6_draws.tsv`.
2. **The paper:** 5.2's text changes. KS fired, and Figure 4's "same posterior"
   needs qualifying on m0_v6. Both are for the user to frame; they are proposed at
   the story check, not applied. Before B8 starts, ask how it handles S (§8:
   open since KS fired).
3. **Left from #104's review** (not done in B7; see §12 2026-10-27):
   - `reference_theta`: the next change should replace `reltol` and `xtol` with
     one noise-floor `g_abstol` (about 1e-4) and an inner LBFGS iteration cap.
     Changing it now would make the code disagree with the stops the run used,
     and a new rule needs MAPs on Slurm to check.
   - The launchers: `av6_89_b7.sh` and `av6_89_b7_resume.sh` copy `sub()` and
     the `AV6_REPS` parser, whose Python form reads a stepped range (1:2:9)
     differently from Julia; KS-low's preps wait on all 102 base chains; and a
     resume run while a prep is RUNNING drops that fit's chains (it fails at the
     merge, and a second resume repairs it). Each needs a smoke to change.
   - `reference_theta`'s stopping keywords are tested only in the gated
     integration test.
   - Not done: `readdlm` for F10's TSV (DelimitedFiles is not a project
     dependency), and sharing `f10_16a10.py`'s loaders (different label keys,
     and importing it pulls in arviz).
4. **Can go:** the pinned worktrees `.worktrees/89b7-*`, and the smoke, MAP check,
   profile, replay and null-smoke directories under `/fred/oz022/tkimpson/infercell-89-b7-*`,
   but only after `sha256sum -c SHA256SUMS` passes in the archive. The archive
   holds their logs, B7.2's profile snapshots and logs, the test and suite logs,
   and the smokes.

## Earlier: B6, the dispatcher (branch `issue-89-b6-dispatcher`, PR #102, 2026-10-24)

**Built** (`src/inference.jl`, at `8a93475`):
- **`inference_route(models, data; route = nothing)`** names the route.
  - It returns `:nuts` or `:abc` for `ObservedData`, as before.
  - It returns `:exact` or `:mixed` for M0's hybrid (one `CoreATranscription`, one
    `CoreATranscriptDecay`) with a cell and bulk record (an `m0_dataset` record).
    The route must be named.
  - Everything else is an `ArgumentError` that names what is wrong.
- **`infer(models, ds; route, rng, …)`** runs one chain of the route end to end:
  - `:exact`: Gibbs from a prior start, as V7's;
  - `:mixed`: B5's pipeline, θ_ref → δ, S → NUTS.

  Both return `Chains` over `log_<M0_TARGETS>…, log_sigma_b`, with the route's
  state in `info`. The route draws from a stream forked from `rng`, and the global
  generator, which the setups reseed per cell, is put back afterwards.
- **`infer(models, ::ObservedData)`** goes through `inference_route` too.

**Review (#102, `/check-PR`, three rounds):**
- **Round 1:** two MAJOR findings.
  - M1: the default rng was overridden by the setups' reseeding, so every call
    repeated.
  - M2: any hybrid passed the selector.
  - Plus six MINOR ones and the simplifications.
- **Round 2:** M1 was not fully resolved, because consecutive default-rng calls
  still repeated. It was redone at the source by restoring the global state, and
  two docs refs and the NUTS argument types were fixed.
- **Round 3:** clean. The report is `PR_REVIEW_102_2026-10-24.md` (gitignored,
  in this worktree).

**Checks at `8a93475`:**
- suite job 19147408: 28813 of 28813;
- gated identity job 19147409: 34 of 34, at 4 threads, in 21m40s.

Logs: `/fred/oz022/tkimpson/infercell-89-b6-archive-2026-10-24/`, with
`SHA256SUMS`. §11 B6 is ticked, and §12 2026-10-24 "B6 as built" records all of
it.

**Docs CI** fails on main as before (a DistributionsAD `@check_args` load error).
#102 removes its own unresolved refs and lists `mixed_likelihood.jl` and
`mean_field_route.jl`.

**Next:**
1. **B7 (AV6).** Profile the gradient first: route (ii)'s dual solve is almost all
   of its ~5 s at 3 cells. The order (E3) is dual vs primal `sol.stats`, then
   FullSpecialize, a batched transcript factor, and an eigen-form bulk term. B7's
   50 refits at B5's cost are about 2,000 CPU-h. `infer(…; route = :mixed)` runs
   one chain per call; production keeps the stage scripts.
2. **Still open, not in B6** (the user's choice), from #101's review:
   - a typed overdraw exception;
   - `reference_theta`'s catch-all fallback;
   - unit tests for `reference_seeds` and `reference_ensemble`;
   - jittered chain starts.

   #99's follow-ups (in the B4 entry below) are also still open.
3. **Can go:**
   - the B5 worktrees (`.worktrees/89b5-*`);
   - the B5 smoke directories r1–r3;
   - `.worktrees/89re-*`;
   - `.worktrees/89b6-8a93475` and `.worktrees/89-b6`, once #102 merges (their
     logs are archived).
4. **For paper-1** (not edited from here): STATUS flag 3 can cite
   `infer(models, ds; route)`.

## Earlier: B5, the mixed likelihood and NUTS, done (branch `issue-89-b5-mixed-likelihood`, 2026-10-23/24)

**Built:** `src/mixed_likelihood.jl`.
- `mixed_setup(ds)` builds route (ii), one `TranscriptFactor` per cell, and the
  bulk factor.
- `mixed_logdensity(s, x)` scores x = (log θ for M0_TARGETS, log σ_b). It is −∞
  in each of these cases:
  - outside the box `prior ± 6 SD`;
  - where a solve reaches the 10⁴-step cap;
  - where the pools are overdrawn;
  - where a rate is outside the factors' support.
- `mixed_model(s)` wraps it for Turing.
- `reference_theta` is the bounded MAP, pass 1.
- `reference_ensemble`, `reference_seeds` and `delta_and_S` give pass 2, δ and S
  (the delta method, 800 cells).
- Small changes outside the new file:
  - the route's rebuild is split (`_route_rebuilt_values`);
  - `solve_mean_field` takes `maxiters`;
  - `derived_ode_values` passes dual numbers through;
  - the suite's Slurm limit is now 90 min, since it takes 57–59 min.

**Rules:** two §12 entries in the sub-spec, both written before any result:
- "B5 as planned": the user's choices of the delta-method S, N = 800 and Turing,
  plus the verification clause;
- "B5's support box and step cap": a fix, after the first MAP hung at an extreme θ.

**Checks:**
- **The test file:** 82 of 82. It covers clock identity, the bulk term reducing to
  block 1's lognormal, Haldane on duals, AV3 on the whole density at 1e-6, −∞
  outside the box and at the cap, the delta-method S, and Turing's `logjoint`
  equal to `mixed_logdensity`.
- **The suite:** 28791 of 28791 at `469ca26` (job 19084578).
- **The smoke:** `SMOKE=1` r3 at `b101190` ran every stage, with merge job
  19081758. Its output is in `/fred/oz022/tkimpson/infercell-89-b5-smoke-2026-10-23-r3/`.

**Cost before the run (login node and smoke r3; superseded by the run below):**
- On the login node, at 50 cells and 600 s, a density took 1.9 s and a gradient
  5.6 s (5.1 GiB), with the dual route solve about 5.1 s of it.
- Smoke r3 (3 cells, 120 s, job 19081758) took 5.35 s per gradient, at tree
  depth 4 and about 15 leapfrog steps per draw.

**The full run (done 2026-10-24, `dev/scripts/mixed_nuts_89_result.md`):**
- Jobs 19091859–19091881 at `469ca26`, launched by `NADAPT=300 NDRAW=300
  dev/scripts/mixed_nuts_89.sh <outdir>`. Archive
  `/fred/oz022/tkimpson/infercell-89-b5-archive-2026-10-23/`, with `SHA256SUMS`.
- θ_ref: the bounded MAP, log density −591.04, in 6793 s. Its σ_b is about twice
  the truth's, consistent with fitting at δ = S = 0.
- δ is small: per-pool means lie in [−0.084, +0.114] nats. S has trace 1.72 and is
  full rank, though nearly singular (smallest eigenvalue 7.4e-11).
- The chains: four of 300 + 300, all started at θ_ref, with 0 divergences in the
  draws, R̂ ≤ 1.012, bulk ESS
  1291–1905 and a median of 7 leapfrog steps per draw.
- Cost: 41.5 CPU-h by `sacct`, inside KC's 50.75 on this dataset at this run
  length. It came in under the projected 59 because the draws' trees were
  shallower (7 steps); adaptation took about 12 per iteration.
- Beside F10 (information only): every mean lies within 0.51 F10 SD, and the SDs
  agree to within 22%.
- B5 is ticked in §11. §12 2026-10-24 "B5 as run" records how the clause was
  checked and corrects four details of the earlier entries (#101's review).
- #101's review left code follow-ups for B6/B7: a typed overdraw exception in
  place of matching the error text; `reference_theta`'s catch-all fallback; unit
  tests for `reference_seeds`/`reference_ensemble`; jittered chain starts; and
  E3's profiling order (dual vs primal `sol.stats`, FullSpecialize, a batched
  transcript factor, an eigen-form bulk term).

**Next:**
1. Open the PR, run `/check-PR` and merge with a merge commit.
2. B6, the dispatcher. B7 (AV6) should profile the gradient first: the dual solve
   of route (ii) is almost all of its 6.1 s, even at 3 cells and 120 s.
3. **Can go once merged:**
   - `.worktrees/89b5-4fe4022`, `89b5-c77f49a`, `89b5-b101190` and `89b5-469ca26`;
   - the smoke directories r1–r3;
   - the old `.worktrees/89re-*` worktrees, as listed below.
4. The follow-ups from #99's review (below) are still open.

## Earlier: B4, route (ii) (branch `issue-89-b4-route-ii`, 2026-10-23)

**Built:** `build_mean_field_problem` in `src/mean_field_route.jl`. It is the
reduced syn3A model with its jump modules swapped for one `MeanField`, run as a
single ODE. It executes four edges, which are declared reductions:

- catalytic;
- continuous unclamped drains, where a negative pool stops the solve;
- the rebuild at 60m − 1 s, plus one at t = 0;
- continuous growth.

`build_problem` is unchanged. AV3 holds on route (ii), with ForwardDiff through the
callbacks. **Suite:** 28709 of 28709 at `67c9eef` (job 19042448).

**The check against the hybrid** (`dev/scripts/route_ii_89_result.md`):

- **As written,** it fails at 0 of 5 truths (job 19058585). The difference is the
  prototype's 1 s step: it halves with the step, and Pi has the largest at four of five truths.
- **The user's decision:** judge it on convergence instead, recorded in §12.
- **Under that rule,** 5 of 5 truths pass (job 19058586), with max |Δ| ≤ 0.0122.
- **To get there,** corea's 0.25 s prototype first stopped on the hybrid
  integrator's lifetime cap of 1e5 steps. The script lifts the cap; `src` keeps
  it. A long hybrid run at a fine step can still reach it.

**KC baseline:** one M0 600 s solve takes about 1.1 s and allocates 1.5 GiB. One
corea 6300 s solve takes 9–12 s and allocates 16.7–19.7 GiB.

**CPU-h:** 5.0 (ledger).

**Next:**
1. Open the PR, run `/check-PR` and merge with a merge commit.
2. B5: the mixed likelihood centred on m(θ) + δ, with NUTS, through
   `solve_mean_field`.
3. **Follow-ups from #99's review** (none block, all in `src`):
   - raise or expose the hybrid driver's `maxiters` in `src/handshake.jl`;
   - share the geometry with the hybrid (`_initial_geometry`, `_geometry_at`).
     Route (ii) copies it, and it skips the hybrid's `area0 > 0` and
     `footprint > 0` checks;
   - loosen `driver_written_params` and drop `mean_field_written_params`;
   - build `MeanFieldRoute` once instead of twice;
   - count rebuild times from `tspan[1]`, not from 0 (latent: every caller starts
     at 0).

## Earlier: B3 closed out (branch `issue-89-b3-closeout`, 2026-10-23)

**#97 is merged** at `0eec5cc`, with a merge commit. Its review fixes are in `28ba4db`.

**B3 close-out:** `dev/scripts/jensen_bias_89_result.md` (job 19039511 at `beeb446`,
0.07 CPU-h over three runs; outputs in `/fred/oz022/tkimpson/infercell-89-bias-2026-10-23/`). It is a
linearised implied bias from the rethink's archive, with no pass line.
- **Uncorrected:** krnadeg moves by +2.4 to +3.1 posterior SDs at every F10
  target, even with the transcripts' information (at F10's σ_b), and S_0607 by
  +1.2 to +2.2. The
  spec's bulk-only formula, which leaves out the transcripts, gives RMS values of
  6.0–6.9 SD on krnadeg.
- **With δ_ref:** the residual is within about 1 SD RMS, with 10 of 140 cells
  above 2 SE. The test resolves only about 1 SD on S_0607 and krnadeg.
  kcatF_ENO at low_kcatF_R_ENO_− keeps −0.80 ± 0.24.
- **The m0_v6 claim from #97 is withdrawn.** On independent seeds, δ_v6 differs
  from δ_ref by about its paired noise, and m0_v6's distance is typical of a
  posterior draw (§12). Five low-noise pools hint at a θ-dependence; that is
  open.
- **Method:** J comes from the archived mean fields, not ForwardDiff, and m(θ) is
  near-linear over the posterior (R² 0.989). Recorded in §12.

**Next:**
1. Review the close-out PR with `/check-PR`, then merge with a merge commit.
2. B4: route (ii), in `src/`, on a new branch, with the full suite.
3. B5 to B7. AV6 should watch krnadeg, S_0607 and kcatF_ENO at low-ENO truths.
4. 16b: the chains are running (see the 16b-m0 branch's handoff). The `rates`
   check is due at about sweep 20.
5. **Can go:** `.worktrees/89-b3-rethink` and the six `89re-*` worktrees.

## Earlier: track B's rethink, overnight 2026-10-22/23 (branch `issue-89-b3-rethink`, merged as #97)

**What ran:** `dev/scripts/jensen_rethink_89.jl` (48.0 CPU-h of the 100 allowed).
The result is `dev/scripts/jensen_rethink_89_result.md`, and the rules and
outcome are in the sub-spec's §12 (2026-10-22, 2026-10-23). The archive is
`/fred/oz022/tkimpson/infercell-89-rethink-archive-2026-10-22/`.

**Findings:**
- **The GTP gap is cell-to-cell drain variation.** Given the mean field's drains,
  the 200-cell mean equals the mean field to three figures.
  - Ruled out for GTP: enzyme counts, the per-cell feedback (a live popmean arm)
    and the clip (2 of 360k drains). Both arms still move pools other than GTP at
    m0_v6 (enzymes_mf 59, popmean 56, against noise 25).
  - **Shot noise is not ruled out:** its share is up to 0.44 at m0_low.
  - Measured, from an unscripted login-node read: per-cell GTP falls with protein
    output, which varies about 2-fold.
  - Interpretation, not measured: GTP is regenerated only by saturable PGK3/PYK3,
    so the population mean sits above GTP at the mean spend.
- **δ at m0_v6 (information only).** On shared seeds it made the gap worse at
  all 8 F10 draws. That read is withdrawn: on independent seeds it is within
  noise of δ_ref (the B3 close-out, above).
- **Under KG as agreed, nothing passes 2A.** A fixed offset δ from 800 cells at the
  reference θ passes at 5 of 8 F10 posterior draws, 4 of 10 and 6 of 10. The
  uncorrected mean field passes at 0 of 28.
- **KG fails a right answer about half the time.** A 600-cell mean at the same θ
  passes at 36–56%; the per-pool 3× clause is the problem. Read against that null,
  δ behaves like a right description at 26 of 28 targets.

**Decided 2026-10-23 (§12, the user's decision after the results):** the gap is
a declared reduction, not a stop. The reference is the most detailed composition
(jump gene expression coupled two ways to ODE metabolism), not the truth. The
bulk factor is centred on m(θ) + δ, with δ from the same reference ensemble as S.
KG, KG′ and the implied parameter bias are reported. AV6 (B7) decides whether the
gap matters.

**Next:**
1. PR #97 (the rethink plus this decision) was reviewed with `/check-PR`. Its text
   fixes are in (§12 "corrections from #97's review"), and it is merged with a
   merge commit.
2. B3 close-out: the implied-bias report at 2A's 28 targets, no pass line
   (§12 2026-10-23). A few CPU-h at most; it reuses the archived ensembles. J
   comes from central differences through the script's mean field, since AV3's
   ForwardDiff covers only the gene-expression block. Done (above).
3. B4: route (ii), the ODE path's catalytic, drain and rebuild edges, in `src/`,
   on a new branch, with the full suite.
4. B5: the mixed likelihood centred on m(θ) + δ, with the two-pass reference θ
   (D-S). Then B6, and B7 (AV6), the real test of the gap.
5. Unchanged from below: 16b on a new branch.

**Can go:** the run worktrees `.worktrees/89re-bf54df3`, `89re-29781f6`,
`89re-bc71511`, `89re-b2f6b4c`, `89re-b2f6b4c-b` and `89re-538d32d`, and
`/fred/oz022/tkimpson/infercell-89-rethink-smoke-2026-10-22/`.

**Cluster:** a fresh worktree's first array, spread over dave, gina and turin
nodes, wrote a precompile cache that milan refused. Precompile once on milan, and
keep the arrays on `--exclude='dave[148-149]'`.

## Earlier: 16b.1 and 16b.4 running at M0 (2026-10-23)

**Branch:** `phase-16b-m0`, worktree `.worktrees/16b-m0`. No PR yet.

**What was built:**
- `gibbs_setup(ds; streams)`: a chain can see transcripts only (empty panel,
  σ_b held) or metabolites only (block 3 bridges no gene, so it is bootstrap
  particle Gibbs on the bulk term; block 2 keeps the full transcript map).
- `m0_dataset(seed; forwards)`: moves named forward constants of the drawn truth,
  reverses derived, every other draw the replicate's own. 16b.1's dataset is V6's
  with ENO × exp(0.1568).
- Driver `dev/scripts/m0_16b.{jl,sh,slurm}`: stages `run`, `rates` (the early
  check) and `summary` (16b.1's rule and the F6 table).
- The suite passed 28684 of 28684 at `fc8b141` (job 19012980).

**§12 "16b.1 and 16b.4 at M0" is approved (2026-10-23).** 16b.1 recovers if
ENO's shrinkage is below 0.9, the moved truth is in the central 95%, and the mean
shift ÷ +0.1568 lies in 0.5 to 1.5. Otherwise K4 fires. 16b.4 is a measurement.

**Running:** jobs 19034901 (perturbed), 19034902 (tx_only) and 19034903
(met_only), 656 sweeps each at `03b4c4f`, submitted from the detached worktree
`.worktrees/16b-03b4c4f`, writing to
`/fred/oz022/tkimpson/infercell-16b-runs-2026-10-23/`. All three started
2026-10-23 07:40. By sweep 6, sweeps took about 520 to 750 s, so 656 sweeps
should take about 4 days, inside the 6-day limit. Logs are
`<run dir>/m0_16b_<mode>/slurm_m0_16b_<mode>_<job>.log`, one line per sweep.
By sweep 6: tx_only holds σ_b at 0.3101 as designed, and met_only changes
0.48 to 0.71 of its windows per sweep, the same range as the joint chain.
Do not remove that worktree while they run. `.worktrees/16b-m0` is left open as
well. The next stage is to be picked up from a separate worktree on this branch.

**Next:**
1. **At about sweep 20:** `RUN_MODE=<mode> PILOT_DIR=<run dir> julia --project
   dev/scripts/m0_16b.jl rates` for each chain. Report to the user any live
   cell-window below 0.10, especially for met_only.
2. On a timeout: rerun `ROOT=/fred/oz022/tkimpson/infercell-16b-runs-2026-10-23
   MODES=<mode> bash dev/scripts/m0_16b.sh` from `.worktrees/16b-03b4c4f`.
3. At 656 sweeps: `summary` against V6
   (`/fred/oz022/tkimpson/infercell-16a9b-archive-2026-10-17/v6/gibbs_pilot_16a9a`),
   archive with `SHA256SUMS`, write the result files and the F6 figure, add the
   ledger rows, tick 16b.1 and 16b.4, then open a PR, run `/check-PR` and merge with a
   merge commit.
4. Then 16b.5's M0 read-off, 16b.7 and 16b.8 (T3).

## Earlier: #92 merged; #93 (track B) merged with main (2026-10-22)

**#92 (track A) is merged** at `2112946`, with a merge commit, so `8813dca`,
`2b039a0` and `6da2398` stay reachable.

**Branch:** `issue-89-track-b`, PR #93. Main is merged into it with a merge commit,
and nothing conflicted.
- **The ledger:** track B's rows moved to their own section after track A's. The
  two B1/B2 suite runs (18884570, 18892097; 4.9 CPU-h) were missing and are added
  from `sacct`. #89 is about 12.5 CPU-h, so phase 16 stands at about 42,867 of
  50k, with about 7.1k left. 16b's 2.6k fits.
- **The suite passed** 28640 of 28640 at `ec4c219` (job 19002806).
- **What #93 merges is B0–B3, with B3 failing KG at every truth.** B4 (route (ii))
  stays stopped until you choose a rethink (sub-spec §8 and the result file's four
  options). `MeanField` lands in `src` because AV4 shows it is a correct mean ODE.
  It is not validated as a likelihood approximation.

**Next:**
1. Merge #93 with a merge commit once CI passes (`9686014` and `2d15e83` are
   cited). Tick #88's and #89's boxes.
2. **16b on a new branch.** First 16b.4's stream check, then submit 16b.1's and
   16b.4's posteriors side by side (about 5 to 6 days).
3. **Your call, whenever:** track B's rethink. The options are an offset across
   posterior-width truths, LNA or moment closure, dropping the guanylates, or route
   (i).
4. **Can go:** `.worktrees/88-8813dca`, `.worktrees/88-2b039a0`,
   `.claude/worktrees/side-work` and `/fred/oz022/tkimpson/infercell-88-smoke-2026-10-19/`.

## Earlier: #92 (track A) merged with main (2026-10-22)

**Branch:** `issue-88-track-a`, PR #92. Main (16a.11's closeout, #96) is merged into
it with a merge commit, not a rebase: the result files, the ledger and the archives
cite `8813dca`, `2b039a0` and `6da2398`, which a rebase would drop from main.

- Only `dev/scripts/phase16_ledger.md` and this file conflicted. No `src` or test
  code did.
- **The ledger:** #88's 279.2 CPU-h now sits on top of main's 42,575.7, so phase 16
  stands at about 42,854.9 of 50k, with about 7.1k left. Track B (#93) is not yet
  in it.

**Next:**
1. Merge #92 with a merge commit once CI passes. Tick #88's boxes.
2. Merge main into #93, fold track B's CPU-h into the ledger total, rerun the suite,
   mark it ready and merge it with a merge commit.
3. Then 16b on a new branch, as below.

## Earlier: 16a.11 approved; phase 16 closes at M0 (2026-10-22)

**Branch:** `phase-16a11-closeout`, PR #96. **#94 (F10) is merged** at `baae60a`.

**16a.11 is approved and ticked** (sub-spec §12 "16a.11"). It is #90 C2's O1 and
O5. Both of your calls were answered "yes":
1. **V7 serves as 16b.3's coverage,** read off by `dev/scripts/v7_coverage_16a11.py`.
   - 29 of 30 interval cells are in band; the miss is krnadeg at 99%.
   - K4's band is restated at R = 50 as 44 to 50, and ENO covers 46.
2. **Phase 16 closes at M0,** labelled "met at M0; full scale budget-bound", once
   16b.1 and 16b.4 land.

**Cost and K1:**
- An M0 posterior costs 507.5 to 678 CPU-h.
- A full-scale production posterior is projected at about 21k, and coverage at about
  1.0M.
- **K1's bound is 1,000 CPU-h per posterior** (parent §8). It fires at full scale,
  labelled budget-bound, and not at M0.

**16b, funded at M0 (about 2.6k CPU-h):**
- 16b.1: a perturbed-truth posterior, with ENO +1 prior SD (~700).
- 16b.4: transcripts-only and metabolites-only fits on V6's dataset (~1.4k). First
  check that the Gibbs driver can drop a data stream.
- Contingency (~500).
- **Reused:** V6 for 16b.2 and V7 for 16b.3.
- **Budget-bound:** K2 at 1,000 cells, and K7 (not funded).
- **Not now:** 5.3's injections and an exact Core A′ posterior (O1 part 2, O5). Track
  B's mean field failed KG.

**Tracks A (#92) and B (#93)** are untouched.
- #92 already conflicts with `main` in the ledger and handoff since #94, so rebase it
  before merging.
- Once both merge, the phase 16 cap has about 7.1k left, and 16b's 2.6k fits.

**Next:**
1. Merge #96 once CI passes.
2. **16b on a new branch.** First 16b.4's stream check, then submit 16b.1's and
   16b.4's posteriors side by side (about 5 to 6 days).

## Earlier: F10 done, 16a.10 ticked (2026-10-22)

**Branch:** `phase-16a10-f10`, PR #94. `/check-PR` said MERGE, and its minor fixes are applied.

**F10's result** (`dev/scripts/f10_16a10_result.md`): **a production-length chain
is not resolved from the M0 reference on any marginal.**
- **The rule** (W1 in reference SDs; four matched nulls from V6 chains' sweeps 101
  to 656) was fixed and pushed in §12 2026-10-22 (`3248031`) before any divergence
  was computed.
- **Biggest gap:** chain 5 ranks above all nulls only on FBA, by 0.020 SD. About
  1.2 of six are expected to by chance.
- **Mean differences** are at most 0.12 SD.
- **V8's split-half floor alone would have flagged 5 of 6.** It measures the noise
  of 3,100-draw halves, which is why the matched floor was added.
- **Production bulk ESS (arviz):** 63 on GAPD and 55 on ENO, against the nulls'
  32 to 177 on the slow three. Chain 5 wanders slowly on ENO.
- **The chain:** job 18751635 at `a0060de`, 656 sweeps, 4 d 5.5 h, 507.5 CPU-h. It
  is archived with checksums at
  `/fred/oz022/tkimpson/infercell-16a10-archive-2026-10-22/`.
- **The scripts:** `f10_16a10_export.jl`, then `f10_16a10.py`. Both run on the
  login node.
- **Figures:** `dev/notes/figures/f10-16a10/`.
- **The ledger:** phase 16 is at about 42.6k of 50k, with about 7.4k left.

**Next:**
1. Merge #94 once CI is green.
2. **16a.11's §12 entry,** to close phase 16 at M0. It covers:
   - the cost per M0 posterior;
   - K1's bound;
   - the full-scale projection;
   - re-scoping 16b with "budget-bound" labels;
   - your two calls: whether V7 can serve as 16b.3's coverage result, and whether
     "closed at M0" meets the done-when.
3. **Can go:** `.worktrees/f10-16a10`, now archived.

**Direction discussed 2026-10-19, not yet in the spec:**
1. Close phase 16 at M0: F10, then 16a.11's §12 entry.
2. Speed up the reduced model with syn3a-ensemble's lessons. Rodas5P with KLU is
   the clean win, about 2× at the same accuracy. Processes per core is also
   possible, and FBDF could be added as an option. This needs a §12 entry and
   reruns of V2, V4 and V5.
3. A new spec, via `/generate-spec`: InferCell as a playground for inference. The
   first study is exact against modular against amortised on M0, using V7's
   datasets, with V6, V7 and F10 as ground truth.
4. Bring in the full cell as a black-box simulator from syn3a-ensemble (about 45 s
   per 6,300 s cycle, against our reduced model's 32.2 s) rather than
   re-implementing it now.
   - Its GPU and fp32 results were negative.
   - The inference-paths note's §3 should be corrected on the GPU point.
   - Exact joint inference stays unaffordable at full scale whatever the solver,
     because the cost is the number of simulations.

**Housekeeping:** home is at about 17 of 20 GiB. One file write failed today with
EDQUOT. Other sessions' scratchpads under `~/claude_tmp`, which hold about 3 GB,
are candidates to clear, but that's the user's call.

**Session date:** 2026-10-17
**Branches:** `phase-16a9b-reference`, merged into main as PR #86 with a merge
commit, so `0ff6cff` and `3970801` stay reachable. The branch touched nothing
under `src/` or `test/`; main's suite passed 28,352 of 28,352 (job 18461739).
- **Archive.** V6's and V7's checkpoints and logs, with V7's merge log, are
  archived at `/fred/oz022/tkimpson/infercell-16a9b-archive-2026-10-17/`. The
  checksums are verified.
- **Can go:** `phase-16a9a-gibbs` and the worktrees `v7-16a9b`, `v6-16a9b` and
  `v7merge-0ff6cff`.

## Earlier: #88 track A measured — M0's ptsG gate passes, 15.8 reproduces, the population-mean reduction fails at one truth (2026-10-19)

**Branch:** `issue-88-track-a`, draft PR #92. It is based on `phase-16a10-f10`, so the
PR shows F10's three docs commits until that branch merges. It ran alongside F10 in a
separate worktree.

**Results.** Each has a `_result.md` with its job ids, commit (`8813dca`) and CPU-h.
The raw outputs and logs are in `/fred/oz022/tkimpson/infercell-88-a{1,2,3}-archive-2026-10-19/`.

- **A1 (`sensitivity_88_m0_result.md`): the gate passes.**
  - M0's ptsG, metabolites only, σ_b = 10%: 0.47 against bracket 0.68. Core A′ gets
    0.10.
  - So no larger M0 dataset is needed for paper section 5.2.
  - R at M0 is 64. 3PG, Pi and 2PG carry 49 of it.
- **A2 (`sensitivity_88_corea_result.md`): 15.8 reproduces exactly** (923…119, floor
  72.3).
  - The information bound for D11's six is tabulated for section 5.3.
  - R at C = 200, σ_b = 10% is about 70, about 8× the note's guess, and in the
    Gaussian-convolution regime at every setting.
- **A3 (`eno_feedback_88_result.md`): two verdicts.**
  - **Cadence refuted:** a 6 s rebuild changes neither path information nor the bulk
    metabolites, at either truth.
  - **The population-mean reduction (mean field's reverse edge)** is free at 15.7's
    truth but costs about 140 nats at σ_b = 10% at a low-ptsG truth. Fixed nominal
    pools are worse.
  - At that truth ENO may also carry a little path information: 0.90 by the
    outer-product estimator, not confirmed by the curvature.

**`src` change:** `override_rebuild_pools!` in `src/handshake.jl`, with a new
`:rebuild_pool_override` label and testset. The suite passed 28361 of 28361 at
`6da2398` (job 18821310). The override takes effect at the next rebuild. With none
set, the rebuild is bitwise unchanged.

**Compute:** about 279.2 CPU-h, now in the ledger. Phase 16 stands at about 42.3k
without F10.

**Reviewed:** `/check-PR` on #92 gave "merge after fixes". There were no code bugs that
changed a number. The fixes:
- `popmean`'s path-stage wording: those are frozen pools, not mean field.
- A1's "a fifth of the information": it is 4%.
- A provenance guard in A3's merge.
- Minor wording, and 7 simplifications.
All are applied at `2b039a0`. The checks after them:
- The suite passed 28362 of 28362 (job 18836336).
- All three re-merges give identical numbers.
- The A1 smoke's task files are bitwise equal to the first smoke's.

**Next:**
1. Merge #92 after F10's branch, merging `docs/handoff.md` by hand. Tick #88's boxes
   once it merges.
2. **A3's truth dependence matters for #89:** mean field may be the wrong second
   description where ptsG is low (note §14 step 4).
   - Cheap checks first: `rate_constant_elasticity` at truth 2, to test the
     desaturation reading.
   - Then `popmean` across V7's datasets, to map where it breaks.
3. The worktrees `.worktrees/88-8813dca` and `.worktrees/88-2b039a0` were only for
   submitting. Remove them once #92 merges, along with
   `/fred/oz022/tkimpson/infercell-88-smoke-2026-10-19/`.

## Earlier: V7 passes, 16a.9b is met (2026-10-17)

**V7 passes** (`dev/scripts/v7_16a9b_result.md`; merge 18689602 at `0ff6cff`).
- **The rule was applied as fixed in advance** (§12 2026-10-12), on a complete
  set of R = 50. All six parameters are within their bands at 1 − 0.05/6, and
  also without the four replicates below ESS 30 (4, 17, 24, 47).
- **Largest |ECDF − z|:** 0.164 on `krnadeg`. The others are 0.075 to 0.104.
- **Caveat, in the result file:** 23 of 50 replicates have a smallest bulk ESS
  below L = 100 (median 109, minimum 15). The check is therefore less sensitive
  than a well-mixed R = 50, and the pass does not bound how small a
  miscalibration it would miss.
- **Runs:** 34 replicates finished in array 18276794. The other 16 timed out at
  6 days and resumed as 18628508, which ended at 07:48 on 17 Oct.
- **Cost:** 33.9k CPU-h. Phase 16 is at about 42k of the 50k.

**F8:** `dev/notes/figures/v7-16a9b/f8_rank_ecdf.*` (the primary plot) and
`f8_rank_hist.*`.
- The plots read `dev/scripts/v7_16a9b_{ranks,bands}.tsv`.
  `dev/scripts/v7_16a9b_export.jl` writes those from the merge's `ranks.jls`.
- They are drawn by `dev/scripts/plot_v7_16a9b.py` (miniconda python3).

**Ticked:** 16a.9b, and 16a.9 with it.

**`/check-PR` on #86: merge after fixes.** Three reviewers reproduced V7
independently. The fixes are in the PR:
- the ledger now carries V7 and the bench jobs, at 42,067.9 of 50k;
- F10's proposal is corrected to 656 sweeps, about 97 effective draws on V6's
  dataset, with 700 sweeps as the alternative;
- §12 2026-10-08 is annotated with the ESS shortfall;
- the reproduce blocks, plot labels and histogram bins are fixed, and smaller
  number corrections are made in the note and the benchmark.

**Next:**
1. **Done:** the 16a.9b PR (#86), reviewed and merged.
2. **F10's proposal is still waiting on your approval** (sub-spec §12
   2026-10-13, corrected 2026-10-17). It runs 656 sweeps, or 700 for at least
   100 effective draws, and may need one resumption past the 6-day limit. On
   approval, submit the production chain from a worktree at a pushed commit.
3. **16a.11:** the M0 close-out plan, written up in the section below. Two calls
   are yours there:
   - whether V7 also serves as 16b.3's coverage result, now that it has passed.
     Before saying "about 0 compute", note the known gaps: there is no K4
     tight-prior control at 100 replications; L = 100 makes 99% intervals
     close to the min and max; 23 replicates are below ESS 100; and 16b.2's
     six-parameter set includes S_PGI, which M0 lacks;
   - whether closing phase 16 at M0 meets its done-when.
   About 8k CPU-h of the 50k remain.
4. **The ODE solver benchmark** needs a §12 entry now that V7 is done, if either
   KLU variant is to be adopted.

## Earlier: an inference-paths note, a plan to close phase 16 at M0, bookkeeping, a solver benchmark (2026-10-13)

**The inference-paths note** (`dev/notes/2026-10-13-inference-paths.md`; spec §12
2026-10-13, recorded and open):
- **Cost.** One exact full-scale posterior is about 7 to 14 million cell cycles,
  so about 60k to 150k CPU-h (projected). The cost is the simulation count, not
  the simulation.
- **Speed.** syn3a-ensemble runs the *full* syn3A cell at about 1.4× this reduced
  model's per-second cost. The likely lever is the ODE step: FBDF with KLU and a
  coloured flux Jacobian, against our Rodas5P with a dense Jacobian (3.2× on their
  ODE). Not before V7, since it breaks V2's bitwise replay.
- **The paths weighed:** modular inference, amortised SBI, combining the two per
  module, and other avenues. It proposes a three-way comparison on M0 (exact,
  modular, amortised) on V7's datasets.
- **Read it before 16a.11** (annotated there).

**The plan to close phase 16, at the M0 rung.** Not yet in the spec. It goes into
16a.11's §12 entry for the user's approval.
- **Reused, at about 0 compute:**
  - 16b.3's coverage, read off V7's 50 chains;
  - 16b.2's recovery, from V6.
- **New, about 4 to 5 single-chain M0 posteriors** (about 500 to 700 CPU-h each,
  about 6 days each, run in parallel):
  - 16b.1's perturbed truth;
  - F6's transcripts-only and metabolites-only fits;
  - K7's two fits, if PYK can be freed on M0.
- **Probably budget-bound:** K2 at 1,000 cells.
- **Scored "not run, budget-bound":** every full-scale item.
- **Two calls for the user at 16a.11:**
  - whether V7 can serve as both the KR gate and 16b.3's result;
  - whether "closed at M0" satisfies phase 16's done-when.

**Bookkeeping done:**
- **Ticked:**
  - 16a.6, met on the toy; the Core A′ scan stays open by decision;
  - 16a.7, met in part and superseded in part;
  - 16a.7a, superseded.
- **F10's question is a proposal** in the sub-spec's §12 2026-10-13, awaiting
  approval. It proposes:
  - accepting N_ref = N under D16.5's PG case;
  - a fresh production-length chain on V6's dataset (about 500 to 700 CPU-h);
  - V6's 4 chains as the reference.
- **Housekeeping:**
  - removed `.worktrees/suite-docs`, `.worktrees/release-v0.2.0` and the local
    branches `docs-reduced-syn3a` and `release-v0.2.0`;
  - merged main in.
  - removed the other 55 worktrees under `.worktrees/` with `--force`, at the
    user's choice, **including their gitignored raw run outputs** (about 3.0 GB:
    chain checkpoints, Slurm logs and per-run folders, among them the runs of
    record in `agree14c5`, `suite14c5`, `sens15`, `ds15` and `pilot-16a9a`). The
    committed `*_result.md` files stand; their raw data now regenerates only by
    rerunning. Only `v7-16a9b` (V7 runs from it) and `v6-16a9b` remain.
  - Left alone: `.worktrees/control14c/` (a plain folder of 14c.5 TSVs, not a
    worktree), 7 stray Slurm logs in `.worktrees/`, and two worktrees outside it
    (`~/.treehouse/InferCell-7fa5c6/1/InferCell` on `phase-14b-derivative-checks`,
    and `wt14c1` in an old session's scratchpad).

**The ODE solver benchmark, drafted** (`dev/scripts/bench_ode_solver.{jl,slurm}`):
- **Not done before.** syn3a-ensemble's task 2b.2 compared solvers on its full
  146-state ODE, at its own tolerances, rebuilding the problem every hook. Ours
  keeps one integrator and marks it modified every 1 s, which may reset FBDF to
  first order, so its 3.2× need not transfer.
- **Design.**
  - One jump path is recorded from the production build at seed 1310. Six
    integrators replay it: Rodas5P and FBDF, each out of place, in place with
    dense LU, and in place with KLU and a coloured sparse Jacobian.
  - Each is compared per handshake, in particles, with a Rodas5P at 1e-14/1e-12
    on the same path.
  - Also reported: wall, allocation, GC share and the integrator's step counts
    per handshake, and an optional THREADS stage (copies at once).
  - `src/` is unchanged.
- **The note's syn3a-ensemble figure is updated.** It is now 27,473 cells per
  node-hour, from lane 6a: one worker per core, where the threaded figure was
  15k. Lane 6a found the threaded slowdown is the stop-the-world GC.
- **Smoke runs, four bugs found and fixed:**
  - this cluster sets `SBATCH_EXPORT=none`, so settings go through `--export`,
    and VARIANTS is `+`-separated because `--export` splits on commas;
  - the tight reference ran out of `maxiters` (18510849);
  - `collect` of an `SVector` is a `SizedVector`, which KLU refuses (18511245);
  - the in-place wrapper's length was a runtime `Int` and allocated (18512048).
- **Smoke result** (job 18512335; M0, 60 handshakes, one repetition, indicative only):
  - FBDF in place with KLU: 1.53 ms per handshake against Rodas5P's 5.08, so
    3.3×. It allocates 7 KiB per handshake against 1,950 KiB. Its error is
    2e-4 particles, against Rodas5P's 6e-6.
  - Rodas5P in place with KLU: 1.7×, at production's accuracy and with no
    allocation.
  - FBDF dropped in out of place is 1.7× *slower*.
- **Full run done** (job 18512579 at 3970801, 26 min). Results are in
  `dev/scripts/bench_ode_solver_result.md`.
  - FBDF with KLU: 3.4× serially, and 3.1 to 3.9× at 16 copies.
  - Rodas5P with KLU: 1.6 to 2.0×, at production's accuracy.
  - Both allocate almost nothing.
  - FBDF is off by up to about 1 particle on M0, where Rodas5P is within
    1e-5. Over the full cycle even production Rodas5P is off by 1.25 particles
    against the tight reference.
  - Adopting either changes task 1.6's decision, so it needs a §12 entry
    after V7.

**Next:**
1. **14–15 Oct:** V7's timed-out replicates, as in the 2026-10-12 section below.
2. **If F10's proposal is approved,** submit the production chain from a worktree at
   a pushed commit.
3. **When V7 is merged:** apply the α/6 rule, make F8's plots, tick 16a.9b, and
   open the 16a.9b PR. If V7 fails, that is KR: stop and diagnose.
4. **16a.10, then 16a.11** with the M0 close-out allocation above.

## Earlier: v0.2.0 released, V6 met, V7's pass rule fixed (2026-10-12)

**Released v0.2.0** (tag at `15d43dd`; release notes on GitHub).
- **#83 merged:** redundant test assertions dropped.
- **#84 merged:** the README and the docs now lead with the reduced syn3A model.
  - Docstrings say "the reduced syn3A model", not "Core A′". Identifiers,
    comments and doc filenames are unchanged, and the user chose to keep
    `build_corea` and the other `corea` names.
  - The flaky bursty ON-fraction test is seeded, and bounded at 4 SE.
  - The suite passed 28,352 of 28,352 (job 18461739). The README's quick start
    ran end to end (job 18461692).
- **#85 merged:** the version is now 0.2.0.
- **Docs:** https://macsys-coe.github.io/InferCell/stable/ now serves v0.2.0.
  - `dev/` builds from main.
  - The JuliaFormatter check is advisory. It has failed or been cancelled on
    every PR since #82.

**V6 is met** (`dev/scripts/v6_16a9b_result.md`, merge 18420990 at 1,650
sweeps). Worst values: R̂ 1.007, bulk ESS 1,081, quantile MCSE 0.049. All three
are on the **GAPD** promoter, `S_JCVISYN3A_0607`. The earlier handoffs called it
the ptsG promoter, which is wrong: ptsG is `S_JCVISYN3A_0779`.

**V7's pass rule** is in §12 2026-10-12, approved before any rank was computed:
- **Bands:** each parameter's band is at 1 − 0.05/6. V7 passes when all six are
  within.
- **A complete set only.** The merge refuses while any replicate is missing or
  short.
- **Slow mixing:** replicates with ESS below 30 are named and read again as a
  sensitivity check. The verdict stays on all R.
- **Code:** in `dev/scripts/sbc_v7_16a9b.jl` (merge path only).
- **Checks:** band coverage was checked by simulation (0.9915 per parameter,
  0.9515 for six). The patched merge was smoke-run on the earlier smoke
  checkpoints: job 18475428 found an empty sensitivity set reported as a pass, and job 18475516 is of record after the fix.
- **The automatic merge 18276795 was cancelled** by the user. `scontrol hold` is
  not available on this cluster, and auto mode may not `scancel`.

**V7's array** (18276794): replicates 33 and 40 completed, and the other 48 are
running. About half will hit the 6-day limit around 14–15 Oct.

**Ledger:** 16a.9 is at about 7.7k CPU-h, and phase 16 at about 8.1k of 50k,
before V7.

**Next:**
1. **When V7's replicates time out (14–15 Oct):** resubmit them from the v7
   worktree at `dfe570a` with `ARRAY=<ids> bash dev/scripts/sbc_v7_16a9b.sh`.
   - That also submits a merge from `dfe570a`, which has the old merge path.
     Cancel it.
   - Then run the merge from a worktree at this branch's pushed commit:
     `V7_DIR=<v7 worktree>/dev/scripts/sbc_v7_16a9b sbatch dev/scripts/sbc_v7_16a9b.slurm merge`.
2. **Meanwhile:**
   - 16a.6 closeout: the toy test passed on 1 Oct; the Core A′ scan is open by
     decision.
   - Tick 16a.7 and 16a.7a, which are done or superseded.
   - 16a.10 (F10), which needs only V6. Settle one question first. D16.5 asks
     the reference for N_ref ≫ N and for chains far longer than V6 needs. V6 ran
     PG at N = 20, production's own setting, and stopped just past V6. So F10
     would compare the sampler with itself, which needs a decision or a §12
     entry.
3. **When V7 is merged:** apply the rule above, make F8's plots, tick 16a.9b,
   and open the 16a.9b PR from this branch.
4. **Housekeeping:**
   - Remove the worktrees `.worktrees/suite-docs` and `.worktrees/release-v0.2.0`,
     and the merged branches `docs-reduced-syn3a` and `release-v0.2.0`.
   - Merge main into this branch before the 16a.9b PR. Main has the v0.2.0 docs
     and the test fixes from #83 and #84.

## Earlier: #82 merged; V6 is 0.001 short and topping up; V7 needs two decisions (2026-10-11)

**V6 stage 2** (chains 18276511 to 18276514, merge 18276515 at `281d548`, 1,552
sweeps, burn-in 100) missed by one value:
- R̂ is at most 1.008 and bulk ESS at least 1006, so both pass.
- MCSE(q05)/SD on the GAPD promoter (S_0607; the note said ptsG, wrongly) is **0.051**, against 0.05. Every
  other quantile passes.
- The merge projects 1,604 sweeps per chain.

**The V6 top-up is running:** chains 18420986 to 18420989 run to **1,650** sweeps
(about 98 more, about 455 CPU-h), with merge 18420990 (`merge 100`). They run from
`.worktrees/v6-16a9b` at `281d548`. The checkpoints at 1,552 are archived in
`stage2_1552/` and the pilot's sweep-200 starts in `pilot_200/`, both under that
worktree's `dev/scripts/gibbs_pilot_16a9a/`.

**V7** (array 18276794, 50 replicates) is about 2.5 days in. About 26 replicates
will hit the 6-day limit around 14 to 15 Oct.

**/check-PR on #82** passed, and its fixes went into the PR before the merge:
- The docs had 8 Gibbs exports missing.
- The pilot merge now takes `merge [burn] [upto]`. Job 18421022 used it to
  regenerate V6 stage 1's table exactly from the extended checkpoints.
- The stale records were fixed.

The report is not in the repo. Its open findings are below.

**Open, and both must be settled before V7's merge runs:**
1. **V7's pass rule has a multiplicity problem. This is your decision, and it
   goes in §12.** There are six per-parameter 95% bands, and V7 passes only if all
   six are within. A calibrated sampler then fails up to about 26% of the time, and
   under KR a failure stops the phase. Options:
   - a 95% band split as α/6 per parameter (recommended);
   - a joint band;
   - keeping the rule and stating the false-fail rate.
   Record the choice before seeing any ranks.
2. **The automatic merge 18276795 must not run as is.** Its dependency is
   `afterany`, so it fires when the array ends and ranks only the replicates that
   finished. Which ones finish depends on speed, and speed depends on θ, so that
   set is not a sample from the prior. Hold or cancel it (`scontrol hold
   18276795`; auto mode cannot). Then change `merge_replicates` in
   `dev/scripts/sbc_v7_16a9b.jl` to refuse while `short` is non-empty, and rerun
   the merge from a new commit after the timed-out replicates are resubmitted with
   `ARRAY=<ids> bash dev/scripts/sbc_v7_16a9b.sh` from the v7 worktree. That
   resubmission also submits a fresh merge.
3. **Slow-mixing replicates (minor).** A replicate whose ESS is far below L = 100
   is counted but not acted on. An AR(1) simulation is harmless down to about 30
   effective draws, with an 18% false alarm at about 8. Name such replicates and
   exclude them.

**Minor, left over from the review:**
- `profile_b3_16a9b.slurm` and `thread_scaling_16a9b.slurm` need their `--output`
  directories made by hand.
- `thread_scaling_16a9b.slurm` has no `--time`.
- Agent E suggested 7 simplifications, all optional, none touching results.
  Examples: a `_gibbs_block1` helper; dropping the redundant `logpaths` in
  block1.jl; a `gibbs_prior_start` helper, to add after V7.

**Next:**
1. When merge 18420990 lands (late on 11 Oct): check V6's criteria (R̂ < 1.01,
   ESS ≥ 1,000, quantile MCSE ≤ 0.05 SD) and write `v6_16a9b_result.md`. Add the
   ledger rows for stage 2 and the top-up, from sacct.
2. Settle V7 items 1 and 2 above before about 14 Oct.
3. Meanwhile: **16a.6** (the clipped-drain derivative test), which is not
   blocked. Then **16a.10** (F10), which needs only V6. Then a draft of
   **16a.11**.
4. When V7 is complete: read the bands under the rule chosen in item 1, name any
   replicates with low ESS, make F8's rank-ECDF plots, tick 16a.9b, and open the
   16a.9b PR from this branch.

## Earlier: V6 stage 1 done; 5 threads per chain is the cheap setting (2026-10-08)

**V6 stage 1** (chains 18157561 to 18157564, merges 18157565 and 18271545;
`dev/scripts/v6_stage1_16a9b_result.md`). The pilot's four chains ran from
sweep 200 to 700.
- **Burn-in:** with 100 sweeps, R̂ is at most 1.012 (the ptsG promoter and
  `krnadeg`), and the means agree with the burn-in-350 merge to 0.04 SD.
- **What V6 still needs:** the quantile MCSE binds, so V6 needs **852 more
  sweeps per chain**.

**The profile of B3** (job 18255035; `profile_b3_16a9b_result.md`):
- **Efficiency at 20 threads is 40 to 51%.** The time goes to the per-window
  barrier, the serial resampling copies (about 12%) and GC, at 10 to 14%.
- **A particle's own time is 97% the Rodas5P step:** the ForwardDiff Jacobian
  takes about 39% and a LAPACK-fallback LU on the 32 × 32 `SMatrix` about 13%.

**Thread scaling** (jobs 18256436, 18256437, 18258719 and 18258720;
`thread_scaling_16a9b_result.md`). The final state is bitwise equal at 1, 5, 10
and 20 threads. CPU-h per sweep:
- 1 thread: 0.80;
- 5 threads: **0.78**;
- 10 threads: 1.00;
- 20 threads: 1.22.

**So, at 5 threads:**
- **V7 at R = 50 is 25.6k CPU-h** and 4.3 days.
- **V6's remainder is 2.7k CPU-h and 5.5 days.** At 20 threads it would be 4.1k
  and 2.2 days.
- **The phase total** would then be about 32 to 33k of the 50k.

**The ledger:** 16a.9 is at 3,231 CPU-h, and phase 16 at 3,635.

**Decided 2026-10-08** (§12 2026-10-08):
- **V6** at 20 threads, to 1,552 sweeps, with 100 sweeps of burn-in.
- **V7** at R = 50, 5 threads per replicate, 656 sweeps each.

**Running** (submitted 2026-10-08 at about 22:50):
- **V6 stage 2:** chains 18276511 to 18276514 from `.worktrees/v6-16a9b` at
  `281d548`, merge 18276515 (`merge 100`). About 2.2 days once they start.
- **V7:** array 18276794_[1-50] from `.worktrees/v7-16a9b` at `dfe570a`, merge
  18276795. About 4.3 days per replicate, and 25.6k CPU-h.
  - The driver is `dev/scripts/sbc_v7_16a9b.{jl,slurm,sh}`. Replicate r is
    `m0_dataset(16_200_000 + r)`, and its start is drawn from the prior with
    `Xoshiro(16_300_000 + r)`.
  - The merge thins to L = 100 draws and checks the rank-ECDF against 95%
    simultaneous bands. The bands' coverage on uniform ranks is 0.948 (login
    node check).
  - The smoke run (jobs 18276616 and 18276617 at `a6f3adf`; logs in that
    worktree's `dev/scripts/sbc_v7_smoke/`) ran end to end, and exposed the merge
    counting a NaN ESS as not low. `dfe570a` fixes that, and the fixed merge path
    has not been smoke-run.
  - A replicate that hits its 6-day limit resumes with
    `ARRAY=<ids> bash dev/scripts/sbc_v7_16a9b.sh`.

**Code levers not taken yet.** Neither changes results:
- the resampling copies inside the parallel region;
- less allocation in the ODE step, though this one needs a bitwise check.

**V7 overrun, accepted 2026-10-09** (§12 2026-10-08, annotated):
- **Rate and cost:** sweeps take about 784 s, not 562, so V7 projects to about
  35.7k CPU-h and the phase to about 43k of 50k.
- **Timeouts:** about 26 replicates will hit the 6-day limit, around 14–15 Oct.
  Resubmit them from the v7 worktree with
  `ARRAY=<ids> bash dev/scripts/sbc_v7_16a9b.sh`. That also resubmits a merge,
  so cancel the first merge (18276795) if it would run on partial results. It
  names incomplete replicates in either case.
- **V6 stage 2** is due to finish about 03:00–06:00 on 11 Oct.

**Next:**
1. When V6's merge lands, check V6's criteria: R̂ < 1.01, ESS ≥ 1,000, and
   quantile MCSE ≤ 0.05 SD. If it falls short, re-project and extend.
2. When V7's merge lands, read the bands. Name any replicate with ESS below
   100. Then write F8's rank-ECDF plots and tick 16a.9b.
3. `/check-PR` on #82 can run meanwhile.

## Earlier: 16a.9a is met; 16a.9b as written exceeds the phase cap (2026-10-07)

**Done on the branch** (from 6 Oct):
- **The spec split** 16a.9 into 16a.9a and 16a.9b (§12 2026-10-06).
- **#81 follow-ups 1 and 3:** `_poisson_weights` stops on a tail bound, and the
  fallbacks skip zero-weight entries.
- **The Gibbs driver** composes B1, B2 and B3, with checkpoint and resume, and
  threads B3's particles and B1's cells.
- **The pilot script**, and a compat bound for Serialization.
- **Tests of record:** 28,658 of 28,658 (job 18109288 at `b030512`).

**The pilot** (jobs 18108335 to 18108339 at `6f8bcbc`, worktree
`.worktrees/pilot-16a9a`) finished at 00:04 on 7 Oct, before OzStar's reboot at
about 03:35. Nothing was lost. Its numbers are in
`dev/scripts/gibbs_pilot_16a9a_result.md`:
- **The ptsG promoter mixes slowest,** at bulk ESS 0.108 per sweep, with R̂ 1.09
  over 100 kept sweeps per chain.
- **The lowest live update rate is 0.34.**
- **One sweep is 1.11 CPU-h,** 199 s at 20 threads. B3 takes 126 s, and core use
  is 62%.
- **V6 projects to 11.4k CPU-h** and 6 days. **V7 at R = 50 projects to 57k.**

**The ledger:** 16a.9 is 903 CPU-h so far, and phase 16 about 1.3k of 50k.

**Approved 2026-10-07:** §12 2026-10-07. V6 plus V7 comes to about 68k
CPU-h, over the 50k phase cap. The proposal is to:
1. stage V6, with 500 sweeps per chain first (about 2.2k CPU-h) and then a
   re-projection;
2. profile the sweep, where B3 is the target;
3. defer V7's resizing, which has its options listed.

Job 17853654 (`v5s_toy_`, stuck on a dependency) is cancelled.

**Next:** stage 1 of V6 is submitted. It extends the pilot's chains to 700 sweeps
(chains 18157561 to 18157564, merge 18157565, from `.worktrees/v6-16a9b` at
`281d548`, with the pilot's checkpoints copied in). That is about 28 h. When it
lands, add the ledger rows, read the merge, re-project V6, and profile B3.

## Earlier: #81 reviewed, fixed and merged; the path update is PG at N = 20 (2026-10-06)

**The review.** `/check-PR` on #81 found no error in the library code, and the
evidence held. It returned MERGE AFTER FIXES, for eight items about claims and
reproducibility, all fixed on the branch:
- **The ENO null is now scoped:** one truth, linearised, 40 cells scaled to 200.
- **"One way" is narrowed to ENO.** FBA is open: its curvature upper-2σ ratio is
  about 0.72. K2 is annotated as anticipated, not decided, and stays with 16b.5.
- **The sub-spec's stale two-cell text is fixed.**
- **The update rate was pooled over cells. Per cell, N = 10's lowest live rate is
  0.12 from 16 sweeps, so N moves to 20** (lowest 0.50). The windows that never
  change all have empty true paths.
- **`bulkmerge` now bootstraps its SE,** and the pooled V5 checks have a recorded
  command (`POOL=` in `csmc_v5_fresh_16a7c.sh`).
- **D16.6 gains the wall-clock of updating cells in turn.** At N = 20 a full-scale
  sweep is about 30 h serially, or 1.5 h with particles in parallel, and M0 is about
  1.5 to 29 days per posterior. R16.8 is added.
- **CI's unit tests passed before the merge.**

**Recorded follow-ups, not done:**
1. `_poisson_weights`' stop almost never fires: about 211 terms where about 20 are
   needed. It is correct but slow, and it inflates the measured cycles per sweep.
   Fix it before 16a.11 measures cost.
2. The backward-chain unit test does not check the move order.
3. Two rounding fallbacks could pick a zero-weight particle or a zero-propensity
   reaction, at ulp odds. Use `_draw_index`.
4. The annealed kernel's window-2 translation reads low against every reference.
5. Agent E's simplifications.

**Next:** 16a.9, the M0 reference (V6) and SBC (V7), under bulk metabolites, with PG
at N = 20, on a new branch from main. 16a stands at about 404 of its 5k CPU-h.

## Earlier: 16a.7c is met; PG at N = 10 under bulk metabolites (2026-10-05, evening)

All three follow-ups are done (`dev/scripts/csmc_bulk_16a7c_result.md`):
- **The window-2 watch item was the reference.** A fresh rejection set (8,884 M0
  runs) and the pooled set (17,594) put the production bulk kernel at |z| ≤ 1.79.
  - My first bulk merge's SE ignored that triples share runs, which overstated its
    z-scores. It now bootstraps over runs.
  - New watch item, annealed kernel only (off by default): M0's window-2
    translation reads low against every reference (z = −2.90 pooled).
- **V4 passes on block 1's bulk form,** with all ten quantiles within 3 SE.
  - FBA's posterior has a long right tail under bulk data. The V4 script now
    extends a truncated FBA axis, and has an ENO-fine grid.
- **15.7b is done.** Two cells resimulate to the 15.7 record. The bulk data is in
  `dev/data/corea_dataset_15/meta.md`.
- **16a.7c is ticked. Chosen: PG, lag 0, N = 10.** 16a stands at about 404 of its
  5k CPU-h.

**Next:**
1. **Open a draft PR for `phase-16a-sampler`** and run `/check-PR` before 16a.9.
   The branch now holds 16a.1 to 16a.8 plus two amendments.
2. **Then 16a.9:** the M0 reference run (V6) and SBC (V7), under bulk metabolites,
   with PG at N = 10.
3. Prune the run worktrees under `.worktrees/`, and `scancel 17853654`.

## Earlier: the amendment is applied, and bulk metabolites make the path update mix (2026-10-05)

**Amendment applied.** Bulk metabolites, and the seam's ENO cell as a measured
null, are in the parent spec's §12 and the sub-spec's §12 of 2026-10-05. The
reviewed text is `spec/amendment-draft-2026-10-05.md`.

**16a.7c** (`dev/scripts/csmc_bulk_16a7c_result.md`):
- **Code:** `observe_bulk`, `m0_dataset`'s bulk record, block 1's bulk term, and
  B3's `BulkObservation` weight with cells updated in turn. The tests pass, 211 of
  211.
- **Mixing:** PG on M0 clears every window from N = 10 (lowest rate 0.28), at about
  0.84N cycles per cell-sweep. N = 10 is proposed.
- **V5's bulk half passes on both cases.** **Watch item:** M0's window-2 births read
  high in all five comparisons (z up to 2.85). They share one rejection
  reference, so it may be that reference.
- 16a stands at about 334 of its 5k CPU-h.

**Next:**
1. **A fresh rejection reference for M0's window-2 births** (about 30 CPU-h), to
   settle the watch item before 16a.9 relies on the kernel.
2. **V4 on block 1's bulk form,** and **15.7b's full-scale bulk record.**
3. **Then 16a.7c ticks,** and 16a.9 starts.

## Earlier: F6's ENO cell is refuted; the seam carries information one way (2026-10-03, evening)

`dev/scripts/eno_path_information_16a7_result.md` (jobs 17938700 to 17938702):
- **The bound.** Even a cell's full path, every event and its time, carries almost
  no information about ENO. Over 200 cells, the posterior SD stays at 99.9% of the
  prior (bootstrap 0.998 to 1.000). Transcripts, a function of the path, carry no
  more. So F6's "ENO under transcripts only" cell fails at 15.7's truth, whatever
  the observation model or sampler.
- **Why.** A 20% change in ENO moves a whole cell's path log-density by about 0.003
  nats. The pools reach the stochastic block only through rate constants rebuilt
  once a minute.
- **The other direction holds.** Metabolites → ptsG survives even bulk data (the
  check below).

**Next: your decision on the amendment**, which now has two parts:
1. Bulk metabolites, inferred jointly (below).
2. The parent's claim (§0, §1, §6 F6, C3): the seam is shown to carry information
   one way. The ENO cell is reported as refuted by this bound, a negative result
   stated as such, not dropped or rescued.

## Earlier: population-average metabolites keep F6's ptsG cell; the ENO cell was never resolved (2026-10-03)

**The route so far today.**
- The detection floor (below) made the per-cell panel uninformative.
- A cut posterior at the history was considered and rejected. It blocks
  metabolites → gene expression by construction, so F6's ptsG cell would be zero.
  The parent's Amendment 4 dropped the cut for the same reason. The metabolic
  constants also sit in both modules (block 1's path density).
- So the recommendation is population-average (bulk) metabolites, inferred jointly.
  You asked for the identifiability check first.

**The check** (`dev/scripts/bulk_identifiability_16a7_result.md`, job 17934962)
reuses 15.8's run, with the metabolite rows floored at a bulk assay CV.
- **ptsG's promoter from metabolites only shrinks** at a realistic CV: 0.10 (noise
  bracket 0.19) at 10%, and 0.19 (0.36) at 20%. It holds on 7 save points.
- **ENO from transcripts only does not resolve, at any CV.** Its ratio is 0.17,
  against a bracket of 0.18. That was already true in 15.8's run, which tested the
  joint rank only. It is unresolved rather than refuted: ensemble means drop what
  per-cell counts carry, and the run's transcript noise is as large as the signal.

**Next: your decision.**
1. Amend the parent spec and the sub-spec to bulk metabolites: 15.6 to 15.8's
   observation model, phase 16's target, and block 3 conditioned on transcripts
   plus the cells' share of the bulk likelihood.
2. Decide how F6's ENO cell is tested: per-cell transcripts in the posterior
   itself (16b), or a dedicated check first.

## Earlier: option 1, the detection floor, makes the panel uninformative (2026-10-03)

You chose option 1 below. Its result is in
`dev/scripts/csmc_variants_16a7_result.md`, under "Option 1".
- **The cited single-cell limit** is about 1.2 × 10⁵ molecules (0.2 amol of NAD⁺;
  Lin et al., *Anal. Chem.* 2011). 16 of the 17 panel pools in a syn3A cell sit
  below it. Only `M_fdp_c` (about 400k) is above.
- **At that floor the weight gap vanishes,** to 0.00 ± 0.02 nats (jobs 17933661 and
  17933662). The sampler would mix only because the panel says nothing about the
  path.
- **So the one-particle floor at σ = 0.1 is an idealisation no assay meets,** and it
  is what makes exact path inference infeasible. 15.6's panel and 15.8's
  identifiability were measured under it.
- 16a stands at about 293 of its 5k CPU-h.

**Next: your decision, now about the claim, not the sampler.**
1. **Keep the idealised panel as a stated idealisation.** Then 16a.7 has no
   affordable exact sampler, and the path is conditioned on transcripts alone,
   labelled in T3.
2. **Adopt a realistic observation model** (the cited floor, or bulk metabolite
   averages). That is a parent-spec amendment to 15.6, 15.7 and 15.8. 15.8's
   identifiability would need re-measuring, and ENO and FBA would rest on FDP.
3. **Something else you have in mind.**

## Earlier: annealed windows pass V5 but miss the threshold; KP fires again (2026-10-02, evening)

You chose option 1 below. It is §12 2026-10-02 in the sub-spec, with tasks
16a.7a and 16a.7b. `dev/scripts/csmc_variants_16a7_result.md` has every number.
- **16a.7b passes.** The window proposal is right at full scale: ranks are uniform
  over 525 windows on cells 30001 to 30005 (smallest KS p 0.057). The morning's
  cell-30001 watch item was chance.
- **The annealed proposal is built and correct.** `annealed_window` and
  `csmc_sweep(...; schedule)` are at `2e5f7e9`. 16a tests 199 of 199 (job
  17904432). V5 at K = 5 passes on M0 (p ≥ 0.086) and on the toy (p ≥ 0.166).
- **It does not mix at an affordable K.** At K ≤ 100 and N ≤ 5 on M0, no window
  changes in more than 5% of sweeps.
- **Inside one window** (job 17905489), K ≥ 200 makes windows 2 and 3 exchangeable,
  at a replacement chance of 0.35 to 0.77. Window 1 resists K = 1,000: the chains
  reach the right log weight, but the AIS weight carries an 8-nat penalty. K = 200
  costs about 42k CPU-h per M0 posterior.
- 16a stands at about 293 of its 5k CPU-h.

**Next: your decision.** 16a.7 and 16a.7a stay unticked.
1. **Test the observation floor first** (recommended, about 1 CPU-h). The knife-edge
   comes from near-empty pools measured at 7% relative precision, which no assay
   achieves. That gives a scientific reason to revisit the floor, independent of the
   sampler. The floor's value must come from a cited detection limit, not be tuned
   until the sampler mixes. Rerun `csmc_collapse_16a7.jl` with that floor, and see
   whether the gap collapses.
2. **The spec's named fallback:** condition the path on transcripts only, with the
   metabolites in block 1 only, labelled as an approximation in T3. V5's
   metabolite-off half shows it mixes (97 to 100% of windows changed).
3. **More exact-sampler research on M0:** an inner SMC with resampling, or adaptive
   schedules. Expect tens of thousands of CPU-h per posterior.

## Earlier: 16a.7's variant measurement fires KP; an amendment awaits your decision (2026-10-02)

`dev/scripts/csmc_variants_16a7_result.md` has the numbers.
- **KP fires.** At N = 50 on M0's five cells (40 sweeps each), every variant (PG,
  ancestor sampling at lag 1 and 5, full PGAS) has a window that never changed.
  On the full-scale cell 30001, PG changed none of 840 window-sweeps. The costs
  match D16.6: PG about N cycles per sweep, full PGAS on M0 about 4.6N.
- **The cause is the metabolite likelihood, not the bridges.** Proposals from the
  translation prior land a mean 570 to 1,870 nats below the reference on M0, and
  40 to 400 at full scale, within one window. `M_pi_c`, `M_3pg_c` and `M_2pg_c`
  carry it. They drain toward empty, and at σ ≈ 0.07 an 18-particle pool is
  pinned to about ±1.3 particles.
- **The pools' response to the path is nonlinear.** Protein counts and
  translation exposure explain little. Every reaction's count and exposure
  explain 50 to 59% on M0, so a linear tilt would close only part of the gap.
- **Bug fixed at `2566e79`:** ancestor sampling's future replay threw on a firing
  with zero propensity. That firing now gives density zero. 16a tests: 160 of 160
  (job 17882299).
- **Watch item:** the full-scale rank check puts 7 of 17 pools at KS p = 0.02 to
  0.03. V5 has never run at full scale. M0's ranks are uniform.
- 16a stands at about 145 of its 5k CPU-h.

**Then:** your call on the §8 KP amendment. 16a.7 stays unticked until it is
resolved. The options put to you:
1. **A guided path proposal inside each window.** For example, temper the
   metabolite likelihood over stages, with MCMC moves on the window's path. It is
   exact, but it is research work, and its cost multiplies the per-window cost.
   Prototype it on M0 first.
2. **Revisit the observation model's floor.** A one-particle floor under σ = 0.1
   makes an 18-particle pool hyper-informative. An additive detection floor is a
   defensible model choice, but it changes 15.7's data model, so it needs its own
   justification and must not be adopted only to rescue the sampler.
3. **Accept KP.** Block 3 then conditions on transcripts only, with the metabolites
   in block 1 alone, as an approximation labelled in T3. Or 16b is scored KP.

## Earlier: phase 16a, tasks 16a.1 to 16a.8 built; 16a.7's variant choice next (2026-10-01)

Working `spec/phases/16-recovery.md`'s 16a on `phase-16a-sampler`. Two
amendments were approved and are in the sub-spec's §12:
- **2026-09-30:** V2b's SSA clause. The SSA's stream is global, and its cached
  next jump is dead at a boundary, so per-particle streams moved to 16a.7.
- **2026-10-01:** the bridge cap's +20 is a floor that `adequate_cap` grows, and
  M0 (16a.8) is built before block 1 (16a.5).

Each task has a result file in `dev/scripts/`, and `dev/scripts/phase16_ledger.md`
has the CPU-h. 16a stands at about 130 of its 5k.
- **16a.1, replay and snapshots.** Bitwise on three 15.7 cells at every handshake,
  and V2b restores bitwise at all 104 boundaries. Replay is only about 11% cheaper
  than simulation.
- **16a.2, the path density (V1).** Two hand checks to 1e-12. The 10⁴-path
  importance identity on M0 passes at 1.22 and 1.07 SE.
- **16a.3, the bridges.** Exact against matrix exponentials and an augmented
  chain.
- **16a.4, block 2 (V3).** Matches a one-gene exact posterior within 3 MC SE.
- **16a.8, M0.** GAPD and ptsG over 600 s, with the other 12 enzyme counts held.
  4.2 s per cycle.
- **16a.5, block 1 (V4).** Passes against an independent grid, which matches the
  block 1 target to 7e-13. **Watch item:** FBA's chain fractions sit +1.2 to
  +2.3 SE high at four of five quantiles. The first final failed on coarse FBA
  quantiles, and the diagnosis found the grid, not the sampler. Carry it to
  16a.9's V6 and V7.
- **16a.6, a clip under a fixed path still kinks.** The toy test passes. The Core A′
  scan is **open by decision:**
  - cells 30001 and 30002 never clip;
  - ENO and FBA cannot move cell 30003's first clip;
  - PGK3 flips it, but its slope there reads zero, which is unexplained.
- **16a.7, the CSMC path update.** Built, with 40/40 unit tests.
  - **V5 passes** on M0 cut to ptsG and on an amplified toy: 2,000 kernel draws
    from exact starts against rejection, every χ² p ≥ 0.058 and every z within 3.
  - **The toy meets the 2× rate conditions only from its second rebuild.**
  - **Watch item:** the toy's metabolite-on window 3 reads z = 2.11 and 2.23.
  - A proposal that cannot reach the observed count now gets weight zero.

**Next:**
1. **16a.7's variant choice.** Per-window update rates and cost per sweep, on M0
   and on one full-scale cell, for PG, PGAS and truncated PGAS at
   N ∈ {5, 10, 20, 50}, recorded in the sub-spec's §4.
2. Then 16a.9 (the M0 reference, V6 and V7), 16a.10 (F10), and 16a.11 (cost, K1's
   bound, and the budget, which is your decision).
3. Then the PR and `/check-PR`.

**Housekeeping:** `.worktrees/` holds about 20 run-of-record worktrees from this
phase. Their logs are gitignored.

## Earlier: phase 16 specified as a sub-spec (2026-09-30)

`/implement-spec phase 16` found the phase unclear rather than long, so it is now
specified in `spec/phases/16-recovery.md`. It splits into 16a, the sampler and the
M0 reference, and 16b, recovery on Core A′. §12 2026-09-30 records the decisions:
- **Block 1 is gradient-free on the published model**, with a prior on the forward
  constants only. 14c's sampler model is off the sampling path, and the promise
  that phase 16's coverage tests 14c.5's GTP mismatch is retired.
- **The path update is conditional SMC over 60 s windows**, with exact per-gene
  transcript bridges. The weight keeps the transition probabilities, because each
  particle has its own rebuilt rates. On the jump clock the rates change at
  60m − 1 s, because `handshake_step!` rebuilds before the jump step. 16a.7
  chooses between PG, PGAS and truncated PGAS.
- **Phase 16 is capped at 50k CPU-h, with 16a at 5k.** §8 now says so. The
  projection is about 54k to 89k CPU-h per full-scale posterior for PG, and about
  1.9M for full PGAS, so the cap cannot fund one. 16a.11 measures the real cost,
  sets K1's bound and reopens the budget. A verdict the cap forces is labelled
  budget-bound in T3.
- **K2 keeps its 1,000 cells** through an 800-cell extension. **K7 gets task
  16b.6.**

The first draft failed `/check-PR` (DO NOT MERGE). It dropped the bridge's
transition probability from the particle weights, assumed rebuilds sit on the
save points, left fields out of the particle state, and put priors on the derived
reverse constants. It also never drew σ in SBC truths, omitted the rounding carry
from the prediction, and left §8 saying compute is unconstrained. All of that is
revised on the branch, and the review is being re-run.

Still ⚠️ DRAFT in the sub-spec: the update-rate threshold (10%), M0's genes (ptsG
and GAPD) and cell count (50), the 16b priority order, keeping `M_lac__L_e`, and
K7's sink form.

Next: merge #80 on a clean `/check-PR`, then 16a on your go-ahead, starting with
16a.1 (path replay and snapshots).

## Earlier: 14c.5 closed, and phase 15 under way (2026-09-29)

**14c.5 is closed, with its coupled half failed.** Two amendments (§12,
2026-09-29):
- **The decoupled half is gated on the difference of ensemble means.** The
  per-seed ratio reads high on a true null: the published model against itself
  gives GTP +88% (z = 16.8). The gate is `|d| + 2·SE ≤ max(R, 1%)`, where R
  is the 200-cell dataset's resolution. 5,000 seeds, about 90 CPU-h (job
  17671709). **50 of 50 observables pass**; the worst sits at 0.53 of its
  tolerance.
- **The coupled half fails**, at 3.75% of max(pool, 500) on GTP against 1%.
  51 of 5,000 seeds exceed 1%, all GTP, and in all of them the sampler model is
  higher. **Continuous pools cause it, not the smoothed drain.** A 2×2 on the
  four worst seeds (job 17695360) shows the clamp with continuous pools
  reproduces the sampler model to within 0.25 particles, decoupling included,
  while the smoothed drain alone stays within one particle and does not decouple
  over that window. The gap builds during runs of clipped GTP drains, at 3 to 7
  particles per 10 s. It is consistent with faster regeneration from GDP when
  pools are fractional, but fluxes were not recorded and the mechanism is not
  pinned down. You
  chose to record the failure and carry it as a measured cost. It is now in the
  `:continuous` rounding policy's driver label. Phase 16's coverage is the
  backstop.
- **A first attribution to the smoothing was wrong,** and /check-PR on #77
  caught it. Under either clip rule `pool − deficit` evolves identically, so the
  smoothing's residue cannot add up across clips.

**Phase 15, built on `phase-15-observables`** (all nine tasks met; #78).
The spec's §11 phase 15 block has the numbers. §12 2026-09-29 (phase 15
planning) records three decisions. 15.8's Jacobian is a noise-weighted
ensemble sensitivity, gated on rank against a split-half noise floor. 15.6 is
the same matrix. The panel is chosen by that audit over D11's six, less check
1b's exclusions and the conserved `M_trna_c`. F2 ranks it but does not select.
- **15.8:** rank 6 of 6 over 1,470 seeds (job 17704779): smallest singular
  value 119 against a floor of 72.3. K6 does not fire. No polymerase ridge is
  seen. The planning entry expected at most a partial one, since the 14 fixed
  promoters anchor the scale; that explanation is untested.
- **15.7:** 200 cells at a truth drawn with `Xoshiro(1507)` (job 17703841).
  The panel is 17 metabolites at σ = 0.1, floored at one particle, with t = 0
  left out, plus 17 exact transcript counts. `dev/data/corea_dataset_15/meta.md`
  is tracked. `observations.tsv` is regenerable and ignored, SHA-256
  `5e6382da…`.
- **The #78 review changed the panel** (§12, phase 15 planning):
  - The polymerase direction no longer counts as a target, which drops `M_pyr_c`.
  - `M_trna_c` is dropped as `M_trna_chg_c`'s conserved partner.
  - F2 ranks the panel but does not select it.
  - The Core A′ observables got their own docs page, because the modules page
    passed Documenter's 200 KiB limit.
- **15.4:** check 9 covers σ in 275 of 300 datasets.
- **Open for phase 16:** `M_lac__L_e` is in the panel, but its scale rests on
  our asserted volume ratio, so decide whether to keep it. The sensitivity run
  was sized to the 250 CPU-h cap and completed (248.3 CPU-h), with the sixth
  singular value 1.65× the floor, not 3×. Transcripts are exact counts in the
  data; score them by D10's exact conditional, not the Poisson modality. Build
  phase 16's metabolite `Modality` with `floor = 1.0`, as the data was, not the
  1e-12 default.

Merged as #78 (/check-PR: MERGE AFTER FIXES, then fixed and re-reviewed; suite 28,396/28,396, job 17710278). Next: Then phase 16, which starts with M0
(16.1) and the path-update choice (16.2). Housekeeping:
`.worktrees/{agree14c5,suite14c5,sens15,ds15}` hold runs of record, and all
their results are committed.

## Earlier: phase 14c, the smoothed drain and a Haldane-consistent prior (2026-09-28)

Six tasks are met. 14c.5 is met for its coupled half and 20 of 50 observables,
and open for the other 30 (below). Spec §11's 14c block has the numbers.
Three amendments were approved this session (§12, all 2026-09-28):
- **Planning.** The equilibrium constant a draw keeps is the one the nominal
  Modes imply. Upstream's own equilibrium-constant rows disagree by more than
  1% on 9 of 15 reactions, by up to 1.6e4 on TPI, all among the ten where a Mode
  departs from its unconstrained geometric mean (the tenth, PFK, is off 0.78%). The smoothing width is one particle,
  and 14c.5's threshold is D10's 1% with a 500-particle floor.
- **Rounding breaks the gradient too.** Fractional carry writes every debited
  pool back as whole particles, so the ODE state is a step function of every
  parameter. The **sampler model** is now `build_corea(; COREA_SAMPLER...)`:
  the smoothed drain plus a new `:continuous` rounding policy (task 14c.7).
  The published model, `build_corea()`, generates data.
- **14c.5's gate splits at the first flipped event.** Continuous pools nudge
  the rebuild enough to flip a stochastic event now and then, after which
  paired seeds are Monte Carlo. The gate is every paired difference within 1%
  while jump states match, plus the end-of-cycle mean over 100 seeds, with an
  SE above 1% reported as unresolved.

Results:
- **K5's prior half, rescored over D11's six, fires** at 81.5%. Only 4.0% of
  draws are starved, so the draws sit near the kink, where smoothing matters.
- **Haldane-consistent broad census:** 70.5% clip, against 73.0% in 14b, with
  overlapping intervals. The all-draw median per-drain fraction (0.653 to
  0.271) only tracks the starved count crossing 100; starved draws clip alike
  (0.969 against 0.957). No detectable effect at n = 200 (starved difference
  95% CI about −5 to +14 points).
- **Loosening the GTP branch** moves the clipping to `tRNA_translat`
  rather than removing it.
- **14c.5, partly open:** the coupled half passes (largest 0.763%). The
  end-of-cycle half resolves 20 of 50, and none fails. It cannot decide the
  other 30, whose SE exceeds 1%, and some gate means sit up to 2.3 SE out,
  skewed upward by the per-seed ratio. A symmetric diagnostic, the difference
  of ensemble means, finds nothing beyond |z| = 1.72. The control decoupled 3
  of 100 pairs against 47, so it is not a null for that half. §12
  2026-09-29 records it: 15.7 and 15.8 keep waiting until the open half is
  closed, by more seeds or a statistic without the skew. **That choice is the
  next decision**, and it needs your call.
- **14c.7:** on the assembled model the sampler's slope jump across a clip
  falls with the spacing; the clamp's stays at 0.915.

Also fixed: `record_clips!` now reads each debit's `clipped` flag (the census
predicate), which closes the #72 review's should-fix on `deficit > 0`.

Housekeeping: home hit its 20 GiB quota mid-session and Slurm jobs died on
compile-cache writes. `~/.cache/pip` and uv's cache were cleared (about 18.2
GiB left in use). Worktrees under `.worktrees/` (`census14c`, `smooth14c7`,
`smooth14c8`, `suite14c2`, `control14c`, `suite14c3`) hold the Slurm runs of record and can go once the
PR merges.

Suite: 28,290/28,290 at `c2e1aac` (Slurm job 17653728), after /check-PR's fixes.
**Merged as #75 on 2026-09-29** (/check-PR: MERGE AFTER FIXES, then fixed and
re-reviewed; the advisory formatter job is cancelled on every recent branch). Then phase 15,
whose tasks 15.2 (truths drawn with `draw_parameters`), 15.7 and 15.8 were
waiting on 14c.

## Earlier: K5's response, approved as an amendment (2026-09-28)

`spec-k5-decision` adds §12 2026-09-28 "K5 fired", **approved
2026-09-28**, plus a new phase 14c, a §9 question and annotations on 15.2, 15.8
and 16.3. It decides:
- **Smooth every consumer counter** and validate the smoothed model against the
  clipped one. The published-parameter half of K5 binds on its own.
- **Rescore K5's prior half over D11's six targets.** 14b's broad census stays
  on record as the stress result.
- **Draw kinetic constants Haldane-consistently.** Each reverse constant is
  derived through the published equilibrium constant.
- **Let most of phase 15 start alongside 14c.**

The census has three findings the verdict alone hides:
- **The GTP clamp is upstream's.** It is at `Minimal_Cell/CME_ODE/program/in_out.py:199`.
  Upstream keeps no run logs, so its clip rate is unknown.
- **The prior draws that clip are mostly starved cells.** The median per-drain
  fraction is 0.653, and `GTP_translat` clips at a median of 5,824 of 6,300 drains.
- **The broad draws break Haldane.**

Left for 14c's planning: the smoothing width and 14c.5's agreement threshold.

Next: merge the amendment's PR, then plan phase 14c: fix the smoothing width
and 14c.5's agreement threshold first. Phase 15's free tasks (15.1, 15.3 to
15.6, 15.9) can run alongside. Housekeeping as below.

## Earlier: `/check-PR` on #72, and its blockers fixed (2026-09-28)

The review found four blockers, all now fixed on the branch (§12 2026-09-28):
- **Docs CI failed.** `control_analysis.jl`'s 8 exports were on no docs page.
  It is now on the Core A′ modules page. Its derivation docstring had been a
  free-floating string, which Julia discards, so it now sits on `ControlProblem`.
- **Check 8's sums cannot see the derivatives.** At a steady state they hold
  for any Jacobian once the multipliers cover every reaction. The new
  `assert_derivatives` compares each coefficient with steady states re-solved
  at `ln α = ±1e-4`: 2.5e-9 over all 24 multipliers (job 17620810). Its
  mutation swaps two columns, which keeps the sums. The coefficients were
  right all along.
- **§12 G's "excludes too readily" was unfounded.** The frozen channels feed
  phospho-PtsG and drain PEP deterministically, which pulls the band's centre
  toward the reference. The direction is unknown, so those two pools are not
  certified for phase 15. The wording is corrected; no number changed.
- **The 14b Slurm logs went to directories a fresh clone lacks.** They now go
  to `dev/scripts/`, and the intermediate directories are gitignored.

Suite at `179085b`: Slurm job **17620809**, **27,655/27,655** (the five new
tests are check 8's derivative half). CI's Documentation build passes.

**Not fixed, from the same review (should-fix):**
- Check 1b reports only excursion, which bounds mean bias, not spread. The
  saved run gives median bias −0.9/−0.3/−0.1% and relative half-widths
  25/18/14% (ptsG-P/PEP/2PG). The spec's D8 row "bounded by check 1b" overclaims.
- Task 9.9's scan crosses the target flux three times, and the 13.1% is from
  the first crossing.
- The census's independent prior draws break each reaction's Haldane
  relation (Keq ×5–40 at 1σ). That is faithful to the inference prior, but it
  matters for phase 15's D8 truth draws. The spec does not record it.
- `record_clips!` counts any deficit > 0, unlike `clipping_census`'s
  tolerance. Under `:smoothed` that reports every drain.
- `replay` hard-codes a 1 s step, merge-band has no provenance check, and
  `total_response` is unused.

Next: decide what K5 firing means for phases 15 to 17 before starting 15
(§8 K5 wants the smoothed model built and validated against the clipped one).
Settle the prior's Haldane problem at the same time, since D8 draws phase 15's
truths from it. Housekeeping: `scancel 17549507` (the dead merge-band), and
the scratchpad worktrees (`wt14b*`, `pr72`, `landed`) and `.worktrees/phase-6`
and `phase-7` can go.

## Earlier: phase 14b, the derivative, ensemble and census checks (2026-09-26)

Phases 13a (#66), 13b (#68) and 14a (#70) merged without handoff entries.
Their records are spec §11's Done blocks and §12. Phase 14b's results are in
spec §11's 14b block. Its run of record is
`dev/scripts/corea_validation_14b_result.md` (every section at `ebe9e9d`), and
check 7's census is `dev/scripts/corea_census_result.md` (`7e3c1c9`). Suite:
Slurm job **17558897**, **27,650/27,650**.

- **Check 1b's Langevin double had a mass-creating clamp** (§12, 2026-09-26
  G). The first band run (job 17549506) crashed on one of 20 tasks. Every
  trajectory had lost its energy charge, because clamping noisy near-empty
  pools (GMP, phospho-EI) at zero injected guanylate and carriers. The fix
  partitions the channels: a channel carries noise only while every species it
  moves holds at least 10 particles. Clamps are booked, and each moiety's drift
  is reported and tested against the booked amount.
- **Check 1b passes.** The reference stays inside the 90% band on all three
  cross-checked pools, and halving enolase leaves it by 4.5 to 7.2. The bands
  are narrower than the truth, since frozen channels carry no noise.
- **K5 fires, and is recorded rather than gated.** Deficits are carried on 10
  of 10 seeds at published parameters, and 73% of 200 prior draws clip. §8 K5
  says the smoothed model must be built and validated before any posterior.
  **That decision is open.**
- **F5 misses on fold change.** The median is 1.614 against [1.7, 2.3], and
  the slope against length is positive. Transcripts pass (Spearman 0.850, 16
  of 17 within 2×).
- **Check 8** holds to 3.6e-14. **Check 6**'s fractional growth is 1.0382.
  Task 9.9's ATP/ADP differs 13.1% between lumpings at matched flux.

Next: /check-PR on #72, fix what it finds, merge, then the spec-landed PR.
Then decide what K5 firing means for phases 15 to 17 before starting 15.
Housekeeping: job 17549507 (the dead merge-band) needs `scancel`. The
scratchpad worktrees (`wt14b*`) and the `.worktrees/phase-6` and `phase-7`
checkouts can go.

## Earlier: phase 11, translation (2026-09-24)

`CoreATranslation` (`src/organisms/coreA/translation.jl`) has 17 translation
jumps at `k_tl_g · mRNA_g` and one ptsG translocation. It publishes the 17
`P_<locus>` counts. Suite: Slurm job **17131233** at `9cd7b66`, **27,305
passed, 0 failed, 0 broken**, 9m40.8s (2,987 on the merged 11a tree). Diagnostics: job
**17131232**, `dev/scripts/translation_diagnostics_result.md`.

- **The metabolic modules' nominal enzyme concentrations are superseded by
  live counts.** In `:translated` mode their 15 slots are filled at every
  handshake from translation's 13 enzyme counts. The nominal mode stays for
  standalone runs only. The four PTS carriers are credited by producer
  counters (ptsG at translocation).
- **Two choices, approved and recorded** (§12, 2026-09-24 A, B):
  - Each tRNA term reads the lumped pool's per-amino-acid share,
    [M_trna_chg_c]/20.
  - The law is the restart law throughout: riboKcat 12, riboKd 1e-3.
- **Results:**
  - The charged-pool elasticity is **0.091**, about 1.9× transcription's.
  - The fold-change median is **1.691** jump-only, with the constants held at
    the nominal pool. There it is neither the charging step nor the ribosome
    constant, and missing replication is the untested candidate.
  - In the full hybrid the median is **1.497**. There the charged pool
    empties at some rebuild instants, the constants then drop about 20×, and charging
    plausibly contributes. The split is unmeasured; it needs a hybrid rerun
    with the constants frozen or a 6 s rebuild (§12 E, F).
  - 0.25 mM clears check 7 (0 clips per cycle) as well as 1b.
- **Early warnings from the first full seven-module cycle** (§12 E):
  - GTP sits at zero from 44 s until task 13.10 credits GDP.
  - The tRNA counter clips on 911 drains as ATP falls to about 0.44 mM
    (R2/K5, annotated on 14.8).
  - The cycle takes 17.9 s after an 80 s compile, against K1's roughly 10 s
    (R7, annotated on 13.7).
- **A test file that compiles for minutes.** `full_models()` in
  `test/test_corea_translation.jl` builds all seven modules. Its first build
  compiles for about 6 minutes on the login node, so the phase's tests take
  about 8 minutes locally. It is built once per test and reused.

Next: phase 13, assembly. 13.9 (chemostat credits) and 13.10 (per-product
counters) come first, because no assembled run means anything for guanylate
without 13.10.

## Earlier: phase 11a, catalytic edges on jump-owned protein counts (2026-09-23)

Phase 11 could not be built as the spec described it, so this phase lands the
framework half first, per R15 (§12, 2026-09-23, "phase 11 cannot be built as
written"). Suite after the `/check-PR` fixes: Slurm job **17127107** at
`5e25125`, **2985 passed, 0 failed, 0 broken** (17057406 at `336e504` gave 2976
before them).

- **A `CatalyticEdge` may now name a non-registry protein count**
  (`src/resolver.jl`). Every other kind still needs a registry species, and
  the driver still requires a jump module to own the count.
- **`CentralGlycolysis(enzymes = :translated)`** and
  **`NucleotideRecycling(enzymes = :translated)`** turn their enzyme
  concentrations into free `enz_R_*` slots, filled from `P_<locus>` counts by
  catalytic edges. There are 13 counts behind 15 slots, because PGK/PGK3 and
  PYK/PYK3 share genes. The default `:nominal` mode is phases 6 and 8 unchanged,
  bitwise.
- **The PTS carriers take new protein by producer counter,** not by catalytic
  edge. Their volume edge stays with `PtsTransport`. The path already worked,
  and is now pinned by a test.
- **Decisions phase 11 inherits** (§12, same entry):
  - Residues exclude the stop codon, so the spot lengths are 745/573/154/89.
  - There is no protein degradation, because `ptnDegRate` is dead upstream.
  - `ATP_transloc` must be declared or recorded as omitted.
  - `riboKcat` is 12 in the files that run and 10 elsewhere. Record which one is
    used.
  - The GTP counter's GDP and Pi products wait on task 13.10.
- **Driver-written slots are still sampled in a hybrid build.** The new
  `enz_*` slots are free parameters the driver overwrites, so a sampler's draw
  is discarded. That is the existing `driver_written_params` caveat, which the
  spec assigns to the inference phases 15 to 17 and explicitly not to task
  13.3.
- **A build with no jump block now refuses any `CatalyticEdge`**
  (`_refuse_inert_catalytic`, `src/orchestrator.jl`). Without it the two
  translated modules built alone as a plain ODEProblem, and their 15 slots were
  sampled and never filled. The `/check-PR` review of #62 caught it.
- **CI runs again.** The repo went public on 2026-09-18, and PR #60 and #62
  both ran checks. Slurm job ids stay the evidence for quoted numbers.

Next: phase 11, translation proper. It owns 13 `P_<locus>` counts plus ptsG,
ptsI, ptsH and Crr. The four carriers are credited through producer counters.
Compose it with the two metabolic modules in `:translated` mode.

## Earlier: phase 12, transcript decay (2026-09-23)

`CoreATranscriptDecay` (`src/organisms/coreA/transcript_decay.jl`): seventeen
first-order jumps at `krnadeg / n_g`, with one free parameter, `krnadeg` =
3.5044, which is a D11 target. Each firing decrements a transcript it does not
own, through `written_states`. It returns its four monomers to NMP counters and
accrues one `ATP_mRNAdeg` per nucleotide. Suite: Slurm job **17023839** at
`a6b7abd`, **2703 passed, 0 failed, 1 broken**, 5m20 (up from 2580). The 123
added tests are all this phase's.

- **The acceptance number was wrong, and the spec now says so** (§12,
  2026-09-23 A). Decay returns **61,219** GMP per cycle (analytic 61,531)
  against a 39,806-particle guanylate pool, a ratio of **1.54**, not the
  scoping note's ~24,000 (60%). Nothing reproduces the note's figure. The
  larger leak makes the case for GK1 stronger.
- **CMP and UMP credit the CTP and UTP chemostats** (§12, 2026-09-23 B),
  because the registry has no CMP or UMP species. This is labelled ours.
  Task 13.9 is widened: its ownerless path must take decay's credits too, and
  a pinned throw in `test/test_corea_transcript_decay.jl` waits for it.
- **`ATP_mRNAdeg`'s ADP and Pi are not credited yet.** Task 13.10 is widened
  to cover them. Until then adenylate loses one ATP per decayed nucleotide,
  and the executed-credit test asserts that loss.
- **The AMP and GMP credits are shown executing** in a hybrid with
  recycling, through a `TranscriptSource` double that stands in for
  transcription while its CTP/UTP counters cannot build.
- **Monomer closure is exact.** Polymerised plus initial stock equals
  returned plus final stock, to zero, per moiety.
- `ToyTranscriptDecay` is kept for phase 10's standalone calibration check,
  as the 2026-09-10 amendment said. Its constant is pinned equal to this
  module's.

Next: phase 11 (translation). Phase 9 (#59) landed alongside this one, so
translation's rate constant can read the live charged pool rather than a
double.

## Earlier: phase 9, lumped tRNA charging (2026-09-23)

`TrnaCharging` (`src/organisms/coreA/trna_charging.jl`) is the fourth ODE
module. It runs `M_trna_c + ATP -> M_trna_chg_c + AMP + PPi` at
`k_chg·[trna]·[ATP]`, owns the tRNA pair, and contributes to ATP, AMP and PPi
through three currency edges. Full suite after merging phase 10b: Slurm job
**17047990** at `d42d74f`, **2,675 pass, 0 broken**. No skips are left: phase 9
executes 8.5's four-module check, and 10b executes 10.7. The diagnostics artefact
is from job **17044321**.

- **Phase 8's `ChargingDrain` is superseded for composed runs** by
  `TrnaCharging` plus `TranslationDemand` (`test/trna_test_models.jl`). It is
  kept only for phase 8's standalone checks, whose recorded numbers belong to it.
- **Amendments, all in §12 under 2026-09-23.**
  - D14 gains a nominal charged fraction. The defaults are 0.25 mM at 0.8
    charged, recalled rather than cited, and each **still needs a source**.
    9.7's flux check becomes a drift (−0.89%).
  - A small moiety that is bitwise zero per evaluation may assert the `tol_C`
    ladder, provided the ladder ends at the pinned tolerances and every rung
    run is reported from Slurm.
  - 9.8's check 7 half is deferred to 11.7.
  - 9.9 was rematched on flux. It answers the kinase traffic (548/s vs 0)
    but **not** the ATP/ADP question, because phase 8's glycolytic double pins
    ADP. That half is carried to task 14.9.
- **Roundoff ladders depend on the machine.** Quote them from Slurm, not the
  login node, which is how the first draft of the §12 entry went wrong.
- **Open for phase 11:** task 11.7's clipping census decides whether 0.25 mM
  buffers enough; it holds 7.23 s of demand. Check 1b needs at least
  ≈ 0.124 mM.

## Earlier: phase 10b, the 2026-09-22 review fixes (2026-09-23)

Phase 10b fixes the review findings that §12's 2026-09-23 entry assigned to
it, one commit per task, plus three commits of `/check-PR` fixes. Suite:
Slurm job **17021441** at `b04d467`, **2580 passed, 0 failed, 1 broken**,
4m56.0s (up from 2513 and 2 broken; 17019818 at `f611345`, before the
review fixes, gave 2577).
The one broken test left was phase 8's `@test_skip`, which waited on phase 9;
phase 9 (#59) executes it.

- **10b.1 (E).** `abc_smc` now returns the tolerance its final population
  was accepted under, not the next one. `n_populations = 1` is refused:
  population 1 is the unfiltered prior.
- **10b.2 (D).** Shared priors are compared by family and parameters, not
  by type.
- **10b.3 (C).** A named peer must integrate the species or declare the
  opposite side of the crossing. No Core A′ module names a peer, so none
  changed.
- **10b.4 (F).** `iterative_infer` throws on an empty boundary before any
  sampling.
- **10b.5 (H).** Transcription's `states`, `reactions` and
  `counter_drains` now follow the configured counters. Before, the
  reactions wrote five fixed positions, which the review did not mention.
  `reduction_notes` follows `base_mapping`.
- **10b.6 (H).** The 10.7 skip is now an executed check against phases 6,
  7 and 8. All seventeen loci agree.
- **Review fixes.** Prior comparison is now plain `isequal`, because a
  `nameof`/`params` fallback let `truncated(Normal)` and
  `truncated(LogNormal)` agree. A transcription counter charged against the
  wrong pool is refused. The peer rule is recorded in the edge and
  resolver docstrings.

Still open from the review: A and B (tasks 13.9 and 13.10) and G (15.9).
The integration suite stays parked, so the ABC and boundary changes are
covered only by the unit tests above.

## Earlier: a hygiene pass, not a phase (2026-09-18)

No spec phase moved. Phase 10 is merged (#51), phase 8 is merged (#52), and
**phase 9 — lumped tRNA charging — is still `_not started_`**, which the next
session should confirm is deliberate: spec §11 says phase 11 wants phase 9
landed and can otherwise only proceed on a double.

### Why CI stopped running

The org's free Actions quota (2000 min/month, shared across MACSYS-CoE, of
which InferCell is the only active repo) was exhausted on 2026-09-17.
Measured from per-job wall clock: August 1320 min, September 2048 min.
September's split — **Integration 1192 min**, Test 432, Format 357,
Documentation 67.

The Integration workflow was the whole problem, and it had never once
worked: across its entire life, **44 runs cancelled at the 90-minute
ceiling, 4 failed, 0 completed**. It triggered on every push to `main`, so
each merge spent ~90 minutes to produce nothing.

It is now **parked** — no workflow at all. Not because GitHub was too small:
Slurm job `16617632` ran the suite on a dedicated core with a 6-hour
walltime and hit the wall (`TIMEOUT` at 06:00:01, no test output). The suite
is serial and CPU-bound — order 10^5 SSA solves per ABC run, and
`test_sequential_inference.jl` does two. The tests stay gated off in
`runtests.jl`; `test/run_integration.slurm` stays so the work is
recoverable. Both say plainly that they do not finish.

**Nothing in that suite has ever been verified.** Its
`conditioned posteriors tighter than unconditioned` testset — the boundary
protocol's headline claim — asserted `cond_var < uncond_var * 5.0`, which
passes when conditioning makes the posterior five times *wider*. It now
asserts the real direction, and carries a NOT VERIFIED note. Treat any claim
resting on these tests as unchecked.

Quota note: the reset is monthly, so CI stays red until **2026-10-01**
regardless. Making the repo public removes the constraint permanently
(Actions is free for public repos) and unblocks Pages.

### Docs moved to Documenter.jl

`docs-migrate-to-documenter` (`457912a`). The docstrings were already
Documenter-flavoured — `@ref` appears 148 times across 20 of 24 source files
— and MkDocs rendered none of it, because the API pages were hand-written
and drifted. Content now lives under `docs/src/`; pages keep their prose and
splice live docstrings via `@autodocs` scoped per source file, so new
exports appear automatically. `checkdocs = :exports` fails the build on an
undocumented export.

`docs/handoff.md` sits outside `docs/src/` and is therefore excluded from
the build for free — CLAUDE.md's pointer at it still works.

Turning the 148 `@ref`s on found 13 undocumented exports. Five were the
Julia gotcha where one docstring covers a pair and attaches only to the
first binding (`is_producer`, `product_terms`, `rate_param`,
`chemostat_species`, `n_chemostats`), now fixed with
`@doc (@doc first) second`. Seven were constants with `#` comments.
`SpeciesEntry`'s field list moved from the page into its docstring.

Verified: `julia --project=docs docs/make.jl` exits 0, 15 pages, one warning
(Documenter declining to deploy locally). Unit suite green on `457912a` —
Slurm `16617643`, **2513 pass / 2 broken / 4m36.8s**.

`docs/Manifest.toml` is untracked on purpose; CI resolves fresh.

### Local gotcha worth knowing

The cluster module is Julia **1.10.5** only, and its loader fails on the
newer package versions a fresh `docs/` resolve picks up — a weak-dependency
extension trigger on `SparseArrays`. The local docs env is pinned to the
committed root manifest's versions to get a build. CI uses `setup-julia` at
`1.10` (a current 1.10.x) and should not hit it, but that is **unverified**,
and cannot be verified until the quota resets.

### Process note

A Slurm run was invalidated mid-flight by switching branches in the working
tree — `Pkg.test()` `include`s test files as it goes, so the job silently
read the other branch's versions. **Use a worktree when a Slurm job is
reading the repo.** `.worktrees/ci-verify` was added for exactly this and
can be removed once these branches land.

### Next steps

1. Open and merge `ci-retire-integration-from-pr-path` and
   `docs-migrate-to-documenter`. Expect three instantly-red checks on each
   until 2026-10-01; they carry no information about the diffs.
2. Decide on repo visibility. Public fixes the quota permanently and
   unblocks Pages. **Two blockers first:** the repo has no `LICENSE` file,
   and `src/organisms/coreA/data/` vendors derived extracts from
   `Luthey-Schulten-Lab/Minimal_Cell`, which is public but unlicensed and so
   grants no redistribution rights. Worth an email upstream.
3. Then phase 9, or confirm skipping it is deliberate.

### Parked, deliberately

- Reviving the integration suite. It is a piece of work, not a re-enable:
  the ABC-SMC configuration has to come down far enough to run in minutes,
  and what each testset claims has to be settled before numbers are picked.
- A simplification pass. `src/handshake.jl` is 2013 lines carrying five
  responsibilities (constants, exchange types, three large lowering
  functions, stepping, reporting) and is the one file that has clearly
  outgrown itself. Everything else is proportionate.
- Julia performance work. There is not a single benchmark in the repo, so
  any optimisation would be guesswork. The cheap prerequisite is one
  benchmark on `handshake_step!` and the 60 s rebuild, before phases 11–17
  land and before phase 16's sampling makes speed bite.

---

## Earlier: phase 10, transcription

**Session date:** 2026-09-17 (phase 10 written 2026-09-10, rebased and
reviewed 2026-09-17)
**Branch:** `phase-10-transcription`

## Earlier: phase 10, transcription (2026-09-10)

**What it is.** The first Core A′ module in the stochastic block: seventeen
genes, one constitutive transcription reaction each, 22 states (17 transcripts,
5 cost counters), none of them registry species. It owns no registry state,
declares eleven edges with every peer unnamed, and composes and runs alone. It
vendors its data extract under `src/organisms/coreA/data/`, the convention
phases 6, 7 and 8 landed first — the branch was written beside them and rebased
onto them afterwards.

**The rate law reproduces the spec's numbers exactly, which is the main
evidence anything is wired right.** The seventeen constants span 1.2579e-3 to
8.2909e-3 per second against the Done-when's 1.26e-3 to 8.29e-3, and the
elasticity to all four nucleotide pools spans 0.043742 to 0.050579 against
0.044 to 0.051. Neither number was tuned; both fall out of the published
formula at the balanced concentrations once the extract is right.

**Four decisions that are not derivable from the goal.**

| Decision | Why |
|---|---|
| The transcript-decay double is an acceptance criterion, not scaffolding | Phase 12 owns decay. With no consumer the counts only accumulate and every gene's time-averaged count is an order of magnitude high, so task 10.8's calibration check would be vacuous rather than weak. Same shape as phase 8.6's charging drain and phase 9.5's translation demand. It uses the published per-gene law, derivable from the extract's own length column, so it introduces no upstream data the phase had not already vendored |
| Promoter strengths are free parameters; the rate constants are the rebuilt ones | The seventeen promoter strengths are what D9 says transcript counts identify. The rate constants are derived, and the driver overwrites them at every refresh — so `rate_constants` reads the strengths from `p` and never the slots it fills, which would compound their own previous values |
| The polymerase globals are fixed | D13: the published stochastic block is a star in which ~19 scalars set all 455 rate constants, and this module inherits its hub. A free `rnaPolKcat` is a ridge through all seventeen constants at once, which is exactly the ridge D11 rejects it for |
| The four nucleotide concentrations are held on the struct *as well as* declared | A fixed parameter does not reach the composed parameter vector, so it cannot be read from `p` inside the rate law. Declaring them keeps the provenance report honest; holding them keeps a standalone run self-consistent with the pool owner before any driver exists |

**Two things the numbers said that the spec did not.** Both are §12 amendments
dated 2026-09-10.

The first is worth carrying. **Design D9's predicted steady-state band of 0.44
to 2.87 copies was computed from a constant the published model never uses.**
`MinCell_CMEODE.py` defines `rnaDegRate = 0.00578/2` at line 295 and it appears
nowhere else — not in that file, not in `MinCell_restart.py`. The reaction the
model actually adds is `DegradationRate(rnaMetID, rnasequence)` at line 444,
which is per-gene: one catalytic constant over transcript length. At the law
that runs, predicted counts span 0.332 to 2.406 against measured 0.292 to
2.178, and **sixteen of seventeen** genes agree within a factor of two rather
than all seventeen. This is the same trap as D2's cross-file ambiguity and D3's
first-minute setup constants — a number that looks corroborated because it is
written down, and is not what executes. Worth assuming the next such number is
the same until checked.

The outlier is **FBA, `JCVISYN3A_0131`, at 3.67×**, and it is not an extract
error: 775 copies matches the scoping note's own table and 0.3469 matches
`mRNA_counts.csv` line 110. Abundant protein, rare transcript — a disagreement
between two measurements, which is what an out-of-sample check is for. The
Done-when now states §3's bound, Spearman ≥ 0.7 and a factor of two for at
least fifteen of seventeen, which §3 already said and phase 10 contradicted.

The second: **the extract needs five upstream files, not the three design D8
names.** Length and base counts come from `syn3A.gb` alone, but that record
carries no AOE protein ids at all — `grep -c AOE` returns 0 against `syn2.gb`'s
454 — so the copy number runs locus → `MMSYN1_xxxx` →
`Syn3A_annotation_compilation.xlsx` → `JCVSYN2_xxxxx` → `syn2.gb`
`/protein_id` → `proteomics.xlsx`. It also carries a `!First2` column D8 omits,
because the rate law reads the first two bases' concentrations as `C₁` and `C₂`.

**A trap this phase walked into, recorded so the next one does not.** The
`!First2` column was added *after* the extract was first committed, and the
Slurm suite reads the working tree rather than `HEAD` — so the tests passed
while the committed extract, generator and README disagreed with each other.
`git status` on the data directory alone hid it, because the generator's change
was outside that path. The four commits were rebuilt. **Check `git status` with
no path filter before trusting a green suite**, and remember that a Slurm run
proves the working tree, not the commit.

**What this leaves for later phases.** Phase 11 reads the seventeen transcripts
as peer states and needs the same loci and the same extract keying. Phase 12
writes them through `written_states`, needs the `!Length` column for its own
decay law, and supersedes this phase's double for composed runs. Phase 8's
phosphate closure must see transcription's pyrophosphate — four counters' worth
— which the scoping note's PPA argument attributed to charging alone. Phase 15's
observable design inherits the proteomics circularity, which `reduction_notes`
names against all seventeen parameters.

**Channel 4's gain, for wave 3 to size its expectations against.** The
nucleotide-dependent term is about 4.5% of the rate constant's denominator and
transcript length is the rest, so the only ODE→stochastic channel in Core A′ is
live, bidirectional and weak: 0.044 to 0.051 to all four pools together.
Correcting the base mapping roughly halves the GTP half of it — 0.0079 to
0.0117 corrected against 0.0156 to 0.0196 published, a per-gene ratio spanning
1.53 to 2.45 with a median of 1.9, which is D4's factor measured rather than
argued.

**Also worth knowing.** Task 10.7's cross-check against the metabolic modules'
copy numbers is a skipped test naming phases 6 and 7 — the second `@test_skip`
in the repo, after phase 8's in `test_corea_nucleotide_recycling.jl`. And the first full-suite run
returned one failure in `test_bursty_gene_expression.jl:50`, an unseeded
500-sample Monte Carlo test whose 0.05 threshold sits at 2.48σ and so fails
about 1.3% of runs on any branch; the rerun was clean. It is pre-existing and
untouched, and it will keep doing this until someone seeds it.

**Suite.** Job 16614893 on the rebased tree, **2513 passed, 0 failed, 2
broken** in 4m40.4s, against 2265 before the phase. The pre-rebase run — job
16373862, 1708/1708 against a 1468 base — was measured on a tree without
phases 6, 7 and 8 and does not describe what merges. Both progress figures
rebuilt, with phase 10 parsed at 8/8 and phase 8 now reading as merged.

**Next.** Phases 6, 7 and 8 — the ODE-track fan-out this branch ran beside —
have since landed (#50, #49, #52), and this branch is rebased onto them; phase 9
depends on 8; phases 11 and 12 depend on this one.

---

## Previous: phase 8, nucleotide recycling (2026-09-11)

**The third Core A′ module, and the one that closes the energy moieties.** Five
reactions — PGK3 and PYK3, which make GTP a live product of glycolysis, and
ADK1, PPA and GK1, which close a moiety — owning the eight pools every other
module routes energy through. Phases 6 (#50) and 7 (#49) landed while this was
in flight and it was rebased onto them, so it inherits the vendored-extract
layout under `src/organisms/coreA/data/`, the conservation-check conventions and
the mutation-test pattern rather than creating them. With phases 6, 7 and 8
composed, `resolve_coupling` closes every species but `M_trna_c` and
`M_trna_chg_c` — which is phase 9.

**Measured, not asserted** (`dev/scripts/full_cycle_recycling_result.md`, Slurm
job 16410838, commit f6ad54f):

| What | Measured |
|---|---|
| all five reactions, full cycle | adenylate residual **5.68e-14 mM**, guanylate **7.26e-14 mM**, against single-run integrator bounds of 4.17e-8 and 2.28e-8 mM |
| ATP | never below **3.491551 mM** (initial 3.6529) |
| pyrophosphate | settles at **0.369718 mM**, moving 1.72e-15 mM over the last ten save points |
| adenylate kinase removed | ATP crosses 1% of initial at **t = 141.0 s**, against the **141.2 s** the scoping note's constant-drain arithmetic gives for the same pool |
| pyrophosphatase removed | pyrophosphate **128-fold** to 12.7902 mM, holding **72.9%** of the 35.0920 mM phosphate budget; ATP below 1% at t = 460 s |
| phosphate closure | exact **6.39e-14 mM**; flux-corrected **3.34e-13 mM** against an uncorrected drift of 0.3092 mM |
| wall-clock | **0.005 s** per 6,300 s trajectory |

**Two amendments, both in spec §12 dated 2026-09-11.**

1. **§3's exact-conservation exception gains a second gate.** §3 asked every
   conservation residual to fall fivefold when tolerances tighten tenfold. Over
   a nine-rung ladder spanning nine decades, adenylate wanders between 128 and
   1,119 ulps of its sum with no trend while the evaluation count grows 36-fold.
   It neither falls nor accumulates. But phase 6's exception, landed the day
   before, is gated on the composed right-hand side returning `sum(nᵢ·duᵢ) ===
   0.0` **bitwise**, and this composition does not — adenylate is bitwise zero
   at only 68–80 of 200 sampled states, because the terms arrive from three
   modules and do not cancel bitwise even though `nᵀf ≡ 0` exactly. So the
   exception gets a *second* gate rather than an override: `|Σ nᵢ·duᵢ| ≤ 1 ulp
   of the conserved sum` per evaluation — measured 1.000, 0.125 and 0.115
   against a mutated 1.7e16 — then the ≥6-decade ladder, bounded by each rung's
   own `tol_C` rather than a flat ulp count. **Nothing inherits it
   retroactively**: phases 6 and 7 already assert the first gate, and phase 14
   keeps the particle restatement phase 6 assigned it.

   *A first draft of this amendment was wrong and is worth remembering.* It
   claimed the fivefold rule binds only where the trajectory is restarted, and
   exempted all three moieties by argument. That reinstated a carve-out phase 7
   had already withdrawn on rebase, and the conclusion did not follow from the
   premise: if the solver preserves a linear invariant exactly, it does so after
   a restart too, so the assembled residual is set by integer rounding — half a
   particle is ~2.5e-5 mM, eight orders above the round-off floor — and does not
   scale with tolerance either. It would have handed task 14.4 an unpassable
   rule.
2. **Removing the pyrophosphatase strands the phosphate moiety; it does not make
   pyrophosphate diverge, and in a closed model it cannot.** The scoping note's
   173 mM is one pyrophosphate per charging event for a whole cycle — open-pool
   arithmetic assuming a phosphate supply Core A′ does not have, since check 4b
   says its phosphate is closed.

**Eleven edges, not the archived design's nine, and the reason is the rate law.**
The published PGK3 and PYK3 laws are reversible and read `M_3pg_c` and
`M_pyr_c` twice over — once in the reverse numerator, once in the denominator's
product bracket. An ODE module reaches a foreign state only through `inputs()`,
and `src/resolver.jl:224` holds every registry input to an *inbound* edge, with
the `written_states` escape reserved for jump modules. So a declaration carrying
those two outbound only cannot evaluate its own rate law. Each product now
carries a mass edge in both directions — phase 1's rule of one edge per
(species, direction) that actually occurs, and a true statement about a
reversible reaction — while `contributed_states` still names each once and
returns the net signed rate. Annotated in place on task 8.5, **not** a §12
amendment: the spec's own rule fixes no direction.

**A trap worth carrying: the framework omits fixed parameters from the parameter
vector entirely.** `_build_p0` and `SubModelContext.param_idxs` both come from
`model_free_params`, so a `fixed = true` constant is not in `p` and cannot be
read from it, and freeing one shifts every index after it. The archived design's
"fixed by default with a `free` keyword" is therefore not implementable as a
plain positional read. This module holds every kinetic constant on the struct
and carries a `pidx` mapping each to its slot in its *own* free list, zero where
it is held; `free = [...]` flips both together. **Phase 6 hit the same wall and
solved it the same way** — `central_glycolysis.jl` carries the identical
`pidx`-into-its-own-free-list pattern — so this is a shared convention rather
than a finding ahead of that phase.

**The five enzyme concentrations are the module's only asserted priors**, and
calling them anything else would be a friendlier label than the source supports:
the proteomics table states a copy number and no width, so the value is the
published model's and the prior is ours. §4 D7 counts thirteen asserted priors
across Core A′ — eleven transport constants plus `k_chg` and the tRNA pool —
and enzyme concentrations are not among them. **Every metabolic module that sets
a concentration from a copy number adds more, so spec task 13.6's count is owed
a reconciliation at assembly.**

**The double did not hold its pools, and that changed what the run showed.**
`dynamics` returned a zero derivative for the four glycolytic species, which is
not the same as holding them: `NucleotideRecycling` names all four in
`contributed_states`, and `_accumulate` folds a contribution into the *owner's*
`du`. So the pools moved at exactly ±v_PGK3 and ±v_PYK3 — 13DPG below 1% of
initial at **t = 0.5 s**, PEP at **t = 18.5 s** — and the GTP branch died of
substrate starvation inside the first save interval of the run whose stated
purpose is to show that PGK3 and PYK3 make GTP a live product of glycolysis.
The result file's explanation of its own inbound-flux number was wrong in the
same way: it said the 0.0505 mM crossing "is bounded because guanylate is",
while GDP ended at 79% of its initial value.

Each pool now relaxes to its registry setpoint at `k_gly` — the four lumped
reactions phase 6 supplies: GAPD makes 13DPG, PGM and ENO carry 3PG to PEP, LDH
drains pyruvate. None is in the tracked phosphate sum, so nothing enters the
closed moiety. **What bounds the branch is now guanylate, which is the honest
limit**: nothing in Core A′ consumes GTP until phase 9's translation, so PGK3
and PYK3 run until GDP is spent and the crossing is GDP₀ + GMP₀ = 0.3098 mM.
The suite asserts the pools stay within 1% of setpoint, which nothing did
before.

**What the doubles do, and one thing a first version got wrong.**
`HeldGlycolytic` owns the four glycolytic species the GTP branch reads and
rephosphorylates ADP as `ADP + Pi -> ATP`. The phosphorylation is not
decoration: nothing in this module produces ATP — the adenylate kinase returns
AMP *at the cost of an ATP* — so without a source ATP falls to zero in about
130 s in every configuration, and the kinase-removed crossing would then be
dominated by ATP draining into ADP rather than by adenylate stranding as AMP,
which is the mechanism the note's 144 s describes. An earlier version took the
phosphate from the 13DPG pool, as the published PGK does; but 13DPG does not
come from glycolysis here, so 345 mM of phosphate entered a closed moiety,
free phosphate climbed without bound, and pyrophosphate rode up to 51 mM instead
of settling at 0.371 mM. Glycolysis from G3P is `G3P + Pi + ADP -> 3PG + ATP`
once GAPD and PGK are composed, so the stand-in takes it from the free pool.

**One skipped test, naming what it waits on**: the four-module
mass-versus-currency agreement needs phase 9, which has not started. The other
skip is gone — one enzyme at one concentration across modules waited on phase 6,
phase 6 landed first, and the spec's fan-out rule makes the assertion this pull
request's. It is written, and it was worth writing: it failed on the first
attempt, because this module divided copy numbers by a transcribed 20180 where
`central_glycolysis.jl` divides by `corea_particles_per_mM()` = 20,180.39, so
`JCVISYN3A_0606` ran at 0.020367 mM in one module and 0.020366 in the other.
Both now derive the factor.

**Suite:** 2265 passed, 0 failed, 1 broken (the one remaining skip), 2266 total
(job 16410902, HEAD `68ce588`, clean tree); **2023 before the phase**, which is
phase 7's recorded count on the rebased tree. Earlier phase-8 figures of
1684/1686 against a 1468 base were measured on the pre-rebase tree — job
16374108's own header says `HEAD: 57b4e5e (tree dirty)` — and that commit is not
an ancestor of this branch. The two full-cycle testsets add tens of seconds,
almost all of it Rodas5P specialising on two new problem types — the horizon
itself is free at 3 ms a trajectory, which is why the suite asserts the
done-when at the horizon the done-when names rather than a shortened one.

**GitHub Actions is blocked on billing, not on this branch.** Every workflow
job since ~09:10 fails in three seconds with zero steps run and the annotation
"The job was not started because recent account payments have failed or your
spending limit needs to be increased." CI passed normally earlier the same day.
Until that is settled the Slurm suite is the only test signal, so quote the job
number rather than a green tick.

**A cluster fact that cost half an hour.** Precompilation caches are keyed on
CPU target and every Slurm job lands on a different node, so a cold node costs
15 to 25 minutes before a single line runs. Two jobs submitted together
precompile concurrently and both stall. Submit one at a time.

### Next steps

1. Phase 8 is **not merged**. PR #52 has completed `/check-PR`; its eight
   blocking findings are corrected. The GitHub-hosted checks did not start
   because the organization exhausted its Actions allowance, while Slurm job
   16410902 passed 2,265 tests with no failures and one intentional phase-9
   skip. Merge awaits the recorded CI waiver and the user's explicit go-ahead.
2. Phase 10 is the remaining independent module phase. Phase 9 depends on this
   one.
3. **Owed to phase 9:** the charging demand is recorded as 553.1 residues/s,
   derived from 3,484,518 residues over 6,300 s, as the *demand* the real module
   must meet — never a value to calibrate `k_chg` against and then re-check,
   which would verify arithmetic (§4 D14). A test asserts the production module
   contains no such constant, so the anti-circularity guard is mechanical rather
   than a note. Phase 8's drain double is superseded for composed runs once
   phase 9 lands and kept only for standalone ones.
4. When writing any Core A′ module: everything in phases 3, 4 and 5's lists
   still holds, plus — a fixed parameter is not in the parameter vector, so hold
   it on the struct; declare an edge per (species, direction) that actually
   occurs, which for a reversible reaction on a foreign pool is both; and a
   standalone linear invariant is preserved exactly, so its evidence is the
   mutation test rather than a tolerance sweep.

## Previous: phase 7, phosphotransferase transport and lactate export (2026-09-10)

**The second Core A′ module, and the first with a stochastic-block neighbour.**
Phase 6 (central glycolysis, #50) landed first and this branch was rebased onto
it. `PtsTransport` owns the eight carrier phospho-states and external lactate,
and it is what makes carbon balance posable at all — glycolysis makes the
lactate, this exports it. It owns the eight carrier phospho-states and external lactate, and it is
what makes carbon balance posable at all.

**Four ways the archived design had gone stale, all of them protocol rather
than chemistry.** `dev/archive/openspec/changes/add-pts-transport/` was written
against the wave-0 interface, and four things moved under it:

| The design said | What the protocol now does |
|---|---|
| `M_g6p_c` and `M_pyr_c` production is "declared and left unexecuted" | Phase 1 made contributions execute, and the resolver holds `contributed_states` to the mass edges in both directions, so all four foreign pools carry a signed term |
| Five edges: pep in, lac_c in, pyr out, g6p out, the clamp | **Ten.** Both reversible steps *read* the pool their forward term fills, and `inputs` — the only channel wiring a foreign state into `dynamics` — is held to the inbound edges. So pyruvate and glucose-6-phosphate each carry an edge in both directions |
| `membrane_protein_states` as a plain function on `PtsTransport` | The protocol function phase 5 promoted |
| (silent — it did not exist) | `extracellular_states`, which task 7.4 needs so growth does not dilute lactate that has already left the cell |

Only the second is a judgement call, and it is forced: one outbound edge alone
would declare the production and leave the rate law unable to see the pool it
draws back from.

**One thing about `fixed` that the next module phase will hit.** Every parameter
is `fixed = true` by default, so nothing is sampled from an invented prior
without an explicit act — that is design D7 and D14, and it is right. But `fixed` in this
codebase means *absent from the composed parameter vector entirely*:
`model_free_params` filters it out, so `p` never carries it and a rate law
cannot read it from there. So the fourteen scalars are carried on the struct as
well, built from the same `load_parameter` call so they cannot drift, and the
free ones are spliced back into their local slots at every call. Phase 6's extract is about 65 rows and phase 8's about 35, so both have
several dozen; they need the same thing.

`:r_cell_nm` is always free, whatever `free` is passed, because a `param_slot`
must be a free parameter to reach the vector at all. That is the trap 5b.10
documents: inference samples it and the handshake overwrites it.

**Reading `proteomics.xlsx` without `openpyxl`.** The four carrier copy numbers
— 353, 314, 290, 831 — exist upstream only in that workbook, behind the
published loader's `MMSYN1 → JCVISYN2 → AOE` chain through a *second* workbook.
No environment on this machine has `openpyxl`, and compute nodes have no
network. `zipfile` plus `ElementTree` reads it in about twenty lines: one sheet,
header on row 2, column **V** is "Absolute abundance (copy number)", which is
what the published loaders reach positionally as `iloc[:, 21]`. The four rows
are keyed by AOE id (`AOE93321.1`, `AOE93571.1`, `AOE93322.1`, `AOE93596.1`), so
the annotation workbook is not needed, and the script asserts each row's NCBI
description as well as its rounded count — a shifted sheet then fails loudly
rather than importing another protein's abundance. **Phase 10 should reuse it:
the promoter proxy is the same table's copy number over 180.**

The cross-check is `setICs_two.py:286-288`, a disabled block stating the same
four totals as concentrations. Disabled code, so not the citation — but an
independent plain-text statement of a quantity otherwise derived from a
spreadsheet, and the script asserts its own arithmetic against it to four
decimals.

**A conversion-factor divergence worth knowing about.** The archived design's
seven-decimal table used a rounded **20180** particles per mM; the code derives
**20180.3873819** from Avogadro. Four of the eight phospho values therefore
differ from D3 in the seventh decimal. The derived factor is the right one,
because the initial conditions are read back with it — building them with the
rounded one would put the carrier totals at 353.007 rather than 353, and "sums
to its published copy number exactly" would have to become a tolerance.

**The phase amended §3.** The tolerance principle asked every conservation
residual to fall at least fivefold when tolerances tighten tenfold. Measured, the
four carrier sums do not: 3.47e-17, 2.78e-17, 8.67e-18 and 1.32e-16 at
`(1e-10, 1e-8)`, eight orders under their bounds, and unchanged at
`(1e-11, 1e-9)` — the ptsI residual *rose*, to 9.02e-17. A carrier sum is a
linear invariant whose two derivative terms are exact IEEE negations, so the
right-hand side conserves it identically and there is no truncation error to
shrink. §3 had already noticed the same of the redox pair without drawing the
consequence.

**Phase 6 got there first, with a better rule.** It hit the same wall on the
redox pair, measured a ladder over eight decades, and landed an *exception* to
the tolerance principle rather than my two-class split — gated on a mechanical
criterion a phase must assert rather than argue: the composed right-hand side
must return the moiety's weighted derivative sum as literally `0.0`, bitwise.
It also fixed §6 F3, which my draft had left demanding a positive slope it had
just declared impossible.

So on rebase my §3 amendment was dropped and phase 7's check 5 now asserts
phase 6's criterion: `du[unphos] + du[phos] === 0.0` at every saved state, then
a six-rung ladder over ten decades with every rung within 100 ulps and the
largest within 100× of the smallest. **Phase 7 is the independent second
instance** — different module, different chemistry, same floor — which is worth
more as corroboration than a rival amendment would have been.

**The mutation test remains the real falsifier**, and that is the part that
matters

**The full-cycle question, answered for one case.** §9 asks whether full-cycle
checks belong in the default suite and says to decide on measured wall-clock.
Phase 7's 6,300 s lactate-export **integration costs 4.56 ms**; the **19.67 s**
around it is compiling the stiff-solver path, which the suite pays once for its
first stiff solve whatever the horizon (job 16364852). It therefore runs by
default. My first draft quoted ~19.5 s as the cost *of the full cycle* — right
magnitude, wrong meaning, and sourced from a failing run of a test version that
no longer existed. Phases 8 and 14 should expect the same shape: horizon is
nearly free on a small ODE module, and it is the handshake driver, not the
length of the integration, that will make the assembled-model checks expensive.
That settles it for a nine-state standalone ODE module and for nothing else:
checks 2, 4 and 4b run on the assembled model across a handshake driver, which
is the expensive case and is still open.

Posing that check at all needed a lactate source, because steady cytosolic
lactate is glycolysis's and glycolysis is phase 6 — so the `HeldMetabolites`
double supplies it at the published two-per-glucose rate. D6's figures come
back: 1.46836 mM cytosolic, 0.006877 mM external after a cycle, **0.468%**
against D6's stated 0.47%, and a ratio of 1e4 missing the criterion as its 4.7%
row says.

**Two failures on the way, both real and both instructive.** The first draft
asserted `steady == production/0.075`, which is wrong by exactly the external
pool — export is driven by the *difference*, so the 0.47% excess is the lactate
that has left. The second asserted the corrected form to 1e-6 and failed at
1e-5, because the system is *quasi*-steady rather than steady: external lactate
is still rising at `production/R`, cytosolic tracks it, and the export flux
falls short of production by exactly one part in `R`. The test now carries the
drift term, which is a better check than either draft.

**What phase 11 and phase 13 inherit.** The four carrier sums are conserved only
as long as nothing else makes PTS protein. Once phase 11's translation feeds the
carriers the invariant must be restated as "conserved up to what translation
adds", by subtraction rather than by widening the bound. The check as written is
scoped to this sub-model's own dynamics and says so.

**Suite.** `sbatch test/run_tests.slurm` job **16374055**, **2023/2023** in
4m58.2s on the rebased tree. Full-cycle timing is job **16364852**. Before the
rebase, on the 1468-test base, phase 7 alone was 1654/1654 (job 16364952); the
post-rebase total is against phase 6's tree and the check-5 rewrite changed
phase 7's own count, so the two deltas are not comparable and no combined one
is claimed here.

**Next.** Phases 6, 8 and 10 are the remaining fan-out, all independent of this
one. Phase 9 waits on phase 8. Three done-when clauses across the fan-out are
still not independent — task 8.4 needs phase 6, task 8.5 composes all four ODE
modules, task 10.7 checks copy numbers against the metabolic modules' — and
belong to whichever PR lands last, or to phase 13.

---

## Previous: phase 6, central glycolysis (2026-09-10)

**The first phase that writes a box on the state graph.** Every merged phase
before this one is framework — that is D0 on purpose — so `src/organisms/coreA/`
held nothing but `registry.jl`. It now holds a sub-model: ten reactions from
glucose-6-phosphate through lactate, owning the eleven glycolytic intermediates
and the redox pair, with all 65 kinetic constants and initial concentrations
imported through the loader from a vendored extract.

**1765 tests pass, up from 1468** (job 16364934, 3m32s).

**The one thing that made the spec move.** Task 6.7's redox check was written as
§3's tolerance principle prescribes — solve at `(1e-10, 1e-8)`, solve again a
decade tighter, require the residual to fall at least fivefold — and it failed on
the first Slurm run: 1.42e-14 mM against 7.99e-15 mM, a ratio of 1.78. A ladder
over eight decades then showed the residual **flat**:

| abstol / reltol | drift (mM) | ulps of the conserved sum |
|---|---|---|
| 1e-4 / 1e-2 | 1.33e-15 | 3 |
| 1e-5 / 1e-3 | 8.88e-16 | 2 |
| 1e-6 / 1e-4 | 4.00e-15 | 9 |
| 1e-8 / 1e-6 | 1.33e-15 | 3 |
| **1e-10 / 1e-8** | 1.42e-14 | 32 |
| 1e-12 / 1e-10 | 2.66e-14 | 60 |

(Six of the nine rungs measured; the suite re-runs four of them.)

`eps` at NAD⁺ + NADH = 2.2097 mM is 4.4e-16. GAPD and LDH_L are the only
reactions that touch the pair, both live in this module, and their stoichiometry
mirrors — so the composed right-hand side returns the two derivatives as
bit-for-bit negatives and the sum is conserved whatever step the solver takes.
There is no integrator error in it to shrink.

§3 check 3 already said the invariant is "exactly invariant there" while the
done-when asked for a residual that shrinks. **Both could not hold, and the
measurement says check 3 was right.**

**Read the fence, not just the exception.** Pre-merge review found the first
draft of the amendment sound in its physics and loose in its wording, and the
fixed version is the one to carry forward. The criterion is **mechanical and
must be asserted**: a check may use the exception only where a test asserts
`sum(nᵢ · duᵢ) === 0.0` bitwise on the composed right-hand side. *Crossing a
module boundary was the wrong discriminator* — it is a property of the
composition, not the moiety, and phase 8 standalone owns every adenylate
species, so tasks 7.7, 8.7 and 9.6 could each have claimed the exception on the
very configuration they are run in. The assertion carries numbers (100 ulps per
rung, 100× across the ladder), and it is scoped to **one continuous solve**,
because growth dilution rewrites every concentration at each of ~6,300
handshakes and task 14.4 would otherwise inherit a bound that breaks at
composition scope.

The residual is also not literally flat: it rises mildly with step count (3 → 32
→ 60 ulps over the last four decades), so the claim is "bounded at the floor and
not falling", never "constant". The mutation test is what keeps this from being
a weakened check: a GAPD stoichiometry of 2 rather than 1 on NAD⁺ moves the
residual by **14.2 orders of magnitude**, to 2.21 mM, the whole pool, and does
not shrink with tolerance either.

**Four decisions that are not derivable from the goal.**

| Decision | Why |
|---|---|
| The include sits after `interface.jl`, not after the registry | `<: AbstractSubModel` is resolved when the struct is *defined*, not when a method is called. The archived design's "after the registry" was written before there was a struct to place |
| The ten protein counts are declared in `inputs` and the double owns them | Task 6.4 says to declare them, but `build_problem` now refuses an input no module owns — the archived design was written when resolution was lenient. Declaring them and having the local double own them keeps the spec's text and costs one extra double. They are a forward wire for phase 11; `dynamics` reads the nominal struct values today, and `protein_sources` is a keyword so translation can re-point them under whatever names it gives its proteins |
| Enzyme concentration divides by `corea_particles_per_mM()`, not a literal 20,180 | The derived factor is 20,180.39, so five of the ten differ from the archived table's six-decimal values in the sixth decimal. A transcribed constant would also disagree with the conversion the handshake itself performs, which is the thing these concentrations have to agree with once translation supersedes them |
| The energy double is local to the test file | Three sibling branches want the same two-line double and six branches editing `corea_test_models.jl` is the conflict the fan-out exists to avoid. Promoting it once 7, 8 and 10 have landed is cheap |
| The element type reaches the rate law as a type parameter | Computing `T = promote_type(...)` as a local inside the body and using it there defeats specialisation: the composed right-hand side allocated **55,520 bytes per call** while inferring fine and returning identical values, so only an allocation probe catches it. Worth knowing for phases 7–9, which write the same shape of rate law |

**One correction of record against the archived reference.** Its task 1.1 names
`conc_M_atp_c = 3.6529` among four spot values while also fixing the
concentration count at thirteen. ATP is not one of the thirteen owned states, so
the two cannot both hold; the count is what spec §11 task 6.1 carries, and
`conc_M_g6p_c = 3.7076` is asserted in its place.
`src/organisms/coreA/data/README.md` records it, and whoever vendors the
adenylate species — phase 8, which needs the central file's rival values anyway
— picks `M_atp_c` up there.

**Four things the vendored extract falsified, all now annotated in the spec.**
§4 D1's "with its geometric standard deviation" names a column that does not
exist — the balanced table offers only `UnconstrainedGeometricStd`, so every
prior pairs a balanced median with an unconstrained width. That is free for all
13 concentrations and all 32 Michaelis constants, whose `Mode` equals the
unconstrained geometric mean exactly, and **not free for ten of the twenty
catalytic constants**, worst `R_TPI` reverse at mode 4 against 65,341.7 carrying
a 1.05 width. §4 D3's declaration understated itself: the column choice
**reverses the sign of the pathway's entry reaction** at the registry's initial
state — R_PGI at −0.3325 mM/s against +4.5963 on what the simulator runs — and
slows R_FBA by 253×. §4 D11's two controls are misdescribed (`kcat_ENO` is not
the tightest prior; `kcat_FBA` is the loosest *forward* one only), though the
target set survives. And task 6.4's "copies over 20,180 to six decimals" cannot
be met by a derived conversion factor.

**One framework gap, loud rather than fixed.** A freed initial condition is
**sampled and then ignored**: `_collect_ic_values` builds `u0` from each
parameter's stored value, and no rate law reads a `conc_` slot. The likelihood
is exactly flat in it, so the posterior equals the prior — which reads as "the
data does not constrain the initial pool" rather than as a channel that was
never wired. Phase 6 refuses to free one; phases 15–17 own the wiring, alongside
the driver-written-slot problem 5b recorded, which is the same defect in a
different channel.

**Two numbers §9's open questions now have.** Whether full-cycle checks belong in
the default suite: phase 6's six full-cycle solves cost about 1m40–2m10 of a
3m32 suite (baseline 2m01s at 1468 tests, job 16341043), which is affordable for
a 13-state ODE block; §9 is annotated with that and left open for the assembled
hybrid, which task 13.7 decides. And
`uninformed_params` on this module returns **four**, not the two prior-default
concentrations: `kcatR_R_PFK` and `kcatR_R_PYK` carry geometric standard
deviations of 33.03 and 11.34, at or above the prior width. The reverse
constants are the loose ones, which matters for D11's target set.

**What phase 6 does not do, and who owns it.** The standalone trajectory is not
physiological and is not asserted to be: G6P is never replenished, so the module
drains its own carbon into lactate and the acceptance criteria are non-negativity
and redox conservation alone. Carbon balance spans transport and export (phase
7), adenylate and phosphate closure span recycling (phase 8), and all three are
phase 14's. Task 8.4's shared-enzyme assertion needs this module and belongs to
whichever of the fan-out lands last.

**Next.** Phases 7, 8 and 10 are running concurrently on their own worktrees.
Phase 9 waits on 8.

---

## Previous: phase 5b, the inbound volume channel (2026-09-09)

**Why it exists, which is the part worth carrying.** Phases 6, 7, 8 and 10 are
mutually independent and were about to be built as four parallel PRs. R15 makes
framework code off-limits on a module branch — and phase 7 breaks that rule by
construction. Task 7.2 needs the cell radius to reach the lactate exporter's
`3P/r`, and phase 5 refuses an inbound `VolumeEdge` by name because the type
carries no parameter slot. The phase 7 author would meet a live `ArgumentError`
in a file they may not edit.

R15's escalation path is written for a need that *surfaces* during a phase. This
one was diagnosed by phase 5 and already in the spec; what was missing was a
place in the ordering. So it is now **phase 5b**, between 5 and 6, and phase 7
is a pure module phase. Recorded as a §12 amendment dated 2026-09-09.

**What the channel is.** The catalytic channel with the source removed. An
inbound `VolumeEdge` carries a `param_slot` naming a position in the declaring
module's own rate law, exactly as `CatalyticEdge` does, and the driver fills it
at step 0 of every handshake. The resolved record is `GeometryExchange`, which
is `CatalyticExchange` minus `count_idx` — and that absence *is* the channel:
the value comes from a driver field, not from any block's state.

**Four decisions that are not derivable from the goal.**

| Decision | Why |
|---|---|
| `quantity` is unit-bearing — `:radius_nm`, `:volume_litres`, `:area_nm2` | Nothing else in the codebase records a unit; neither `InferParameter` nor `SpeciesEntry` has the field. The symbol is the only place a nanometre is told from a centimetre, and a `μm`-for-`nm` slip would be absorbed into the permeability it multiplies rather than caught |
| `species` names the **declarer's own state** whose rate law reads the geometry | The geometry is a sum over every flagged state, so it belongs to no module — but `src/resolver.jl` requires every edge to name a registry species, so a pseudo-species is not available. Naming the membrane protein instead would silently become a different claim the moment task 7.6 flags a second protein |
| Written **outside** `_update_volume!` | It returns early on `isempty(d.growth)`, so a write inside it would skip exactly the fixed-cell composition phase 7 needs standalone |
| Rate laws get the geometry of the **capped** volume | `_update_volume!` caps volume and leaves radius uncapped, as `in_out.py:107` does. Harmless while the radius is only reported; wrong once it drives `3P/r`, whose whole content is that `3/r` is a sphere's surface-to-volume ratio. Labelled `:capped_rate_law_geometry` |

**One refinement the first Slurm run forced.** Deriving the rate-law geometry
from the capped volume *unconditionally* round-trips radius → volume → radius
and loses an ulp, so a fixed cell at exactly 200 nm handed its rate law
200.00000000000003. Below the cap the reported geometry is already one sphere,
so it is now passed through untouched and only the capped branch reconstructs.
The below-cap assertion is `==`, not `≈`, which is what says so.

**What 5b deliberately does not fix, and who owns it.** A `param_slot` must be a
*free* parameter, and free non-observation parameters are exactly what inference
samples — so a driver-written slot is sampled and then overwritten. Pre-existing:
`rebuilt_params` documents it at `src/interface.jl`, the catalytic channel has it
undocumented. It is sharper here, because a geometry slot is not an unknown at
all and in `3P/r` its Jacobian column is exactly proportional to the
permeability's, so a rank deficiency of one is an artefact of the declaration
rather than a finding. 5b adds the warning to `VolumeEdge` and
`driver_written_params(driver)` to enumerate the slots.

**The fix stays where `rebuilt_params` already put it: the inference phases, 15
to 17.** An earlier draft of this phase assigned it to task 13.3 — that was
wrong twice over. 13.3 is hybrid *dispatch*, its text says nothing about the
sampled set, and its test (a mixed composition dispatching or throwing) cannot
catch this, because the composition that silently samples a geometry slot is the
*homogeneous* ODE block. Core A′'s four ODE modules compose without any jump
module, so `infer` on that block runs today and would sample the radius.

**A refusal considered and rejected.** Refusing an inbound edge in a homogeneous
`build_problem`. Rejected on two grounds: all four cross-block channels are
accepted by a homogeneous build today, deliberately and documented; and task
phase 7's own done-when wants the export rate checked "at the registry's
radius", which is a homogeneous-path assertion. Instead the module declares its
geometry slot as the registry radius, and `src/interface.jl` records that the
driver writes 200.03505 nm over it — the two agree to the four significant
figures the source states the radius in and differ beyond them, deliberately.

**Also closed, as a side effect.** One writer per ODE parameter slot is now
enforced across the catalytic and geometry channels both (`_claim_slot!`). Two
catalytic edges into one slot is a hole the catalytic channel had today: both
lower, both write, the later wins, and the loser is declared, lowered, reported
and has no effect.

**Suite.** See the run recorded in spec task 5b.11. Both progress figures were
rebuilt and all five of their build-time guards re-checked in a scratch copy,
plus a sixth this phase adds: a `### Phase` heading the regex cannot read now
raises rather than being skipped. The old regex did not skip the new heading
quietly — it attributed 5b's `**PR:**` line to phase 5 and tripped the
pre-existing two-PR-lines assertion — but it would have gone quiet for a phase
whose heading carried no PR line, and the guard closes that.

**A trap for the next person who ticks a spec box.** The figures are generated
from §11 and the PNGs are byte-reproducible, so ticking a task without
re-running `make_progress.py` leaves them understating the work by exactly that
many tasks, silently. It happened once in this session and the review caught it.
`dev/notes/figures/corea-progress/README.md` now says so.

**Next.** 5b landed as PR #48. The fan-out can start: phases 6, 7, 8 and 10 as four
parallel PRs. Three of their done-when clauses are still not independent —
task 8.4 needs phase 6, task 8.5 composes all four ODE modules, task 10.7 checks
copy numbers against the metabolic modules' — and belong to whichever PR lands
last, or to phase 13. §11's parallelism paragraph now says so.

---

## Previous: two progress figures, parsed from the spec (2026-09-07)


**No executable change. No Julia, no Slurm run.** Six PRs had merged and it had
become hard to see what they delivered, for a structural reason: every merged
phase is framework, and the coupling figure draws the model. Two figures now
answer "what is built", in
[`dev/notes/figures/corea-progress/`](../dev/notes/figures/corea-progress/):

| Figure | What it claims |
|---|---|
| `fig1d_state_graph_progress` | **only what the reduction keeps**, laid out fresh, with every module and device badged by the spec §11 phase that writes it, and the edge-kind key gaining an **executes since** column |
| `fig2d_phase_roadmap` | all eighteen phases in dependency order, including the five that put nothing on a state graph |

**Fig 1d breaks the chain's one rule, deliberately.** Figs 1r and 1c draw the
reduction *onto* fig 1's canvas, which is right for "what did the reduction do"
and wrong for "what is built": half the ink is four deleted modules and thirty
dead couplings in grey, and the live machine has to be subtracted by eye. A
first version of fig 1d was that overlay plus badges, and it was unreadable. Fig
1d now keeps only the survivors — seven modules, three devices, two clamped
drawing devices, thirty couplings — on a layout chosen for them: two blocks,
three coupling devices, one cycle. **Fig 1c is not superseded**; it stays the
record of what the reduction cut, and the only figure that overlays the
published model.

**The one design decision worth carrying.** Fig 1c already spends a red ✗ and a
grey wash on *removed by the reduction*. Progress is a second, independent axis,
so it gets its own vocabulary — a green ✔ pill carrying the PR for merged, a
hollow ☐ pill carrying the phase number for not written — and its own key,
stating both axes side by side. A crossed-out box says nothing about whether
code exists, and a hollow badge says nothing about whether the module is in the
model; conflating the two is the misreading the figures exist to prevent.

**Two independent derivations, both asserted at build time, so neither figure
can state something the repo does not.**

1. *Status.* `progress_spec.phases()` parses `spec/spec.md` §11 — the headings,
   the `**PR:**` line, the `- [x]` ticks. Every badge, pill, title count and
   footer count comes from that parse. Only the phase → figure-element mapping
   is authored.
2. *The coupling set.* Laying fig 1d out fresh means authoring its edges, which
   is exactly how an arrow gets lost. So `live_couplings()` re-runs fig 1c's own
   edge stage and drops the removed modules and dead couplings its spec names,
   and `check_edges()` asserts fig 1d's table is **exactly** that set plus only
   what `ADDED_EDGES` declares with a reason.

Five guards, all exercised in a scratch copy: a coupling dropped from the table,
a coupling invented and not declared, a renamed `### Phase N —` heading, a
merged phase with an unticked task, and an `ELEMENT_PHASE` id the figure does
not draw. Flipping phase 6 to merged in a scratch spec turns its badge green.

**One coupling fig 1d draws that fig 1c does not, and it is the only one.**
`HOOK → ODE block`, the catalytic channel's ODE half. Fig 1 draws that channel
once, into Cofactor; Core A′ deletes Cofactor, so fig 1c greys the edge and puts
the real targets in a footnote. With the deleted modules gone there is no
footnote to hang it on, so fig 1d draws it where the channel runs — into the
block, once, which is how fig 1 labels it anyway.

Badge positions are *measured*, not guessed: the build renders once through
`neato -n -Tdot`, reads back the true box geometry (realigned against the hook,
because `-Tdot` renormalises the origin) and only then places the badges. A
clean rebuild reproduces both PNGs byte for byte.

**Two staleness items fixed, because the figures read from them.**

1. `spec/spec.md` phase 5 said `**PR:** _open_`; #46 merged as `dc5c288`. Now
   `#46 (merged 2026-09-05)`. A status field catching up, **not** a §12
   amendment — nothing the spec said became false.
2. `dev/notes/2026-09-05-reading-the-coupling-figure.md` listed phase 4 as
   *next* and said *four* of seven edge kinds execute. Both were true when
   written. Corrected to six merged phases and **six of seven** edge kinds —
   only `clamped` is still declare-only, no phase schedules it, and its held
   value still travels as a fixed parameter. The note now carries a dated
   update header and points at the two figures, which cannot go stale the way it
   did.

**What the figures say, in one line each.** Fig 1d: six of seven edge kinds
execute and not one box in the figure exists in code. Fig 2d: every merged phase
is framework, that is D0 on purpose, and phases 15–17 put nothing on a state
graph at all.

**One thing fig 1d's key now says that no earlier figure did.** The two solid
intra-CME arrows are not `CouplingEdge`s at all — spec §12 (2026-09-04) settled
that a jump module's peer writes are gated on `written_states` rather than on an
edge, and phase 2 is what made them work. The key carries that as an eighth row
below a divider, deliberately not counted among the seven kinds.

**Next.** Phase 6, central glycolysis — the first phase that writes a box.

## Previous: phase 5 — growth and volume (2026-09-05)

Spec §11 phase 5, on branch `phase-5-growth-and-volume`. **Six of the seven
edge kinds now execute. Only the clamped edge remains declare-and-validate,
its held value still travelling as a fixed parameter, and no phase schedules
it.** The volume chain is the sixth coupling channel and the one on neither
clock: every handshake the flagged membrane-protein counts set the surface
area, hence the radius, hence the volume, hence the particles-per-mM factor
that both conversion directions read — and a change in that factor dilutes
every ODE concentration at constant particle count, exactly as the published
model's `Rxns.partTomM` and `in_out.mMtoPart` do by calling
`calcCellVolume(pmap)` at every hook.

**Two protocol functions, both defaulting to empty.**

```
membrane_protein_states(m)      the module's own states whose counts set surface area
extracellular_states(m)         its own states referred to a volume other than the cell's
```

`membrane_protein_states(models)` is the sweep: a composition is *asked* for
its membrane proteins rather than the growth code knowing which sub-model to
ask, which is what `add-pts-transport`'s D7 wanted and what its Open Questions
deferred to "wave 2's call". Task 7.6 and task 11.5 already name it. **Either
block may declare it** — the toy owns `M_ptsg_c` as a jump state, task 7.6 has
`PtsTransport` own both phospho-forms in the ODE block — and a jump state's
count is read directly while an ODE state's is `u × factor` at the factor in
force at that hook, continuous rather than rounded.

**`extracellular_states` is one declaration more than the phase's tasks name,
and here is why.** Task 5.3 says growth dilutes "every ODE concentration".
True of the toy; false of the assembled model. Task 7.4 integrates external
lactate as a dynamic ODE state whose millimolar is a *medium* concentration
through D6's 1e5 ratio, and diluting it by the cell's volume ratio would
destroy lactate that has already left and open carbon balance. The registry has
no extracellular marker — `M_lac__L_e` is an ordinary dynamic species there —
so the exemption is a module declaration. Recorded in the PR and annotated on
task 5.3 in place, **not** as a §12 amendment: nothing the spec said became
false, the same call tasks 2.2 and 3.2 made.

**Measured, not asserted:**

| What | Measured |
|---|---|
| task 5.2, the radius | `sqrt(502831/4π)` = **200.03505 nm**, not 200.000 — the published area is **176 nm² larger** than an exact 200 nm sphere |
| task 5.2, the baseline | **479,563 nm²** = 502,831 − 831 × 28.0, derived at build time from the composition's own initial counts, never typed |
| task 5.3, dilution | at 831 → 1662 copies every concentration falls by **0.93440**, against `(200.035046/204.610919)³ = 0.93440` from the geometry; counts preserved to `rtol = 1e-14`; carried remainders bitwise unchanged; the exempt state untouched |
| task 5.4, the cap | volume stops at exactly `2 × V(0)` at 50,000 copies and stays there at 500,000, while the radius keeps rising |
| task 5.5, the arithmetic | area **502,831.0 → 526,099.0 nm² exactly**, radius **200.03505 → 204.61092 nm**, volume **1.07021×** |
| task 5.7, wall-clock | worst extrapolation **0.019 s** per 6,300 s trajectory (job 16226707) against K1's 10 s budget, unchanged from phase 4; the chain's own cost against a **matched control** is **+1.9% / +4.4% / +2.2%** at the three horizons against within-configuration spreads of **1.5–8.5%**, so it is **not resolved above the scatter** and is not claimed to be |

**Four things a reader should not over-read.**

1. **"Exactly 200.0 nm" is the one thing the spec got wrong, and it is a word
   rather than a number.** `4π(200 nm)²` is 502,654.8 nm², the published
   `setICs_two.py:342` area is 502,831, and `sqrt(502831/4π)` is 200.03505.
   Both notes say "returns r = 200.0 nm exactly"; that is four significant
   figures. The **area stays the primitive** — task 5.5's arithmetic closes only
   with 502,831 — and the assertion is made at the precision the source states
   it, with the full-precision value pinned beside it. Phase 3 did the same with
   20,180 particles/mM against a true 20180.39. Consequence worth knowing: **a
   growing composition's initial factor is 20,190.998, not 20,180.39**, a 0.05%
   difference, which is why passing `radius_nm` alongside a growing cell is
   refused rather than quietly ignored.
2. **A growing cell has a *larger* factor, not a smaller one.** Particles per
   millimolar scales with volume, so growth raises the factor and lowers every
   concentration at fixed count. Getting this backwards is easy and cost this
   session two test failures before the suite caught it.
3. **Dilution is a fourth operation.** The three existing conversion sites
   (catalytic write, debit, write-back) do not imply it: the ODE state is held
   in mM between hooks, so nothing rescales it unless the driver does. Each
   state is rewritten as *the count it held divided by the new factor*, in that
   order — going through the volume ratio instead would conserve the ratio and
   let the counts drift. Exactness is **one ulp, not bitwise**: `(u·f_old)/f_new`
   multiplied back by `f_new` need not return `u·f_old` in binary floating point.
4. **The numbers are the toy's, and the wall-clock one is not resolved.** Two
   ODE states diluted against Core A′'s thirty-two, one membrane protein against
   ptsG's two phospho-forms; the chain's cost scales with the number of states
   diluted. And on a shared node these timings scatter by several percent, which
   is the size of the effect — the benchmark now prints the within-configuration
   spread beside each row precisely so that a future reader checks it before
   quoting a gap. The first version of the measurement compared the growing toy
   against a row that starts at **zero** protein, and since the protein count
   fills the ODE rate law through a catalytic edge, that gap was a different ODE
   trajectory as much as a volume chain; the pre-merge review of PR #46 caught
   it, and the matched control is the fix.

**Growth may be reported as fractional growth or time-to-threshold, and as
nothing else — in code (task 5.6).** `reporting_constraints(driver)` returns
that as structured data so a composed model is asked rather than read, and
`doubling_time(driver)` throws, naming the ~92% reduction. `growth_report` and
`time_to_threshold` are the two admissible reportings, the latter read off the
recorded trajectory rather than extrapolated from a rate — a rate being one
algebraic step from the quantity being refused. Phase 14 task 14.9 consumes it.

**Fifteen refusals phases 6–12 inherit**, each asserted on its own message.
*From the sweep (2):* a flag on a state its declarer does not own; the same
species flagged twice, whose count would enter the area twice. *From the
lowering (8):* an **inbound** `VolumeEdge`; a flag with no `VolumeEdge`, which
would execute undeclared; an edge with nothing flagged, declared and never
executed; an edge on a species the module does not flag; a flagged state with no
edge of its own — the trap a module flagging both ptsG phospho-forms and edging
one would hit; a `:jump` module declaring `extracellular_states`, which has
counts and not concentrations; an exempt state the declarer does not own; and a
state both exempt and membrane-flagged, which would make the area depend on the
volume it sets. *From the build (5):* a growth keyword on a fixed cell and
`radius_nm` on a growing one; a non-positive initial area; a non-positive
footprint; and a derived baseline below zero.

**`REDUCTION_CATEGORIES` gained two**, both emitted by `driver_declarations`
whenever the chain is live: `:calibrated_constant` for the 28.0 nm² footprint —
the published model's *calibrated* value, chosen to reproduce 54% coverage for
~9,600 membrane proteins, and its own `getProtSA` docstring says 35 nm² while
its code uses 28.0, so the code governs and the contradiction is recorded — and
`:exogenous_growth` for the frozen non-ptsG baseline, which is **ours, not the
model's** and is why growth reaches ~1.07× rather than approaching the 2× cap.
§6 T2 already lists exogenous membrane growth as a row; the footprint is a row
T2 does not yet have, and gains one through this label.

**Suite:** 1381 passed, 0 failed (job 16226536); 1230 before the phase.

### Next steps

1. **Phase 5 is not merged.** The PR is open and awaits `/check-PR` and the
   user's go-ahead; the user asked explicitly for no merge without their say-so.
2. Phase 6 (central glycolysis) is the natural next one, and the ODE track of
   phases 6–9 may fan out — 6, 7 and 8 are mutually independent, 9 depends on 8.
   It is the user's call to start.
3. **Owed to phase 7, and deliberately not built here:** volume re-entering an
   ODE rate law, which task 7.2 wants for the lactate exporter's `3P/r`. The
   radius is live on the driver but reaches no rate law, `VolumeEdge` carries no
   parameter slot to write it into, and an inbound edge is refused by name
   rather than left to resolve and never run. Delivering it means an edge kind
   gains a field, which by R15 is a conversation on `main` and its own phase.
   Task 7.2 now says so in the spec.
4. When writing any module: everything in phases 3 and 4's lists still holds,
   plus — flag a membrane protein on the module that *owns* the state, one
   outbound `VolumeEdge` per flagged state; and declare `extracellular_states`
   for anything whose millimolar is not referred to the cell's volume, which for
   Core A′ is `M_lac__L_e` and nothing else.

## Previous: phase 4 — the 60 s rebuild (2026-09-05)

Spec §11 phase 4, delivered as PR #45 from branch `phase4`. **The coupling is
now bidirectional in execution, not only in topology.** Live ODE pools re-enter
the stochastic block as recomputed rate constants, held piecewise-constant
between refreshes as the published model holds them. Five of the seven edge
kinds now execute — mass and currency (phase 1), catalytic and deferred counter
(phase 3), rate constant (this phase) — and **two remain declare-only: volume
(phase 5) and clamped.** *(Phase 5 has since landed the volume chain; one
remains.)*

**The mechanism (task 4.1): the constants live in the jump block's parameter
vector**, written by the hook, exactly as phase 3's catalytic channel writes the
ODE block's. The rejected alternative is the one the drafted transcription
design chose — mutable state on the sub-model struct — and the reason to reject
it is not style: a constant held there is invisible to `remake(prob; p = θ)`
*and* to `model_free_params`, so it could never reach a posterior, the
provenance table T1, or K6's identifiability Jacobian.

**Two protocol functions, both defaulting to empty**, the rate-constant twins of
phase 1's `contributed_states`/`contributions`:

```
rebuilt_params(m)               the module's own free parameters the rebuild fills
rate_constants(p, t, m, pools)  their values, given the pools its inbound
                                RateConstantEdges name, in mM
```

`RateConstantEdge` carries no `param_slot`, and one pool feeds many constants —
the nucleotide pools set all seventeen transcription rate constants — so the
edges name the inputs and the module names the outputs. `pools` arrives as an
argument rather than through `inputs()`, which phase 3 forbids across the
boundary.

**Where it fires.** After the debit and before the SSA step, so the pools it
reads are the ones the hook just left behind — the published order. One
correctness consequence worth knowing: phase 3 gated `reset_aggregated_jumps!`
on `isempty(d.debits)` alone, and a rate-constant write rewrites what every
propensity is computed from, so the gate is now "a debit or a rebuild happened
this handshake". A rebuild fires at the handshake whose end time is a multiple
of the edge's interval, so the declared nominal values hold for the first
interval and there is no rebuild at t = 0.

**Measured, not asserted:**

| What | Measured |
|---|---|
| task 4.2 refresh count | **10** in 600 s at a 60 s edge, **20** at a 30 s edge — counted from the recorded jump parameter vector, not from the schedule |
| task 4.2 written value | bitwise equal to the module's own law at that handshake's recorded pool |
| task 4.3 piecewise-constancy | rebuilt slot bitwise unchanged across each inter-refresh window while the pool moves at >150 of 180 handshakes |
| task 4.5 elasticity | 15 (km, pool) settings against the closed form `km/(km+pool)`, worst relative error **7e-9**; gain spans **0.0025–0.667**; the `km = 0.175`, 3.6529 mM row sits at **0.0457**, inside the 0.044–0.051 band phase 10 compares against |
| task 4.6, dynamics | drain-aligned, paired per seed, one row per pool: on the debited pool **+0.02% ± 0.02%** (5 s) and **+0.01% ± 0.02%** (60 s); on the product pool **−0.17% ± 0.16%** and **−0.04% ± 0.17%** — *none resolved above noise*, all far below D10's 1% |
| task 4.6, sawtooth | reported separately, on the debited pool: 60 s at **+0.65% ± 0.02%** against a closed form of **+0.64%**; 5 s at **+0.06% ± 0.02%** against **+0.04%** |
| task 3.8 re-run | `run_handshake!` now copies the jump parameter vector per handshake: worst extrapolation **0.019 s** per 6,300 s trajectory, up from 0.014 s, still ~500× inside K1's budget |

Full tables in `dev/scripts/rebuild_channel_result.md`, which names the job and
commit that produced it.

**Three things a reader should not over-read.**

1. **The granularity measurement was got wrong first, and how it was wrong is
   the part phase 13 needs.** The first version sampled at every handshake, and
   its headline "0.65% granularity cost" was the *sawtooth of the outstanding
   debit*: between drains a coarse configuration holds up to `drain − interval`
   seconds of unpaid cost, so its pools sit high by exactly that, and `argmax`
   landed at t = 599 — the instant furthest from the last drain. In closed form
   59 s × 40 particles/s ÷ 20,180 ÷ 18.13 mM = 0.00645 against the 0.0065
   reported: three significant figures, a deterministic bookkeeping offset
   needing no simulation. Three method points follow, all now in §12's
   amendment B and in D10 itself: sample at instants that are multiples of
   every drain compared; pair the difference per seed, because coarsening the
   drain changes how often the propensity aggregation is rebuilt and so
   consumes different randomness (three configurations at one seed give three
   different paths); and state the multiplicity behind any maximum, since a
   maximum over a noisy field is a selection statistic. With all three applied,
   **the dynamical effect is not resolved above noise at either granularity**
   on this toy, and the sawtooth agrees with its closed form to within one
   standard error.
2. **The granularity numbers are the toy's.** Its ATP pool is ~404,000 particles
   against a ~40 particle/s drain; the pools D10 is really about turn over in
   109 s (adenylate) and 30 s (guanylate), which is why D10 expects 60 s to fail
   *there* and 5 s to pass. Both rows here are below 1%; that bounds the
   mechanism and nothing else.
3. **The elasticity is the toy's law, not the model's.** What the table
   establishes is that the diagnostic recovers a *known* elasticity exactly, so
   phase 10's number will be the published rate law's and not the estimator's.

**A continuous cadence is refused, by name (task 4.4).** The spec offered
either implementing it or rejecting it; rejection is the honest option, because
the outer-loop mechanism of task 3.1 holds a constant between refreshes by
construction — which is precisely what makes task 4.3's assertion possible —
and a genuinely continuous cadence needs the `JumpProblem`-over-`ODEProblem`
shape 3.1 rejected. Running it at 1 s and calling that continuous would be a
label that overstates what runs. The error points at a shorter
piecewise-constant interval instead, which is what §10 R11's cadence comparison
actually varies. A declared-but-unexecuted continuous edge is still labelled a
deviation by `reduction_declarations`, unchanged.

**Ten refusals phases 10–12 inherit.** A rebuilt name that is not one of the
module's own free parameters; a name another module in **either** block also
declares (the `param_slot` dedup trap arriving on the rebuild side — with
seventeen genes and shared gene-expression globals this is the likely real
mistake, and across the boundary the two parameter vectors are separate so the
hook would rewrite one copy and leave the other); a pool no ODE module
integrates; rebuilt parameters with no edge; an inbound edge with nothing to
rebuild; an ODE module's outbound edge no jump module consumes; a *jump*
module's **outbound** edge, the direction convention read backwards; an `:ode`
module declaring `rebuilt_params`; two intervals on one module; and an interval
that is not a whole number of handshakes. Phase 3's catalytic `param_slot`
guard had the same one-block name scan and is widened to match.

**`drain_interval` is new on the driver**, defaults to the handshake interval,
must be a whole number of them, and is a labelled reduction when coarser. With
it came `driver_declarations`, which enumerates departures carried by the
driver's *policy* rather than by any module's declarations —
`reduction_declarations` takes models and cannot see them. It labels the coarse
drain and, as a carried-along fix, a non-fractional rounding policy, which
phase 3's own docstring already called "a labelled departure" while nothing
labelled it. `REDUCTION_CATEGORIES` gained `:coarse_drain` and
`:rounding_policy`.

**The pre-merge review changed the phase materially**, and `/check-PR`'s
report is the record: two blocking findings (the granularity number above, and
a §12 amendment that was owed and unwritten) plus eight majors. The three that
matter downstream: `clipping_census`'s fraction was per *handshake*, so a
coarse drain diluted it by exactly `steps_per_drain` — at 60 s a run in which
every debit clipped would have reported 1.7% and passed K5's 5% gate, and it is
now per drain with the pending accrual surfaced; `driver_declarations` could
not reach `reduction_report`, and the one script running a coarse drain never
called it, so the committed result file carried no label at all; and two
refusals were missing, a jump module's outbound rate-constant edge (the
direction convention read backwards, and the only remaining *quiet* mistake)
and an ODE module sharing a rebuilt parameter's name.

**Suite:** 1230 passed, 0 failed (job 16222708, on the final tree); 1126 before the phase.

### Next steps

1. Phase 5 (growth and volume) is the natural next one: it makes `radius_nm`
   live, and the conversion already takes it as an argument rather than closing
   over it, so that is a call-site change and not an equation change. It is the
   user's call to start it.
2. The ODE track (phases 6–9) remains independent and may still fan out.
3. When writing any module: everything in phase 3's list still holds, plus —
   a rebuilt rate constant must be one of the module's *own* free parameters and
   must carry a name no other module in *either* block uses; the rebuild law
   must be a function of the pools and of the module's *other* parameters, never
   of the slot it fills, which would compound its own previous value; and the
   consuming module declares `direction = :in`, the pool's owner `:out`.
4. **Known and deliberately unfixed:** a rebuilt slot is still an entry of
   `model_free_params`, so `build_turing_model` and the ABC path sample it and
   the hook discards the draw at the first refresh. Harmless today — no hybrid
   inference path exists — but at phase 10 that would be seventeen posterior
   dimensions coming back shaped like their priors. Phases 15 to 17 own the
   fix; the consequence is documented on `rebuilt_params`.
5. Check 7 and K5 are scored at the **published 1 s drain** (§12, amendment C).
   A coarse `drain_interval` makes each debit `steps_per_drain` times larger
   against the same pool while there are that many fewer of them, so its census
   is about our choice rather than the published model's.

## Previous: phase 3 — the 1 s handshake, on a two-module toy (2026-09-05)

Spec §11 phase 3, **the kill phase**, delivered as PR #44 from branch
`phase3`. **Neither of the phase's two stated kill conditions fired, and K5 did
not fire on the toy. The project continues.**

**What now runs.** A mixed ODE/jump composition returns a `HandshakeDriver`
instead of throwing (spec §2, G1 — the one-line refusal at
`src/orchestrator.jl:27` is gone). Phase 1 made mass and currency edges
execute; this phase adds catalytic and deferred counter, so four of the seven
edge kinds now run and three — rate constant, volume, clamped — remain
declare-only (G2). Every simulated second: protein counts fill
rate-law parameter slots through a `CatalyticEdge`, the metabolic block
integrates one second, accrued costs are debited against the pools through a
`DeferredCounterEdge` under the published clamped policy, and the stochastic
block advances one second.

**Mechanism (task 3.1): an outer loop over two stepped integrators**, mirroring
the published `hookSimulation` at `delt = 1.0` s. The two rejected candidates
are in the PR. The one worth knowing: a `JumpProblem` over an `ODEProblem` — the
SciML-native hybrid, and the obvious choice — makes propensities track the ODE
pools *continuously*, which is a different model from the published one and
leaves phase 4's task 4.3 ("propensities bitwise unchanged between refreshes")
with nothing to be true about. No new dependency: `init`, `step!` and
`reset_aggregated_jumps!` come from SciMLBase and JumpProcesses, both already
direct deps, so `Project.toml` is untouched.

**The two blocks keep separate state vectors** — ODE in mM over `Float64`, jump
in particles over `Int`. That is what makes the conversion a real boundary, and
it is the fact phases 4 to 12 most need to hold onto.

**Measured, not asserted:**

| What | Measured |
|---|---|
| conversion factor | 20,180 particles/mM at 200 nm, **derived** from Avogadro and a sphere |
| check 0, fractional carry | drift **0.0** particles at 630 and at 6,300 hooks; round trip exactly zero |
| check 0, deterministic | **252.0 → 2,520.0** — exactly linear, so the spec's rejection is now evidenced |
| check 0, stochastic | RMS **11.63 → 41.12** over 60 seeds, ratio 3.53 vs √10 = 3.16 |
| task 3.4 | every count and pool **bitwise unchanged** across all 600 handshakes |
| task 3.5 | 250-particle cost on a 100-particle pool: floors at **0.0**, deficit **150.0** exactly, repaid next hook |
| task 3.6 | 400 vs 800 copies: slot filled with exactly `n/20180.39`, flux ratio exactly **2.0**, nothing else moved |
| check 7 census | **0** deficits at nominal; **0 of 200** prior draws clip |
| task 3.8 wall-clock | **1.50–1.51e-06 s** per simulated second frozen (steady across horizons), 1.57e-06 s live at 600 s rising to 2.16e-06 at 60 s → **0.014 s per 6,300 s trajectory** worst case against a 10 s budget |

**Three things a reader should not over-read.**

1. **The wall-clock is a floor, not Core A′'s cost.** One gene and two metabolite
   states against seventeen and thirty-two. It establishes that the exchange
   carries no fatal per-handshake overhead; K1 is decided by task 13.7.
2. **The clipping census bounds the mechanism, not Core A′'s counter.** The toy
   drains ~40 particles/s from ~74,000. D13/D14 put the charged-tRNA counter at
   ~553 residues/s against a pool of order 10³, which is the case K5 is really
   about, and it is re-scored in phase 14.
3. **Nothing here executes the 60 s rebuild or the volume chain.** `RateConstantEdge`
   and `VolumeEdge` are still declare-only. Phases 4 and 5 hook into the same loop.
   *(Both have since landed; only the clamped edge remains.)*

**A new refusal phases 6–12 inherit: a state name may not be owned in both
blocks.** The blocks hold separate vectors, so one name for two states makes
every crossing that mentions it resolve to whichever block was asked first —
phase 2's aliasing bug arriving *between* blocks instead of inside one.
`_check_state_ownership` does span both blocks — it iterates every model
regardless of formalism — but skips any name the registry does not know, and
phase 10's transcripts are non-registry by task 10.2, so that is exactly the
case it misses. This surfaced because rewriting the test that pinned the old
mixed-formalism refusal showed `TranscriptionTranslation` +
`StochasticGeneExpression` had quietly *stopped* failing. Recorded as an
annotation on task 3.2 rather than a §12 amendment: it is a new rule, not a
contradicted one. Two more rules arrived with it — a module may not reach
across the boundary through `inputs()` or `written_states()`, and may not fill
a catalytic `param_slot` whose name a second ODE module also declares.

**`param_slot` now has semantics.** It was a required field on `CatalyticEdge`
that no code in `src/` read. It is resolved at build time to the declaring
module's own free parameter, and a slot that is not one is refused by name.

**Two facts about the test environment**, both cost time if met cold. The Julia
depot had been wiped, so the first run rebuilt the whole stack (~20 min). And
because caches are keyed on CPU target (`-C native`), alternating between the
login node and compute nodes invalidates them and forces a full recompile each
way — run the suite through Slurm and stay there.

**Suite:** 1126 passed, 0 failed (job 16213224); 1006 before the phase.

### Next steps

1. Phase 4, the 60 s rebuild, is the natural next one: it hooks into
   `handshake_step!` between the debit and the SSA step, where a comment marks
   the slot. It is the user's call to start it.
2. Phase 5 (growth and volume) then makes `radius_nm` live; the conversion
   already takes it as an argument rather than closing over it, so that is a
   call-site change and not an equation change.
3. The ODE track (phases 6–9) remains independent and may still fan out.
4. When writing any module: a state name may not be owned in both blocks; debits
   to ODE pools go through a `DeferredCounterEdge`, never through an affect; and
   a catalytic edge's `param_slot` must name the declaring module's own free
   parameter.

## Orientation note added (2026-09-05)

`dev/notes/2026-09-05-reading-the-coupling-figure.md` reconciles the coupling
figure against what phases 0–3 delivered, for anyone navigating by the picture
rather than by the phase list. Three points a future session should not
rediscover: `fig1r_state_graph_reduced.pdf` is superseded by
`fig1c_state_graph_corea.pdf` (tRNA charging moved to the ODE block, §12
amendment 1); the figure's HOOK, REBUILD and GROWTH devices are phases 3, 4 and
5 while its boxes are phases 6–12, so nothing merged so far builds a box; and
the inference layer of phases 15–17 has no representation in the figure at all.
Docs only — no decisions, and the spec wins on any disagreement.

## Previous: phase 2 — several jump modules compose (2026-09-04)

Spec §11 phase 2, delivered as PR #43 from branch `phase2`. **Two or more
jump modules now compose correctly, and a jump module can read and write a
declared peer's state.** The three gene-expression modules of phases 10–12 may
assume composability; the drafted transcription design
(`dev/archive/openspec/changes/add-corea-transcription/design.md`) said that
`build_problem` "already dispatches on `formalism = :jump`; the existing
stochastic gene-expression models exercise that path", which was true for one
module and false for a composition (spec §2, G3). It is true now.

**The `reactions` contract changed shape.** `reactions(m)` returns
`Reaction(rate, affect!)` values written in the module's *own* coordinates —
`rate(u, p, t, u_inputs)` and `affect!(u, u_inputs)`, the same arguments
`dynamics` receives — and `_build_jump_problem` wraps each in a
`ConstantRateJump` over views of the composed vectors using the
`SubModelContext` it previously computed and discarded. A module cannot
address a slot outside its slice whatever position it is composed at; nothing
captures `p`, so `remake(prob; p = θ)` on the ABC path is unchanged. A module
still returning `ConstantRateJump`s is refused at build time by name. The
alternative — passing an explicit index context and having authors write
`u[ctx.s[1]]` — was rejected because it relies on the discipline whose absence
is the bug. Both shipped jump models are converted and reproduce their
pre-change seeded trajectories event for event (`test/fixtures/ssa_reference.jl`,
regenerated by `dev/scripts/make_ssa_reference.slurm`).

**Peer writes are declared with `written_states(m)`** — the jump-side twin of
phase 1's `contributed_states`, and a §12 amendment (2026-09-04). The spec said
"gated on an outbound edge", but no edge kind can name a non-registry species
and phase 10 keeps the transcripts outside the registry, so decay's write to a
transcript could carry no edge. Now: `written_states ⊆ inputs` (resolver
check); `u_inputs` is a `PeerView` whose `setindex!` throws, naming module and
state, unless the write is declared, so removing the declaration makes the
write fail at its first firing; where the written state *is* a registry species
the resolver also requires a mass or currency edge on it, `:in` where the
module consumes the pool and `:out` where it produces into it, and an outbound
edge alone satisfies the inputs contract for that species (the pool is an input
only as the write channel). The converse is not required: an inbound edge may
be a pure read. An ODE module listing `written_states` is refused by the
resolver and pointed at `contributed_states`. The three declaration checks
run in `resolve_coupling`, so a module checked alone hears them; the write
refusal itself is at run time, in the orchestrator's `PeerView`. Two facts about the
fixture: it was generated on a tree whose `src/` equals the merge base
(`e03d102`), and it is valid only while the random stream is unchanged — a
JumpProcesses or Julia RNG change invalidates it legitimately, so a test 2.6
failure after a Manifest bump means "rerun the slurm script", not "regression".

**Consequences for phases 10–12.** Transcription owns the 17 transcripts (plus
counters) and writes nothing of a peer's. Translation lists the transcripts in
`inputs()` and reads them in its propensities; it writes only its own proteins
and counters. Decay lists the transcripts in both `inputs()` and
`written_states()` and decrements them through `u_inputs`; its task 12.2 now
reads "throwing once the `written_states` declaration is removed". None of
these writes is a registry species, so none needs an edge for the write; the
deferred-counter, rate-constant and clamped edges are unaffected. Debits to
ODE pools still go through the hook phase 3 builds, never through an affect.

**Done-when, measured.** Composed `BirthOwner` + `PeerBirthDeath` against a
hand-written `BirthDeath`, λ = 12, 400 replicates each at ten relaxation
times: means 12.04 (composed) and 12.12 (single), variances 13.68 and 11.71, against tolerances of 0.69 on each mean from λ and 4.9 on the variance difference. Task 2.4's peer read: over 200 replicates the mean firing count went from 19.78 at X = 20 to 39.47 at X = 40, a ratio of 1.995 against a four-standard-error tolerance of 0.155.

**Suite:** 1006 passed, 0 failed (job 16185576, after both review passes; 1002 at job 16185348 before them); 932 before the phase.

### Next steps

1. Phase 3, the kill phase: the 1 s handshake on a two-module toy, with
   wall-clock measured. It is the user's call to start it.
2. The ODE track (phases 6–9) is independent of phases 2–5 and may fan out.
3. When phases 11 and 12 are written: read peers through `inputs()`, write only
   through `written_states()`, and keep every ODE-pool debit on a
   `DeferredCounterEdge`, never in an affect.

## Previous: phase 1 — a module contributes to a state it does not own (2026-09-03)

Spec §11 phase 1, delivered as PR #42 from branch `phase-1`. **Mass and currency
edges now execute rather than merely resolve.** Two protocol functions, both
defaulting to empty: `contributed_states(m)` names registry states of *other*
modules this one adds derivative terms to, and `contributions(u, p, t, m[,
u_inputs])` returns one signed term per name as a static vector. The
orchestrator resolves each name to the owner's global index (new `contrib_idxs`
on `SubModelContext`) and adds the terms after the per-module slices are
assembled. Nothing in the five existing models changed, and the
`TranscriptionTranslation` trajectory is byte-identical to a fixture generated
before the change (`test/fixtures/txl_reference.jl`, regenerated by
`dev/scripts/make_txl_reference.slurm`).

**One amendment, in §12.** The spec said *outbound* edges. A module that draws on
a foreign pool declares an *inbound* edge, and that consumption is a derivative
term the owner never sees unless executed, so the channel and its drift check
cover mass/currency edges in **both directions** on non-owned dynamic registry
species. Approved at planning time, before implementation.

**What the resolver now enforces** (`_check_contributions_consistency`): a
contributed species must be a registry name and not chemostatted; where a module
declares coupling, the set of its contributed states must equal the set of
non-owned dynamic registry species on which it has a mass or currency edge, in
either direction. A module with contributions but no edges is *not* skipped.
Ownership of the target is the orchestrator's check, so standalone
`resolve_coupling(module)` still succeeds and reports the species as unowned
(phase 6.5 depends on that). A `:jump` module declaring contributions is an
error in the resolver; its mass and currency edges are declared and resolved but
not held to the channel, because its writes go through its reactions, which
phase 2 builds.

**Consequences for the module phases (6–9).** Every module that produces into or
draws from a pool it does not own declares the edge *and* lists the species in
`contributed_states`, returning the signed term from `contributions`. Glycolysis
contributes to ATP/ADP/Pi/NAD(H); PTS to PEP/pyruvate and the carrier states are
its own; charging to ATP, AMP, PPi. Five `CoreAStub` fixtures in
`test/test_resolver.jl` gained `contribs = [...]` for this reason.

**State container (task 1.6).** Re-taken at 32 states; numbers in
`dev/scripts/bench_rhs_containers_result.md` (Slurm job 16184994, commit b14839a):

| RHS | bytes / call | ns / call | Tsit5 solve | Rodas5P solve |
|---|---|---|---|---|
| legacy out-of-place (no contributions; Vector→SVector conversion added) | 3152 | 2087 | 3.9 ms | 18.4 ms |
| **phase-1 static out-of-place** | **0** | **26** | 0.4 ms | 7.6 ms |
| hand-written in-place `Vector` | 0 | 11 | 0.2 ms | 4.2 ms |

The in-place row is one hand-written function with no per-module dispatch, so it
bounds what a mutating framework could reach rather than what one would cost;
reaching it would rewrite every `dynamics` in mutating form and break ForwardDiff
through `remake(p=Dual)` without a `DiffCache`. The legacy row needed an explicit
result conversion: it handed each module a plain `Vector` slice, so a
broadcasting `dynamics` returned a `Vector` and OrdinaryDiffEq refused the solve;
the real models only ever worked by returning `SA[...]` by hand.

Decision: static out-of-place stays. `_build_rhs` now holds the modules as a
`Tuple` and every index as an `SVector{_,Int}`, so slicing, `reduce(vcat, …)`
and the contribution fold are all static; the composed RHS allocates nothing on
the 32-state doubles, asserted in `test/test_contributions.jl`. Two things to
know: (1) the zero-allocation claim is the framework's, not every model's —
`TranscriptionTranslation`'s own `dynamics` branches on `gene_names` at runtime
and is not inferable, so a composition containing it still allocates. Measured
in the same benchmark: 560 → 224 bytes per call, but **549 → 866 ns per call**,
because the uninferable return type now goes through dynamic dispatch inside the
tuple machinery. Nothing in Core A′ is built from that model, and the Core A′
modules return static vectors, but lifting the gene count into a type parameter
is now a real follow-up rather than a nicety. (2) At most 31 sub-models compose: `Base.Any32` matches any tuple
of 32 or more and Base stops unrolling tuple `map` there, and the guard says so.

**Pre-existing side finding, out of scope.** Multi-gene `TranscriptionTranslation`
`dynamics` allocates `Vector{eltype(u)}`, so calling it directly with Float64 `u`
and Dual `p` throws; harmless in `infer`, which promotes `u` first.

**Suite:** 932 passed, 0 failed (job 16171912); 829 before the phase.

### Next steps

1. Phase 2 (several jump modules compose) can start; it is on the framework
   track and independent of the ODE track (phases 6–9), which may now fan out.
2. When phases 6–9 are written: the `contributions` term for a currency edge is
   the *net* rate of that species across the module's reactions; declare one
   edge per (species, direction) that actually occurs.

## Previous: coupling figure redrawn with charging in the ODE block (2026-09-03)

New figure `dev/notes/figures/corea-coupling/fig1c_state_graph_corea.{pdf,png}`,
built by `make_corea.py` from fig 1r's machinery with the tRNA charging node
moved onto the ODE grid and its edges redrawn by kind. Fig 1r is untouched and
kept as the record of the wave plan's placement; spec §2 now cites fig 1c and
§12 has a dated entry. Two things to know before rebuilding: fig 1r's
byte-identity check against the shipped fig 1 raster cannot pass on the cluster
(Graphviz 2.44 renders a larger canvas), so fig 1c reports the mismatch and
continues, and fig 1r itself does not build here for the same reason. No
`--verify` step and no ImageMagick dependency. The README records the
judgement calls, including that currency traffic is drawn by fig 1's pool-node
convention rather than as a labelled edge into Nucleotide.

## Previous: executive summary added to the spec (2026-09-03)

`spec/spec.md` now opens with a §0 executive summary, eleven bullets written
for a scientist who knows whole-cell modelling but not this project. It carries
no decisions and no status; for current status it points here. The header's
"Last amended" date is set to 2026-09-03, matching the §12 entry. Nothing else
in the spec changed. Next step is unchanged: phase 0 of §11.

## Previous: the spec is amended for an unshared-parameter boundary (2026-09-03)

Four amendments to `spec/spec.md`, all logged in its §12 with evidence. **Read
that log first**; this is the summary.

**The finding.** Core A′ has **no parameter shared between the ODE block and the
stochastic block**, and that is inherited from the published model, not
introduced by our reduction. Metabolism went through SBtab balancing and gene
expression did not; the derived parameter-coupling figure draws them as separate
panels with no edge between them; and 22 of 23 upstream ODE synthetase reactions
are commented out to avoid duplication.

**Amendment 1: the lumped tRNA charging step moved to the ODE block.** This is a
**correction, not a departure**. The scoping note always put it there — its
CME-side count is 52 reactions with no charging reaction, both tRNA species are
in its dynamic-ODE-state list, and the charged pool is in its energy-interface
table. `dev/plans/reduced-syn3a-wave-plan.md` assigned it to the CME and the spec
inherited the error. The frozen registry agrees with the note, marking both
species metabolite-scale.

It also removes 3.49 million jump events per trajectory. Charging fired 553 times
a second, 353 times every other stochastic event combined, which was a
forward-cost problem before it was an inference one.

**Two costs of that move, both recorded rather than buried.** The dominant
adenylate forward channel becomes two-stage and buffered by the tRNA pool size,
which is a quantity we assert — about 81% of ATP turnover was charging, and its
flux now contains no stochastic-block quantity. And the non-smooth boundary
*relocates* rather than disappearing: translation's charged-tRNA counter debits
~553 residues per second against a pool of order 10³ particles, so it can clip on
ordinary Poisson fluctuation. Kill criterion K5 may be more likely to fire, not
less.

**Amendments 2 to 4.** The unshared-parameter finding is recorded as new decision
D13, accepted as a first-stage assumption with the extension path written up in
the survey note. The inference architecture becomes a three-block conditional
scheme (D10 rewritten), with the path-update mechanism deliberately deferred to
phase 16 — because with charging gone the stochastic block is purely first order
and may need no particles at all. And the joint-versus-cut comparison arm is
**dropped**: `src/boundary.jl` matches parameter names to decide what to pass, so
for Core A′ it passes nothing.

**One claim retracted.** An earlier draft of D10 said conditioning on the path
makes the ODE block smooth. It does not: the clip depends on the ODE pool and
hence on the ODE parameters.

**Nine defects fixed in the same pass.** The most serious: translation credited
uncharged tRNA without ever debiting the charged pool, so the composed model had
no steady state. Also the adenylate exhaustion time cannot survive a mass-action
rate law, check 8's summation theorem omitted the charging rate constant, the
charging acceptance test was circular against its own calibration, and §2's
reaction count was wrong twice. All nine are listed in §12.

**Phases 9 to 12 renumbered** so charging precedes translation: charging 12→9,
transcription 9→10, translation 10→11, decay 11→12. Translation's rate constant
reads an ODE state charging owns, so the old order had the dependency backwards.
The ODE track is now phases 6 to 9 and is **not** a clean fan-out, since phase 9
depends on phase 8.

**Also changed:** the survey note
`dev/notes/modular-bayesian-inference-heterogeneous-modules.md` gained a section
on this boundary and what the cut and iterative protocols would need if a shared
parameter ever appeared; the scoping note gained a clarifying row; the wave plan's
superseded header records where the charging error entered.

### Next steps

1. Review the amended spec, starting at §12, then D13, D14 and the rewritten D10.
2. Then phase 1, still alone: a module contributing to a state it does not own.
   It is now a prerequisite for charging as well as for the other ODE modules.
3. Open questions worth knowing: the tRNA pool size is a single asserted number
   with three consequences and no value yet, and whether protein degradation is a
   published reaction at all is unresolved (phase 11 task 9).

---

## This session: OpenSpec out, one authoritative spec in (2026-09-03)

`spec/spec.md` is now the authoritative document for Core A′ — 1,860 lines, 18
phases, 135 tasks each carrying its own verification clause. It replaces the
OpenSpec workflow entirely. `openspec/` moved to `dev/archive/openspec/`,
read-only, so the frozen wave-0 interface requirements and the four drafted
module designs stay citable.

**Nothing executable changed.** `src/` and `test/` are untouched.

### The four drafted changes were untracked

`openspec/changes/add-central-glycolysis`, `add-pts-transport`,
`add-nucleotide-recycling` and `add-corea-transcription` were never `git add`ed.
They are now at `dev/archive/openspec/changes/`, still untracked. **`git add -A`
before committing** or they are lost outright — they are not in history and
cannot be recovered. Their derived findings are absorbed into `spec/spec.md` §4
and into the scoping note's correction table, but the designs themselves are
worth keeping.

### What the spec changed about the plan

**The wave ordering is reordered, and `dev/plans/reduced-syn3a-wave-plan.md`
carries a superseded header saying so.** Four framework gaps were verified in
source this session and none of them appears in the wave plan or in the four
drafts:

| Gap | Where |
|---|---|
| Mixed ODE/jump composition is refused in one line | `src/orchestrator.jl:27`, pinned by `test/test_stochastic_ge.jl:58` |
| No execution layer for coupling — no callback, no periodic hook, no operator splitting anywhere | six of seven edge kinds are declare-only |
| Jump composition mis-indexes state and parameters — the contexts are computed and discarded, and `reactions` gets no inputs | `_build_jump_problem` |
| Inference dispatch reads only the first module of a composition | `src/inference.jl:84` |

Two of the fixes change the sub-model protocol, and the wave plan freezes those
files against module branches — so doing them after the seven modules re-opens
seven merged PRs. They move ahead of the modules. The 1 s handshake becomes
**phase 3, the kill phase**, proven on a two-module toy with wall-clock measured
before any module is built.

One drafted design's central assumption is wrong and is corrected in the spec:
`add-corea-transcription/design.md` says the jump path is already exercised by
the existing models. True for one module, false for a composition.

### Five corrections of record added to the scoping note

Absorbed from the four drafts, in the note's own inline correction table: the
Michaelis-constant column trap (8 of 32 constants differ, one by 227×); the
cross-file trap being wider than recorded (all five recycling reactions, GK1 by
54× and PPA by **902×**); the base-to-nucleotide mapping bug (makes every
transcription rate constant **1.9× too sensitive to GTP**, on the only ODE→CME
channel); the PTS phospho-split, which the model's own data files do specify; and
transcription's pyrophosphate, which the note's phosphate accounting omits.

Plus one measurement: **channel 4's elasticity is ~0.045**. Live, bidirectional,
and weak. The spec turns this into a kill criterion on the posterior rather than
on the gain, because 0.045 costs tens to hundreds of cells, which is affordable.

### Decisions taken, so they are not re-litigated

- Scope runs through synthetic recovery, coverage and per-module calibration.
- The claim is calibrated inference across the boundary; the architecture is the
  enabling result, not the claim.
- First target set is six parameters, **and it deviates from the scoping note**:
  the polymerase turnover constant is replaced by the decay constant, because
  only the product of the former and the promoter strengths enters the rate law
  and the cap never binds, so the pair is exactly degenerate. The ptsG promoter
  is added as the headline, being the only one crossing by two channels.
- ~~The protocol comparison is joint versus explicit cut.~~ **Reversed by the
  later amendment:** the cut arm is dropped too, because `src/boundary.jl` matches
  parameter names to decide what to pass and Core A′ shares none. Both the cut
  and the iterative protocol are now §7 non-goals.

### Three findings carried as unverified

Derived this session, in no note, not checked against a run. Each is marked in
§9 with the phase that settles it:

1. ~~Whether the stochastic block's likelihood is closed-form (phase 12).~~
   **RESOLVED by the later amendment**: moving charging out makes every remaining
   reaction first order, so the kernel is closed form and factorises over genes.
2. Whether the charged-tRNA channel is weaker than transcription's (now phase 11).
   The scoping note hopes it rescues the reverse direction; a first pass suggests
   the opposite.
3. Whether protein fold change over a cycle reaches two (now phase 11). A first pass
   suggests it may fall well short.

### One thing to know about CLAUDE.md

It is **gitignored** (`.gitignore:8`, the `/*.md` root pattern). It was updated
this session to point at `spec/spec.md`, but that edit is local only and will not
reach another clone or a teammate. If the spec pointer should travel, CLAUDE.md
needs force-adding or the pattern needs narrowing.

## Next steps

1. `git add -A` (**mandatory** — see above), review `spec/spec.md`, commit and
   open the PR. Phase 0's remaining items are the finding-by-finding diff (0.2)
   and the test-suite confirmation (0.6).
2. Then phase 1, alone: make a module able to contribute to a state it does not
   own. It is the prerequisite for the three ODE modules, so nothing else starts
   until it lands.
3. Then the four-way fan-out: the ODE track of phases 6 to 9 concurrently with
   the framework track of phases 2 to 5. Phase 9 depends on phase 8.

## Open questions this session did not settle

In `spec/spec.md` §9, with the three unverified findings above. The two that most
change the work: the closed-form likelihood question, and what handshake
granularity the pools require — the GTP pool turns over in half the rebuild
interval, so 60 s is expected to fail.

---

Everything below is the handoff from the wave-0 sessions, kept for context.

**Session date:** 2026-08-28
**Branch:** `refactor/split-organism-from-framework`

## This session: split the organism from the framework (2026-08-28)

`src/corea/` held two different kinds of thing under one name: the reduced-syn3A
species registry (organism data) and the edge kinds, resolver, loader and labels
(framework). Filing the framework under an organism name would have made a second
organism reach sideways into `corea/` to compose itself, so the split ran the
other way — `src/` root was already the framework layer, so the four framework
files moved up into it and only the organism kept a directory:

```
src/edges.jl  src/resolver.jl  src/loader.jl  src/labels.jl   <- from src/corea/
src/organisms/coreA/registry.jl                               <- from src/corea/
```

Four test files renamed to match (`test_corea_edges.jl` → `test_edges.jl`, and
likewise resolver/loader/labels). A test is named after the source file it
covers, so `test_corea_registry.jl` keeps its name; `corea_test_models.jl` keeps
its name because it is a shared `CoreAStub` double with no corresponding source
file, and renaming it would be churn. (It is not itself organism-specific — it
names no registry symbol. Neither split is clean for tests: all four renamed
framework tests still use real registry species names, because the framework
validates against the registry.) All nine moves are git renames, so history
follows. 829/829 tests pass, identical to the last pre-move run (job 16003213,
whose `src/` and `test/` trees are byte-identical to the merge base) — that
count identity is the check that nothing was dropped in the rename.

**Timing was the reason to do it now.** Wave 1 fans out into seven parallel
branches that all add sub-model files here. `dev/plans/reduced-syn3a-wave-plan.md`
gained a "Where the files go" section under Wave 1 fixing the destination
(`src/organisms/coreA/<module>.jl`) so seven branches do not invent seven
locations.

**What this did NOT do:** decouple the framework from Core A′. `resolver.jl`
reaches for nine registry symbols (`is_registered`, `is_chemostatted`,
`is_dynamic`, `dynamic_species`, `species_group`, `species_index`, `held_value`,
`COREA_SPECIES`, `TRANSCRIPTION_ATOL`) and `loader.jl` four (`is_registered`,
`species_entry`, the `SpeciesEntry` layout, `TRANSCRIPTION_ATOL`). `edges.jl`
and `labels.jl` name none — so the split is two clean, two coupled. Every one of
those calls is inside a function body, resolved at call time, so the include
order in `src/InferCell.jl` is a reading convention and not a load-time
constraint; the comment there says so. Parameterising resolver and loader over a
registry object is what organism #2 costs, and it is deliberately unpaid. Out of scope for the same reason: the
OpenSpec capability id `corea-interface` and `docs/api/corea-interface.md`, both
arguably misnamed now, but not worth renaming with wave 1 about to start.

---

## Previous session: archived the change (2026-08-28, after #38 merged)

PR #38 merged as `d8ecf13`. This session ran `/opsx:archive
establish-corea-interface` — resolving the decision left open in "Next steps"
below in favour of archiving. Pre-archive checks: all 4 artifacts done, 34/34
tasks ticked, and all three delta specs verified byte-identical (requirement
bodies) to `openspec/specs/corea-interface/`, so no sync ran. The change
directory moved, as a pure git rename, to
`openspec/changes/archive/2026-08-28-establish-corea-interface/` on PR #39.

**Next:** merge PR #39, then propose the seven wave-1 changes against
`openspec/specs/corea-interface/` (see step 2 under "Next steps" below —
still current).

---

Everything below is the handoff from the PR #38 sessions, kept for context.

## What this session did

Implemented OpenSpec change `establish-corea-interface` — wave 0 of the Core A′
port, per `dev/plans/reduced-syn3a-wave-plan.md`. The change was proposed and
applied in the same session, so `openspec/changes/establish-corea-interface/`
carries the proposal, three delta specs, design and tasks alongside the code.

Wave 0 is contract only: it declares and validates a boundary, and executes
nothing. Wave 2 is where the resolved edges start driving actual coupling.

### New source

| File | What it holds |
|---|---|
| `src/organisms/coreA/registry.jl` | The 32 dynamic states and 5 chemostats, named and ordered once |
| `src/edges.jl` | The seven `CouplingEdge` kinds from fig1r's legend |
| `src/resolver.jl` | `resolve_coupling`, its checks and its reports |
| `src/loader.jl` | Provenance-carrying parameter import, cross-file ambiguity report |
| `src/labels.jl` | `reduction_declarations` — enumerating what is ours, not the model's |

### Changed source

- `src/parameters.jl` — added `ParameterSource` and a seventh `provenance` field
  on `InferParameter`, behind a six-argument outer constructor so all 54
  existing construction sites (47 in `src/models/`, 7 in `test/`) work
  untouched.
- `src/interface.jl` — added `coupling`, `module_id` and `reduction_notes`, all
  with defaults. `inputs` is unchanged.
- `src/orchestrator.jl` — `_resolve_coupling` now calls `resolve_coupling`;
  `_validate_shared_params` warns when one parameter name arrives from two files.
- `src/InferCell.jl` — includes and exports for the above.

### Two decisions worth knowing

**The boundary hazards became fields, not hard-coded behaviour.** The clipped
`max(0, ·)` ATP drain and the 60 s piecewise-constant rebuild are both
declarable, and both default to what the published model does. Departing from
the published model is now something an author has to type, and
`reduction_declarations` enumerates every departure so it can reach a report.
This is how the scoping note's two open questions are handled without answering
them prematurely.

**The loader parses SBtab-shaped TSV with Base only.** `DelimitedFiles` stopped
being a stdlib at Julia 1.9, so using it would mean a new `[deps]` entry, a
`[compat]` bound, and a network fetch. Compute nodes have no network. The format
needs no quoting logic, so a small Base parser was the lower-risk choice.

## Two pre-existing problems fixed in passing

Both were broken on `main` before this branch, and both blocked this change's
own verification steps:

1. **The test suite could not run on this cluster at all.** `Pkg.test()` resolves
   a fresh test environment needing Aqua, Aqua was not in the Julia depot, and
   compute nodes have no network — so every `sbatch test/run_tests.slurm` died in
   ~20 s with `Could not resolve host: pkg.julialang.org`. Fixed by populating
   the depot from the login node, which does have network and does have Julia at
   `/apps/modules/software/Julia/1.10.5/bin/` (the wrapper needs `EBROOTJULIA`
   set and its own `bin` on `PATH`). **If the depot is wiped, this recurs** — see
   `reference_cluster_env` in auto-memory.
2. **`mkdocs build --strict` was failing.** `docs/positioning.md` was deleted in
   `390aa22` but was still referenced from `mkdocs.yml`'s nav *and* from a link
   in `docs/index.md`. Under `strict: true` either one aborts the build, so
   `.github/workflows/docs.yml` was red. Both references removed.

## Status

- `openspec validate establish-corea-interface --strict` — passes.
- `mkdocs build --strict` — passes, with the new `docs/api/corea-interface.md`
  rendering. Verified in a scratch venv, since mkdocs is not installed on the
  cluster.
- Julia test suite — **759 passed, 0 failed, 0 errored** (job 15972827, ~3m
  wall; 701 before the review-driven hardening, 269 before this change). All
  34 tasks in `tasks.md` are ticked.

Two failures were found and fixed along the way, both worth knowing about:
`SpeciesEntry`'s validating constructor originally took eight untyped positional
arguments, which is the signature Julia auto-generates, so it overwrote the
generated one and made precompilation illegal — it is an inner constructor now.
And `test/corea_test_models.jl` extended `states` after a bare `using InferCell`,
which Julia rejects; it needs an explicit `import`. That second one silently took
all five new test files with it, so the first green-looking run had in fact never
executed any of the new tests. Worth remembering as a failure mode: a passing
count that did not go *up* is not a passing run.

## Pre-merge review (2026-08-27, later session)

`/simplify` + `/check-PR` ran against PR #38: nine parallel review agents,
every MAJOR finding adversarially verified. Verdict: merge after fixes, all of
which are applied on this branch. The substance:

- **Hardened the contract** where the review found silent-pass gaps, all
  additive validation: an inbound `MassEdge` must appear in `inputs()` (the
  drift wave-1 authors would hit — only `inputs` wires a state into dynamics);
  producer-with-no-consumer is now a reported dead end (`DeadEnd` gained
  `missing_role`, replacing `consumers` with `modules`); a `ClampedEdge` on a
  chemostat must match the registry's held value; `conc_<species>` imports are
  checked against the registry row's `initial_value` (the GTP 1.6627-vs-0.1
  trap now fails at load); a `governing` declaration binds even with a single
  holder; truncated TSV rows and misspelled `Informedness` cells error instead
  of being skipped; `CurrencyEdge.pool` is registry-checked; positional edge
  construction validates (inner constructors).
- **`DeferredCounterEdge` gained `smoothing`**, required exactly when
  `clip = :smoothed` — the edge-kinds spec's "parameter controlling the
  smoothing is exposed" clause, previously unimplemented.
- **Simplified**: vocab validation consolidated on `_check_vocab` (now in
  `parameters.jl`, shared with the registry's gstd⟺informedness invariant);
  `deviates_from_published` derives from `deviation_reason`; dead code dropped
  (`_module_name`, unused accessors, write-only `SourceTable.path`, unreachable
  `state_index::Nothing` arm); six unused exports removed; corea exports moved
  into their own files so seven wave-1 branches don't all append to one block
  in `src/InferCell.jl`.
- **Spec/docs reconciled with the code**: the edge-kinds table no longer names
  a `debited_pool` field that never existed, marks which fields default to the
  published model's behaviour, and the unknown-kind failure is honestly
  resolution-time; design.md sketches and the informedness vocabulary now match
  the source.

Wave-1 advisories the review surfaced but deliberately did not act on: lower
`ResolvedEdge`s into concrete typed callback state before any hot path iterates
them; resolve chemostat `held_value`s to plain `Float64` at build time if an
RHS ever reads them; assert registry-vs-table agreement when wave 1 vendors the
real balanced tables. (A third advisory — the cost-with-no-payer throw blocking
standalone validation — was resolved by the later `claude code-review` pass
below.)

## Automated code review fixes (2026-08-27, third session)

`claude code-review` (high effort) reviewed PR #38 and reported 10 findings
plus below-cap items; each was verified against the code, design.md and the
spec deltas before acting. Seven findings plus four cleanups were fixed
directly, two were resolved as design decisions (user-approved), one was
documentation-only, and three cleanup suggestions were rejected (one would
violate the spec's "registry positions it touches" requirement; two were
YAGNI). The substance:

- **Standalone validation now works for importing modules** (design amendment):
  the cost-with-no-payer throw in `_find_dead_ends` is demoted to a report —
  the species shows in `unowned_states` and, absent a producer, as a
  `:producer` dead end. The edge-kinds spec delta's "A cost with no paying
  state" scenario was amended to match. **This gives up a check the assembled
  model needs** — in a complete composition a cost with no payer is an error,
  and now nothing fails on it — so the spec states that a successful resolve is
  not evidence of a closed boundary, and the obligation to assert completeness
  is recorded against wave 3 in `dev/plans/reduced-syn3a-wave-plan.md`. It is
  deliberately not a spec requirement here: promising behaviour this change does
  not implement is the exact failure the earlier review round flagged as
  blocking.
- **Hybrid modules unblocked**: `_check_inputs_consistency` only holds
  registry-species inputs to the typed contract, so a module with typed
  coupling can still read legacy state (mRNA, protein) through `inputs()`.
- **Clamp payloads compared edge-vs-edge**: two clamps on one species must
  agree on `held_value` even when the registry records none
  (`_check_clamp_agreement`).
- **Chemostatted inputs get a real diagnostic**: the orchestrator now points at
  the ClampedEdge + fixed-parameter pattern instead of "not owned by any
  sub-model". Wiring held values into dynamics stays a wave-2 non-goal
  (documented in design.md).
- **Loader hardening**: registry agreement uses `atol=5e-5` (the 4-decimal
  transcription's half-unit) instead of exact `==`, so full-precision wave-1
  tables won't spuriously fail; the truncation guard covers the GeometricStd
  and Informedness columns; a non-empty unparseable or NaN gstd throws instead
  of misclassifying; the default logical file name is the extension-free
  basename, matching the registry's `central_balanced`/`nucleotide_balanced`
  names (the old `basename(path)` default could never match them, and the
  registry comment claiming the loader resolves logical names to paths was
  corrected). The `conc_<species>` identifier convention is now documented in
  the registry so wave-1 tables adopt it rather than silently killing the
  agreement check.
- **Jump path parity**: `_build_jump_problem` now runs
  `_validate_shared_params`, so `:jump` compositions get the shared-parameter
  equality check and the cross-file provenance warning.
- **Cleanups**: `RateConstantEdge`'s keyword constructor no longer silently
  discards an explicit `interval` under `cadence=:continuous` (sentinel
  default); duplicate `:asserted_prior` labels deduped via `unique_params`;
  `species_in_group` reuses `_check_vocab`; two quadratic `reduce(vcat, …)`
  flattened.

`CoreAStub` gained a `form` (formalism) field for the jump-path test. Suite:
**788 passed, 0 failed** (job 15974254; 759 before this session).

After that session, `7a7d010` ran the delta→main promotion: the three specs now
also live under `openspec/specs/corea-interface/`, byte-identical to the deltas
modulo the title header. The sync that earlier drafts of this file listed as a
pending next step is therefore **done, in-branch, before merge**.

## Fourth review round (2026-08-28)

A fresh `/check-PR` (six agents, adversarial verification) plus a second
`claude code-review` pass (8 finder angles, 13 verifier passes) ran over the
whole PR. One finding was CRITICAL and design-level; everything confirmed was
fixed on this branch. Suite: **829 passed, 0 failed** (job 16003213, 1m11s;
788 before this round). `openspec validate --strict` passes.

- **The kind-agreement collision unit was redefined — the spec amendment of
  this round.** The spec (and `_check_kind_agreement`, faithfully) treated any
  two kinds on one global `(species, direction)` pair as a disagreement. But
  the published boundary puts three kinds on ATP and on GTP at once — currency
  traffic, a deferred-counter debit, a rate-constant rebuild — against only two
  directions, so by pigeonhole the flagship composition this contract was
  frozen for could not be declared without a resolver error. No test had
  composed two kinds on one species and passed, which is how three review
  rounds missed it. The amended rule: **mass and currency are mutually
  exclusive per (species, direction)** — two descriptions of one continuous
  transport — and every other kind combination coexists as distinct mechanisms.
  Both spec copies, the resolver, the docs and the tests changed together; a
  new test declares the full ATP triple and passes. The `RateConstantEdge`
  direction convention this depends on is now pinned: the module whose rate
  constants are rebuilt declares `:in`, the pool's owner `:out`.
- **Silent-pass gaps closed** (each verifier-confirmed): the converse
  inputs-drift check now covers `CurrencyEdge`, not just `MassEdge` — a
  currency consumer omitting the `inputs()` entry used to build and silently
  never receive the coupling; a `ClampedEdge` on a state another module
  integrates now throws (a value cannot be both held and evolving); a
  chemostatted species in a coupled module's `inputs()` now fails in the
  resolver with the actual remedy (drop the input, keep the ClampedEdge)
  instead of passing the contract and then always failing `build_problem` with
  circular advice — the orchestrator diagnostic remains as the backstop for
  legacy modules; `module_id` uniqueness is checked for participating modules
  (legacy duplicates still compose); `clip = :unclamped` is now a labelled
  deviation (`deviation_reason` recognised only `:smoothed`, so an unclamped
  pool — negative counts — shipped unlabelled, falsifying the "no departure
  reaches a result unlabelled" guarantee).
- **Labelling and provenance hardening**: `unique_params` prefers the
  provenance-carrying copy over a bare one, so `:asserted_prior` labelling no
  longer depends on module composition order; `ParameterSource` validates in an
  inner constructor (positional construction could bypass the informedness
  vocabulary); `ReductionLabel.category` is a validated vocabulary
  (`REDUCTION_CATEGORIES`, gaining `:unclamped_counter`), with the category
  derived per edge kind by `deviation_category` in `edges.jl` instead of a
  bare-else `isa` chain in `labels.jl`; the producer-side chemostat exemption
  is recorded in `chemostat_exemptions` like the consumer side; clamp-vs-registry
  agreement uses the shared `TRANSCRIPTION_ATOL` (5e-5) rather than exact `!=`;
  the loader warns when `role = :initial_condition` arrives outside the
  `conc_<species>` convention (the agreement check silently forfeits otherwise);
  the cross-file provenance `@warn` fires once per parameter per session.
- **Docs/specs reconciled**: `docs/api/corea-interface.md` no longer lists the
  demoted cost-with-no-payer check as a throw (the one place the bfac1a5
  demotion missed — found independently by four review agents); proposal.md and
  tasks.md 3.5/3.8 now describe the final contract; the state-registry spec's
  ownership requirement no longer calls an unowned state "an error" while its
  own scenario reports it; registry.jl names the upstream repo, commit and
  physical filenames (`Luthey-Schulten-Lab/Minimal_Cell` @ `db048ac`); the
  central fixture's header says its GTP row is *deliberately* stale rather than
  claiming to mirror the registry.
- **Simplifications applied** (from the review's Agent E): a `caught(f)` helper
  replaces the 5-line try/catch idiom at 31 sites; `RateConstantEdge`'s
  sentinel keyword constructor collapsed to a cadence-dependent default;
  `check_gradient_safety` has one return path; the loader's truncation bound is
  hoisted out of the row loop. Two suggestions deliberately not taken:
  `_owned_states`' Dict values are now read (by the clamp-ownership check), and
  the governing-file branch merge would lose the bespoke stale-table message.

## Next steps

1. Push, let CI go green, re-run `openspec validate establish-corea-interface
   --strict`, then merge PR #38. The delta→main spec sync is already done
   (`7a7d010`); do **not** run it again. After merge, either archive the change
   (`/opsx:archive establish-corea-interface`, the wave plan's assumption) or
   leave it open for amendment while wave 1 reads the contract — decide once,
   in one place.
2. Only then propose the seven wave-1 changes. A wave-1 proposal written
   against anything but `openspec/specs/corea-interface/` will invent its own
   interface instead of consuming this one. Propose all seven before applying
   any — that is the last good chance to catch an interface assumption two
   modules disagree about.

## Open questions this change did not settle

Deliberately deferred, and none of them changes the contract:

- Which clip policy Core A′ actually runs under for inference. All three are
  declarable; whether NUTS on the ODE block needs `:smoothed` is answered by
  trying it, in wave 3.
- Whether the 60 s rebuild stays piecewise-constant. Same shape — declarable,
  defaults to published, and the deviation should be measured rather than
  assumed. A wave-2 task on `add-cme-rebuild-60s`.
- The on-disk format and location of the real balanced tables. The loader takes
  a path and a logical file name; only the parser behind it would differ. Wave 1
  vendors them.

## Scope notes for the reviewer

Three things went slightly beyond the literal task list, each flagged rather
than absorbed:

- **`module_id` is a new protocol function** not named in `tasks.md`. The specs
  require coupling errors to name both modules involved; using the type name
  alone would name two instances of one type identically. It defaults to the
  type name, so nothing changes for the five existing sub-models.
- **The two `mkdocs` nav fixes** are unrelated to this change but were blocking
  its docs verification and CI.
- **`test/corea_test_models.jl`** establishes a test-double convention the suite
  did not have — no existing test file subtypes `AbstractSubModel`, because they
  all drive the five real models. The resolver cannot be tested without doubles.

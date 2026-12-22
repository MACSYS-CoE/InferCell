# M16 Confirmatory Freeze (`KIM-192`)

**Status:** Frozen BEFORE reading or simulating any held-out `52–105 min` ground truth or oracle truth comparisons (`/fred/oz022/tkimpson/infercell-m15-archive-2026-12-20/{dataset.jls,ppc.jls,dataset.md,summary.md}` remain unread as of this commit). All decisions below are locked strictly from M2's exploratory scan (`dev/scripts/m16_forward_prediction/scan_result.md`) and `SPEC.md`.

---

## 1. Intervention Arm (`do(a)`)

- **Mechanism (Option A — native named constant scaling):**
  `InferCell.Knockdown(Symbol("CHOLt.Const1"), 0.55)` applied post-draw via `InferCell.intervene`, scaling `CHOLt.Const1` by `1 - 0.55 = 0.45` at every minute and ODE step throughout the cycle (zero rebound, zero missing-species risk).
- **Target & dose:** `CHOLt.Const1` at `dose = 0.55`.
- **Empirical justification from M2 (`scan_result.md`):**
  - M15 posterior (`80 × 50` cells @ `180 min`): shifts doubling time from `100.40 min` to `127.95 min`, giving **paired `ΔT = +27.58 min` (`+27.5%`)** and **unpaired `μ_int - μ_base = +27.55 min`** (zero survivorship bias), **`11.8%` collapse**, **`0.0%` censoring at `180 min`**, and `0` ODE failures.
  - Prior (`:block` 6D, `80 × 20` cells): `+12.54 min` paired (`+12.0%`), `28.2%` collapse, `0.3%` censoring at `180 min`, strictly positive net-of-noise variance (`s² = 262.68 / 327.28 / 15.91 min²` for base / int / `ΔT`).
  - 6D-block share of 838D prior variance (`:block / :full838`): `77.6%` (baseline), `81.0%` (intervened), `121.4%` (`ΔT`).
  - Out-of-block metabolic comparators (`ENO.kcatF@0.68`, `PGK.kcatF@0.80`, `PFK.kcatF@0.78`, `FAKr.kcatF@0.90`, `SMuptake.Kcat_R@0.75`) either plateaued at `~+10–11%` or triggered an ATP-depletion collapse cliff (`ENO.kcatF@0.68` suffered `88.6%` collapse in the 6D prior and severe survivorship bias).

---

## 2. Simulation Horizons & Recorded Species

- **Within-cycle trajectory arm (F4C):**
  - `horizon = 6300.0` s (`105 min`, `minutes = 106`, `every = 60.0` s), starting from `t = 0`.
  - Scored held-out window: `t ∈ [53, 105] min` (`3180:60:6300` s, `53` timepoints).
  - Recorded species (`474` total):
    `vcat(SYN3A_M15_PANEL, :CellSA, :CellV, Symbol.("M_RNA_", syn3a_genes(m), "_c"))`
    (17 bulk metabolite pools + `CellSA` + `CellV` + 455 single-cell mRNAs). Per-block summary statistics / trajectories are extracted cleanly without bloated multi-GB raw `.jls` retention.
  - Note: Baseline doubling times MUST NOT be read from this `105 min` arm (`88.2%` of intervened and substantial baseline cells censor by `105 min`).
- **Doubling-time & large-intervention arm (F4D + `ΔT`):**
  - `horizon = 10800.0` s (`180 min`, `minutes = 181`, `quantity = :doubling_time`, `trajectory = nothing`, early-stop enabled at doubling or collapse) for **both** baseline and `CHOLt.Const1@0.55` paired arms.
  - M2 verified `0.0%` posterior censoring at `180 min` (`0.3%` in 6D prior) for both baseline and `CHOLt.Const1@0.55`.

---

## 3. Completion, Viability, Doubling-Time Estimand & Censoring Policy

- **Completion policy:** `completion = :none` (matching M15's synthetic generative model in which all 832 constants outside `SYN3A_M15_BLOCK` are fixed at `1.0`).
- **Viability & per-cell doubling time (`syn3a_doubling`, `prereg/kim-180` §1):**
  - First minute `i` where `CellSA >= 2 * CellSA(0)`, yielding `time = (i - 1) * 60.0` s (`time / 60.0` min).
  - Healthy-doubled (`failure === :none`) iff the cell doubles at or before `180 min` with no minute having `hooks_per_minute < 59` (`SYN3A_MIN_HEALTHY_HOOKS = 59`) and no ODE/engine failure at or before doubling. Cells collapsing strictly after doubling remain `:none`.
- **Primary doubling-time estimand (`doubling_variance_decomposition`):**
  - Per-draw mean $\hat{\mu}_d$ and within-draw sample variance $\hat{s}_d^2$ over healthy-doubled cells (`failure === :none`), requiring $n_d \ge 2$ finite cells per kept draw (reporting `n_kept` and `n_dropped` without `NaN` poisoning).
  - For the intervention arm, report **both** paired `ΔT = T_int - T_base` (over cells with `failure === :none` in both arms) **and** unpaired `μ_int - μ_base` alongside full `statuses`, `statuses_intervened`, collapse fractions, censoring fractions (`105/120/180 min`), and `n_failed_intervened` to audit survivorship bias.
- **Secondary doubling-time estimand (`prereg/kim-180` §1/§3):**
  - Per-draw median `T_med` over healthy cells (`failure ∈ (:none, :not_doubled)` with `:not_doubled` set to `+Inf`, draw median capped at `180.0 min`), $B = 200$ paired cell bootstrap for $v_d$, and net-of-noise variance $s^2 = \max(0, \mathrm{Var}_d(w_d) - \mathrm{mean}_d(v_d))$.

---

## 4. Ensemble Sizes & Strictly Disjoint Seed Allocations

- **Prior predictive (`N_prior = 100`, `n_cells = 50`):**
  - `100` draws from `syn3a_prior_draws(Xoshiro(16_600_001), 100; scope = :block)` (`gSD = 1.3`, `prior_sd = log(1.3)`, `sigma_b ~ SIGMA_MET_PRIOR`).
  - `n_cells = 50` per draw (kept at `50` rather than `25` per M2's `mc_share` sizing: at `n_cells = 25`, `mc_share` on `CHOLt@0.55` reached `0.843–0.878` and `s²` clipped to `0`, whereas `n_cells = 50` drops `mc_share` to `0.096` baseline / `0.588–0.603` intervened and resolves `V_θ > 0` and `s² > 0` cleanly).
- **Posterior predictive (`N_post = 200`, `n_cells = 50`):**
  - `200` evenly thinned draws (`draws = collect(1:6:1200)`, `50` draws per chain across `chain_1..4.jls`) loaded via `syn3a_m15_posterior_draws`, × `50` cells per draw.
- **Oracle truth (`θ_true` from `dataset.jls`):**
  - **Realized dataset replay (`ds.seeds`, `50` cells × `105 min`):** re-run via `simulate_cells(m, θ_true_vec, jobs; minutes = 106, threaded = true)` (recording any post-52-min ODE failure gracefully rather than throwing), verifying `0–52 min` bitwise equality (`==`) with `ds.latent[:, :, 1:52]` and `ds.transcripts[:, :, 1:52]`, plus `Z = randn(Xoshiro(ds.bulk_seed), 17, 105)` for `53–105 min` noisy bulk `Y_dataset` (verifying `1:52` reproduces `ds.bulk`).
  - **Oracle trajectory batches (`B_oracle = 50` × `50` cells = `2,500` cells @ `105 min`):** fresh cell seeds, producing `474` latent 50-cell batch means + noisy bulk batch realizations (`σ_b_true = 0.2`) for finite-batch `CRPS_oracle > 0` and population-mean target `μ(θ_true)`.
  - **Oracle doubling-time & intervention batches (`50 × 50 = 2,500` paired cells @ `180 min`):** baseline + `CHOLt.Const1@0.55` on paired seeds, giving population targets `T_base(θ_true)`, `T_int(θ_true)`, `ΔT(θ_true)` and intrinsic single-cell variance $\hat{\sigma}^2_{\mathrm{int,oracle}}$ for F4D.

### Disjoint Seed Map (All inside `0:(1000 * 2^32 - 1)`, verified `allunique`)

| Allocation | Cell Seed Formula (`c ∈ 1:50`) | Range |
|---|---|---|
| M4 `prior_traj` (`d ∈ 1:100`, `105 min`) | `16_610_000_000 + (d - 1) * 1000 + c` | `16_610_000_001 .. 16_610_099_050` |
| M4 `post_traj` (`d ∈ 1:200`, `105 min`) | `16_620_000_000 + (d - 1) * 1000 + c` | `16_620_000_001 .. 16_620_199_050` |
| M4 `prior_int` (`d ∈ 1:100`, `180 min`, paired) | `16_630_000_000 + (d - 1) * 1000 + c` | `16_630_000_001 .. 16_630_099_050` |
| M4 `post_int` (`d ∈ 1:200`, `180 min`, paired) | `16_640_000_000 + (d - 1) * 1000 + c` | `16_640_000_001 .. 16_640_199_050` |
| M4 `oracle_traj` batches (`b ∈ 1:50`, `105 min`) | `16_650_000_000 + (b - 1) * 1000 + c` | `16_650_000_001 .. 16_650_049_050` |
| M4 `oracle_int` paired batches (`b ∈ 1:50`, `180 min`) | `16_660_000_000 + (b - 1) * 1000 + c` | `16_660_000_001 .. 16_660_049_050` |
| Bulk observation noise RNGs (`53–105 min`) | `Xoshiro(16_670_001)` (`prior_traj`), `Xoshiro(16_670_002)` (`post_traj`), `Xoshiro(16_670_003)` (`oracle_traj` batches), `Xoshiro(ds.bulk_seed)` (`ds.seeds` replay) | Disjoint from all cell seeds |

All ranges are strictly disjoint from M15 (`15_*`) and M2 (`16_100..16_400`), and M4 `score` asserts `allunique` across all M15 `ds.seeds` and M4 seed pools.

---

## 5. Confirmatory Scoring Contracts (F4C & F4D)

- **F4C (`53–105 min` within-cycle trajectories):**
  - `crps_fair(x, y)` and `crps_skill(crps_post, crps_prior, crps_oracle)` evaluated against:
    1. **Realized 50-cell dataset continuation (`ds.seeds`):** `CRPS_oracle` computed across the `50` independent 50-cell oracle batches (`CRPS_oracle > 0`).
    2. **Population mean estimand (`μ(θ_true)`, 2,500-cell mean):** `CRPS_oracle = 0.0`.
  - Evaluated on **both** noiseless 50-cell latent means (`17` `SYN3A_M15_PANEL` pools, `CellSA`, `CellV`, `455` mRNAs) **and** noisy 50-cell bulk observations `Y_q(t) = max(x̄_q(t), 1.0) * exp(σ_b^(d) * Z)` using each draw's `sigma_b` (`SIGMA_MET_PRIOR` for prior, `PosteriorDraws.sigma_b` for posterior, `0.2` for oracle batches).
  - Never sum raw particle CRPS blindly across species; compute **per-species time-aggregated Skill** over `t = 53..105 min`:
    $$\mathrm{Skill}_{\mathrm{species}}(s) = \frac{\sum_{t=53}^{105} \mathrm{CRPS}_{\mathrm{prior}}(s,t) - \sum_{t=53}^{105} \mathrm{CRPS}_{\mathrm{post}}(s,t)}{\sum_{t=53}^{105} \mathrm{CRPS}_{\mathrm{prior}}(s,t) - \sum_{t=53}^{105} \mathrm{CRPS}_{\mathrm{oracle}}(s,t)},$$
    summarized across the `17` bulk pools and `455` mRNAs by **median and IQR**, PLUS **log-scale CRPS** (`crps_fair(log.(max.(x, 1.0)), log(max(y, 1.0)))`) on metabolite pools.
  - `interval_coverage(x, y; levels = (0.50, 0.90, 0.95))` (hits, widths, `z`, empirical PIT) across `(species, minute)` for `53–105 min`.
- **F4D (Doubling time & `CHOLt.Const1@0.55` uncertainty decomposition):**
  - `doubling_variance_decomposition` (`V_θ`, `σ²_int`, `V_total`, `MC`, `mc_share`, leave-one-draw jackknife SEs) across Prior (`100 × 50`), Posterior (`200 × 50`), and Intrinsic (`50 × 50` at `θ_true`) for `T_base`, `T_int`, and paired `ΔT`.
  - `variance_reduction_factor(prior_decomp, post_decomp)` reporting `VRF_θ`, `VRF_total`, and `ratio_v`.
  - `crps_fair`, `crps_skill` (against oracle population mean `CRPS_oracle = 0.0` AND 50-cell batch `CRPS_oracle > 0`), and `interval_coverage` (`50%/90%/95%`, PIT) for `T_base`, `T_int`, and `ΔT`.

---

## 6. M4 Compute Guard

All M4 production Slurm jobs split draws across blocks so every single job remains **`<= 75` active CPU-h** (`<< 1,000` CPU-h):
- `oracle`: `2` jobs (`oracle_traj` `2,550` cells @ `105 min`, ~`35` CPU-h; `oracle_int` `5,000` cells @ `180 min`, ~`55–65` CPU-h)
- `prior_traj`: `1` job (`5,000` cells @ `105 min`, ~`60–70` CPU-h)
- `post_traj`: `2` blocks (`5,000` cells/block @ `105 min`, ~`60–70` CPU-h/job)
- `prior_int`: `2` blocks (`5,000` cells/block @ `180 min`, ~`55–65` CPU-h/job)
- `post_int`: `4` blocks (`5,000` cells/block @ `180 min`, ~`55–65` CPU-h/job)
- `score` + `plot_m16.py`: `< 0.5` CPU-h
- Estimated total M4 active compute: `~620–730` active CPU-h.

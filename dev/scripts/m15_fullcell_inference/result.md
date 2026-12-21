# M15: Targeted Bayesian Inference on the Full JCVI-syn3A Whole-Cell Model

**Verdict: Gate 5 PASS (`KIM-309`).** Route R1 (product-of-means whole-cell mean field + exact closed-form 60 s birth-death transcript factor + 17-pool bulk lognormal/delta-method factor with KIM-225 Jensen rate-ratio correction `R(θ_ref)`), differentiated by KIM-234's segment adjoint and sampled with NUTS under a dense Laplace metric, infers KIM-186's 6-parameter doubling-time block plus bulk noise `σ_b` inside the full 2,661-species JCVI-syn3A cell (all 6 block point estimates within `~3%` of truth).

- **Gate 5 checks (`KIM-309` thresholds):**
  - Convergence (within MAP basin): **max $\hat{R} = 1.0079$** ($\le 1.02$ — **PASS**), **min bulk ESS = $1{,}855$** ($\ge 100$ — **PASS**), min tail ESS = $721$, **0 post-warmup divergences** across 4 chains $\times$ 300 draws ($1{,}200$ pooled draws; $6.25$ leapfrog steps/draw).
  - Native-engine Posterior Predictive Check (`200` posterior draws $\times$ `50` cells = `10,000` full-cell simulations, `0` ODE failures): **`17 / 884` (`1.92%`)** of observed bulk rows fall outside the central 99% band ($\le 5\%$ — **PASS**; `4.41%` outside 95%, `10.41%` outside 90%). Single-cell mRNA means (455 genes $\times$ 52 min) fall outside the 99% PPC band on **`1.23%`** of gene-minutes (`7.22%` outside 90%).
  - Independent algorithm cross-check (same target density): 2,000-draw PSIS Laplace importance sampling (`k̂ = 0.105`, threshold `0.697`, `ESS = 1,893.5 / 2,000`, `0` non-finite) agrees with NUTS to **$\le 0.053$ posterior SD** on every parameter (SD ratios `0.961–1.054`).
- **Joint calibration caveat (single synthetic truth, no full-cell SBC):** Although `6 / 7` marginals cover truth at 95% and 5 of 7 posterior eigendirections are well-calibrated (combined squared Mahalanobis distance `3.3` on 5 dof), total joint $D^2 = 159.7$ on 7 dof (`137.4` along the `0.17%`-SD `rnaPolKcat`/`mRNA_deg` birth-death ratio ridge and `18.9` along the second `0.45%`-SD transcription direction). Treating 1.16M single-cell mRNA transitions as independent across 455 genes $\times$ 50 cells under a fixed 400-cell `R(θ_ref)` ignores shared cell-level variance (fork timing, NTP/RNAP fluctuations) and `R` estimation noise, making that tightest ridge overconfident despite `~2%` point accuracy (§2).
- **Figures & tables:**
  - **F4A:** `figures/f4a_posterior.pdf` (`.png`) — prior vs. NUTS posterior vs. PSIS-IS with truth marked.
  - **F4B:** `figures/f4b_ppc_bulk.pdf` (`.png`) — native-engine PPC across all 17 observed bulk metabolite pools.
  - **T1:** measured Slurm `sacct` **final production-run** compute ledger below (**81.6 active / 199.6 allocated CPU-h** for full NUTS inference; **12.8 active / 60.8 allocated CPU-h** for Laplace + PSIS-IS; **130.4 active / 298.8 allocated CPU-h** end-to-end including 10,000-cell native PPC).
- **Archive (verified `SHA256SUMS`, 30 files):** `/fred/oz022/tkimpson/infercell-m15-archive-2026-12-20/` (contains `dataset.jls`, `pass1.jls`, `laplace.jls`, `chain_1..4.jls`, `ppc.jls`, TSVs, markdown reports, figures, and Slurm logs).

---

## 1. Experimental Design & Synthetic Truth

Data were generated on InferCell's native full-cell stochastic CME+ODE engine (`simulate(syn3a_model(), θ; design, seed)`, job `24667675`, `39.3 s` on 32 threads):

- **Window & streams:** `50` cells $\times$ `52 min` (`3,120 s`, half-cycle; `52–105 min` held out for M16), `455` exact single-cell mRNAs (transitions `m = 2..52`, conditioned on observed `t = 60 s` counts without peeking at `t = 0`), and `17` bulk metabolite pools (`SYN3A_PANEL` + `M_chsterol_c` + `M_fa_c`, resolving the `CHOLt`–`FAt` ridge per PR #248) with true lognormal bulk noise `σ_b = 0.2`.
- **Prior & truth:** M12 default geometric SD `gSD = 1.3` (`prior_sd = ln 1.3 ≈ 0.2624`) on the 6-parameter KIM-186 doubling-time block (`log θ_j ~ N(0, 0.2624²)`), `log σ_b ~ Normal(log 0.2, 1.0)`. The 6-parameter block truth was drawn deterministically (`SEED_TRUTH = 15_20261220`) from the prior with rejection on non-trivial displacement (`≥ 0.5 SD` RMS) and an 8-cell full-cycle viability pre-check (accepted on attempt 2 at `1.60 SD` RMS, including `mRNA_deg` at `+2.35 SD` and `CHOLt` at `+2.47 SD`; `7/8` cells complete a full 105-min cycle, median doubling time `102.0 min`). Bulk noise `σ_b = 0.2` is fixed at the prior median.

---

## 2. Full-Cell Posterior of Record (F4A)

Four independent NUTS chains (`50` warmup + `300` post-warmup draws each = `1,200` pooled draws; jittered starts from $\mathcal{N}(x_{\mathrm{MAP}}, 0.25\,\Sigma)$, `0.5` posterior SD around MAP; dense Laplace metric `M⁻¹ = Σ`, `adapt_metric = false`, initial `ϵ₀ = 0.5`, frozen `ϵ ∈ [0.687, 0.709]`, `target_accept = 0.8`, `0` post-warmup divergences):

| Parameter | Named constant | `x_true` | NUTS mean ± SD | 90% CI | `z` | in 90% / 95% | Contraction | $\hat{R}$ | Bulk ESS | Tail ESS |
|---|---|---:|---|---|---:|:---:|---:|---:|---:|---:|
| `riboKcat` | `translation_rate_restart.py:riboKcat` | `-0.3782` | `-0.4053 ± 0.0149` | `[-0.4291, -0.3812]` | `-1.82` | no / yes | 99.7% | 1.0040 | 1,930 | 958 |
| `mRNA_deg` | `MinCell_restart.py:kcat` | `+0.6177` | `+0.6148 ± 0.0037` | `[+0.6082, +0.6209]` | `-0.79` | yes / yes | 100.0% | 1.0003 | 2,111 | 1,017 |
| `rnaPolKcat` | `MinCell_restart.py:rnaPolKcat` | `+0.3024` | `+0.2836 ± 0.0050` | `[+0.2758, +0.2918]` | `-3.79` | no / no | 100.0% | 1.0014 | 1,951 | 965 |
| `CHOLt` | `CHOLt.Const1` | `+0.6493` | `+0.6572 ± 0.0425` | `[+0.5866, +0.7260]` | `+0.19` | yes / yes | 97.4% | 1.0077 | 2,098 | 902 |
| `FAt` | `FAt.Const1` | `+0.1590` | `+0.1631 ± 0.0112` | `[+0.1447, +0.1815]` | `+0.37` | yes / yes | 99.8% | 1.0079 | 2,043 | 758 |
| `FBA` | `FBA.kcatF` | `-0.0298` | `-0.0201 ± 0.0088` | `[-0.0350, -0.0054]` | `+1.11` | yes / yes | 99.9% | 1.0064 | 1,855 | 721 |
| `sigma_b` | `log_sigma_b` | `-1.6094` | `-1.5985 ± 0.0253` | `[-1.6381, -1.5550]` | `+0.43` | yes / yes | 99.9% | 1.0015 | 2,162 | 722 |

- **Recovery & joint calibration:** All six block point estimates land within `~3%` of truth, `5 / 7` marginals (`4 / 6` block + `σ_b`) lie inside the 90% CI and **`6 / 7` (`5 / 6` block + `σ_b`) inside the 95% CI**, with **97.4%–100.0% variance contraction** from the prior. Jointly, however, truth lies at squared Mahalanobis distance **$D^2 = 159.7$ on 7 dof** (`chains_draws.tsv`): `137.4` (`~11.7 σ`) sits along the tightest posterior eigendirection (`SD = 0.0017`, loadings `rnaPolKcat -0.73, mRNA_deg +0.61, riboKcat -0.28` — the birth/death ratio controlling mean mRNA abundance) and `18.9` along the second (`SD = 0.0045`, `mRNA_deg +0.79, rnaPolKcat +0.56`), while the remaining 5 eigendirections sum to just **`3.3` on 5 dof**. This reflects composite-likelihood overconfidence along the `R`-rescaled transcription ridge: treating `1.16M` single-cell mRNA transitions as conditionally independent across `455 genes × 50 cells` under a fixed 400-cell `R(θ_ref)` ignores shared cell-level variance (stochastic fork initiation and UTP/CTP/RNAP fluctuations across the 50 dataset cells) as well as 400-cell `R(θ_ref)` Monte Carlo uncertainty, compressing the birth/death ratio SD to `0.17%` even though the underlying `~1.9%` relative offset on `rnaPolKcat` (`θ = 1.328` vs. `1.353`) is on the scale of 50-cell + 400-cell sampling fluctuation. Consistent with this, `mRNA_deg` (which has `R_deg ≡ 1` and no gene-dosage coupling) lands at `z = -0.79`.
- **17-pool panel ridge resolution:** Adding `M_chsterol_c` and `M_fa_c` (PR #248) cleanly separates lipid transport: `corr(CHOLt, FAt) = -0.20`, with `CHOLt` (`z = +0.19`, 97.4% contraction) and `FAt` (`z = +0.37`, 99.8% contraction) both recovered within `0.4 σ`.
- **Scope of sampler diagnostics:** Because chains start within `0.5` posterior SD of `x_MAP` and PSIS-IS evaluates the same target density from the same Laplace proposal, `R̂ = 1.0079` and PSIS agreement (`k̂ = 0.105`) verify accurate sampling within the MAP basin rather than global multimodality.

### NUTS vs. PSIS Laplace Importance Sampling (`k̂ = 0.105`, `ESS = 1,893.5 / 2,000`)

| Parameter | NUTS mean | PSIS-IS mean | Mean shift (NUTS SD) | SD ratio (PSIS / NUTS) |
|---|---:|---:|---:|---:|
| `riboKcat` | `-0.4053` | `-0.4054` | `-0.006` | `1.022` |
| `mRNA_deg` | `+0.6148` | `+0.6146` | `-0.053` | `0.961` |
| `rnaPolKcat` | `+0.2836` | `+0.2834` | `-0.039` | `0.977` |
| `CHOLt` | `+0.6572` | `+0.6576` | `+0.009` | `0.991` |
| `FAt` | `+0.1631` | `+0.1632` | `+0.007` | `1.054` |
| `FBA` | `-0.0201` | `-0.0203` | `-0.024` | `1.035` |
| `sigma_b` | `-1.5985` | `-1.5987` | `-0.005` | `1.021` |

---

## 3. Native-Engine Posterior Predictive Check (F4B)

`200` evenly-thinned NUTS posterior draws $\times$ `50` cells = `10,000` full-cell trajectories simulated on InferCell's native stochastic CME+ODE engine (job `24757646`, `5,168 s` on 64 threads, **`0` ODE failures**):

- **Bulk pools (`17 × 52 = 884` observed rows):**
  - Outside central **99%** PPC band: **`17 / 884` (`1.92%`)** — well below Gate 5's `5%` threshold (with `200` draws, the empirical 99% quantiles sit near the 1st/2nd and 199th/200th order statistics, giving a finite-sample expected exceedance of `~1.5–2%` rather than asymptotic `1.0%`).
  - Outside central **95%** PPC band: **`4.41%`** (nominal `5.0%`).
  - Outside central **90%** PPC band: **`10.41%`** (nominal `10.0%`).
  - Median per-pool log relative error vs. PPC median ranges from `0.109` (`M_fdp_c`) to `0.185` (`M_atp_c`), matching the true `σ_b = 0.20` observation noise floor (`median |N(0, 0.2²)| = 0.135`; note that `σ_b = 0.20` lognormal noise dominates the bulk band width).
- **Single-cell transcripts (`455 genes × 52 min = 23,660` population means):**
  - Outside central **99%** PPC band: **`1.23%`** (`7.22%` outside 90%). Note that this checks 50-cell population means rather than single-cell cross-gene dispersion, so it is insensitive to the `0.17%`-SD composite-likelihood overconfidence in §2.

---

## 4. Measured Full-Cell Compute Cost (Table T1 — Final Production Run)

All final production jobs ran on OzSTAR Milan Zen3 nodes (`--partition=milan --exclude=dave148,dave149,gina18`, Julia 1.11.9). Earlier exploratory/debugging runs listed in `jobs.tsv` (prior to the dNTP saturation fix and fixed-point centering) are excluded from this final-run table. Both active `TotalCPU` and allocated Slurm `CPUTime` (`AllocCPUS × Elapsed`) from `sacct` are reported (note that NUTS chains ran single-threaded under `--cpus-per-task=2`, inflating allocated NUTS CPU-h by 2× relative to active CPU-h; `launch.sh` now uses `--cpus-per-task=1`):

| Stage | Slurm Job ID | Commit | Cores | Wall time | Active CPU-h (`TotalCPU`) | Alloc CPU-h (`CPUTime`) | Peak RAM |
|---|---|---|---:|---:|---:|---:|---:|
| Synthetic dataset (`50` native cells) | `24667675` | `1028cc8` | 32 | `00:03:40` | `0.44` | `1.96` | `1.8 GB` |
| Pass 1 + fixed-point centering (`400` ref cells) | `24716436` | `b66d7f4` | 32 | `01:18:02` | `8.30` | `41.62` | `22.5 GB` |
| Pass 2 MAP (`noR` & `withR`) + Hessian + PSIS-IS (`2,000` draws) | `24716437` | `b66d7f4` | 32 | `00:36:01` | `4.53` | `19.21` | `27.3 GB` |
| NUTS chain 1 (`50 + 300` iters) | `24757642` | `9770321` | 2 | `18:41:36` | `18.52` | `37.39` | `3.0 GB` |
| NUTS chain 2 (`50 + 300` iters) | `24757643` | `9770321` | 2 | `17:12:43` | `17.08` | `34.42` | `2.9 GB` |
| NUTS chain 3 (`50 + 300` iters) | `24757644` | `9770321` | 2 | `17:09:32` | `17.03` | `34.32` | `2.7 GB` |
| NUTS chain 4 (`50 + 300` iters) | `24757645` | `9770321` | 2 | `16:18:01` | `16.18` | `32.60` | `2.9 GB` |
| Native-engine PPC (`200 × 50 = 10,000` cells) | `24757646` | `9770321` | 64 | `01:31:00` | `48.23` | `97.07` | `3.4 GB` |
| Summarize & diagnostics | `24757647` | `9770321` | 2 | `00:03:37` | `0.02` | `0.12` | `1.1 GB` |
| **Inference subtotal (`pass1 + laplace + 4 NUTS`)** | — | — | — | **~20.6 h** | **`81.64`** | **`199.56`** | — |
| **Fast Laplace + PSIS-IS subtotal (`pass1 + laplace`)** | — | — | — | **~1.9 h** | **`12.83`** | **`60.83`** | — |
| **End-to-end M15 total (incl. dataset + 10k-cell PPC)** | — | — | — | **~22.2 h** | **`130.35`** | **`298.75`** | — |

*(Precompile jobs `24716434` and `24757641` added `0.02` active / `0.04` allocated CPU-h.)*

---

## 5. Key Scientific & Methodological Findings from M15

1. **Live intra-minute dNTP saturation eliminates a chaotic 60 s sawtooth in `Syn3AMeanField` (`b81d7ee`):**
   - Holding the 493 DNA replication elongation rates constant for 60 s drains `M_dttp_c` (~1,500–4,000 copies, ~6 s depletion timescale) to `~0.1` particles inside each minute, causing a period-4-minute Nyquist sawtooth with positive Lyapunov exponent that amplified parameter sensitivities up to `1.66 × 10⁷` and stalled L-BFGS.
   - Scaling replication elongation reactions inside each 60 s segment by `s(x)/s(x(t0))` where `s(x) = ∏_{q ∈ dNTP} x_q / (x_q + K)` (`dntp_throttle_K = 50.0`, opt-in in `build_syn3a_mean_field`, declared as `:live_dntp_saturation` in `route_declarations`, with exact analytic Jacobian and `inv_s0` segment-adjoint pullback verified against central FD to `2.9 × 10⁻⁹` at 2 min and `1.56 × 10⁻⁶` at 52 min) reduced max parameter sensitivity by **65,000×** (`1.66 × 10⁷ → 2.55 × 10²`) while speeding up the 52-min ODE solve by **~35%** (`~5.9 s` forward, `~17–25 s` adjoint). Default `dntp_throttle_K = 0.0` leaves KIM-233 (`98/98`) and KIM-234 (`14/14`) bitwise unchanged.
2. **KIM-225's Jensen rate-ratio `R(θ_ref)` is essential on the full cell (`24716437`):**
   - Stochastic DNA replication fork initiation (mean gene dosage lags the deterministic mean field by ~7%) and low-copy UTP/CTP fluctuations pull `R(θ_ref)` down to median `0.920` (5% quantile `0.733`, dropping to `0.825` by minute 50; `R_deg` is identically `1.000000`).
   - Omitting `R` (`noR` arm) degrades the log-posterior by **`-508` nats** and yields severe parameter bias (`RMS |z| = 8.48`: `riboKcat` `-13.98 σ`, `rnaPolKcat` `-13.47 σ`, `CHOLt` `+9.94 σ`, `σ_b` `+4.14 σ`). Enabling `withR` collapses `RMS |z|` nearly 5× to **`1.74`**.
3. **Truth-blind fixed-point reference centering (`bcc5b04`, `b66d7f4`):**
   - Because mean-field bias `δ(θ)` is regime-dependent across `riboKcat` (reaching `+5.25` on `M_gmp_c` at `θ = 1` vs. `-0.10` near truth), freezing `δ` at the prior median traps Pass 1 in the wrong basin. Starting Pass 1a at `δ = 0, R = 1` locates the basin cleanly, and iterating `(δ, S, R) → withR MAP` (stopping at `max_fp = 4` with `||Δx_block||_∞ = 0.0274` on `CHOLt`, vs. target `0.015`, due to 200-cell Monte Carlo jitter) stabilizes `θ_ref` so that `lp` shifts only `2.0` nats on final Pass 2 (with `CHOLt` shifting `1.3` posterior SD on the fresh 400-cell ensemble).
4. **Closed-form 60 s birth-death transcript factor (`1028cc8`) & NUTS dense-metric initialization (`9770321`):**
   - Because `engine/cell.jl` holds CME rates constant for the full 60 s of each minute, the exact Binomial–Poisson convolution over collapsed `(a, y, count)` sufficient statistics evaluates all 455 genes $\times$ 50 cells $\times$ 51 transitions + exact `(∂/∂b, ∂/∂μ)` in `~5 ms` (zero truncation cap).
   - On a well-whitened near-Gaussian target (`k̂ = 0.105`) with a finite support box, `AdvancedHMC.find_good_stepsize` doubles `ϵ` into the box wall and stalls for 100 bisection evaluations; initializing directly at `ϵ₀ = 0.5` with the dense Laplace metric eliminates that stall and yields `6.25` leapfrog steps/draw with `0` post-warmup divergences and super-efficient bulk ESS (`1,855–2,162` from `1,200` draws).

---

## 6. Handoff to M16 (Out-of-Sample Forward Prediction & Intervention)

All M15 posterior draws (`chain_1..4.jls`), synthetic dataset (`dataset.jls`, observed over `0–52 min` with `52–105 min` held out), and Laplace/PSIS artifacts are archived with verified `SHA256SUMS` at `/fred/oz022/tkimpson/infercell-m15-archive-2026-12-20/`. M16 (`KIM-192`) can load the M15 posterior directly to predict held-out cell-cycle doubling times (`52–105 min`) and untested parameter/drug interventions against held-out native-engine ground truth.

# Validation of KIM-225's Jensen rate-ratio correction `R(θ_ref)`

This note validates the candidate correction proposed at the close of KIM-225
(`dev/scripts/corea_replicates_transcript_only/result.md`): scaling the mixed route's
mean-field transcription rates by the reference ensemble's cell-mean rate ratio
`R(θ_ref)`, i.e. `K_mf(θ) .* R(θ_ref)`, with **free pools** solved by route (ii) at every
`θ`, and checks cell-to-cell NTP spread and the implied Jensen transcription-rate gap in
existing full-cell syn3A trajectories (KIM-58 / KIM-239).

## 1. Implementation and tests

- Added `rate_ratio::Matrix{Float64}` (defaulting to all ones) to `MixedSetup`,
  `mixed_setup`, `with_reference(s, delta, S; rate_ratio = nothing)`, and
  `mixed_loglik(s, x)` (`route_transcription_rates(s, r.sol, r.p) .* s.rate_ratio`) in
  `src/mixed_likelihood.jl`, plus `transcription_rate_ratio(s, x_ref, cells)` to compute
  `R(θ_ref)` from a reference ensemble.
- Added unit and ForwardDiff gradient (AV3) tests in `test/test_mixed_likelihood.jl`:
  - targeted `KIM-225 R` suite: 17/17 pass, `max_rel_grad_err = 4.77e-8` (job `24075078`);
  - full regression run of `test/test_mixed_likelihood.jl` and `test/test_corea_mixed.jl`:
    all pass, exit code 0 (job `24076945`, 40m 49s).
- Run directory: `/fred/oz022/tkimpson/infercell-jensen-rate-ratio-2026-12-18/` (jobs
  `24076898` precompile, `24076899` decomp, `24076900_0..10` `joint_R`,
  `24076901_0..2` `cut_R`, `24076902` read; all exited `0:0`).

## 2. Reduced model: `K_mf(θ) .* R(θ_ref)` with free pools on KIM-178's 10 replicates (+ KIM-92)

Every fit reuses KIM-178's and KIM-92's archived `dataset.jls` and `prep.jls` (same
datasets, `θ_ref`, 800-cell reference ensembles, `δ`, and `S`), computes `R(θ_ref)` from
`prep.cells`, runs MAP + central-difference Laplace Hessian + KIM-225's Newton check
(`NEWTON_TOL = 0.05` Laplace SD). All 14 fits (11 `joint_R`, 3 `cut_R`) succeeded and
converged in **0 Newton steps** (max Newton step ≤ 0.0084 Laplace SD).

### 2.1 Joint R1 (`streams = (:tx, :bulk)`, free pools): KIM-178 (`R = 1`) vs `joint_R`

| dataset | mean log R | KIM-178 e | R-corr e | KIM-178 mean z | R-corr mean z | SE | R-corr z/SE | below (R=1 → R) | z_FBA (R=1 → R) | z_ENO (R=1 → R) | z_krnadeg (R=1 → R) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| kim92 | −0.0204 | −0.0219 | −0.0034 | −0.797 | −0.091 | 0.263 | −0.35 | 14 → 11 | −1.25 → −1.13 | +0.04 → +0.41 | +0.28 → +0.18 |
| 17200002 | −0.0382 | −0.0529 | −0.0254 | −2.156 | −1.026 | 0.246 | −4.17 | 16 → 13 | +4.45 → +4.69 | −0.07 → +0.42 | +0.71 → +1.51 |
| 17200003 | −0.0033 | +0.0040 | +0.0072 | +0.028 | +0.133 | 0.256 | +0.52 | 8 → 6 | −1.74 → −1.73 | +0.13 → +0.14 | −0.60 → −0.59 |
| 17200004 | −0.0002 | −0.0115 | −0.0113 | −0.321 | −0.315 | 0.268 | −1.18 | 13 → 13 | +0.87 → +0.87 | −0.93 → −0.92 | −0.09 → −0.09 |
| 17200005 | −0.0955 | −0.0734 | +0.0000 | −2.721 | −0.081 | 0.267 | −0.30 | 17 → 11 | +1.33 → +1.50 | −0.82 → −0.47 | −0.54 → +0.00 |
| 17200006 | −0.0029 | +0.0191 | +0.0209 | +0.434 | +0.499 | 0.223 | +2.23 | 7 → 7 | −0.30 → −0.31 | −0.23 → −0.21 | +0.83 → +0.85 |
| 17200007 | −0.0029 | +0.0029 | +0.0057 | +0.064 | +0.158 | 0.255 | +0.62 | 7 → 7 | −0.10 → −0.10 | +0.09 → +0.12 | −1.98 → −1.98 |
| 17200008 | −0.0061 | −0.0078 | −0.0027 | −0.325 | −0.131 | 0.249 | −0.53 | 12 → 12 | −0.14 → −0.10 | −2.46 → −2.32 | −0.37 → −0.31 |
| 17200009 | −0.0184 | −0.0129 | +0.0040 | −0.361 | +0.270 | 0.256 | +1.06 | 11 → 7 | −2.40 → −2.32 | −1.07 → −0.80 | +0.03 → +0.06 |
| 17200010 | −0.0403 | −0.0461 | −0.0107 | −1.547 | −0.157 | 0.264 | −0.60 | 17 → 10 | −0.14 → −0.05 | −0.49 → −0.07 | +1.71 → +1.88 |
| 17200011 | −0.0973 | −0.0856 | −0.0150 | −2.945 | −0.452 | 0.265 | −1.70 | 17 → 11 | +2.85 → +3.12 | −2.06 → −1.32 | −0.26 → +0.51 |

### 2.2 Gate 2 and calibration summary (10 KIM-178 replicates)

| metric | KIM-178 (`R = 1`) | `joint_R` (`K_mf(θ) .* R(θ_ref)`) |
|---|---|---|
| Replicates with mean z < 0 | 7 / 10 | **6 / 10** |
| Pooled mean z (SD, SE, t on 9 df) | −0.985 (1.245, 0.394, t = −2.50) | **−0.110 (0.428, 0.135, t = −0.81)** |
| `SD(mean z) / mean(SE)` | 4.86× | **1.68×** (1.15× excluding `002`) |
| `Σ(mean z / SE)²` (10 df; expected 10) | **337.3** | **29.2** (11.8 on 9 df excluding `002`) |
| Max `\|mean z / SE\|` (count > 2) | 10.87 (4 / 10) | **4.17 (2 / 10)** |
| Promoter log error `e`: mean / RMSE / max \|e\| | −0.0264 / 0.0429 / 0.0856 | **−0.0027 / 0.0129 / 0.0254** |
| Non-promoter RMSE(z): FBA / ENO / krnadeg / σ_b | 1.98 / 1.15 / 0.94 / 0.94 | **2.08 / 0.95 / 1.05 / 0.94** |

- **Three of the four severe replicates are fully repaired:**
  - `17200005`: mean z `−2.721 → −0.081` (`−9.9 → −0.30 SE`), `e = −0.0734 → +0.0000`, `17/17 → 11/17` below.
  - `17200010`: mean z `−1.547 → −0.157` (`−5.9 → −0.60 SE`), `e = −0.0461 → −0.0107`, `17/17 → 10/17` below.
  - `17200011`: mean z `−2.945 → −0.452` (`−10.9 → −1.70 SE`), `e = −0.0856 → −0.0150`, `17/17 → 11/17` below.
- **`kim92` reference check:** mean z `−0.797 → −0.091` (`−0.35 SE`), `e = −0.0219 → −0.0034`, `14/17 → 11/17` below.
- **Residual outlier `17200002`:** error halved (`e = −0.0529 → −0.0254`, mean z `−2.156 → −1.026`, `−8.8 → −4.17 SE`), accounting for 17.4 of the 29.2 total `Σ(mean z / SE)²`. Here `log_kcatF_R_FBA` sits at `+0.264` above truth at `θ_ref` and remains `+4.69 SD` above truth at the fitted MAP (a bulk-side `δ`/`S` offset untouched by `R`). Across all 10 replicates, `R` slightly improves `ENO` (`RMSE(z) 1.15 → 0.95`) and leaves `FBA`, `krnadeg`, and `σ_b` essentially unchanged.

### 2.3 Transcript-only cut with free pools (`cut_R` vs KIM-225 `cut`)

Directly tests KIM-225's open free-pool option (`streams = (:tx,)`, all 21 parameters free):

| dataset | KIM-225 `cut` e | KIM-225 `cut` mean z | `cut_R` e | `cut_R` mean z | `cut_R` z/SE | `joint_R` e | `joint_R` mean z |
|---|---|---|---|---|---|---|---|
| kim92 | −0.0223 | −0.810 | −0.0031 | −0.078 | −0.29 | −0.0034 | −0.091 |
| 17200005 | −0.0670 | −2.484 | +0.0062 | +0.135 | +0.50 | +0.0000 | −0.081 |
| 17200011 | −0.0822 | −2.789 | −0.0101 | −0.269 | −0.99 | −0.0150 | −0.452 |

With free pools, `R(θ_ref)` removes 86–109% of the transcript-only promoter bias on `kim92`, `005`, and `011`, eliminating the precondition confound that blocked KIM-225's frozen arms.

### 2.4 Decomposition of `R(θ_ref)` in the reduced model (`jrr_decomp`, job `24076899`)

| dataset | total log R | mean-pool shift | pure Jensen | ATP total | GTP total | ATP CV (mean/max) | GTP CV (mean/max) | GTP < 0.1 mM |
|---|---|---|---|---|---|---|---|---|
| kim92 | −0.0204 | +0.0042 | −0.0247 | −0.0010 | −0.0194 | 0.128 / 0.186 | 0.427 / 0.582 | 7.1% |
| 17200002 | −0.0382 | +0.0090 | −0.0472 | −0.0009 | −0.0374 | 0.140 / 0.209 | 0.501 / 0.651 | 11.5% |
| 17200005 | −0.0955 | +0.0436 | −0.1392 | −0.0011 | −0.0940 | 0.179 / 0.268 | 0.691 / 1.095 | 23.8% |
| 17200010 | −0.0403 | +0.0029 | −0.0431 | −0.0004 | −0.0402 | 0.110 / 0.172 | 0.424 / 0.656 | 13.2% |
| 17200011 | −0.0973 | +0.0595 | −0.1568 | −0.0021 | −0.0939 | 0.214 / 0.295 | 0.738 / 1.125 | 25.1% |
| other 6 | −0.0184 to −0.0002 | +0.0011 to +0.0025 | −0.0199 to −0.0017 | ≤ 0.0006 | −0.0181 to +0.0004 | 0.070–0.101 | 0.201–0.373 | 0.0–5.8% |

97–99% of `log R` in CoreA is **pure GTP Jensen concavity** (ATP contributes `< 0.002` everywhere, 0% `< 0.1 mM`). This also explains replicate `010`, where `δ GTP` was small (`+0.033`) yet `log R = −0.0403`: its GTP spread (`CV = 0.424`, `13.2% < 0.1 mM`) produces a pure Jensen gap of `−0.0431` with almost zero mean-pool shift (`+0.0029`).

## 3. Full-cell NTP spread and implied Jensen gap (KIM-58 / KIM-239)

Analysis script: `dev/scripts/jensen_rate_ratio/fullcell_ntp_spread.py` (full report at
`/fred/oz022/tkimpson/infercell-jensen-rate-ratio-2026-12-18/fullcell_ntp_spread.md`).

- **KIM-58** (`/fred/oz022/tkimpson/infercell-kim58-2026-11-29/`): `minutes_d*.csv.gz`
  records only `draw,j,minute,CellSA,CellV,hooks` — no NTP species are stored.
- **KIM-239** (`/fred/oz022/tkimpson/infercell-kim239-archive-2026-12-11/`): reproduced
  KIM-58's first 50 default-width prior draws (`draws`, 50 × 100 = 5,000 cells, `gSD = 1.3`)
  bit-for-bit AND ran 400 published-default cells (`defaults`, 200 procids × 2 seeds,
  0–120 min), saving per-minute `CellV`, `M_atp_c`, `M_gtp_c`, `M_ctp_c`, `M_utp_c`.
- Evaluated the exact full-cell transcription-rate denominator across all **455 mRNA genes**
  from `src/organisms/syn3a/data/model/params/nodes.csv` (verified against direct DAG
  evaluation to `max_rel = 2.21e-16`), computing the pure Jensen gap
  `Δ_J = log( mean_c [1 / D_g(cell c)] / [1 / D_g(mean_c counts, mean_c CellV)] )`.

### 3.1 Published defaults (`KIM-239 defaults`, 400 cells: 337 completing, 63 non-completing)

| subset | window | [ATP] mM (CV) | [GTP] mM (CV) | [CTP] mM (CV) | [UTP] mM (CV) | frac < Kd (A/G/C/U) | pure Jensen Δ_J (455) | worst min | single-NTP Δ_J (A / G / C / U) |
|---|---|---|---|---|---|---|---|---|---|
| all 400 | 1–60 min | 8.11 (0.332) | 4.36 (0.327) | 2.86 (0.355) | 1.70 (0.863) | 1.0%/1.6%/0.0%/14.2% | **−0.0578** | −0.1574 | −0.0095 / −0.0169 / −0.0010 / −0.0391 |
| all 400 | 1–100 min | 10.37 (0.458) | 5.46 (0.464) | 3.46 (0.445) | 2.07 (0.960) | 1.6%/6.1%/0.1%/18.4% | **−0.1308** | −0.3265 | −0.0171 / −0.0653 / −0.0018 / −0.0581 |
| completing 337 | 1–60 min | 8.16 (0.308) | 4.39 (0.301) | 2.81 (0.358) | 1.54 (0.877) | 0.0%/0.0%/0.0%/15.1% | **−0.0429** | −0.0753 | −0.0006 / −0.0008 / −0.0010 / −0.0413 |
| completing 337 | 1–100 min | 11.22 (0.382) | 5.90 (0.384) | 3.52 (0.442) | 1.83 (1.029) | 0.0%/0.1%/0.1%/20.4% | **−0.0669** | −0.1699 | −0.0014 / −0.0018 / −0.0019 / −0.0637 |

Across all 455 genes over minutes 1–60 (all 400 cells), `Δ_J` is highly coherent across
genes (`mean = −0.0578`, `sd = 0.0052`, range `[−0.0855, −0.0446]`), so an uncorrected
mean-field transcript factor would absorb it as a shared downward promoter bias, just as
in KIM-178. Crucially, unlike CoreA (where CTP and UTP are chemostats), **UTP is a live
pool in the full cell and drives 96% of the completing-cell Jensen gap** (`CV = 0.88–1.03`,
with 15–20% of completing cell-minutes below `rnaPolKd = 0.1 mM`).

### 3.2 Fifty prior draws (`KIM-58` default width `gSD = 1.3`, via `KIM-239 draws`, minutes 1–60)

| stratum | n draws | med completing | ATP CV (med/max) | GTP CV (med/max) | CTP CV (med/max) | UTP CV (med/max) | all-active Δ_J (med / min) | completing-only Δ_J (med / min) |
|---|---|---|---|---|---|---|---|---|
| All 50 draws | 50 | 47% | 0.593 / 4.545 | 0.440 / 5.504 | 0.394 / 2.128 | 0.549 / 2.786 | **−0.3626** / −3.3709 | −0.0909 / −0.4854 |
| High viability (≥80%) | 14 | 97% | 0.222 / 0.404 | 0.223 / 0.643 | 0.465 / 0.858 | **1.100** / 1.758 | **−0.1193** / −0.5065 | **−0.1203** / −0.4511 |
| Moderate viability (50–79%) | 10 | 67% | 0.412 / 0.860 | 0.415 / 0.512 | 0.293 / 0.692 | 0.428 / 2.786 | **−0.1193** / −0.3869 | −0.0281 / −0.3037 |
| Low viability (1–49%) | 18 | 16% | 1.167 / 4.545 | 1.281 / 5.504 | 0.595 / 2.128 | 0.415 / 0.916 | **−0.8313** / −3.3709 | −0.1635 / −0.4854 |
| Zero viability (0%) | 8 | 0% | 1.755 / 3.669 | 0.376 / 4.378 | 0.264 / 0.617 | 0.519 / 1.987 | **−0.4928** / −3.2030 | — |

- `|Δ_J| > 0.04` in **46 / 50** draws (and **20 / 24** draws with ≥50% viability; **15 / 24**
  even restricted to completing cells only).
- `|Δ_J| > 0.08` in **42 / 50** draws (**16 / 24** draws with ≥50% viability).
- Even 100%-viable draws can have very large Jensen gaps (e.g. draw 45: 100/100 complete,
  `Δ_J = −0.3687` from UTP/CTP spread; draw 37: 98/100 complete, `Δ_J = −0.4752` from UTP).

## 4. Conclusion

1. **KIM-225's `R(θ_ref)` correction is validated on the reduced model with free pools.**
   Applying `K_mf(θ) .* R(θ_ref)` reduces `Σ(mean z / SE)²` across KIM-178's 10 replicates
   by **11.5×** (`337.3 → 29.2`; `11.8` on 9 df outside replicate `002`), moves the pooled
   promoter mean z from `−0.985` to `−0.110` (`t = −0.81`), and cuts promoter RMSE by 3.3×
   (`0.0429 → 0.0129`) at negligible compute cost (computed from the same reference
   ensemble already needed for `δ` and `S`).
2. **The full cell needs `R(θ_ref)` even more than the reduced model does.** In KIM-239's
   full-cell trajectories, cell-to-cell UTP spread (`CV ≈ 0.88–1.10`) produces pure Jensen
   transcription-rate gaps of `−0.043` to `−0.058` even at published defaults over minutes
   1–60 (and median `−0.119` in ≥80%-viable prior draws, `−0.363` across all 50 prior
   draws) — as large as or much larger than the gaps that caused 6–11 SE promoter biases
   on KIM-178. Moreover, in low-viability / bimodal-collapse draws where collapsing cells
   drop ATP/GTP near zero, `Δ_J` reaches `−0.8` to `−3.4`, so full-cell R1 must both apply
   `R(θ_ref)` and account for viability/collapse conditioning when building the reference
   ensemble.

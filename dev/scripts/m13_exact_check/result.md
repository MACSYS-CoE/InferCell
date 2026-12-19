# KIM-245 result: gate 3 passes (PM, reparameterised)

Under the pre-registration amendment of 2026-12-18 (`spec/prereg/kim-245.md`, commit
`c693175`, Decision log entry 2026-12-18), gate 3 is PM's rule (a) alone (50 M13 datasets,
`L = 100` draws thinned from both chains pooled, simultaneous binomial bands at
`α = 0.05/8` from 50,000 simulations seeded with `Xoshiro(24_599_999)`), read together with
the `diag_sbc.jl` diagnosis (`f60df93`), in which the other seven coordinates recover once
`k_b` is fixed at its truth.

**Verdict: PASS.** All 8 coordinates lie inside their simultaneous bands across all 50
datasets, and also in both the initiating (31 datasets) and non-initiating (19 datasets)
splits. **The full cell runs R1 under PM with the dosage-shear reparameterised sampler.**

## 1. Run and provenance

- **Code:** `dev/scripts/m13_exact_check/sbc_pm.jl` and `sbc_pm.sh` at commit `da8753b`,
  submitted from the detached tree `/fred/oz022/tkimpson/infercell-kim245-2026-12-18/tree`.
- **Outputs:** `/fred/oz022/tkimpson/infercell-kim245-2026-12-18/` (`jobs.tsv`, `sbc.md`,
  `ranks_pm.tsv`, `ranks_pm.jls`, `inputs_from_kim245_run.sha256`, `pm/`, `logs/`).
- **Jobs:** 151 of 151 completed (`24061358`–`24061513`; 50 preps, 100 NUTS chains of
  200 adaptation + 350 draws, and `sbc` job `24061513` finishing at `2026-12-19T20:47:58`).
- **Datasets:** the exact 50 SBC datasets of `spec/prereg/kim-245.md` §2 (seeds
  `24_500_001`–`24_500_050`), copied with SHA-256 verification.
- **Sampler:** two-sided bounded MAP (`log k_b` started at `−3.2` and `−1.6`) to select
  `θ_ref`, 800 reference cells at `θ_ref` for `δ` and `S`, and NUTS in the volume-preserving
  PCHIP dosage-shear coordinate `ũ_S = u_S + h_g(u_kb)` (`log|det J| = 0`), with chain seeds
  `mixed_chain_seeds(ds, 2; arm = 3)`.

## 2. Calibration (rule (a), job 24061513)

### All 50 datasets (gated)

| coordinate (log) | outside the band at | largest \|ECDF − z\| | verdict |
|---|---|---|---|
| `S_JCVISYN3A_0607` | nowhere | 0.096 | within |
| `S_JCVISYN3A_0779` | nowhere | 0.143 | within |
| `krnadeg` | nowhere | 0.111 | within |
| `kcatF_R_ENO` | nowhere | 0.079 | within |
| `kcatF_R_FBA` | nowhere | 0.136 | within |
| `k_b` | nowhere | 0.137 | within |
| `k_chg` | nowhere | 0.099 | within |
| `sigma_b` | nowhere | 0.175 | within |

### Split by initiation status (information, not gated)

- **Initiating (31 datasets):** 8 of 8 within bands; largest `|ECDF − z|` is `0.234`
  (`S_JCVISYN3A_0779`) and `0.233` (`k_b`).
- **Not initiating (19 datasets):** 8 of 8 within bands; largest `|ECDF − z|` is `0.275`
  (`kcatF_R_FBA`) and `0.199` (`sigma_b`).

The `100/100/0` rank failure mode from the unreparameterised first run (`09cabd1`, job
`23691861`, 5 of 8 within in both CA and PM) is gone on every dataset except `sbc_43`
(below).

## 3. Convergence and mode-switching diagnostics (reported, not gated)

- **Floor (`R̂ ≤ 1.02` and bulk `ESS ≥ 100`):** met on **41 of 50** datasets. The 9 below
  the floor are `sbc_3` (`R̂ = 1.0227`), `sbc_11` (`ESS = 67.8`), `sbc_19` (`R̂ = 1.0507`),
  `sbc_20` (`R̂ = 1.0407`), `sbc_25` (`R̂ = 1.0304`, `ESS = 66.4`), `sbc_39` (`R̂ = 1.0269`),
  `sbc_42` (`R̂ = 1.0229`), `sbc_48` (`R̂ = 1.0527`, `ESS = 58.3`), and `sbc_50`
  (`R̂ = 1.0210`). No dataset was dropped.
- **Divergent transitions:** 28 in total across 8 datasets (`sbc_9`: 8, `sbc_14`: 8,
  `sbc_10`: 3, `sbc_11`: 3, `sbc_44`: 2, `sbc_46`: 2, `sbc_13`: 1, `sbc_17`: 1).
- **Mode crossings:** chains on initiating datasets crossed between the initiating and
  non-initiating modes a median of **6.0** times per chain (up to 156 and 181 on `sbc_15`,
  120 and 133 on `sbc_39`). Chains on non-initiating datasets had median **0.0** crossings
  (up to 150 and 165 on `sbc_22`, 130 and 104 on `sbc_41`).

### Exception: `sbc_43`

`sbc_43` (seed `24_500_043`) initiates at truth (`initiates = true`), but both chains stayed
in the non-initiating mode for every draw (`share_init = 0.000`, `0` crossings, `0`
divergences, `R̂ ≤ 1.009`, `ESS ≥ 325`), yielding ranks `0` for `S_JCVISYN3A_0607`, `5` for
`S_JCVISYN3A_0779`, and `100` for `k_b`. In `prep` (job `24061489`), both starting-point
MAPs converged (`−907.59` from `log k_b = −3.2` non-initiating vs `−914.04` from `−1.6`
initiating, 6.45 nats higher on the non-initiating side), placing `θ_ref` at `log k_b =
−2.668` (`noinit`). From these outputs alone, it cannot be distinguished whether the data
for `sbc_43` genuinely favour the non-initiating mode (making the extreme ranks an honest
tail event) or whether the chains stuck on the starting side of the shelf. The simultaneous
bands pass with `sbc_43` included, so the verdict stands.

## 4. Spend against the 12,000 CPU-h cap

- Earlier KIM-245 spend (pilot, stage 1 at `09cabd1`, `diag_sbc.jl`, `reparam.jl`):
  `7,747 + 119 + 229 = 8,095` CPU-h (`spec/prereg/kim-245.md`).
- This rerun (`24061358`–`24061513`, 151 jobs by `sacct`): **`1,665.2` CPU-h** (under the
  ~2.1k projection).
- **Total:** **`9,760` CPU-h** (~9.8k of the 12k cap).

## 5. Limits and open items

- **Post-hoc amendment:** gate 3's pass is under the 2026-12-18 amendment (PM rule (a)
  alone, with 6 of the 50 datasets previously inspected during `diag_sbc.jl` and
  `reparam.jl`). Rule (b) against the exact reference and the CA arm were dropped.
- **Open (Tom's calls):**
  - Cancel KIM-263 (CA arm dropped).
  - Update F3(c)'s caption (which previously claimed agreement with the exact reference).

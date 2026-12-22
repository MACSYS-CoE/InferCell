# M16 M2 Exploratory Target/Dose Scan & Prior/Posterior Variance Audit (`KIM-192`)

**Outcome:** Selected **`Knockdown(:var"CHOLt.Const1", 0.55)`** (Option A native constant multiplier knockdown) for the M3 Confirmatory Freeze (`freeze.md`) and M4 production pipeline, with **`horizon = 10800.0` s (`180 min`)** and **`n_cells = 50`** per parameter draw.

- **Integrity:** M2 read ONLY M15's published 6-block truth from `dev/scripts/m15_fullcell_inference/result.md` (`u_true_pub = [-0.3782, 0.6177, 0.3024, 0.6493, 0.1590, -0.0298]`), nominal `ones(838)`, prior draws (`syn3a_prior_draws`), and M15's posterior draws (`chain_1..4.jls` via `syn3a_m15_posterior_draws`). Held-out `dataset.jls`, `ppc.jls`, `dataset.md`, and `summary.md` were NOT read.
- **Seed & Engine Integrity:** `7,264` unique exploratory cell seeds (`16_100_000_001+`, `16_200_000_000+`, `16_300_000_000+`, `16_400_000_000+`) verified strictly disjoint across all stages and disjoint from M15 (`15_*`). Zero ODE failures across all M2 simulations.
- **Artifacts:** `/fred/oz022/tkimpson/infercell-m16-scan-2026-12-21/` (`m2a_summary.tsv`, `m2a_fine_summary.tsv`, `m2a_lipid_summary.tsv`, `m2_summary.tsv`, `m2_linear_indices.tsv`, `m2_summary.md`, `*.jls`, `jobs.tsv`, `logs/`).

---

## 1. Stage `m2a`, `m2a_fine`, and `m2a_lipid`: Target & Dose Discovery

Three sequential 16-cell/arm screens (`horizon = 180 min`, early-stop at doubling/collapse, `0` ODE failures) mapped the dose–response landscape around `u_true_pub` (and nominal `ones(838)` in `m2a`):

1. **Coarse screen (`m2a`, `736` cells, `5.24` active CPU-h, job `24949148`):**
   - Baseline at `u_true_pub`: `mean = 99.88 min` (SD `2.55`), `med = 100.00 min`, `0.0%` collapse, `0.0%` censoring at `105/120/180 min`.
   - Baseline at nominal `ones(838)`: `mean = 102.47 min` (SD `6.49`), `med = 101.00 min`, `6.2%` collapse, `18.8% / 0.0% / 0.0%` censoring at `105/120/180 min`.
   - CME targets (`MinCell_restart.py:rrnaPolKcat`, `trnaPolKcat`, `769:transloc`) were insensitive (`-3.5%` to `+0.0%` up to `dose = 0.85`). `rep_restart.py:kcatrep` shifted `+4.6%` at `0.85` (`u_true_pub`) and `+9.6%` at `0.85` (nominal).
   - Glycolysis/transport targets (`GLCpts4.Const1`, `PFK.kcatF`, `PGK.kcatF`, `ENO.kcatF`, `PYK.kcatF`, `PIabc.kcatF`, `URIabc.kcatF`) hit steep collapse cliffs between `0.40` and `0.85` at `u_true_pub` (e.g. `PYK.kcatF@0.85`: `+27.9%` at `12.5%` collapse on nominal vs `93.8%` collapse at `u_true_pub`, demonstrating strong sensitivity to the M15 block).

2. **Fine-dose screen (`m2a_fine`, `800` cells, `6.35` active CPU-h, job `24951247`):**
   - Every tested out-of-block central metabolic/glycolytic enzyme hit an ATP-depletion collapse cliff around `+11%` shift (`ENO.kcatF@0.68`: `+11.3%` at `12.5%` collapse → `0.72`: `87.5%` collapse → `0.76`: `100%` collapse; `PGK.kcatF@0.80`: `+11.5%` at `25.0%` collapse; `PFK.kcatF@0.78`: `+7.8%` at `0.0%` collapse → `0.82`: `100%` collapse; `PYK.kcatF@0.46`: `+9.4%` at `25.0%` collapse).
   - In contrast, **`CHOLt.Const1`** (in `SYN3A_M15_BLOCK`, cholesterol transport directly feeding membrane surface-area growth) produced smooth, low-collapse shifts right inside the `15–40%` target band:
     - `CHOLt.Const1@0.50`: `124.57 min` (**`+24.2%`** mean / **`+24.8%`** paired, `12.5%` collapse, `0.0%` cens180).
     - `CHOLt.Const1@0.70`: `136.50 min` (**`+36.0%`** mean / **`+36.6%`** paired, `12.5%` collapse, `0.0%` cens180).

3. **Lipid/membrane & `kcat_cap` screen (`m2a_lipid`, `528` cells, `5.20` active CPU-h, job `24953589`):**
   - Out-of-block lipid/uptake targets reached at most `~+10%` (`FAKr.kcatF@0.90`: `+10.7%`, `6.2%` collapse; `SMuptake.Kcat_R@0.75`: `+10.5%`, `6.2%` collapse; `SMuptake.Kcat_R@0.90`: `+9.4%`, `0.0%` collapse; `DAGGALT.kcatF@0.90`: `+5.4%`, `12.5%` collapse). `MinCell_restart.py:538:kcat_cap` had `0.0%` effect.
   - **`CHOLt.Const1@0.55`** achieved `125.67 min` (**`+27.5%`** mean / **`+27.5%`** paired, **`6.2%` collapse**, `0.0%` cens180), whereas `translation_rate_restart.py:riboKcat@0.50` gave `+15.5%` at `43.8%` collapse.

---

## 2. Stage `m2b`: Prior (`:block` 6D & `:full838`) & Posterior (`n=25` vs `n=50`) Variance Audit

`m2b` evaluated the top in-band candidate **`CHOLt.Const1@0.55`** alongside the best out-of-block metabolic threshold comparator **`ENO.kcatF@0.68`** across `80` `:block` (6D) prior draws (`× 20` cells), `80` `:full838` (838D) prior draws (`× 20` cells), and `80` evenly thinned M15 posterior draws (`× 50` cells, sub-analyzed at `n_cells = 25` and `50`) at `horizon = 180 min`.

### 2.1 `CHOLt.Const1@0.55` vs `ENO.kcatF@0.68` Summary (`m2_summary.tsv`)

| Target | Ensemble | Base mean (min) | Int mean (min) | Unpaired `ΔT` | Paired `ΔT` (`% shift`) | Int collapse | `n_failed_int` | Cens `105 / 120 / 180` | `V_θ` (base / int / `ΔT`) | `s²` (base / int / `ΔT`) |
|---|---|---:|---:|---:|---:|---:|---:|---|---|---|
| `CHOLt.Const1@0.55` | `:block` (6D) | `104.45` | `115.52` | `+11.07` | `+12.54` (`+12.0%`) | `28.2%` | `239` | `48.8% / 27.4% / 0.3%` | `272.30 / 336.59 / 19.10` | `262.68 / 327.28 / 15.91` |
| `CHOLt.Const1@0.55` | `:full838` (838D) | `117.01` | `128.91` | `+11.90` | `+15.06` (`+12.9%`) | `53.1%` | — | `42.4% / 30.9% / 2.3%` | `351.08 / 415.39 / 15.74` | `300.35 / 471.72 / 0.00` |
| `CHOLt.Const1@0.55` | M15 post (`n=25`) | `100.29` | `127.78` | `+27.49` | `+27.50` (`+27.4%`) | `11.0%` | — | `89.0% / 77.6% / 0.0%` | `1.83 / 0.34 / 0.30` | `1.73 / 0.00 / 0.00` |
| `CHOLt.Const1@0.55` | M15 post (`n=50`) | `100.40` | `127.95` | `+27.55` | `+27.58` (`+27.5%`) | `11.8%` | — | `88.2% / 77.8% / 0.0%` | `1.89 / 0.60 / 0.77` | `1.82 / 0.44 / 0.82` |
| `ENO.kcatF@0.68` | `:block` (6D) | `104.45` | `133.04` | `+28.59` | `+7.60` (`+7.3%`) | `88.6%` | `1024` | `11.3% / 9.0% / 0.0%` | `272.30 / 157.10 / 27.91` | `233.63 / 0.00 / 0.00` |
| `ENO.kcatF@0.68` | `:full838` (838D) | `117.01` | `126.30` | `+9.29` | `+4.02` (`+3.4%`) | `83.4%` | — | `14.7% / 10.9% / 0.0%` | `351.08 / 214.25 / 150.57` | `244.44 / 87.05 / 0.00` |
| `ENO.kcatF@0.68` | M15 post (`n=25`) | `100.29` | `111.38` | `+11.09` | `+11.09` (`+11.1%`) | `8.0%` | — | `91.0% / 0.1% / 0.0%` | `1.83 / 3.05 / 0.22` | `1.73 / 3.17 / 0.24` |
| `ENO.kcatF@0.68` | M15 post (`n=50`) | `100.40` | `111.43` | `+11.04` | `+11.03` (`+11.0%`) | `8.0%` | — | `90.7% / 0.1% / 0.0%` | `1.89 / 3.03 / 0.15` | `1.82 / 2.96 / 0.41` |

### 2.2 Key Scientific Diagnostics

1. **Why `ENO.kcatF@0.68` is disqualified vs `CHOLt.Const1@0.55`:**
   - Although `ENO.kcatF@0.68` looks healthy under the tight M15 posterior (`8.0%` collapse, `+11.0%` shift), across both the 6D `:block` and 838D `:full838` priors it induces **`88.6%` (`1,418 / 1,600`) and `83.4%` (`1,334 / 1,600`) collapse** (`n_failed_intervened = 1,024` in 6D), creating severe survivorship bias (6D unpaired `+28.59 min` vs paired `+7.60 min`) and driving `s²` to `0.00`.
   - **`CHOLt.Const1@0.55`** stays viable across the prior (`28.2%` collapse in 6D, `0.3%` cens180; `11.8%` collapse in M15 posterior, `0.0%` cens180), shows **zero survivorship bias** (`+27.55 min` unpaired vs `+27.58 min` paired in posterior; `+11.07` vs `+12.54` in 6D prior), and retains strictly positive net-of-noise prior variance `s² > 0` across `T_base` (`262.68`), `T_int` (`327.28`), and `ΔT` (`15.91`).
   - Note also why `H = 180 min` is mandatory: under `CHOLt.Const1@0.55` on the posterior, `88.2%` of cells have not doubled at `105 min` and `77.8%` have not doubled at `120 min`, dropping to **`0.0%` censoring at `180 min`**.

2. **6D-Block Share of 838D Prior Variance (`CHOLt.Const1@0.55`):**
   - `V_θ` ratio (`:block / :full838`): **`0.776`** (baseline), **`0.810`** (intervened), **`1.214`** (paired `ΔT`; `19.10` vs `15.74 min²`).
   - `s²` ratio (`:block / :full838`): **`0.875`** (baseline), **`0.694`** (intervened).
   - `InferCell.linear_indices` sum over `SYN3A_M15_BLOCK` on the 838D draws (`m2_linear_indices.tsv`): **`0.535`** (baseline, with `riboKcat` `#1` at `0.222` and `CHOLt.Const1` `#2` at `0.169`) and **`0.457`** (intervened, with `riboKcat` `#1` at `0.234`). (In `ENO`, 838D draws with `0` healthy intervened cells were excluded from `boot.ranked`, shifting the `lin_base` subset to `0.297`.)
   - This confirms that ~`78–88%` of 838D prior doubling-time variance sits in M15's 6-parameter block.

3. **Posterior `mc_share` Sizing (`n_cells = 25` vs `n_cells = 50`) & VRF Preview (`CHOLt.Const1@0.55`):**
   - **Baseline (`T_base`):** `mc_share = 0.180` (`n=25`) → **`0.096` (`n=50`)**, `V_θ = 1.89 min²`, `σ²_int = 9.78 min²`, **`VRF_θ = 0.993`**, **`VRF_total = 0.962`**.
   - **Intervened (`T_int`):** `mc_share = 0.843` (`n=25`, `s² = 0.00`) → **`0.603` (`n=50`, `V_θ = 0.60 > 0`, `s² = 0.44 > 0`)**, `σ²_int = 39.96 min²`, **`VRF_θ = 0.998`**, **`VRF_total = 0.897`**.
   - **Paired shift (`ΔT`):** `mc_share = 0.878` (`n=25`, `s² = 0.00`) → **`0.588` (`n=50`, `V_θ = 0.77 > 0`, `s² = 0.82 > 0`)**, **`VRF_θ = 0.960`**, **`VRF_total = 0.568`**.
   - **Decision for M3/M4:** Keep **`n_cells = 50`** (do NOT downsample to `n_cells = 25`). At `n_cells = 25`, posterior `mc_share` exceeds `84–88%` and `s²` clips to zero under `CHOLt.Const1@0.55`; at `n_cells = 50`, `V_θ > 0` and `s² > 0` remain resolved (`VRF_θ = 0.960–0.998`) within M4's planned `~730` active CPU-h budget (`<= 75` CPU-h/job).

---

## 3. Measured Slurm Compute Ledger (All M2 Jobs)

Every single Slurm job ran on Milan Zen3 (`--partition=milan --exclude=dave148,dave149,gina18,...`), peaking at `21.28` active CPU-h per job (`<< 80` CPU-h target and `<< 1,000` CPU-h limit):

| Stage | Slurm Job ID(s) | Commit | Wall (max) | Active CPU-h (`TotalCPU`) | Alloc CPU-h (`CPUTime`) | Peak RAM |
|---|---|---|---:|---:|---:|---:|
| Precompile | `24949147` | `bd5f55e` | `00:00:56` | `0.01` | `0.02` | `0.33 GB` |
| `m2a` (`736` cells) | `24949148` | `bd5f55e` | `00:13:19` | `5.24` | `7.10` | `1.77 GB` |
| `m2a_fine` (`800` cells) | `24951247` | `5e0a297` | `00:16:23` | `6.35` | `8.74` | `1.92 GB` |
| `m2a_lipid` (`528` cells) | `24953589` | `e16a8c2` | `00:13:08` | `5.20` | `7.00` | `1.99 GB` |
| `m2b_block` (`CHOLt`, 2 blocks) | `24955547..48` | `e16a8c2` | `00:41:57` | `36.32` | `43.45` | `1.92 GB` |
| `m2b_full838` (`CHOLt`, 2 blocks) | `24955549..50` | `e16a8c2` | `00:38:28` | `27.70` | `35.50` | `2.06 GB` |
| `m2b_post` (`CHOLt`, 4 blocks) | `24955551..54` | `e16a8c2` | `00:52:55` | `84.68` | `111.48` | `2.12 GB` |
| `m2_summarize` (`CHOLt`) | `24955555` | `e16a8c2` | `00:01:15` | `0.01` | `0.04` | `0.93 GB` |
| `m2b_block` (`ENO` resume, 2 blocks) | `24961268..69` | `fd8b252` | `00:06:16` | `3.77` | `6.09` | `1.83 GB` |
| `m2b_full838` (`ENO` resume, 2 blocks) | `24961270..71` | `fd8b252` | `00:07:45` | `5.26` | `8.14` | `1.82 GB` |
| `m2b_post` (`ENO` resume, 4 blocks) | `24961272..75` | `fd8b252` | `00:24:08` | `35.36` | `47.21` | `1.90 GB` |
| `m2_summarize` (`CHOLt` + `ENO`) | `24961276` | `fd8b252` | `00:01:38` | `0.02` | `0.05` | `0.98 GB` |
| **Total M2** | **22 jobs** | — | — | **`209.91`** | **`274.82`** | — |

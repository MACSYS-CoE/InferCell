# M15 6-parameter local identifiability check

Computes exact local Fisher Information Matrices (FIM) for KIM-186's 6 target parameters
(`riboKcat`, `mRNA_deg` (`MinCell_restart.py:kcat`), `rnaPolKcat`, `CHOLt.Const1`,
`FAt.Const1`, `FBA.kcatF`) under `Syn3ADesign`'s default panel (15 central-carbon/nucleotide
pools + 455 exact mRNAs) vs candidate additions (`CellV`, `CellSA`, `M_chsterol_c`,
`M_fa_c`, 9 membrane lipids, proteomics).

- **Script:** `dev/scripts/m15_identifiability/fisher_analysis.jl`
- **Run:** Slurm job `24512585` (`milan`, 16 threads, 8m 06s, exit `0:0`)
- **Full outputs:** `/fred/oz022/tkimpson/m15-identifiability-2026-12-18/` (`fisher_results.jls`,
  `fisher_summary.md`, `logs/m15_fisher_24512585.log`)
- **Numerical checks:**
  - Finite-difference convergence (`h = 1e-4` vs `2e-5`, 52 min): max relative diff
    `3.13e-4` (`riboKcat`), `2.33e-4` (`rnaPolKcat`), `2.04e-4` (`FBA`), `1.34e-4`
    (`mRNA_deg`), `2.15e-7` (`CHOLt`), `2.40e-8` (`FAt`).
  - Exact 455-mRNA transition FIM vs 4,000-path Monte Carlo (top 5 genes): max Frobenius
    relative diff `0.040`; max tail mass `≤ 1.84e-11`.

## Headline findings (Baseline `θ = 1`, 52 min half-cycle, `N = 50`, `σ_b = 0.2`)

| Panel | #bulk | CRLB SD: `riboKcat` | `mRNA_deg` | `rnaPolKcat` | `CHOLt` | `FAt` | `FBA` | `κ(F)` | Whitened eigs > 2 (gSD 1.3 / 2.0) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| Bulk-15 only (no mRNA) | 15 | 0.0141 | 0.0572 | 0.0573 | 0.2967 | 0.2634 | 0.0024 | 3.44e5 | 5/6 · 6/6 |
| mRNA-455 only (N=50) | 0 | 0.0570 | 0.0035 | 0.0080 | 3.4321 | 3.1877 | 0.0356 | 2.81e6 | 4/6 · 4/6 |
| **Default (15 pools + 455 mRNAs)** | 15 | **0.0041** | **0.0034** | **0.0034** | **0.2468** | **0.2193** | **0.0020** | **2.54e5** | **5/6 · 6/6** |
| Default + `CellSA` + `CellV` | 17 | 0.0041 | 0.0034 | 0.0034 | 0.2452 | 0.2180 | 0.0020 | 2.51e5 | 5/6 · 6/6 |
| Default + All 455 proteins | 470 | 0.0036 | 0.0034 | 0.0033 | 0.2140 | 0.1987 | 0.0017 | 2.06e5 | 5/6 · 6/6 |
| Default + `M_chsterol_c` | 16 | 0.0036 | 0.0034 | 0.0034 | 0.1151 | 0.1167 | 0.0015 | 5.90e4 | 6/6 · 6/6 |
| **Default + `M_chsterol_c` + `M_fa_c`** | 17 | **0.0036** | **0.0034** | **0.0034** | **0.0629** | **0.0111** | **0.0015** | **9.51e3** | **6/6 · 6/6** |
| Default + 9 membrane lipids + `M_fa_c` | 25 | 0.0035 | 0.0034 | 0.0033 | 0.0584 | 0.0066 | 0.0015 | 8.38e3 | 6/6 · 6/6 |

### Key takeaways for M15's observation panel

1. **Under the Default panel (52 min, `N = 50`), 4 of 6 parameters are strongly identified (`riboKcat`, `mRNA_deg`, `rnaPolKcat`, `FBA`: CRLB SD `0.0020–0.0041`, 100% shrinkage at gSD 1.3), while `CHOLt` and `FAt` sit on a weakly identified anti-correlated ridge:**
   - `corr(CHOLt, FAt) = −0.902`, CRLB SD `0.2468` / `0.2193` (prior SD `0.2624` at gSD 1.3; VIF `9.04` / `7.31`; smallest whitened eigenvalue `1.644`, posterior shrinkage `65%` / `72%`).
   - Increasing `N` from 50 to 200 barely helps (`CHOLt` `0.2281`, `FAt` `0.2057`), because `CHOLt` and `FAt` are constrained primarily by the bulk stream, not mRNAs.
   - Extending the horizon to 105 min (full cycle) brings Default CRLB SD down to `0.0619` / `0.0734` (6/6 > 2), whereas a 10 min horizon leaves `CHOLt` and `FAt` unidentifiable (`1.75` / `1.82`).
2. **Adding `CellV`, `CellSA`, or proteomics (even all 455 proteins) does not resolve the `CHOLt`–`FAt` ridge** (CRLB SD remains `0.20–0.25`, `κ(F) ≈ 2.1–2.5e5`, still 5/6 > 2 at gSD 1.3).
3. **Adding just two lipid pools — `M_chsterol_c` and `M_fa_c` (17 bulk pools total) — resolves the ridge cleanly at 52 min:**
   - `CHOLt` CRLB SD drops **3.9×** (`0.2468 → 0.0629`, posterior shrinkage `95%` at gSD 1.3, VIF `9.04 → 2.36`).
   - `FAt` CRLB SD drops **19.8×** (`0.2193 → 0.0111`, posterior shrinkage `100%`, VIF `7.31 → 1.10`).
   - Condition number `κ(F)` drops **27×** (`2.54e5 → 9.51e3`), smallest whitened eigenvalue jumps **11×** (`1.644 → 18.32`), and **6/6** directions exceed 2 at both gSD 1.3 and gSD 2.0.
   - Expanding further to all 9 membrane lipids + `M_fa_c` (25 pools) gives modest additional tightening (`CHOLt` `0.0584`, `FAt` `0.0066`, `κ(F) = 8.38e3`).
4. **Caveat on perturbed operating points (`u = ±0.2`):** both `slow_viable` and `fast_viable` exhibit much larger local sensitivities (`CRLB → < 1e-4` for several coordinates in `fisher_summary.md`), reflecting proximity to steep/nonlinear metabolic transitions; full-cycle nonlinear inference should not assume the baseline linear FIM holds uniformly across the prior.

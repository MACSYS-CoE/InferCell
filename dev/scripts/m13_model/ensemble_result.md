# KIM-241: the M13 forward ensemble, the M0 hashes and the dataset check

2026-12-02. Two runs, both launched by `launch.sh` into directories outside the repo.
The walk's rule and rates were fixed at 5937a48 before either ran
(`walk_design_result.md`); nothing was refitted after a result was read.

- **Run 2, the result of record**, code a6b2a5c (charging composed before
  translation, 5a51ee5), `/fred/oz022/tkimpson/infercell-kim241-ensemble2-2026-12-02`.
  Jobs: cells 22126921 (array 1–20 × 50 cells), walk 22126922, merge 22126923,
  fingerprints 22126924, dataset check 22126925.
- **Run 1**, code 2904879 (charging composed after translation),
  `/fred/oz022/tkimpson/infercell-kim241-ensemble-2026-12-01`. Jobs: cells
  22123688, walk 22123689, merge 22123690, fingerprints 22123691, dataset check
  22123692. Kept on record; its clamps are why run 2 exists (below).

## Verdicts against the frozen thresholds (Decision log 2026-12-01)

| Check | Run 2 | Run 1 | Threshold | Verdict |
|---|---|---|---|---|
| d log E[T] / d log D₀ at D₀ = 148 | −11.41, SE 0.29 | −11.41, SE 0.29 (the walk files are byte-identical) | within ±2 of −11 | pass |
| In-window initiation fraction, 1,000 full cells | 0.914 (914 / 1,000), SE 0.009 | 0.887 (887 / 1,000), SE 0.010 | ≥ 0.8 | pass |

## Item 1: M0's dataset is unchanged

`m0_dataset(16_200_001)`, and the same replicate built through M13 with both
switches off (`m13_dataset(16_200_001; replication = false, charging = :ode)`),
hash field by field (truth, seeds, noise seed, times, species, latent, genes,
transcripts, observed, observed species, σ, bulk, bulk seed) identically to main at
ab92b46 (job 22122194), at 2904879 (job 22123691) and at a6b2a5c (job 22126924)
(`m0_fingerprint.jl`).

## Item 4: `m13_dataset` is a function of its seed

`m13_dataset(24_100_001)` (50 cells, 600 s) built twice in one process: every field
hashes equal (`dataset_check.jl`; run 1 job 22123692). The second build took
1,472.7 s, 29.45 s per 600 s cell on one milan core, against cost_pilot_kim38's
1.74 s for M0. That replicate drew k_b = 0.184, twice the fit, so all 50 cells
copied both genes by 600 s.

## The clamps, and why run 2 exists

Run 1 had 9 handshakes with a clamped debit over 1,000 cells, all in cells with
more than 99,000 charging events. Two were traced (seeds 241000015 at t = 305 s,
deficit 42, and 241000654): translation's debit on `M_trna_chg_c`. Over the same
seeds (`/fred/oz022/tkimpson/infercell-kim241-logs/clip_*`):

| Composition | Cells | Clamped handshakes | Pools |
|---|---|---|---|
| M0 (both switches off) | 1,000 | 2 | GTP 2 (job 22125171) |
| copy number on, ODE charging | 1,000 | 9 | GTP 9 (job 22125172) |
| jump charging, no replication | 100 | 0 | (job 22125173) |

The hook drains deferred counters in composition order, and run 1 composed
charging after translation, so a second's charged tRNA reached `M_trna_chg_c` only
after translation's debit for that second: a one-handshake lag M0's ODE charging
does not have. Run 2 composes charging just before translation. Its one clamp is on
GTP, the pool M0 itself clamps.

**The clamp semantics** (unchanged code, `src/handshake.jl` `_exchange!`): at each
1 s handshake every counter is drained in composition order; a consumer pays
min(accrued + carried deficit, pool) under `:clamped_deficit_carried`, carries the
rest as deficit to the next handshake, and its producers are credited what was
paid, not what was asked. An exact sampler that replays the hook reproduces this.

## Run 2 (ensemble.jl merge, verbatim)

## M13 forward ensemble at the operating point (KIM-241)

M13_WALK = (sites = 26, D0 = 148, k_D = 0.02349206349206349, k_b = 0.0923243, k_u = 15.8354, k_f1 = 0.016666666666666666, k_f2 = 0.010897435897435897)

Full cells: 1000, 600 s each.

- In-window initiation fraction: 0.9140 (914 of 1000), binomial SE 0.0089. Threshold ≥ 0.8.
- ptsG copied by 600 s: 0.8650; GAPD copied by 600 s: 0.7460.
- Initiation time among initiating cells: mean 276.1 s, median 266.9 s.
- Events per cell-second: all 122.30; charging 108.18; walk (binding, unbinding, initiation, forks) 13.796; the rest 0.325.
- Charging events per cell: mean 64906, max 164926.
- Lowest uncharged tRNA at any handshake: 1.000 particles; lowest ATP: 22591.0.
- Handshakes with a clamped debit: total 1 over 1000 cells. Clamped debits by pool: charged tRNA 0, uncharged tRNA 0, ATP 0, GTP 1, other 0.
- CPU s per 600 s cell: mean 43.71, median 41.09 (beside cost_pilot_kim38's 1.74 s for M0).

Charging's product at each save: E[N_trna·N_atp] against E[N_trna]·E[N_atp].

| t (s) | E[N_trna] | E[N_atp] | E[N_trna·N_atp] | relative gap |
|---|---|---|---|---|
| 60 | 378.8 | 34948 | 1.345e+07 | 0.0157 |
| 120 | 401.8 | 33669 | 1.39e+07 | 0.0269 |
| 180 | 402.2 | 35359 | 1.466e+07 | 0.0300 |
| 240 | 427.3 | 36199 | 1.588e+07 | 0.0260 |
| 300 | 420.0 | 36434 | 1.562e+07 | 0.0206 |
| 360 | 480.0 | 36453 | 1.774e+07 | 0.0136 |
| 420 | 479.3 | 36242 | 1.76e+07 | 0.0130 |
| 480 | 513.8 | 36072 | 1.87e+07 | 0.0091 |
| 540 | 560.3 | 35800 | 2.019e+07 | 0.0067 |
| 600 | 572.0 | 35463 | 2.037e+07 | 0.0042 |

## Elasticity of initiation time to DnaA (walk alone, to initiation)

| arm | D₀ | cells | mean T (s) | CV | P(T ≤ 600) | walk events per passage |
|---|---|---|---|---|---|---|
| -1 | 141 | 1000 | 523.4 | 0.536 | 0.6210 | 13881.7 |
| +0 | 148 | 1000 | 316.3 | 0.626 | 0.9090 | 8611.9 |
| +1 | 156 | 1000 | 165.1 | 0.771 | 0.9930 | 4642.8 |

- d log E[T] / d log D₀ = -11.411, SE 0.294 (delta method). Threshold: within ±2 of −11, i.e. [−13, −9].
- In-window fraction, walk alone at D₀: 0.9090; full cells: 0.9140; difference -0.0050, combined SE 0.0127.

82 of 1,000 cells fired more than 1e5 charging events (run 2; run 1: 65).

## Run 1 (ensemble.jl merge, verbatim; clamps counted only in total)


M13_WALK = (sites = 26, D0 = 148, k_D = 0.02349206349206349, k_b = 0.0923243, k_u = 15.8354, k_f1 = 0.016666666666666666, k_f2 = 0.010897435897435897)

Full cells: 1000, 600 s each.

- In-window initiation fraction: 0.8870 (887 of 1000), binomial SE 0.0100. Threshold ≥ 0.8.
- ptsG copied by 600 s: 0.8230; GAPD copied by 600 s: 0.7180.
- Initiation time among initiating cells: mean 282.2 s, median 275.5 s.
- Events per cell-second: all 123.26; charging 108.50; walk (binding, unbinding, initiation, forks) 14.430; the rest 0.326.
- Charging events per cell: mean 65101, max 159602.
- Lowest uncharged tRNA at any handshake: 1.000 particles; lowest ATP: 22459.0.
- Handshakes with a clamped debit: total 9 over 1000 cells.
- CPU s per 600 s cell: mean 38.25, median 35.39 (beside cost_pilot_kim38's 1.74 s for M0).

Charging's product at each save: E[N_trna·N_atp] against E[N_trna]·E[N_atp].

| t (s) | E[N_trna] | E[N_atp] | E[N_trna·N_atp] | relative gap |
|---|---|---|---|---|
| 60 | 378.4 | 34929 | 1.344e+07 | 0.0170 |
| 120 | 417.3 | 33815 | 1.449e+07 | 0.0260 |
| 180 | 414.7 | 35563 | 1.523e+07 | 0.0317 |
| 240 | 395.7 | 36277 | 1.476e+07 | 0.0272 |
| 300 | 421.5 | 36563 | 1.57e+07 | 0.0182 |
| 360 | 449.5 | 36524 | 1.664e+07 | 0.0131 |
| 420 | 489.8 | 36361 | 1.799e+07 | 0.0098 |
| 480 | 516.6 | 36093 | 1.88e+07 | 0.0084 |
| 540 | 562.2 | 35806 | 2.025e+07 | 0.0060 |
| 600 | 590.3 | 35487 | 2.107e+07 | 0.0057 |

## Elasticity of initiation time to DnaA (walk alone, to initiation)

| arm | D₀ | cells | mean T (s) | CV | P(T ≤ 600) | walk events per passage |
|---|---|---|---|---|---|---|
| -1 | 141 | 1000 | 523.4 | 0.536 | 0.6210 | 13881.7 |
| +0 | 148 | 1000 | 316.3 | 0.626 | 0.9090 | 8611.9 |
| +1 | 156 | 1000 | 165.1 | 0.771 | 0.9930 | 4642.8 |

- d log E[T] / d log D₀ = -11.411, SE 0.294 (delta method). Threshold: within ±2 of −11, i.e. [−13, −9].
- In-window fraction, walk alone at D₀: 0.9090; full cells: 0.8870; difference 0.0220, combined SE 0.0135.

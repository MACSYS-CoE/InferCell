# KIM-241: the M13 forward ensemble, the M0 hashes and the dataset check

2026-12-02. Three runs of the same 1,000 cell seeds, each launched by `launch.sh`
into a directory outside the repo. The walk's rule and rates were fixed at 5937a48
before any of them ran (`walk_design_result.md`), and nothing was refitted after a
result was read. The walk alone is the same chain in all three, and its files are
byte-identical across them.

| Run | Code | What changed from the run before | Directory | Jobs (cells, walk, merge, fp, data) |
|---|---|---|---|---|
| 1 | 2904879 | — | `infercell-kim241-ensemble-2026-12-01` | 22123688, 22123689, 22123690, 22123691, 22123692 |
| 2 | a6b2a5c | charging's counters drain before translation's (5a51ee5) | `infercell-kim241-ensemble2-2026-12-02` | 22126921, 22126922, 22126923, 22126924, 22126925 |
| **3, of record** | **0c6bfc4** | charging reads the pools as unrounded counts (6e889c5); also zero-padded origin state names and the refusal of mixed dataset switches (5288daf), and the merge of main (version 0.3.0) | `infercell-kim241-ensemble3-2026-12-02` | 22134130, 22134131, 22134132, 22134133, 22134134 |

Run 3's model is the merged model: after 0c6bfc4, `src/` changes only by
docstrings, comments, one reduction-note string and the removal of two unused
constructor keywords, and
`m13_dataset` at seeds 24_100_001 and 24_100_002 (10 cells, 600 s) hashes identically
at 0c6bfc4 and c53af38 (jobs 22134742 and 22134743, `m13_fingerprint.jl`).

## Verdicts against the frozen thresholds (Decision log 2026-12-01)

| Check | Run 1 | Run 2 | **Run 3** | Threshold | Run 3 |
|---|---|---|---|---|---|
| d log E[T] / d log D₀ at D₀ = 148 | −11.41, SE 0.29 | −11.41, SE 0.29 | **−11.41, SE 0.29** | within ±2 of −11 | pass |
| In-window initiation, 1,000 full cells | 0.887, SE 0.010 | 0.914, SE 0.009 | **0.888, SE 0.010** | ≥ 0.8 | pass |

## Side by side

| | Run 1 | Run 2 | **Run 3** |
|---|---|---|---|
| ptsG / GAPD copied by 600 s | 0.823 / 0.718 | 0.865 / 0.746 | **0.821 / 0.706** |
| Events per cell-second: all / charging / walk / rest | 123.26 / 108.50 / 14.430 / 0.326 | 122.30 / 108.18 / 13.796 / 0.325 | **125.45 / 111.05 / 14.070 / 0.333** |
| Charging events per cell: mean / max / cells above 1e5 | 65,101 / 159,602 / 65 | 64,906 / 164,926 / 82 | **66,628 / 163,769 / 81** |
| Lowest uncharged tRNA / ATP at any handshake | 1.000 / 22,459 | 1.000 / 22,591 | **0.000 / 19,199** |
| Handshakes with a clamped debit; clamped debits by pool | 9; not split (2 traced: charged tRNA) | 1; GTP 1 | **8; charged tRNA 2, GTP 7** |
| Wall s per 600 s cell on one core, warm (each task's compiling first cell excluded; includes the event bookkeeping): mean / median | 36.58 / 35.07 | 42.06 / 40.87 | **37.57 / 35.77** (median 20.6× M0's warm median, 1.74 s) |

The verbatim blocks below label the wall time "CPU s" (the merge's old label) and
include each task's first cell, which compiles. The lowest uncharged tRNA is 1 in
runs 1 and 2 because the floored count read n
particles as n − 1; with unrounded counts charging can take the last one.

## Item 1: M0's dataset is unchanged

`m0_dataset(16_200_001)`, and the same replicate built through M13 with both
switches off (`m13_dataset(16_200_001; replication = false, charging = :ode)`),
hash field by field (truth, seeds, noise seed, times, species, latent, genes,
transcripts, observed, observed species, σ, bulk, bulk seed) identically to main's
at ab92b46 (job 22122194): at 2904879 (job 22123691), a6b2a5c (22126924), 0c6bfc4
(22134133) and c53af38 (22134743, `m0` only) (`m0_fingerprint.jl`).

## Item 4: `m13_dataset` is a function of its seed

`m13_dataset(24_100_001)` (50 cells, 600 s) built twice in one process: every field
hashes equal in each run (`dataset_check.jl`). Wall seconds per 600 s cell of the
second build, one milan core, against cost_pilot_kim38's 1.74 s for M0: 30.62
(run 3, job 22134134); 24.74 (run 2, job 22126925); 29.45 (run 1, job 22123692).
That replicate drew k_b = 0.184, twice the fit, so all 50 cells copied both genes.

## The clamps

The clamp semantics (unchanged code, `src/handshake.jl` `_exchange!`): at each 1 s
handshake every counter is drained in composition order; a consumer pays
min(accrued + carried deficit, pool) under `:clamped_deficit_carried`, carries the
rest as deficit to the next handshake, and its producers are credited what was
paid, not what was asked. An exact sampler that replays the hook reproduces this.

Run 1's clamps led to run 2. Two of them were traced (`clip_trace.jl`, seeds
241000015 at t = 305 s with deficit 42, and 241000654; printed to the terminal, not
kept): translation's debit on `M_trna_chg_c`. Over the same seeds
(`clip_count.jl`, all at 2904879):

| Composition | Cells | Clamped handshakes | Pools |
|---|---|---|---|
| M0 (both switches off) | 1,000 | 2 | GTP 2 (job 22125171) |
| copy number on, ODE charging | 1,000 | 9 | GTP 9 (job 22125172) |
| jump charging, no replication | 100 | 0 | (job 22125173) |

The hook drains counters in composition order, and run 1 composed charging after
translation, so a second's charged tRNA reached `M_trna_chg_c` only after
translation's debit for that second. Run 2 composes charging just before
translation and had one clamp, on GTP. Run 3 has 8 handshakes with 9 clamped
debits: GTP 7, the pool M0 itself clamps, and charged tRNA 2, both in seed
241000015 (one of its handshakes clamped GTP too), which fires 142,588 charging
events, the cell run 1 traced. So translation's charged-tRNA debit still clamps,
rarely, in the most extreme charging cells (2 handshakes in 600,000).

## Run 3 (ensemble.jl merge, verbatim)

## M13 forward ensemble at the operating point (KIM-241)

M13_WALK = (sites = 26, D0 = 148, k_D = 0.02349206349206349, k_b = 0.0923243, k_u = 15.8354, k_f1 = 0.016666666666666666, k_f2 = 0.010897435897435897)

Full cells: 1000, 600 s each.

- In-window initiation fraction: 0.8880 (888 of 1000), binomial SE 0.0100. Threshold ≥ 0.8.
- ptsG copied by 600 s: 0.8210; GAPD copied by 600 s: 0.7060.
- Initiation time among initiating cells: mean 273.2 s, median 261.0 s.
- Events per cell-second: all 125.45; charging 111.05; walk (binding, unbinding, initiation, forks) 14.070; the rest 0.333.
- Charging events per cell: mean 66628, max 163769; cells above 1e5: 81 of 1000.
- Lowest uncharged tRNA at any handshake: 0.000 particles; lowest ATP: 19199.0.
- Handshakes with a clamped debit: total 8 over 1000 cells. Clamped debits by pool: charged tRNA 2, uncharged tRNA 0, ATP 0, GTP 7, other 0.
- CPU s per 600 s cell: mean 39.21, median 36.01 (beside cost_pilot_kim38's 1.74 s for M0).

Charging's product at each save: E[N_trna·N_atp] against E[N_trna]·E[N_atp].

| t (s) | E[N_trna] | E[N_atp] | E[N_trna·N_atp] | relative gap |
|---|---|---|---|---|
| 60 | 386.5 | 34843 | 1.37e+07 | 0.0169 |
| 120 | 435.5 | 33831 | 1.509e+07 | 0.0234 |
| 180 | 408.7 | 35643 | 1.495e+07 | 0.0256 |
| 240 | 437.8 | 36488 | 1.631e+07 | 0.0205 |
| 300 | 460.1 | 36631 | 1.714e+07 | 0.0168 |
| 360 | 481.0 | 36570 | 1.782e+07 | 0.0127 |
| 420 | 496.0 | 36345 | 1.824e+07 | 0.0118 |
| 480 | 547.1 | 36003 | 1.983e+07 | 0.0067 |
| 540 | 563.1 | 35660 | 2.026e+07 | 0.0088 |
| 600 | 618.9 | 35418 | 2.204e+07 | 0.0053 |

## Elasticity of initiation time to DnaA (walk alone, to initiation)

| arm | D₀ | cells | mean T (s) | CV | P(T ≤ 600) | walk events per passage |
|---|---|---|---|---|---|---|
| -1 | 141 | 1000 | 523.4 | 0.536 | 0.6210 | 13881.7 |
| +0 | 148 | 1000 | 316.3 | 0.626 | 0.9090 | 8611.9 |
| +1 | 156 | 1000 | 165.1 | 0.771 | 0.9930 | 4642.8 |

- d log E[T] / d log D₀ = -11.411, SE 0.294 (delta method). Threshold: within ±2 of −11, i.e. [−13, −9].
- In-window fraction, walk alone at D₀: 0.9090; full cells: 0.8880; difference 0.0210, combined SE 0.0135.

## Run 2 (verbatim; the >1e5 count was added to the merge after it ran)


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

## Run 1 (verbatim; clamps counted only in total)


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

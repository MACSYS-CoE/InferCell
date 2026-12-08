# KIM-265 probe: the joint move's log-target change and cost on KIM-245's pilot state

Two jobs at ffa8370, each resuming one KIM-245 exact chain at its last checkpoint
(sweep 10; run at 1b9e203, `/fred/oz022/tkimpson/infercell-kim245-2026-12-06/run`),
50 cells, 5 threads:
- ref_1 chain 1: job 22358414;
- ref_3 chain 1: job 22358415. On ref_3, KIM-245 measured k_chg's slowest step, 0.0005 per sweep.

Each job re-times every cell's path at ln θ + δ for each target and reports
Δ = log target(θ e^δ) − log target(θ). A random-walk step is accepted with
probability min(1, e^Δ). The two output files follow, copied unchanged.

## Reading

- **k_b, ref_1.** Δ is exactly the prior's change (centred paths 0.000). The chain sits
  at ln k_b = −3.76, where no cell's walk initiates inside 600 s at θ or θ e^δ. The
  likelihood is then flat in k_b, and the move takes prior-scale steps.
- **k_b, ref_3** (ln k_b = −2.13, near the prior centre). The walk's re-timed path
  changes with δ: 27,775 firings at δ = 0, 26,163 at +0.01 and 30,149 at −0.01. Δ has a
  jitter of about 0.5 at small δ (−0.66 at −0.01, −0.51 at +0.01), but it is −0.16
  and −0.11 at ±0.1. It falls to −44 only at −0.3. The re-timed walk does not
  collapse the acceptance.
- **k_chg, ref_1.** Δ is smooth and small, +0.021 and −0.005 at ±0.01 and −0.54 at
  +0.3, so large steps are accepted.
- **k_chg, ref_3** (5.4 million charging firings). The target is sharply peaked:
  −122.6 at −0.1 and −49.5 at +0.1, so its local scale is a few hundredths in ln
  k_chg. It is also rough: −7.2 at −0.01 against +2.8 at +0.01, then −11.1 at −0.03 and
  −7.3 at +0.03, which a quadratic cannot give. Almost all of it is in the centred
  paths, not the bulk term. The cause is not diagnosed.
- **Where k_chg's roughness on ref_3 comes from** (job 22367249 at e7a34e7,
  `diag_chg.jl`; output in `/fred/oz022/tkimpson/infercell-kim265-2026-12-06/diag/`).
  - All of the centred Δ is in two translation reactions, CoreATranslation_1 and _2.
    Transcription, decay and the walk each contribute less than 0.003.
  - Translation's rate law reads the charged-tRNA level (`translation_rate_constant`'s
    `chg_mM`). When k_chg changes, charging is re-timed but translation's firings keep
    their times, so translation's log λ at those firings and its exposure both move.
  - The two terms are each about 10–17 per 0.01 step in ln k_chg and nearly cancel.
    Their difference is a steady slope of about 300 per unit ln k_chg up to +0.01,
    which then turns: Δ is +2.1 at +0.01 and −4.1 at +0.02. So the target is narrow
    and has a kink, not noise.
  - A wider S for k_chg that also re-times translation would remove the coupling. It
    is not done here. The pilot measures whether w = 0.01 is enough.

- **Cost.** One proposal over 50 cells takes 78–113 s at 5 threads. Extracting the
  clocks takes 81–97 s for k_b and 189–192 s for k_chg.

# KIM-265 probe: the joint move on KIM-245's ref_1 chain 1 at sweep 10

Commit ffa8370 (this tree), KIM-245's check.jl at 1b9e203; job 22358414, 5 threads, 2026-12-07T00:04:36.542. 50 cells, 10 windows.

## k_chg: ln θ = -12.4727, 1 channels, 2992884 firings in S over the cells

Clock extraction: 188.7 s. Current target 189128.551 (centred paths 189413.433, bulk -283.871).

| δ | Δ log target | Δ centred paths | Δ bulk | Δ prior | S firings | seconds |
|---|---|---|---|---|---|---|
| -0.30 | -0.237 | 0.193 | 0.078 | -0.508 | 2977886 | 84.0 |
| -0.10 | 0.149 | 0.277 | 0.021 | -0.149 | 2988402 | 86.2 |
| -0.03 | 0.047 | 0.082 | 0.007 | -0.042 | 2991602 | 80.5 |
| -0.01 | 0.021 | 0.030 | 0.005 | -0.014 | 2992459 | 93.4 |
| +0.01 | -0.005 | -0.019 | -0.000 | 0.014 | 2993310 | 90.9 |
| +0.03 | -0.043 | -0.080 | -0.003 | 0.040 | 2994153 | 83.3 |
| +0.10 | -0.167 | -0.271 | -0.024 | 0.128 | 2996931 | 82.9 |
| +0.30 | -0.537 | -0.783 | -0.075 | 0.321 | 3004045 | 78.1 |

## k_b: ln θ = -3.7576, 54 channels, 217164 firings in S over the cells

Clock extraction: 81.1 s. Current target 11668423.181 (centred paths 11668709.572, bulk -283.871).

| δ | Δ log target | Δ centred paths | Δ bulk | Δ prior | S firings | seconds |
|---|---|---|---|---|---|---|
| -0.30 | -0.952 | -0.000 | 0.000 | -0.952 | 161203 | 91.1 |
| -0.10 | -0.297 | 0.000 | 0.000 | -0.297 | 196568 | 92.6 |
| -0.03 | -0.087 | -0.000 | 0.000 | -0.087 | 210733 | 95.2 |
| -0.01 | -0.029 | 0.000 | 0.000 | -0.029 | 214977 | 91.3 |
| +0.01 | 0.029 | 0.000 | 0.000 | 0.029 | 219390 | 98.4 |
| +0.03 | 0.085 | 0.000 | 0.000 | 0.085 | 223687 | 97.2 |
| +0.10 | 0.276 | 0.000 | 0.000 | 0.276 | 239731 | 97.8 |
| +0.30 | 0.765 | 0.000 | 0.000 | 0.765 | 292600 | 96.5 |


# KIM-265 probe: the joint move on KIM-245's ref_3 chain 1 at sweep 10

Commit ffa8370 (this tree), KIM-245's check.jl at 1b9e203; job 22358415, 5 threads, 2026-12-07T00:04:40.228. 50 cells, 10 windows.

## k_chg: ln θ = -12.8194, 1 channels, 5446395 firings in S over the cells

Clock extraction: 191.8 s. Current target 1794.255 (centred paths 1773.088, bulk 22.781).

| δ | Δ log target | Δ centred paths | Δ bulk | Δ prior | S firings | seconds |
|---|---|---|---|---|---|---|
| -0.30 | -1767.644 | -1734.406 | -32.514 | -0.724 | 5360318 | 98.4 |
| -0.10 | -122.614 | -115.042 | -7.352 | -0.221 | 5426478 | 95.9 |
| -0.03 | -11.124 | -9.196 | -1.864 | -0.064 | 5440969 | 96.8 |
| -0.01 | -7.239 | -6.619 | -0.599 | -0.021 | 5444585 | 94.6 |
| +0.01 | 2.762 | 2.137 | 0.604 | 0.021 | 5448094 | 95.7 |
| +0.03 | -7.309 | -9.082 | 1.711 | 0.062 | 5451434 | 93.7 |
| +0.10 | -49.515 | -54.817 | 5.103 | 0.200 | 5462314 | 95.8 |
| +0.30 | -216.242 | -228.207 | 11.428 | 0.537 | 5487007 | 99.5 |

## k_b: ln θ = -2.1265, 54 channels, 27775 firings in S over the cells

Clock extraction: 96.7 s. Current target 23924989.811 (centred paths 23924967.651, bulk 22.781).

| δ | Δ log target | Δ centred paths | Δ bulk | Δ prior | S firings | seconds |
|---|---|---|---|---|---|---|
| -0.30 | -44.198 | -44.264 | 0.000 | 0.066 | 476628 | 103.7 |
| -0.10 | -0.163 | -0.206 | 0.000 | 0.043 | 66999 | 100.3 |
| -0.03 | 0.173 | 0.158 | 0.000 | 0.015 | 35033 | 107.5 |
| -0.01 | -0.664 | -0.669 | 0.000 | 0.005 | 30149 | 112.5 |
| +0.01 | -0.512 | -0.506 | 0.000 | -0.005 | 26163 | 113.0 |
| +0.03 | 0.009 | 0.026 | 0.000 | -0.017 | 23367 | 112.7 |
| +0.10 | -0.109 | -0.045 | 0.000 | -0.064 | 13935 | 102.7 |
| +0.30 | -1.541 | -1.288 | 0.000 | -0.253 | 7587 | 103.5 |


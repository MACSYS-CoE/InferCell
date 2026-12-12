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


# KIM-268 probe gate: k_chg's target with translation re-timed too

Two jobs at 3e36ba0 (`diag_chg.jl`, S = TrnaChargingJump_1 and CoreATranslation_1, _2
and _3), each resuming one KIM-245 exact chain at its sweep-10 checkpoint (run at
1b9e203), 50 cells, 5 threads:
- ref_1 chain 1: job 22445741 (1:05:47);
- ref_3 chain 1: job 22445742 (1:09:47).

Each row re-times S at ln k_chg + δ and reports Δ log target, split into the prior,
the centred reactions by module, and the rest ("bulk" = Δ target − Δ prior − Δ
centred). No δ gave a zero-density proposal. The two output files follow, copied
unchanged.

## The gate, as frozen on KIM-268

"Proceed only if ref_3's target is smooth (no sign change in the slope within ±0.03)
and no other module takes over the roughness. Otherwise stop: outcome (b)."

**It fails, on both clauses.**

- **Slope.** On ref_3, Δ target at δ = −0.03, −0.02, −0.01, −0.005, −0.002, −0.001,
  +0.001, +0.002, +0.005, +0.01, +0.02, +0.03 is −3.09, −1.53, −3.84, −1.22, −0.67,
  −0.39, −0.47, −0.77, −1.50, −3.62, −1.25, +0.03. The slope changes sign near
  −0.02, −0.01, 0 and +0.01.
- **Another module.** All of ref_3's centred Δ is now in CoreATranscription: −3.65
  at −0.01 and −1.64 at +0.01, and between −1.29 and +0.17 at the other δ. This is
the centred part only: the bulk term carries much of the cusp too (−2.00 of −3.62 at
+0.01). Decay and the
  walk give 0.000. Transcription owns the observed births and deaths, so the
  edge-based closure cannot add it to S.

**Overridden post hoc by Tom, 2026-12-08** (Decision log (from 2026-12-05), entry
2026-12-08, "KIM-268's failed probe gate is overridden"). Items 4–6 went ahead: the
scale below, the Geweke run (`geweke_result.md`) and the pilot (`pilot_result.md`).

## What else the tables show

- **The target is much wider on ref_3.** Δ at −0.3 is −30.3 (KIM-265: −1767.6) and
  at −0.1 is −9.3 (−122.6). It rises to +4.9 at +0.1 and +12.0 at +0.3, mostly in
  the bulk term.
- **Near δ = 0 it falls by about the same amount either way:** −0.39/−0.47 at
  ±0.001, −0.67/−0.77 at ±0.002, −1.22/−1.50 at ±0.005, −3.84/−3.62 at ±0.01. The
  centred and bulk parts are not symmetric. The table cannot show whether Δ is
  continuous at δ = 0, so the cause is not diagnosed. The follow-up below (job
  22453598) ran ref_3 at δ = 0 and ±1e-4; it does not diagnose the cause either.
- **S's firing count is no longer monotone in δ** on either reference (ref_3:
  5,409,280 at −0.02 against 5,461,254 at −0.03). KIM-265's single-reaction S was.
- **ref_1** stays small (|Δ| ≤ 0.5 out to ±0.3), but it now jitters by about
  0.05–0.2 in transcription and bulk, where KIM-265's table was smooth.
- **Cost.** One row (a proposal over 50 cells) takes 171–218 s at 5 threads, against
  78–113 s in KIM-265's probe.

# k_chg's joint-move target on KIM-245's ref_1 chain 1, split by reaction

S = TrnaChargingJump_1, CoreATranslation_1, CoreATranslation_2, CoreATranslation_3 (3001110 firings over the cells).

Commit 3e36ba0, job 22445741, 2026-12-08T15:52:41.116. ln k_chg = -12.4727. Per module, Δ(Σ log λ) − Δ(exposure), summed over the cells; then the reactions with the largest |Δ| at δ = ±0.01.

| δ | Δ target | Δ prior | Δ centred | Δ bulk | CoreATranscription | CoreATranscriptDecay | DnaAOriginWalk | S firings | seconds |
|---|---|---|---|---|---|---|---|---|---|
| -0.300 | -0.499 | -0.508 | -0.122 | 0.131 | -0.122 | -0.000 | -0.000 | 2968400 | 178.8 |
| -0.200 | -0.109 | -0.318 | -0.022 | 0.231 | -0.022 | -0.000 | 0.000 | 2977604 | 172.9 |
| -0.100 | -0.059 | -0.149 | -0.092 | 0.182 | -0.092 | -0.000 | -0.000 | 2991089 | 171.0 |
| -0.050 | 0.096 | -0.072 | -0.006 | 0.174 | -0.006 | 0.000 | -0.000 | 2996588 | 176.2 |
| -0.030 | -0.001 | -0.042 | -0.040 | 0.081 | -0.040 | 0.000 | -0.000 | 2998821 | 181.4 |
| -0.020 | 0.174 | -0.028 | -0.003 | 0.205 | -0.003 | -0.000 | -0.000 | 3000748 | 177.8 |
| -0.010 | -0.006 | -0.014 | -0.045 | 0.053 | -0.045 | 0.000 | -0.000 | 3000867 | 180.5 |
| -0.005 | -0.010 | -0.007 | -0.061 | 0.057 | -0.061 | 0.000 | -0.000 | 3001690 | 178.9 |
| -0.002 | -0.043 | -0.003 | -0.033 | -0.007 | -0.033 | -0.000 | -0.000 | 3001238 | 177.1 |
| -0.001 | -0.003 | -0.001 | -0.002 | 0.001 | -0.002 | -0.000 | -0.000 | 3000904 | 180.9 |
| +0.001 | 0.001 | 0.001 | -0.001 | 0.001 | -0.001 | -0.000 | -0.000 | 3001417 | 177.9 |
| +0.002 | 0.014 | 0.003 | -0.002 | 0.014 | -0.002 | -0.000 | -0.000 | 3001542 | 176.5 |
| +0.005 | -0.035 | 0.007 | -0.032 | -0.010 | -0.032 | 0.000 | -0.000 | 3002363 | 180.9 |
| +0.010 | -0.136 | 0.014 | -0.085 | -0.065 | -0.085 | -0.000 | -0.000 | 3002359 | 179.0 |
| +0.020 | -0.016 | 0.027 | -0.079 | 0.035 | -0.079 | 0.000 | -0.000 | 3003725 | 175.9 |
| +0.030 | 0.007 | 0.040 | -0.062 | 0.028 | -0.062 | 0.000 | -0.000 | 3005855 | 181.2 |
| +0.050 | 0.022 | 0.066 | -0.080 | 0.036 | -0.080 | -0.000 | -0.000 | 3008773 | 174.6 |
| +0.100 | 0.323 | 0.128 | -0.034 | 0.229 | -0.034 | 0.000 | -0.000 | 3014192 | 177.7 |
| +0.200 | 0.368 | 0.235 | -0.090 | 0.223 | -0.090 | 0.000 | -0.000 | 3023414 | 178.8 |
| +0.300 | 0.171 | 0.321 | -0.200 | 0.050 | -0.200 | -0.000 | 0.000 | 3028381 | 175.1 |

## δ = -0.01: the 12 centred reactions with the largest |Δ|

| reaction | firings | Δ Σ log λ | Δ exposure | Δ |
|---|---|---|---|---|
| CoreATranscription_1 | 170 | -0.019 | 0.019 | -0.038 |
| CoreATranscription_2 | 125 | 0.008 | 0.015 | -0.007 |
| DnaAOriginWalk_27 | 83747 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_3 | 18946 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_28 | 18942 | 0.000 | -0.000 | 0.000 |
| DnaAOriginWalk_4 | 4327 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_29 | 4327 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_1 | 706 | 0.000 | 0.000 | -0.000 |
| CoreATranscriptDecay_1 | 204 | 0.000 | -0.000 | 0.000 |
| DnaAOriginWalk_30 | 947 | 0.000 | -0.000 | 0.000 |
| DnaAOriginWalk_5 | 947 | 0.000 | -0.000 | 0.000 |
| DnaAOriginWalk_31 | 202 | 0.000 | -0.000 | 0.000 |

## δ = 0.01: the 12 centred reactions with the largest |Δ|

| reaction | firings | Δ Σ log λ | Δ exposure | Δ |
|---|---|---|---|---|
| CoreATranscription_1 | 170 | -0.059 | 0.000 | -0.060 |
| CoreATranscription_2 | 125 | -0.025 | 0.000 | -0.026 |
| DnaAOriginWalk_27 | 83747 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_2 | 83765 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_3 | 18946 | 0.000 | -0.000 | 0.000 |
| DnaAOriginWalk_4 | 4327 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_1 | 706 | 0.000 | -0.000 | 0.000 |
| DnaAOriginWalk_5 | 947 | 0.000 | -0.000 | 0.000 |
| DnaAOriginWalk_30 | 947 | 0.000 | -0.000 | 0.000 |
| CoreATranscriptDecay_2 | 75 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_6 | 202 | 0.000 | -0.000 | 0.000 |
| CoreATranscriptDecay_1 | 204 | 0.000 | -0.000 | 0.000 |


# k_chg's joint-move target on KIM-245's ref_3 chain 1, split by reaction

S = TrnaChargingJump_1, CoreATranslation_1, CoreATranslation_2, CoreATranslation_3 (5461553 firings over the cells).

Commit 3e36ba0, job 22445742, 2026-12-08T15:52:54.709. ln k_chg = -12.8194. Per module, Δ(Σ log λ) − Δ(exposure), summed over the cells; then the reactions with the largest |Δ| at δ = ±0.01.

| δ | Δ target | Δ prior | Δ centred | Δ bulk | CoreATranscription | CoreATranscriptDecay | DnaAOriginWalk | S firings | seconds |
|---|---|---|---|---|---|---|---|---|---|
| -0.300 | -30.310 | -0.724 | -0.200 | -29.386 | -0.200 | 0.000 | 0.000 | 4953892 | 177.2 |
| -0.200 | -18.708 | -0.462 | -1.287 | -16.959 | -1.287 | 0.000 | 0.000 | 5114775 | 175.6 |
| -0.100 | -9.282 | -0.221 | -1.077 | -7.984 | -1.077 | -0.000 | -0.000 | 5369963 | 177.3 |
| -0.050 | -5.763 | -0.108 | -0.563 | -5.092 | -0.563 | -0.000 | -0.000 | 5385181 | 184.7 |
| -0.030 | -3.087 | -0.064 | -0.766 | -2.257 | -0.766 | 0.000 | 0.000 | 5461254 | 188.3 |
| -0.020 | -1.529 | -0.042 | -1.059 | -0.427 | -1.059 | -0.000 | 0.000 | 5409280 | 190.3 |
| -0.010 | -3.841 | -0.021 | -3.650 | -0.170 | -3.650 | -0.000 | -0.000 | 5456637 | 192.6 |
| -0.005 | -1.220 | -0.011 | -0.611 | -0.598 | -0.611 | -0.000 | -0.000 | 5456146 | 189.2 |
| -0.002 | -0.667 | -0.004 | -0.028 | -0.634 | -0.028 | -0.000 | -0.000 | 5445100 | 194.8 |
| -0.001 | -0.391 | -0.002 | -0.165 | -0.224 | -0.165 | 0.000 | -0.000 | 5446776 | 188.6 |
| +0.001 | -0.469 | 0.002 | 0.165 | -0.636 | 0.165 | -0.000 | 0.000 | 5451074 | 190.2 |
| +0.002 | -0.765 | 0.004 | -0.590 | -0.179 | -0.590 | -0.000 | -0.000 | 5459334 | 186.2 |
| +0.005 | -1.501 | 0.010 | -1.028 | -0.483 | -1.028 | 0.000 | -0.000 | 5456767 | 185.6 |
| +0.010 | -3.615 | 0.021 | -1.636 | -2.000 | -1.636 | -0.000 | -0.000 | 5469495 | 187.8 |
| +0.020 | -1.247 | 0.042 | -0.770 | -0.519 | -0.770 | 0.000 | 0.000 | 5498746 | 188.7 |
| +0.030 | 0.033 | 0.062 | -0.697 | 0.668 | -0.697 | -0.000 | -0.000 | 5481048 | 188.6 |
| +0.050 | 1.946 | 0.103 | -0.740 | 2.583 | -0.740 | 0.000 | 0.000 | 5487745 | 188.8 |
| +0.100 | 4.940 | 0.200 | -0.850 | 5.590 | -0.850 | -0.000 | 0.000 | 5590551 | 188.9 |
| +0.200 | 7.672 | 0.379 | -0.920 | 8.213 | -0.920 | 0.000 | -0.000 | 5718353 | 199.4 |
| +0.300 | 12.027 | 0.537 | -0.913 | 12.403 | -0.913 | -0.000 | -0.000 | 5833512 | 217.7 |

## δ = -0.01: the 12 centred reactions with the largest |Δ|

| reaction | firings | Δ Σ log λ | Δ exposure | Δ |
|---|---|---|---|---|
| CoreATranscription_2 | 285 | -1.976 | -0.027 | -1.950 |
| CoreATranscription_1 | 196 | -1.722 | -0.021 | -1.701 |
| DnaAOriginWalk_1 | 735 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_11 | 686 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_28 | 717 | 0.000 | -0.000 | 0.000 |
| DnaAOriginWalk_35 | 706 | 0.000 | -0.000 | 0.000 |
| DnaAOriginWalk_3 | 767 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_4 | 726 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_10 | 756 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_13 | 652 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_15 | 592 | 0.000 | -0.000 | 0.000 |
| DnaAOriginWalk_27 | 671 | 0.000 | -0.000 | 0.000 |

## δ = 0.01: the 12 centred reactions with the largest |Δ|

| reaction | firings | Δ Σ log λ | Δ exposure | Δ |
|---|---|---|---|---|
| CoreATranscription_2 | 285 | -0.712 | 0.206 | -0.918 |
| CoreATranscription_1 | 196 | -0.535 | 0.183 | -0.718 |
| DnaAOriginWalk_28 | 717 | 0.000 | -0.000 | 0.000 |
| DnaAOriginWalk_9 | 785 | 0.000 | -0.000 | 0.000 |
| DnaAOriginWalk_10 | 756 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_11 | 686 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_18 | 551 | 0.000 | -0.000 | 0.000 |
| DnaAOriginWalk_39 | 566 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_1 | 735 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_2 | 721 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_7 | 748 | 0.000 | 0.000 | -0.000 |
| DnaAOriginWalk_12 | 704 | 0.000 | -0.000 | 0.000 |

## KIM-268 follow-up: does re-timing at δ = 0 give back the current path? (job 22453598)

ref_3 chain 1, run at 407c30d (`diag_chg.jl` with the δ list `0,-1e-4,1e-4`), took 17:38.
Tom asked for it after the gate failed, to tell real roughness from a re-timing defect.

- **At δ = 0 the move gives back the path.** Δ target, Δ centred and Δ bulk are all
  0.000. Every cell has the same number of firings, and S has 5,461,553 against
  5,461,553.
  - The times differ by at most 4.79e-11 s, which is round-off. That is why the exact
    bitwise match counts 0 of 50 cells.
  - Reaction labels were not compared on their own. The per-module Δ of 0.000 at
    δ = 0 is consistent with the same sequence.
- **Δ is continuous at 0.** It is −0.029 at −1e-4 and −0.027 at +1e-4. With the main
  probe, Δ falls about linearly in |δ|, at roughly 240–470 per unit ln k_chg, out to
  ±0.01: −0.03 at ±1e-4, −0.4 at ±0.001, −1.2 to −1.5 at ±0.005, −3.6 to −3.8 at ±0.01.
  It then recovers to −1.25 to −1.5 at ±0.02.
- **So the re-timing gives back the path at δ = 0, and Δ is continuous there.** That
  rules out a non-identity at δ = 0. It does not rule out a defect that acts only at
  δ ≠ 0, which this check cannot see. The current point sits on a cusp about 0.01
  wide and 3–4 deep, in a target that is otherwise far wider than KIM-265's.

# k_chg's joint-move target on KIM-245's ref_3 chain 1, split by reaction

S = TrnaChargingJump_1, CoreATranslation_1, CoreATranslation_2, CoreATranslation_3 (5461553 firings over the cells).

Commit 407c30d, job 22453598, 2026-12-08T17:43:05.395. ln k_chg = -12.8194. Per module, Δ(Σ log λ) − Δ(exposure), summed over the cells; then the reactions with the largest |Δ| at δ = ±0.01.

| δ | Δ target | Δ prior | Δ centred | Δ bulk | CoreATranscription | CoreATranscriptDecay | DnaAOriginWalk | S firings | seconds |
|---|---|---|---|---|---|---|---|---|---|
| +0.000 | 0.000 | 0.000 | 0.000 | 0.000 | -0.000 | -0.000 | 0.000 | 5461553 | 180.0 |

At δ = 0: 0 of 50 cells' re-timed paths equal the current path exactly; the largest |Δt| over matched-length cells is 4.79e-11 s; 0 cells have a different number of firings; S firings 5461553 against 5461553.

| -0.000 | -0.029 | -0.000 | -0.005 | -0.024 | -0.005 | -0.000 | -0.000 | 5460650 | 179.6 |
| +0.000 | -0.027 | 0.000 | -0.010 | -0.017 | -0.010 | -0.000 | -0.000 | 5462813 | 177.9 |

## KIM-268 item 4: k_chg's scale per dataset, from the probe

The scale is fixed here, before the pilot, from the two Δ tables above (jobs 22445741
on ref_1 and 22445742 on ref_3, at 3e36ba0). `scale_from_probe.jl` gives the expected
acceptance E[min(1, exp Δ(δ))], δ ~ N(0, w²), with Δ interpolated linearly in the
table and Δ(0) = 0:

| w | 0.01 | 0.02 | 0.03 | 0.05 | 0.1 | 0.15 |
|---|---|---|---|---|---|---|
| ref_1 | 0.970 | 0.977 | 0.983 | 0.987 | 0.978 | 0.958 |
| ref_3 | 0.256 | 0.272 | 0.325 | 0.386 | 0.440 | 0.459 |
| draws beyond ±0.3 | 0 | 0 | 0 | 0 | 0.0026 | 0.0456 |

- **ref_1 and ref_2: w = 0.1.** On ref_1 the acceptance stays above 0.95 at every w
  the table can score, so the plan's 0.3–0.5 band is out of reach. w = 0.1 keeps 3w
  inside the table. ref_2 had no probe and takes ref_1's scale, as KIM-265's
  acceptances on the two were alike (185/200 and 197/200).
- **ref_3: w = 0.03.** It is the smallest w in the band. The estimate includes the
  slope of the target at this start (+12.0 at +0.3, −30.3 at −0.3), which is uphill
  for half the proposals and favours a larger w. Away from this start the acceptance
  may be lower. Even at w = 0.01 it is 0.26, because the start sits on the cusp the
  δ = 0 check found.
- **Proposals per sweep: 5** (`JOINT_PROPOSALS`), as in KIM-265. k_b keeps w = 0.1.

The scales are `KCHG_SCALES` in `pilot.jl`. `JOINT_SCALES` in `noncentred.jl` stays the
default (0.01 on k_chg).

# KIM-225 result: transcript-only fits on 005 and 011

The question is whether the promoters' downward offset on some replicate truths comes from
the transcript factor's mean-field rates (KIM-178 result §4). The arms and the reading rule
were frozen in `README.md` at ef18bb4. That commit was pushed before any job of this issue:
the first, smoke precompile 21900020, was submitted 3 min after it.

Every job of record ran at **54e5678**. The archive is
`/fred/oz022/tkimpson/infercell-kim225-archive-2026-11-29`. It holds `run/`, the run of
record, and `superseded_71bb384/`, whose fits never started (see "Run"). It also holds
`sacct.tsv`, `sacct_smokes.tsv` and a `SHA256SUMS` over 96 files, which `sha256sum -c` passes.

## The verdict as frozen: not read

The rule has a precondition. On each of 005 and 011, `frozen_mf`'s mean z must lie within
1 SE of the cut's (README.md). It fails on both (read stage, job 21919700):

| replicate | m(cut) | m(frozen_mf) | difference | SE (frozen_mf) |
|---|---|---|---|---|
| 005 | −2.484 | −2.907 | 0.423 | 0.249 |
| 011 | −2.789 | −3.543 | 0.754 | 0.253 |

So the frozen arms do not stand in for the factor on these replicates, and **the rule is not
read**. The verdict is "not read (precondition)" for both ensemble arms. It is neither
"follows" nor "does not follow". Tom's call of 2026-11-29 is to close the issue as frozen.
The sections "What the numbers show" and "What this means for R1" are descriptive and post
hoc. Items 1 and 2 report checks the plan named before the runs.

**What the precondition compared.** The transcripts carry no information on ENO or FBA, so
the cut leaves both at their priors. On 005 and 011:

- FBA's MAP is 4.049 and 4.062, with Laplace SD 0.577 and 0.578. Its prior has median
  ln 59.7 = 4.089 and SD 0.558.
- ENO's MAP is 4.149 and 4.163, with Laplace SD 0.156 and 0.155. Its prior has median 4.130
  and SD 0.157.

The frozen arms instead hold every pool at θ_ref, the δ = S = 0 MAP, whose ENO and FBA were
fitted to the bulk panel. So `cut` against `frozen_mf` compares the pools at the prior
medians of the glycolytic constants with the pools at θ_ref's values.

| dataset | FBA: truth | FBA: θ_ref | FBA: cut MAP | FBA: KIM-178's fitted MAP | ENO: θ_ref → cut MAP | e(cut) − e(frozen_mf) |
|---|---|---|---|---|---|---|
| KIM-92 | 4.218 | 4.239 | 4.084 | 4.108 | 4.052 → 4.130 | +0.0001 |
| 005 | 4.020 | 4.482 | 4.049 | 4.246 | 4.217 → 4.149 | +0.0109 |
| 011 | 3.813 | 4.383 | 4.062 | 4.057 | 4.286 → 4.163 | +0.0187 |

On 005 and 011, θ_ref's FBA sits 0.46 and 0.57 above the truth. KIM-178's fitted MAP, which
R1 would use, puts it 0.23 and 0.24 above. The prior median happens to lie nearer the truth
than θ_ref does.

That the precondition fails because of FBA is a hypothesis, not a measurement. No run
separates FBA from ENO, or from the promoters' own effect on the pools. It also says nothing
about R1's fitted MAP, which none of these arms freezes at. On KIM-92's dataset, ENO moves
about 0.5 prior SD and FBA 0.16, and yet the two arms agree to 1e-4.

## The fits

All twelve fits succeeded, and every MAP passed the Newton check: the step is at most
0.024 Laplace SD for the cut and at most 0.003 for the frozen arms. The polish threshold is
0.05 Laplace SD, so no Newton step was
taken. e is the promoters' mean log error, MAP − truth. The SE is the correlation-aware SE
of the mean z (KIM-178).

| dataset | arm | mean z | SE | below truth | e (log) | mean Laplace SD | job |
|---|---|---|---|---|---|---|---|
| KIM-92 | cut | −0.810 | 0.265 | 14 of 17 | −0.0223 | 0.0314 | 21913367 |
| KIM-92 | frozen_mf | −0.817 | 0.262 | 14 of 17 | −0.0224 | 0.0314 | 21913373_0 |
| KIM-92 | ens_meanpool | −0.963 | 0.262 | 14 of 17 | −0.0262 | 0.0314 | 21913373_1 |
| KIM-92 | ens_meanrate | −0.095 | 0.262 | 11 of 17 | −0.0035 | 0.0314 | 21913373_2 |
| 005 | cut | −2.484 | 0.281 | 16 of 17 | −0.0670 | 0.0302 | 21913370_0 |
| 005 | frozen_mf | −2.907 | 0.249 | 17 of 17 | −0.0779 | 0.0300 | 21913373_3 |
| 005 | ens_meanpool | −4.340 | 0.249 | 17 of 17 | −0.1172 | 0.0300 | 21913373_4 |
| 005 | ens_meanrate | +0.096 | 0.249 | 9 of 17 | +0.0050 | 0.0300 | 21913373_5 |
| 011 | cut | −2.789 | 0.283 | 17 of 17 | −0.0822 | 0.0339 | 21913370_1 |
| 011 | frozen_mf | −3.543 | 0.253 | 17 of 17 | −0.1009 | 0.0337 | 21913373_6 |
| 011 | ens_meanpool | −5.489 | 0.253 | 17 of 17 | −0.1543 | 0.0337 | 21913373_7 |
| 011 | ens_meanrate | −0.541 | 0.253 | 11 of 17 | −0.0173 | 0.0337 | 21913373_8 |

The frozen arms share one −H shape, so their Laplace SDs agree within a dataset (0.0300 on
005, 0.0337 on 011). The changes in z are therefore changes in e.

## Item 1: the cut on KIM-92's dataset reproduces both references

These numbers are from `kim92cmp`, job 21913368.

- **The cut's mean z.** The transcript-only MAP + Laplace gives a mean z of −0.810, with
  14 of 17 below the truth.
- **Against KIM-116's cut stage 1.** Its NUTS draws (1,600 pooled, four chains with the
  extension) give −0.825, with 14 of 17 below.
  - The two are within 0.04 NUTS SD of each other on every promoter (−0.019 to +0.040).
  - Laplace SD / NUTS SD is 0.91 to 1.05.
  - KIM-116's note gives −0.79 for the same cut. That figure is taken over
    `cut_draws_cut.tsv`, the merged modular distribution, whose promoter columns are 200
    thinned stage-1 draws. The −0.825 here uses all 1,600 pooled stage-1 draws.
- **Against KIM-178's joint MAP and Laplace** (job 21727400). The joint gives −0.797.
  The cut's MAP is within −0.22 to +0.16 joint Laplace SD of it on every promoter.

So the transcripts alone carry the offset on KIM-92's dataset, as KIM-116 found by NUTS.
On 005 and 011 the cut gives −2.484 and −2.789, close to KIM-178's joint −2.721 and
−2.945.

## Item 2: the rates at θ_ref (job 21913372)

**Unit checks.** They pass on all eleven datasets (KIM-92's and the ten replicates).

- Fed the mean field's own panel, the ensemble builder returns `frozen_mf`'s states to
  1.4e-16 relative, and its density exactly.
- The mean-rate factorisation, K_mf(θ) .* R, matches the direct 800-cell average to at most
  4.3e-14. The pass line is 1e-12. At θ_ref the check holds by construction, since R is
  defined there. Only the θ jittered by 0.5 prior SD in the promoters and krnadeg tests the
  factorisation.
- At R = 1, the mean-rate density equals `frozen_mf`'s exactly.
- Check (1) round-trips through the indexing that `mf_panel` shares with `frozen_states`.
  So it cannot catch a misaligned pool or save axis, and it is not compared with the
  library's `panel_plugin_states`. Alignment is supported indirectly. On all eleven
  datasets, δ GTP and the mean-pool Δ log k agree in sign, and the linear prediction below
  holds to 0.014.

So the frozen arms differ only through the rates. `frozen_mf`'s rates differ from route
(ii)'s own rates by at most 0.0005 in log. That gap is the 1 s between a switch and the
save it reads.

**The rate gap.** These are the mean Δ log k over genes × switches against `frozen_mf`, and
the ensemble's offset δ on the two pools the rate law reads. KIM-178's columns are its joint
MAP.

| dataset | KIM-178 e | KIM-178 mean z | mean-rate Δ log k | mean-pool Δ log k | δ ATP | δ GTP | max abs δ (pool) |
|---|---|---|---|---|---|---|---|
| KIM-92 | −0.0219 | −0.797 | −0.0204 | +0.0042 | −0.015 | +0.064 | 0.188 (Pi) |
| 002 | −0.0529 | −2.156 | −0.0382 | +0.0090 | −0.007 | +0.127 | 0.276 (GTP) |
| 003 | +0.0040 | +0.028 | −0.0033 | +0.0025 | −0.009 | +0.052 | 0.123 (Pi) |
| 004 | −0.0115 | −0.321 | −0.0002 | +0.0014 | −0.021 | +0.055 | 0.122 (Pi) |
| 005 | −0.0734 | −2.721 | −0.0955 | +0.0436 | +0.008 | +0.389 | 0.898 (GTP) |
| 006 | +0.0191 | +0.434 | −0.0029 | +0.0021 | −0.012 | +0.048 | 0.115 (Pi) |
| 007 | +0.0029 | +0.064 | −0.0029 | +0.0011 | −0.012 | +0.030 | 0.118 (Pi) |
| 008 | −0.0078 | −0.325 | −0.0061 | +0.0016 | −0.004 | +0.034 | 0.104 (Pi) |
| 009 | −0.0129 | −0.361 | −0.0184 | +0.0015 | −0.006 | +0.025 | 0.090 (Pi) |
| 010 | −0.0461 | −1.547 | −0.0403 | +0.0029 | +0.000 | +0.033 | 0.132 (3PG) |
| 011 | −0.0856 | −2.945 | −0.0973 | +0.0595 | −0.005 | +0.522 | 1.039 (GTP) |

Across the ten replicates, KIM-178's offset e and the mean-rate Δ log k correlate at
r = +0.94 (n = 10, descriptive; Fisher 95% interval 0.77–0.99; rank r 0.83; 0.91 without
005 and 011). `rates.md` prints this as r(e, −Δ) = −0.94. On 005 and 011, the max |δ| that KIM-178 found associated
with the offset is GTP, which the rate law reads.

## What the numbers show (post hoc, not the frozen verdict)

- **The mean-rate arm.** Moving from `frozen_mf` to `ens_meanrate` takes e from −0.0779 to
  +0.0050 on 005 and from −0.1009 to −0.0173 on 011. That leaves 6% and 17% of the offset.
  Measured against the cut instead of `frozen_mf`, |e_ens| / |e_cut| is 0.07 and 0.21. That
  comparison mixes the frozen pools with the rates, and it is not the rule's.
- **The mean-pool arm goes the other way.** It makes the offset about 50% worse:
  −0.1172 and −0.1543. The ensemble's mean GTP is 47% and 69% above the mean field's on
  005 and 011 (exp δ).
  - So the rate rebuilt at the mean pools is higher than the mean field's.
  - The cells' mean rate is about 9% lower.
  - The rate law is concave in each NTP over the operating range, so cell-to-cell spread in
    the pools lowers the mean rate (a Jensen gap). A widely spread pool can do this even as
    it raises the mean pool.
  - The spread is inferred from the two arms' difference, not measured. The cells'
    distributions are not examined, and no arm separates ATP from GTP. On 010 the
    mean-rate gap is −0.040 with δ GTP only +0.033, so a shift in the mean of GTP does not
    account for it.
- **The linear prediction holds to about 0.014.** Below the turnover ceiling, a frozen
  arm's e should move by about −(mean Δ log k). For the mean-rate arm that predicts e of
  +0.018 and −0.004, against +0.005 and −0.017. For the mean-pool arm it predicts −0.122 and
  −0.160, against −0.117 and −0.154. On KIM-92's dataset the gaps are under 0.002.
- **What the rule would have said.** Without the precondition, the mean-rate arm meets
  "follows" (|e_ens| ≤ 0.5 |e_mf| on both), and the mean-pool arm reads "partly". That
  reading is post hoc, and the precondition was written to stop exactly this kind of
  reading.

## What this means for R1 on the full cell

This is a reading for Tom, who decides what stop condition 3 implies.

- **The frozen test gives no verdict.** On 005 and 011, the factor with its pools frozen at
  θ_ref (the δ = S = 0 MAP) does not match the factor with free pools, where ENO and FBA
  sit at their priors.
- **The descriptive evidence points one way.** The transcript factor builds one rate per gene
  and switch from mean-field pools. Each cell's rate depends on its own pools (ATP and GTP,
  not separated here). At θ_ref the cells' mean rate is on average about 9% below the mean
  field's on 005 and 011, and up to about 25% at single switches. In the frozen arms, the
  promoters absorb that as a shared shift. That the factor itself does so is an inference
  from the association below.
  - Across ten truths, the size of that gap at θ_ref tracks the offset (r = 0.94).
  - In the frozen arms, correcting the rates for it moves e by 106% and 83% of the offset
    on 005 and 011. On 005 that overshoots, and e's SE is about 0.008. This is the same
    Δ log k as the correlation, so it is not separate evidence.
- **The full cell keeps the factor under R1.** Its 455 genes are transcribed by the
  published rate law, which is concave in each NTP over the operating range (the reduced model's copy,
  `transcription_rate_constant`). So the same bias should be expected wherever those
  pools spread widely across cells. Whether they do in the full cell is not measured.
- **A candidate correction, not tested here with free pools.** Scale the factor's rates by
  the reference ensemble's cell-mean ratio R at θ_ref. This is the transcript-side
  counterpart of δ for the bulk factor, and it is cheap. The options that would test it
  were offered on 2026-11-29: a cut with R applied, or a re-freeze at each cut MAP with a
  fresh ensemble. Tom chose to close as frozen.

## Limits

- **The ensemble was run at θ_ref, not the truth.** The rates any arm uses are rates at
  θ_ref's pools.
- **The ensemble keeps the panel at the 60 s saves only.** A switch at 60m − 1 s reads save
  60m. Volume, t = 0 and the switch times are not stored, and the volume is the mean
  field's.
- **Every arm gives all cells one rate per gene and switch.** Heterogeneity between cells is
  averaged into R, not modelled.
- **MAP and Laplace stand in for NUTS.** That was checked only on KIM-92's dataset (item 1
  here, and KIM-178 §1).
- **Two of the ten replicates are fitted (005 and 011), plus KIM-92's dataset.** The ten-replicate association is a correlation
  at θ_ref, with no fit.

## Run

- **Commits.**
  - ef18bb4 froze the rule.
  - 9b5ad24 added the cut arm, and 047f20b the frozen arms, `rates` and `read`.
  - 71bb384 added the Newton check (below) and the array job ids.
  - 54e5678 kept the time limits under a day.
- **Smokes.** Each is plumbing only, never a result. The first was 21900020–23 at 9b5ad24.
  The second was 21900105–08 at 047f20b. The third was 21904227–30 at 71bb384. The 005 cut
  smoke, 21900021, hit its 4 h smoke limit in the Hessian.
  - Their directories are `/fred/oz022/tkimpson/infercell-kim225-smoke-9b5ad24`,
    `-smoke2-047f20b` and `-smoke3-71bb384`.
  - Their `sacct` rows are in the archive's `sacct_smokes.tsv`, including job 21900020's
    submit time (09:22:41, after ef18bb4's push).
  - The full-size smokes printed the rates table and frozen-arm smoke fits before the jobs
    of record ran. The rule had been frozen before any of them.
- **The Newton check was added after the smokes, before any full fit.** KIM-92's cut smoke
  (21900022) returned "Success" with a gain of only 0.42, which looked like an early stop.
  It was not.
  - The bounded MAP runs Optim's Fminbox, and `MAP_ITERS` caps its outer iterations, not
    the inner LBFGS. So the smokes were full fits.
  - Their MAPs match the run of record's log density to four decimals.
  - The check replaced the optimiser's retcode test rather than adding to it. A MAP that
    threw would be judged on its Newton step alone. None threw: all twelve report
    "Success".
  - The check never took a Newton step in the run of record.
- **The superseded submission.** The first full submission, at 71bb384, sat in
  BadConstraints: a rolling node drain began on 2026-11-29, and the jobs had 2–3 day limits.
  Tom approved cancelling it (21908760, 21908761, 21908763, 21908766), and none of those
  jobs started. Its `rates` job (21908765) did complete, and its `rates.md` matches the run
  of record's line for line past the header.
- **Cost.** The run of record took 16.3 CPU-h (`sacct.tsv`). The cut fits were 2.6–3.4 h
  each, and the frozen fits 0.5–1.2 h each.
- **To regenerate the tables.** Copy `run/` to a scratch directory first. Each stage
  writes its `.md` into the directory it is given, and the archive's copies are covered by
  `SHA256SUMS`.

      cp -r <archive>/run <scratch> && cd <repo>
      julia --project dev/scripts/corea_replicates_transcript_only/tx_only.jl read <scratch>      # the fits table, from the .jls
      julia --project dev/scripts/corea_replicates_transcript_only/tx_only.jl kim92cmp <scratch>  # item 1
      julia --project dev/scripts/corea_replicates_transcript_only/tx_only.jl rates <scratch>     # item 2, about 12 CPU-min

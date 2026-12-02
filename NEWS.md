# Release notes

Each release is tagged in the repository, https://github.com/MACSYS-CoE/InferCell.
The documentation is at https://macsys-coe.github.io/InferCell/stable/.

## v0.3.0

InferCell v0.3.0 adds a second inference route across the ODE–stochastic boundary, and
`predict`, which turns a posterior into forward and intervention predictions. Both are
demonstrated on the reduced syn3A model.

Tag: [`v0.3.0`](https://github.com/MACSYS-CoE/InferCell/releases/tag/v0.3.0) in
https://github.com/MACSYS-CoE/InferCell.

### What's new

- **The mixed route.** `MeanField` replaces the three gene-expression jump modules with
  their mean equations. Route (ii), `build_mean_field_problem`, then runs the whole model
  as one ODE that executes the coupling edges. Transcripts are scored by their exact
  likelihood at the mean-field rate constants (`TranscriptFactor`). Bulk metabolites are
  scored by a Gaussian whose offset δ and covariance S come from a hybrid ensemble at a
  reference point (`reference_ensemble`, `delta_and_S`). NUTS samples the posterior
  (`mixed_setup`, `mixed_logdensity`).
- **One call for both routes on M0.** `infer(models, ds; route = :exact)` runs v0.2.0's
  conditional sampler on an M0 dataset, and `route = :mixed` runs the mixed route.
  `inference_route` says which route a composition takes. The reduced-model fits below
  ran from scripts in `dev/scripts/`, not through `infer`.
- **Two-stage inference.** `modular_stage` and `modular_model` sample the mixed route's
  coordinates in stages. Each stage frees some coordinates and holds the rest at a draw
  from the stage before. Stage 1 scores the transcripts by the transcript factor, or by a
  data plug-in that needs no solve (`plugin_loglik`).
- **`predict`.** It predicts a quantity Q from a posterior. Its arguments keep five things
  apart: the posterior, the forward description, the completion policy, the estimand and
  the intervention.
  - `posterior_draws` reads any posterior InferCell writes: the exact route's and the
    mixed route's files, the `Chains` that `infer` returns, and the toy models'
    posteriors.
  - The forward description is `:hybrid` (stochastic cells) or `:mean_field`, which can be
    corrected by δ (`delta_correction`).
  - The parameters the data do not reach are drawn from their priors
    (`completion = :prior`). Or the draws are filtered by a declared `ViabilityRule`
    (`completion = :viability_conditioned_prior`).
  - An intervention is applied after the parameter draw. Both arms run on the same cells,
    so the effect is paired. The first intervention is `Knockdown` of the ptsG promoter.
  - `variance_split` splits the predictive variance between the inferred and the held
    parameters, in both orders. The Monte Carlo term and the cell-to-cell spread are kept
    apart.
  - `trajectory_bands` and `trajectory_split` give uncertainty bands and the variance
    split over time.
  - `combine_rows` recombines a prediction that was run in blocks.
- **Synthetic data on the reduced model.** `corea_dataset` and `corea_draws`.
- **Groundwork for the full syn3A model.** These are in the code, but this release makes
  no claim about the full model.
  - A prior table for its 838 kinetic constants: `src/organisms/syn3a/data/prior_table.tsv`.
  - First-order variance indices and a rule that selects a block of parameters from them:
    `first_order_indices` and `select_block`.
  - The full model's exported tables (species, reactions, rate rules and the expression
    DAG), vendored under `src/organisms/syn3a/data/model/`.
  - `InferCell.SSA`, a CPU stochastic simulator vendored from LowPrecSSA. Its names are
    not exported.
  - M13, an exact-check model: M0 with one replicating origin, a DnaA threshold walk,
    and tRNA charging as a jump reaction (`build_m13`, `m13_dataset`).

No export was removed since v0.2.0, and 102 were added. InferCell still targets
Julia 1.10.

### Results

The data are synthetic and the priors asserted. Each number below comes from a result
note on `main`, named beside it.

**On M0,** the two-gene reference system with six parameters:

- **The exact route** passes simulation-based calibration (SBC) on all six parameters, over
  50 prior-drawn datasets (`dev/scripts/v7_16a9b_result.md`, merge job 18689602). With 50
  datasets, this check has low power.
- **The mixed route** passes SBC on all six parameters over the same 50 datasets
  (`dev/scripts/av6_89_b7_result.md`, job 19292232).
  - It costs a median of 6.57 CPU-h per posterior. The exact sampler costs 507.5–678
    (`dev/scripts/f10_16a10_result.md`; `spec/phases/16-recovery.md` §12).
  - Its largest mean bias against the exact posteriors is 0.095 ± 0.050 SD (krnadeg).
  - On one dataset, m0_v6, three parameters sit 0.42–0.56 SD from the exact reference.
    The cause is not known. A diagnosis ruled out some candidate causes and left three
    untested (`dev/scripts/gap_diag_kim90_result.md`).
- **Scored predictions** of the lactate a cell exports by 600 s (Q). They are scored
  against held-out truth on the 50 datasets (`dev/scripts/m0_evidence_kim40_result.md`).
  - With the hybrid forward description, both routes' posteriors cover Q at the declared
    reference. At nominal 90%, the exact route covers 92.0 ± 3.8% and the mixed route
    88.0 ± 4.6%, against 88.2%.
  - Under a 30% ptsG knockdown, the 90% interval for the effect excludes zero, with the
    right sign, on all 50 datasets, in all six arms (two posteriors, each with the hybrid,
    the mean field and the mean field with δ). This read-off was not declared before the
    run. The effect fails its sizing rules, so its coverages are not clean calibration
    numbers.

**On the reduced model,** with 21 free parameters and one synthetic dataset of 200 cells.
From here on, Q is the population mean of the lactate a cell exports over the full
6,300 s cycle.

- **One joint posterior by the mixed route,** over the 17 promoter strengths, the
  transcript decay constant, two catalytic constants and the bulk noise. It took about
  492 CPU-h (`dev/scripts/corea_pilot_kim92_result.md`).
  - The convergence gate passed after the one extension that the pre-registration
    allows: worst R̂ 1.0102, smallest bulk ESS 2,302.
  - The posterior predictive check had 11 of 884 rows outside the band, against a limit
    of 44.
  - The truth is inside the 90% interval for 20 of 21 parameters.
  - The promoter strengths sit low: 14 of 17 are below the truth, with a mean
    standardised error of −0.81 posterior SD, 3.06 SE from zero. In rate terms that is
    about 2% (`dev/scripts/pilot_promoter_shift_result.md`).
- **It is not calibrated across truths.** Ten more prior-drawn truths were fitted by MAP
  and Laplace (`dev/scripts/corea_replicates/result.md`). The pre-registered gate passes
  as frozen. But the promoters' mean offset ranges from +0.43 to −2.95 posterior SD, and
  four of the ten sit 5.9–10.9 SE below zero. The ten offsets have an SD 4.9 times their
  mean SE; under calibration the two would be about equal.
- **Scored predictions** over the full 6,300 s cycle. They are scored against the true
  simulator on a later horizon and under a 30% ptsG knockdown
  (`dev/scripts/corea_predict_kim95_result.md`).
  - They cover Q, and Q under the knockdown, with intervals of ±1.4%.
  - 900 of 901 transcript saves are inside the 90% interval.
  - 10 of the 17 metabolite pools are missed by about 1–1.4 posterior SD.
  - The knockdown's effect is not resolved. Its true size, +6.4e4 ± 2.3e4, is about
    0.4% of Q, and is small next to the cell noise.
- **Two two-stage alternatives** sit beside the joint posterior
  (`dev/scripts/corea_modular_kim116_result.md`).
  - With the transcript factor cut, the result is close to the joint posterior: every
    shift is at most 0.27 joint SD. It costs 1.33 times the pre-registered comparator,
    the joint's 491.9 CPU-h.
  - With the data plug-in, it costs 0.74 times as much, but it fails the frozen test for
    "close": one promoter shifts by +0.65 joint SD. Its CRPS on Q is about twice the
    joint's (6.6e4 against 3.3e4).
- **The uncertainty budget** of Q (`dev/scripts/corea_budget_kim96_result.md`). Q's
  parameter variance is 1.15e13 under the prior and 1.29e10 under the joint posterior.
  With M0's posterior on five parameters and the other 15 promoters held at their priors,
  under that run's viability rule, which accepted every parameter set at the default prior
  width, it is 2.17e12, and 0.908 ± 0.041 of that sits in the held promoters
  (`dev/scripts/reduced_budget_kim42_result.md`, unscored). These ratios depend strongly
  on the prior width.

### Not claimed

- Calibrated inference on the reduced model. Only M0 is calibrated, by a low-powered SBC.
- An all-parameter posterior of syn3A, a fit to real data, or a biological finding.
- The reduced model does not reproduce syn3A's doubling time, metabolite levels or
  proteome, and is not to be compared with them.

### Licence of the vendored parameter values

InferCell's MIT licence covers this project's code. **It does not cover the parameter
values it imports.** The extracts under `src/organisms/coreA/data/`, and the prior table
and exported tables in `src/organisms/syn3a/data/`, are derived from
[`Luthey-Schulten-Lab/Minimal_Cell`](https://github.com/Luthey-Schulten-Lab/Minimal_Cell),
the syn3A files through a private port of the full model. Minimal_Cell is public but
carries no licence, so it grants no redistribution rights. The values are kept here so the
reduced model runs, the syn3A tables are tested, and the prior's draws can be repeated from
the committed table, without network access or a checkout of either upstream repository. This is a declared,
accepted risk. Each file records where its values came from. The reduced model's extracts
can be regenerated from Minimal_Cell; regenerating the syn3A files also needs the private
port. `src/ssa/` is vendored from LowPrecSSA, an unreleased package by InferCell's author, who
licenses it here under InferCell's MIT licence. For
redistribution or commercial use, ask the upstream authors.

### Checked for this release

Every quick start in the README and in the documentation's guides was rerun as printed,
from a fresh clone, on Slurm. [PR #224](https://github.com/MACSYS-CoE/InferCell/pull/224)
lists each job and its outcome. The prediction-uncertainty guide reads a saved M0 fit; the
run used an archived one, where a reader uses their own. API-page fragments that name
objects the page does not build were not run.

## v0.2.0 (2026-10-12)

InferCell v0.2.0: the reduced syn3A model, its hybrid driver and a conditional sampler.
Tag: [`v0.2.0`](https://github.com/MACSYS-CoE/InferCell/releases/tag/v0.2.0).

**What's in it**
- **The reduced syn3A model.** It is cut from the JCVI-syn3A whole-cell model of Thornburg
  et al. (2022).
  - 22 metabolic reactions in four ODE modules: glycolysis, phosphotransferase transport
    and lactate export, nucleotide recycling, and tRNA charging.
  - 17 genes in three jump modules: transcription, translation and transcript decay.
  - The two blocks exchange state every 1 s and rate constants every 60 s.
- **A composition framework.** Modules couple only through typed edges. The resolver
  checks the composition is complete before anything runs. Every departure from the
  published model is enumerated by `reduction_report`.
- **The hybrid driver.** It runs the 1 s handshake and the 60 s rebuild, records
  conservation, clipping and growth, and replays a recorded jump path exactly.
- **A three-block conditional sampler.** It is a Gibbs chain over the ODE parameters, the
  stochastic rate constants and the jump path. The path is updated by particle Gibbs with
  exact transcript bridges. Each block is unit-tested against an exact or independent
  reference.
- **Synthetic data.** Observables, noise models (including bulk metabolite measurements),
  a dataset generator, and M0, a two-gene reference system.

**Status**
- The test suite has 28,352 assertions, and all pass.
- **Calibration has not yet passed.** The simulation-based calibration of the sampler on
  M0 is running. This release makes no claim that its posteriors are calibrated.
- Recovery and coverage on the full reduced model have not started. No real data is
  fitted.

**Also in this release**
- The README and documentation are rewritten around the model.
- The earlier toy models (`infer()` with NUTS and ABC-SMC) are kept in their own section.

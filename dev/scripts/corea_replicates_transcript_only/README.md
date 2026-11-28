# KIM-225: transcript-only fits on replicates 005 and 011

This directory tests the hypothesis in KIM-178's result note
(`dev/scripts/corea_replicates/result.md` §4). The hypothesis is about the promoters'
downward offset on some replicate truths. It says the offset comes from the transcript
factor's **mean-field transcription rates**, which go uncorrected where the mean field sits
far from the stochastic mean. The plan is in Linear (KIM-225). This file freezes how the
result will be read. It was committed and pushed before any Slurm job of this issue ran, so
the rule below predates every number it is applied to.

## Design

The datasets are KIM-92's (seed 17_200_001), and KIM-178's replicates 17_200_005 and
17_200_011. Each dataset uses its archived `dataset.jls` and `prep.jls`.

- `prep.jls` holds θ_ref, which is the δ = S = 0 MAP.
- It also holds the 800-cell reference ensemble at θ_ref, as `cells`: cells × the 17 panel
  pools × saves, in particles.

Each dataset is fitted four ways. Every arm scores the transcripts only, by MAP and then by
a Laplace approximation, under KIM-178's definitions.

| arm | rates from | free coordinates |
|---|---|---|
| `cut` | route (ii)'s solve at each θ (KIM-116's stage 1) | all 21 |
| `frozen_mf` | route (ii)'s states at θ_ref, held fixed | 18: the promoters and krnadeg |
| `ens_meanpool` | the states of `frozen_mf` with the panel replaced by the ensemble's mean pools | 18 |
| `ens_meanrate` | the mean, over the 800 cells, of each cell's rate (each cell's panel in place of the mean field's) | 18 |

The three frozen arms differ only in the pools the rates are rebuilt from. Only ATP and
GTP among the panel pools enter the rate law. Two arms are compared:

- `cut` against `frozen_mf` shows what freezing the pools does;
- `frozen_mf` against each ensemble arm is the test.

## The reading rule

**Quantities.** For each dataset and arm:

- e is the promoters' mean log error, mean over the 17 promoters of (MAP − truth), in log
  units;
- m is the promoters' mean z;
- SE is the correlation-aware SE of m.

Each comes from that arm's own MAP and Laplace Hessian. The rule reads e. m would mix a
change in the error with a change in the Laplace SD, which differs between arms.

**Precondition.** On each of 005 and 011, `frozen_mf`'s m must lie within 1 SE (its own) of
`cut`'s m. If it does not, freezing the pools has itself moved the offset. The frozen arms
then do not stand in for the factor on that replicate, and the rule is not read there.

**The rule.** The primary reading is `ens_meanrate`. `ens_meanpool` is read the same way and
reported beside it. On 005 and 011, with e_mf from `frozen_mf` and e_ens from the ensemble
arm:

- **The offset follows the rates** if |e_ens| ≤ 0.5 |e_mf| on both replicates. The ensemble
  rates remove at least half of the offset.
- **The offset does not follow the rates** if |e_ens − e_mf| < 0.25 |e_mf| on both
  replicates. The ensemble rates move it by less than a quarter.
- **Partly** in every other case, including when the two replicates disagree.

KIM-92's dataset is reported beside these as a third case, but it does not enter the rule.
Its offset is about −0.8 SD, smaller than on 005 and 011.

**What the rule does not say.**

- The ensemble ran at θ_ref, not at the truth.
- It keeps the panel at the 60 s saves only. A switch at 60m − 1 s reads save 60m, as the
  plug-in does.
- The volume is the mean field's.
- Every arm gives all cells one common rate.

A "does not follow" verdict therefore rules out the mean-field rates *as this ensemble
measures them*. It does not rule out a per-cell rate effect. The diagnostic below says
whether the test could see the mechanism at all.

## The rates diagnostic (no fit)

This runs on KIM-92's dataset and all ten KIM-178 replicates. At θ_ref it reports two
things:

- Δ log k for each ensemble reading against `frozen_mf`, per gene and switch;
- δ on the ATP and GTP rows, beside max |δ| and the pool that carries it.

Below the turnover ceiling S_g enters the rate linearly. So a frozen-arm fit should move the
promoters by about −(mean Δ log k). That is the prediction to set beside each offset.

The offsets on 005 and 011 are −0.073 and −0.086 in log units (KIM-178 §4). If Δ log k is
small next to them, the note says so in two parts:

- At θ_ref, the ensemble's rates are close to the mean field's. Rates rebuilt from mean
  pools, or averaged over cells, therefore cannot carry the offset.
- What is left untested is in the list above: rates at the truth rather than at θ_ref,
  per-cell rates, and the switch times.

So "does not follow" then means "not through these rates". It does not mean "not through
any rate".

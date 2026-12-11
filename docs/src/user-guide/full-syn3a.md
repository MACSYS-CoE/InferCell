```@meta
CurrentModule = InferCell
```

# The full syn3A model

[`syn3a_model`](@ref) is the whole published JCVI-syn3A model of Thornburg et al.
(2022), run by InferCell's own hybrid engine: stochastic gene expression, with an ODE
for metabolism solved about once per simulated second. One model object makes the data and
the predictions. Inference on the full cell is not available yet.

## Quick start

```julia
using InferCell
using Random: Xoshiro

M = syn3a_model()

# θ: multipliers on the published constants, by name. What is not named stays at 1.
kcat, ribo = Symbol("PGI.kcatF"), Symbol("translation_rate_restart.py:riboKcat")
truth = [kcat => 1.3, ribo => 0.8]

# A synthetic dataset: 2 cells for 10 minutes.
y = simulate(M, truth; design = Syn3ADesign(; ncells = 2, horizon = 600), seed = 1)
size(y.transcripts), size(y.bulk)       # cells × genes × times, panel × times

# A posterior over the two constants; here, three draws made by hand.
draws = [1.3 0.8; 1.2 0.9; 1.4 0.7]
post = PosteriorDraws([kcat, ribo], draws, nothing, ones(Int, 3), [1, 2, 3], nothing, nothing,
                      (; kind = :example))

# Predict the ATP count at 10 minutes, and the effect of halving the ribosome's rate.
i_atp = findfirst(==("M_atp_c"), M.names)
p = predict(M, post; horizon = 600, n_cells = 2, quantity = run -> run.record[i_atp, end],
            intervention = Knockdown(ribo, 0.5), trajectory = [:M_atp_c], rng = Xoshiro(2))
p.summary.uniform
p.effect_summary.uniform.mean
trajectory_bands(p, :M_atp_c).cells
```

Start Julia with several threads: the cells of a call share them.

## Parameters

The model has 838 named constants, [`syn3a_param_names`](@ref). Each parameter value is
a **multiplier** on its constant's published value, for `simulate` and in the posterior
that `predict` reads, so 1 is the published model. A constant that is not named keeps its
published value. `predict` does not draw it from a prior: `completion` is `:none` only.

## Seeds

One integer seed fixes a cell. It sets both the cell's initial mRNA counts, one of the
1,000 sets in the model's tables, and its random stream. `simulate` returns its
cells' seeds and [`Prediction`](@ref) keeps its own, so
`simulate(M, θ; design, seed, cells = p.seeds[:, 1, 1])` reruns a prediction's cells.
At the same θ the two agree bit for bit on the same machine and Julia flags. `simulate`
stops with an error if one of the cells breaks off, where `predict` records a failed run.

Seeds run from 0 to 1000 · 2³² − 1, and each is a different cell. Two drawn seeds can be
equal by chance: about 1% of the time among 300,000 cells, and 11% among a million. One
`predict` call then stops before any cell runs; [`combine_rows`](@ref) refuses blocks that
share a seed, but only after they have run.

## Doubling time

`predict`'s default quantity is `:doubling_time`, in seconds: the first recorded minute
at which the cell's surface area is twice its initial value. A cell needs about 100
minutes to get there at the published constants, so give it a horizon of at least
7,200 s.

A cell that collapses first, or has not doubled by the horizon, has no doubling time. It
counts as a failed run, and its [`CellRun`](@ref) says which. The same goes for a cell
whose ODE step fails, or whose engine throws, before it doubles. So `summary`'s mean is a
mean **over the cells that doubled**, not over all cells. Read it with `p.statuses`,
which counts the failed ones. The same holds for an intervention's effect: a pair whose
intervened cell no longer doubles by the horizon leaves the effect, so an intervention
that slows growth loses its slowest pairs. `n_failed_intervened` counts them; a longer
horizon keeps more of them.

`prereg/kim-180`'s population doubling time is another statistic: the median over the
healthy cells of a 10,800 s run, where a healthy cell that does not double counts as +∞.
Compute it from `p.cells` at that horizon.

Whatever the quantity, each `CellRun`'s `accounts` holds the cell's doubling time and
health, so a prediction of another quantity can still be split by them. For another
quantity, a cell whose run breaks off at any time is a failed run.

With the doubling time as the quantity and no `trajectory`, a cell's run ends once it has
doubled or collapsed. With a `trajectory` it runs on. If it reaches the horizon it is in
[`trajectory_bands`](@ref), whether or not it collapsed. If its ODE step fails or its
engine throws first, as happens to some collapsed cells, it has no trajectory, and the
bands' `n_failed` counts it.

## What it does not do

- **Interventions** scale one of the 838 constants. None of them is one gene's promoter
  strength, so [`Knockdown`](@ref)'s default, the ptsG promoter, is refused. Knocking down
  one gene needs a new parameter in the engine, and an intervention that sets it.
- **The mean field, δ and viability rules** are refused on the full cell.
- **Time** is recorded every minute, so `horizon` and `every` are whole minutes.

See [the API page](../api/full-syn3a.md) and [Prediction](../api/predict.md).

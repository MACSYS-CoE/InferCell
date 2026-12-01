# `data/model/params/`: the named kinetic constants

Written by `scripts/export_params.py` (Phase 10, task 10a.1). Do not edit by hand,
except `classification.csv`. The published export one directory up is unchanged; these
files sit beside it so that SpeedyCell can multiply each named kinetic constant at run
time (`SpeedyCell.Cell.Params`).

The published export inlines every kinetic constant as a number: an ODE rate reads
`804.3384 * ( M_g6p_c / 0.28 )`, and the CME rate graph folds and shares equal
constants. Here each named constant is a symbol instead, so it can take a multiplier.
Everything else is the published model: with every multiplier at 1, every ODE flux and
CME rate constant is bit-identical to the published one
(`code/model_export/tests/test_params.py`, at the 20 hook and 20 minute-boundary
fixture states).

## Which constants are named

`classification.csv` says, for every constant of the reference build, whether it is
named (`lift=yes`). It is carried over from the archived precell branch
(`archive/precell`, `a6f5656`), where it was approved against the same reference commit
(`Minimal_Cell@db048ac`). Columns: `kind,source,class,lift,lifted_name,note`.

- `ode_key`: an odecell parameter key, named in every reaction whose rate form reads it,
  as `<reaction>.<key>` (e.g. `PGI.kcatF`). 19 keys are named (kcats, Kms and the
  transporters' constants), giving 805 constants. A key is skipped in a reaction where
  its value is 0, where the rate form does not read it, or where every catalytic
  constant is 0 (GHMT2): there a multiplier could not act.
- `cme_name`: a named assignment in a reference script, named `file:variable` (e.g.
  `MinCell_restart.py:rnaPolKcat`). 14 are named.
- `cme_site`: an inline literal, at `file:line:col` of the pinned source. 20 sites give
  19 constants. 17 are named by their site (`file:line:col`). Two carry a label instead:
  the `2*90` transcription cap, one constant over two sites
  (`MinCell_restart.py:538:kcat_cap`), and the literal at `MinCell_restart.py:769:21`
  (`MinCell_restart.py:769:transloc`).

Not named (`lift=no`, by `class`): physical constants and geometry, unit conversions,
odecell's debug switch (`onoff`, always 1), structural numbers (count floors, the 1s and exponents of rate-law forms, accumulators,
sequence-derived counts), fixed concentrations written into ODE rate laws, enzyme
levels (copy numbers, the fixed 0.001 mM), and kinetic-degenerate literals that only
rescale a named constant (e.g. ribosome loading 0.25, which multiplies `riboKcat`).
Media stay as in `../ode/parameters.csv`.

## Files

| File | Columns | What |
|---|---|---|
| `ode_reactions.csv` | `number,id,rate_form,rate` | `../ode/reactions.csv` with each named constant written as a token `K__<i>`. Its `N__<id>` refer to the published `../nodes.csv`. |
| `ode_constants.csv` | `token,reaction,key,text,type` | Token `K__<i>` is row i: its reaction, key, and published value as odecell substitutes it. |
| `nodes.csv` | `id,op,args` | The CME rate program, in `../nodes.csv`'s format, plus op `param` (args: the constant's name). Only the nodes reachable from the rate roots. |
| `rate_rules.csv` | `index,rate_node` | Each CME reaction's rate root in `nodes.csv`, as `../cme/rate_rules.csv`. |
| `cme_constants.csv` | `name,value,source` | Each named CME constant, its published value (Python `repr`), and the `file:line` the rewrite wrapped. |
| `params_meta.json` | | Provenance (repo and Minimal_Cell commits) and counts. |

A named constant's value is always a float. An integer literal in the reference (e.g.
`650`) becomes `650.0`, which gives the same bits in every operation it enters.

## Checks

- C-D2 (`scripts/oracle_params.py`): at multipliers 0.5 and 2, these files give the
  rates of the reference's own builders with that one constant patched, to 1e-12. A
  constant with no effect at a state is retested where it can act (a CME constant at
  0.01 and 100, an ODE constant with every species at 1 mM), and every constant must act
  somewhere.
- C-D3 (`code/SpeedyCell/test/params.jl`): SpeedyCell's parameterised path gives these
  files' rates, to 1e-12, from `data/fixtures/params/`.

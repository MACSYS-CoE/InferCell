# The full syn3A model's prior table

`prior_table.tsv` has one row for each kinetic constant that the full-cell simulator can
multiply. That is 838 rows: 805 ODE and 33 CME, in the order of KIM-56's `param_names()`
(`dev/scripts/fullcell_params_kim56/results/param_names.csv`). Each row gives:

- the constant's prior: its centre and its width, each with a source;
- where the published value is set;
- how well its source knows that value.

The table is a derived extract, not an upstream file. Nothing here is read at run time by
the simulator. KIM-58 draws from it.

## The prior

Each constant i is multiplied by m_i, with log m_i ~ N(0, (ln 2)²), independently.

- **The centre is the published value** (`Centre` = `Default`). So the median draw is the
  published cell (Decision log 2026-11-29, KIM-57).
- **The width is a geometric SD of 2 on every constant** (`GeometricStdUsed`). This is
  Tom's call of 2026-11-27, frozen in `prereg/kim-180` §2. The half and double widths
  (√2 and 4) scale it.
- The SBtab widths are recorded beside each row as information. They do not drive the
  draws. The reasons are set out under "Why the SBtab widths do not drive the draws".

## Regenerate

```
julia dev/scripts/fullcell_priors_kim57/extract_prior_table.jl \
      <syn3a-ensemble checkout> <Minimal_Cell checkout>
```

It reads two checkouts:

- **Minimal_Cell** is public:
  `git clone https://github.com/Luthey-Schulten-Lab/Minimal_Cell && git -C Minimal_Cell checkout db048ac`.
- **syn3a-ensemble** is the maintainer's port of the full model, and it is a **private**
  repository. Without access to it the table cannot be regenerated, only checked by the
  tests below. On the project's cluster both checkouts are at `/fred/oz022/tkimpson/`.

It needs Base Julia and the SHA stdlib only. It runs on the login node in a few seconds,
and it refuses both of these:

- syn3a-ensemble at any commit but `dev/scripts/fullcell_params_kim56/SYN3A_PIN`
  (2075809), or with local changes under `data/model`;
- Minimal_Cell at any commit but `db048ac`, or with local changes under `CME_ODE`.

A second run over the same checkouts writes the same bytes. The committed file's SHA-256
is:

```
eff755a9b13849eff19c658f2d9f7ae391df568c19339e60b4fae9d246386cd2
```

The test suite cannot check the round trip, because CI has neither checkout.
`test/test_syn3a_prior_table.jl` checks what the committed file must hold:

- the 838 names, in order;
- the glycolysis rows against the reduced model's extract;
- a source on every row;
- the three class totals below (not their breakdowns by key or by reason).

## Columns

| Column | What |
|---|---|
| `ID`, `Index`, `Module`, `Reaction`, `Key`, `Default` | KIM-56's name table: the multiplier's name, its position, ODE or CME, the reaction (or the CME source file) and key, and the published value |
| `Compound` | For a KmSub/KmProd key, the species the Km divides in the rate string (`data/model/params/ode_reactions.csv`). `fixed:<value>` is an external concentration folded into the rate as a number (59 rows) |
| `Centre`, `GeometricStdUsed`, `WidthSource` | The prior |
| `ValueSource` | Where the published value is set (below) |
| `Informedness` | `balanced`, `prior_default` or `asserted` (below). `read_source_table` reads it as declared |
| `SBtabFile`, `SBtabRow`, `SBtabMode`, `SBtabUnconstrainedGeometricStd` | The governing file's balanced `Parameter` row, as `QuantityType\|reaction\|compound`, with its cells copied as the file holds them |
| `CorrectedValue`, `CorrectedSource` | InferCell's own value, where it departs from the published one |
| `Note` | The reasons behind a row's class, and flags carried from the reduced model's extract |

## Informedness

The class describes the value the published simulator runs. It uses the same rule and the
same names as `src/loader.jl`:

- **`balanced`**: the published value is the governing file's balanced Mode, and that
  row's width is below 10;
- **`prior_default`**: the published value is the balanced Mode, but its width is 10 or
  more;
- **`asserted`**: anything else. The value departs from the Mode, is set by the program
  or hand-coded without being taken from the file, or has no balanced row at all.

**The governing file.** It follows the reference build (`CME_ODE/program/defMetRxns.py`).
Its module lists send each reaction to the central, nucleotide or lipid file. PGK and PYK
are on both the central and the nucleotide lists. The build reads its concatenated kcat
and Km tables central first, so the central file governs both.

**Hand-built reactions.** A reaction built by hand in `defMetRxns.py` reads no file. Its
value counts as balanced only where the line says it came from the parameter file. Only
NADHK's 4 constants qualify. A hand-coded 0.1 that merely equals a Mode of 0.1, the
balancing prior's median, stays asserted.

**Patches that set the Mode.** The class follows the value that runs. For 8 rows on a
module list, that value comes from a later patch line, and it equals the governing
file's balanced Mode, so the row keeps the Mode's class:

- for 4 (TKT1.KmSub2, TKT1.KmProd2, TKT2.KmSub2, TKT2.KmProd1), the file's `Quantity`
  entry differs, and `PPP_patch.py` replaces it with the Mode, to every figure the file
  gives (3.7298, 0.134, 0.743, 0.0227);
- for the other 4 (TALA.KmSub1, TALA.KmSub2, TKT1.KmProd1, and ACPPAT.KmSub2 in
  `lipid_patch.py`, cited there to BRENDA), the patch repeats the `Quantity` value, which
  already equals the Mode.

The hand-built 0.1s above differ: they match only the balancing prior's median, a number
too common to show that the value was taken from the file. The rule covers patch
literals only: a value the program computes is asserted even where it equals the Mode
(next paragraph).

**Values the program computes.** `defMetRxns.py` overwrites the kcatF of PYK2–9 and
PGK2–4 with `pykRate` or `pgkRate` times a scaling factor (`editRxnsDict`, lines
598–611), after the nucleotide file is read. So these 11 values are the program's, not
balancing's, and they are asserted, even though the file's Mode holds the same scaled
numbers. PGK.kcatF and PYK.kcatF are read from the central file and not overwritten, so
they stay balanced.

| Informedness | Rows | kcat | KmSub/KmProd | other ODE keys | CME |
|---|---|---|---|---|---|
| balanced | **392** | 89 | 303 | 0 | 0 |
| prior_default | **89** | 60 | 29 | 0 | 0 |
| asserted | **357** | 95 | 206 | 23 | 33 |
| total | **838** | 244 | 538 | 23 | 33 |

**Why the 357 asserted rows are asserted:**

| Reason | Rows |
|---|---|
| The published value is not the balanced Mode (a Quantity-layer or program patch, or a hand-coded value) | 204 |
| A Km of a folded external species, so no species is named | 59 |
| No balanced Parameter row for the triple: 20 amino-acid transporters' KmProd1 and CYS4abc's kcatF (21); PUNP5's 6 constants; 16 transport Const1/Const2 (GLCpts0–4 and 6 others); COAabc's KcatR and Km1; and 3 Kcat_R (SMuptake, PCuptake, TAGt) | 48 |
| A CME constant: no SBtab table covers the CME | 33 |
| A kcatF of PYK2–9 or PGK2–4, which `defMetRxns.py`'s `editRxnsDict` sets to `pykRate` or `pgkRate` times a scaling factor (Pollack et al. 2002) after the file is read | 11 |
| A hand-coded literal that equals the balanced Mode without being taken from it (ATPase.KmSub1, CA2abc.KmProd2) | 2 |

## Why the SBtab widths do not drive the draws

- **Balanced widths are informative only in part.** The 392 balanced rows have a median
  UnconstrainedGeometricStd of 4.25, and 102 of them are below 2. Another 97 sit between
  9 and 10, just under the default.
- **Default widths are wide.** The 89 prior_default rows have a median of 22.2, and the
  largest is about 5e32. The 29 Km rows sit exactly at the balancing prior's width of 10.
  The 60 kcat widths run from about 11 to 5e32, and the widest would put draws far
  outside any range the model can run.
- **The width often belongs to another value.** For 204 rows the published value is not
  the balanced Mode at all. PGI.KmSub1, for example, is 0.28 published against 22.94
  balanced, so a narrow balanced width around the published value would contradict its
  own source.
- **The width may belong to another distribution.** Where balancing moved the Mode away
  from the unconstrained mean, the file's only width belongs to that mean. The reduced
  model's README makes this point for glycolysis, and `Note` flags it on 85 rows.

## Where each value is set

`ValueSource` is traced in the order the reference build sets values. The first match
wins:

1. The `editRxnsDict` entry, for the 11 edited kcats above. Then the last `addParameter`
   call for the key, when it evaluates to the published value.
   The files are taken in `Rxns.defineRxns`'s order: `defMetRxns.py`, `lipid_patch.py`,
   then `PPP_patch.py`. A small evaluator handles `217/3`, `1.9/10**3` and names
   assigned earlier in the file.
2. A kcat's governing `Parameter` Mode, or a Km's `Quantity` entry `kmc_<R>_<species>_<R>`.
3. Any `Quantity` entry that names the reaction and holds the value. These are the
   transport constants.
4. A line of the reference scripts that names the reaction and holds the value. Only the
   40 amino-acid transporters' `aaTransport` rows (`defMetRxns.py` lines 2456–2475) are
   found this way, 120 constants, and the source says "matched by value".

The result: 328 rows trace to a program line (33 of them CME, through syn3a-ensemble's
`cme_constants.csv`), and 510 trace to an SBtab table. The script stops on a value it
cannot trace, and no last call contradicts a published value.

## Glycolysis, against the reduced model

The reduced model's `src/organisms/coreA/data/central_glycolysis.tsv` was cut from the
same balanced table. Its 52 kinetic rows match the full-cell rows with the same upstream
triple, string for string, in both Mode and width.

**The published model departs from the balanced Mode on 21 of those 52**: 15 Km and 6
kcat. The reduced model takes the Mode, so all 21 carry its value in `CorrectedValue`.
Earlier notes say 8: the Kms where the `Quantity` layer differs from the Mode. But
`PPP_patch.py` (lines 84–115) runs after the file is read and hand-sets 16 glycolytic
constants, 10 Km and 6 kcat. Three of its Kms are among the 8 (FBA.KmSub1, FBA.KmProd2
and PGM.KmProd1), so their `Quantity` value never runs. Of the 21 published values, 5
come from the `Quantity` layer and 16 from `PPP_patch.py` (`ValueSource`). The
reduced model's README flags 10 kcats whose width belongs to the unconstrained mean, and
`Note` carries the same flag on those 10.

**The base-count swap is not represented.** The reduced model's other correction is to
transcription's NTP demand, which the published rate function charges against the wrong
pools. That is a code fix, not one of the 838 constants, so no multiplier or
`CorrectedValue` can express it. It is a structural difference between the published
model and InferCell's reduced one.

## What is not in the table

Only named constants can take a multiplier, so everything else stays at its published
value in every draw. syn3a-ensemble's `data/model/params/classification.csv` lists what
is not named (`lift=no`). By class, its rows are:

| Class | Rows |
|---|---|
| structural (count floors, rate-law exponents, sequence-derived counts) | 42 |
| physical constants and geometry | 22 |
| unit conversions | 14 |
| kinetic-degenerate (only rescale a named constant, e.g. ribosome loading 0.25) | 6 |
| enzyme levels | 4 |
| fixed concentrations in ODE rate laws | 4 |
| odecell's `onoff` switch | 1 |

Media also stay as published. Giving any of these a prior would need a new named constant
in syn3a-ensemble's export, which is a plan amendment.

## Licensing

These values derive from
[`Luthey-Schulten-Lab/Minimal_Cell`](https://github.com/Luthey-Schulten-Lab/Minimal_Cell)
(commit `db048ac`) through syn3a-ensemble's export. The upstream repository carries no
licence, so it grants no redistribution rights. The file is kept here because the prior
must be reproducible without the checkouts, and each row records where it came from.
InferCell's MIT licence covers this project's code, not these values.

# The full syn3A model's exported tables (`model/`)

`model/` holds the full model's exported tables: the CME and ODE species, reactions and
rate rules, the expression DAG (`nodes.csv`), and the parameterised export under
`params/`. The whole-cell mean field (KIM-233) and the ported engine (KIM-238) read them
from here, so neither needs a private checkout, and public CI can test them.

## Provenance

The 20 files are syn3a-ensemble's `data/model/` at commit **`2075809`**, copied byte for
byte. They were taken from the commit itself (`git archive 2075809 data/model`), not
from a working tree, and `data/model` had no local changes at the time. syn3a-ensemble
is the maintainer's port of the full model, and it is a **private** repository.

The tables are derived from
[`Luthey-Schulten-Lab/Minimal_Cell`](https://github.com/Luthey-Schulten-Lab/Minimal_Cell)
at commit **`db048ac`**. Two files record how:

- `model/export_meta.json`: the export of the model (`minimal_cell_commit: db048ac`,
  syn3a-ensemble at `514fa79`), with its species, reaction and node counts;
- `model/params/params_meta.json`: the parameterised export (`minimal_cell_commit:
  db048ac`, syn3a-ensemble at `d4b29cd`), which names the 805 ODE and 33 CME constants
  that KIM-56's `param_names()` and the prior table above use.

Both commits are ancestors of `2075809`. `model/README.md`, `model/inventory.md` and
`model/params/README.md` are syn3a-ensemble's own documentation, copied unchanged. The
commands, scripts and spec sections they cite are syn3a-ensemble's, not InferCell's.
Do not edit any file under `model/` by hand. A new export is a new pin, and it replaces
the whole directory and `SHA256SUMS` together.

## A declared, accepted risk

Minimal_Cell carries no licence, and syn3a-ensemble is private and unlicensed. Vendoring
these tables into a public MIT repository is therefore a risk, declared and accepted in
the Decision log entry of 2026-12-01 ("M14 decomposed", KIM-189). It is the same call
that was made for the reduced model's extracts in `src/organisms/coreA/data/`. Asking
the Luthey-Schulten lab about redistribution is KIM-21.

**Licensing.** These are derived from an upstream repository that carries no licence,
so it grants no redistribution rights. They are kept here because the full model must
run and be tested from this package, on compute nodes with no network, and
`export_meta.json` and `params/params_meta.json` record exactly where they came from.
InferCell's MIT licence covers this project's code, not these values. Redistribution
or commercial use is a question for the upstream authors.

## Checking the hashes

`model/SHA256SUMS` lists the SHA-256 of all 20 files, with paths relative to `model/`.
To check the files on disk:

```
cd src/organisms/syn3a/data/model && sha256sum -c SHA256SUMS
```

`test/test_syn3a_model_data.jl` runs the same check in the suite, with Base Julia only.
It also fails if a file under `model/` is missing from `SHA256SUMS`.

To check a file against the pin, with a syn3a-ensemble checkout:

```
git -C <syn3a-ensemble checkout> show 2075809:data/model/<path> | sha256sum
```

Its hash must equal the line for `<path>` in `SHA256SUMS`.

# KIM-245 pilot (prereg §5): OVER the cap, so the run stops

The run is at commit 1b9e203 (`prereg/kim-245`) in `/fred/oz022/tkimpson/infercell-kim245-2026-12-06/run`. It has 43 jobs, 22330431–22330473, and `jobs.tsv` there names each one. `check.jl project` was run on 2026-12-06 at 20:40 AEDT, once the 12 exact chains had finished. The R1 chains were still running. Its output is `pilot_projection.md`, copied unchanged.

**Verdict: OVER.** The exact sampler's lower bound alone is 41,822 CPU-h, against a cap of 12,000. With R1's 4,000 CPU-h and the data, the lower-bound projection is 45,834 CPU-h (rerun on 2026-12-07, after every job had finished). The prereg's stop rule applies: no further compute is launched, and the run goes to Tom.

## The exact sampler

All 12 chains ran 10 sweeps each, 3 datasets × 4 chains, in jobs 22330448–22330459.

- **Datasets.** The three reference datasets are seeds 24510001–24510003. These were the first three candidates, and all of their cells initiate (`ref_selected.tsv`).
- **Cost.** The median sweep cost 3.70 CPU-h (wall time × 5 cores), over 120 sweeps. KIM-242 measured 2.11 CPU-h on Julia 1.10.5. The exact pilot spent 471.1 CPU-h in all.
- **Mixing.** k_b and k_chg are the binding coordinates. Their RMS step per sweep, in log, was:

  | dataset | k_b step | k_chg step |
  |---|---|---|
  | ref_1 | 0.012 | 0.011 |
  | ref_2 | 0.0047 | 0.00067 |
  | ref_3 | 0.0059 | 0.00050 |

  The spread across the 4 chains is 0.43–0.98 for k_b and 0.51–1.02 for k_chg. That is where the chains started: their starts were drawn from the prior, and after 10 sweeps they have not left them.
- **Ballistic lower bound.** This is the number of sweeps a chain needs to cross the spread once.
  - k_chg: 96, 764 and 1,960 sweeps per chain on ref_1, ref_2 and ref_3.
  - k_b: 77, 92 and 160.
  - The other six coordinates need at most 5.3 sweeps.
- **Diffusive projection** (spread/step)², for information only: up to 3.9 million sweeps per chain, on ref_3's k_chg.
- **Excursions after a small σ_b start.** In 6 of the 12 chains, log σ_b jumped in sweep 1, to between 2.7 and 85. In 2 of those chains, log kcatF_R_FBA jumped to about 22.
  - Each of these chains started at a small σ_b (about 0.03–0.08), with paths that fit the bulk data badly. The current point then had a very low conditional density. The slice level fell low with it, so the slice covered most of the range, which is valid behaviour for a slice sampler.
  - By sweep 10 the excursions had settled, except on ref_1/3, which ended at log σ_b 1.7 and log FBA 5.5.
  - These excursions inflate the step and spread for σ_b and FBA. Neither is a binding coordinate.

## R1's cost pilot

`project` was rerun on 2026-12-07, after all 43 jobs had completed. `pilot_projection.md` is that rerun's output, unchanged. The 2026-12-06 read, made while the R1 chains were still running, billed them at their CPU time so far (2,519 CPU-h). That figure is superseded.

**Preps.** Each prep is the bounded MAP, then 800 reference cells on one core.

| prep | job | CPU-h | MAP | reference cells |
|---|---|---|---|---|
| CA, sbc_1 | 22330461 | 13.19 | 891 s | 46,380 s |
| PM, sbc_1 | 22330464 | 13.56 | 705 s | 47,968 s |
| CA, sbc_2 | 22330468 | 5.98 | 859 s | 20,483 s |
| PM, sbc_2 | 22330471 | 5.91 | 707 s | 20,418 s |

**Chains.** Each chain ran 200 + 200 NUTS steps on one core.

| chain | job | wall time | divergent draws |
|---|---|---|---|
| CA, sbc_1, 1 | 22330462 | 32,883 s | 16 |
| CA, sbc_1, 2 | 22330463 | 41,693 s | 11 |
| CA, sbc_2, 1 | 22330469 | 49,713 s | 22 |
| CA, sbc_2, 2 | 22330470 | 74,982 s | 2 |
| PM, sbc_1, 1 | 22330465 | 25,532 s | 13 |
| PM, sbc_1, 2 | 22330466 | 26,118 s | 2 |
| PM, sbc_2, 1 | 22330472 | 58,741 s | 0 |
| PM, sbc_2, 2 | 22330473 | 70,602 s | 0 |

- **The early steps were the slow ones.** The 870–1,900 s a step seen in the first 20–40 steps did not last.
- **Divergences are reported, not read.** No rank or posterior summary was computed.

**Mean CPU-h.**

| arm | prep | a chain |
|---|---|---|
| CA | 9.58 | 13.91 |
| PM | 9.74 | 12.67 |

**R1 projection.** R1 in all comes to **4,000 CPU-h**: 50 SBC fits per arm at 2 chains, plus 3 reference fits per arm at 4. This is under the cap on its own. Even with it, the projection is 45,834 CPU-h on the exact lower bound against 12,000: **still OVER**.

These 4 fits are SBC fits 1 and 2 of the real run, at the frozen configuration.

## Why k_b and k_chg stick

This was read from the checkpoints' `changed` field on the login node.

- **The paths do move.** Block 3 changes 63–86% of the cell-windows' paths in every sweep, in all 12 chains.
- **The rates still stay put.** Block 2 updates k_b and k_chg conjugately, from the new paths' firing counts and exposures. Those paths were drawn at the current rates, so their counts pin the rates near where they were.
- **So the fix is a joint move, not more particles.** This is the rate–path coupling of a Gibbs sampler that alternates the two. A move that changes a rate together with its paths would address it.
- **k_b binds as well as k_chg.** Its ballistic bound alone is about 4.9k CPU-h. Any fix has to cover both rates.

## What this leaves open (Tom's call)

The options, each checked against both rates, are in the KIM-245 comment of 2026-12-06:

1. a joint move for both rates (a `src/` issue);
2. conditioning both rates at the truth on both sides;
3. a smaller reference, which helps only together with option 1;
4. gate 3 on SBC (a) alone, which changes F3(c)'s caption claim.

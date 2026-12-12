# KIM-286: the translation part of k_chg's joint move, on a test bed where translation depends on k_chg

**Result: VALIDATED by the rule frozen at tag `prereg/kim-286` (7645ec7).** The planted
translation error (`sabotage_tl`) fails both checks, and the real move passes both. By
that rule, KIM-245's condition on gate 3 is withdrawn.

The design is the plan Tom approved on 2026-12-11 (KIM-286's comment "Night-manager plan
(approved 2026-12-11)"), frozen in `spec/prereg/kim-286.md`. One clause there was added by
the worker after Tom's approval, before any production run: a job that ends for an outside
reason (time or memory limit, node failure) loses no unit, and its units are rerun once at
their own seeds. No job ended that way, so the clause was not used.

## Runs

Every production job ran at 7645ec7, from a detached worktree at
`/fred/oz022/tkimpson/infercell-kim286-2026-12-11/tree`, submitted by `launch.sh`. One
core per job. The job ids are in `run/jobs.tsv`, and sacct's records in
`run/sacct_s{2,3}.txt`. The reader's output for each step is `run/read_step{1,2,3}.log`,
from `testbed_run.jl read` run on the login node at 7645ec7. sacct reported every job
COMPLETED. No unit was lost: 400 of 400 states and 64 of 64 chains in each arm.

| step | what | jobs | CPU-h |
|---|---|---|---|
| before the freeze | pool probe, size of the planted error, timing | 22767646, 22769695 (array), 22777894 | 10.0 |
| smoke and the reader's self-test | both arms, seeds outside the production ones | 22807105–22807108, 22812761 | 0.5 |
| 1 | planted error, before/after, 400 states | 22813518–22813535 (16 jobs) | 5.9 |
| 2 | planted error, Geweke, R = 64, L = 40 | 22816867–22816898 (32 jobs) | 115.5 |
| 3 | real move, Geweke and before/after | 22850796–22850849 (48 jobs) | 256.4 |
| total | | 109 jobs | 388.3 of 650 |

Jobs 22767646 (probe) and 22769695 (size) ran from the uncommitted worktree, just before
1ac34b8 committed the same scripts. Job 22777894 ran at 1ac34b8.

## Results

**Test bed.** `testbed_setup(0.03, 4)`: KIM-268's scaled-down M13 with k_chg's prior
centred at 0.03 × the D14 constant, and 4 windows of 60 s. On it, the planted error
changes log α by more than 0.1 in 95% of proposals, and by more than 1 in 90% (job array
22769695, 192 proposals). On KIM-268's bed both shares were 5% (job 22520413).

**Before/after check** (400 states, state i seeded 286_200_000 + i, 4 proposals of k_chg's
move alone; the same states and proposals in both arms):

| statistic | planted error: mean (SE), z | real move: mean (SE), z |
|---|---|---|
| z | −0.1075 (0.0167), −6.43 | +0.0024 (0.0055), +0.43 |
| z² | +0.1208 (0.0432), +2.79 | +0.0165 (0.0162), +1.02 |
| l | −0.0335 (0.0053), −6.32 | −0.0014 (0.0015), −0.95 |
| z·l | −0.3534 (0.0550), −6.42 | +0.0118 (0.0199), +0.59 |
| accepted | 156 / 1,600 | 97 / 1,600 |
| verdict | FAIL (max 6.43) | PASS (max 1.02) |

**Geweke** (64 chains of 40 steps, chain i seeded 286_500_000 + i, 3 proposals per sweep,
against 200,000 prior draws; z of the mean and of the second moment of each ln θ):

| parameter | planted error | real move |
|---|---|---|
| S_0607 | −0.07, −0.10 | −0.63, −0.71 |
| krnadeg | −0.33, −0.03 | −1.48, −1.65 |
| k_b | 0.79, −0.72 | 0.42, −0.44 |
| k_chg | **−5.46, 5.49** | 0.84, −0.81 |
| kcatF_R_ENO | 0.09, 0.08 | 0.22, 0.22 |
| kcatF_R_FBA | −1.02, −1.01 | −0.94, −0.92 |
| sigma_b | 0.60, 0.04 | 0.58, 0.03 |
| max \|z\| | 5.49: FAIL | 1.65: PASS |
| k_chg acceptance | 1,119 / 7,680 (0.146) | 592 / 7,680 (0.077) |
| k_chg corr(start, last) | 0.41 | 0.81 |

S_0779, on its own line because it was KIM-268's worst real-mode test: **−0.10, −0.02**
under the real move, and −0.60, −0.38 under the planted error.

The start rows alone give max |z| 1.56, the same in both arms because they share their
starts.

## What this shows, and what it does not

- The planted error moves ln k_chg's mean down by about 0.57 against the prior (−15.886
  against −15.315), and both checks see it. The real move, run on the same starts and
  seeds, shows no such shift (−15.240).
- **Size of error ruled out.** About 7.7% of the real move's k_chg proposals are accepted
  on this bed. A pass rules out errors as large as the planted one, not very small ones.
- **The real move barely moves k_chg along a chain here:** corr(start, last) is 0.81,
  against 0.41 under the planted error. The Geweke check sees a wrong move only through
  the drift it causes. The before/after check does not depend on mixing, and it passes as
  well.
- `joint_block2`, the pilot's sweep, was not run on this bed. It passed on KIM-268's bed.
- The −2γ̂s² shift formula of KIM-268 is a small-error result and was not used.
- This is a scaled-down model. The pass is about the move's code and target, not about
  how it mixes on the full M13.

## Reproduce

From a worktree at 7645ec7, `source test/julia_env.sh`, then, for each step,
`dev/scripts/m13_exact_mix/launch.sh <run> . 1 <time> 4G <name> dev/scripts/m13_exact_mix/testbed_run.jl pairs|chains <run>/<kind>_<arm> <arm> <first> <count>`
as in `run/jobs.tsv`. Then `julia --project dev/scripts/m13_exact_mix/testbed_run.jl read <run> 3`.

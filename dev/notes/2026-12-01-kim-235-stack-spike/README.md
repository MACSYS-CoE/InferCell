# KIM-235: can one environment hold InferCell and SpeedyCell at the pin?

**Verdict.** Yes, with three of the pin's 177 package versions moved. One Julia
1.11.9 environment holds InferCell and SpeedyCell at the pin 2075809, and the pin's
digests reproduce bit for bit in it. That covers SpeedyCell's golden digest
0x4eec80217dcaa9cb and KIM-56's six 181-minute digests, 7 of 7 runs, event counts
included. They reproduce with InferCell loaded in the same process (job 22122225) and
without it (job 22122226), on EPYC 7543. So the environment does not rule out gate 4's
primary check, and the stop rule does not fire.

Three things this does not test: the ported engine (this is SpeedyCell's own engine),
gate 4's N cells (N is still to be set), and any CPU but the EPYC 7543.

What it takes:
- InferCell: four compat bounds widened. SciMLBase 2 → 3, ForwardDiff 0.10 → 1 and
  OrdinaryDiffEq 6 → 7. For Turing, `compat.patch` admits 0.39 to 0.49, but 0.46 and
  below do not resolve. 0.47 and 0.49 do (0.48 was not probed), and the resolver picks
  0.49.0. The package loads and the unit suite
  runs with no source change. Turing's sampling and MAP paths were not run, and they
  probably do need source changes (§3).
- The pin: 174 of its 177 package versions hold. LLVM, LLVMExtra_jll and EnzymeCore
  were freed so that SciMLSensitivity's Enzyme dependency resolves, and they change no
  digest. Without SciMLSensitivity the pin holds exactly.
- InferCell's unit suite in that environment: 31,192 passed and 24 failed, with no
  errors. Group 1 is job 22122811 and group 2 is job 22122812. None of the failures is
  an API break: 22 are bitwise fixtures recorded on the old stack, and 2 are numerical
  tolerances. The integration tests, the only tests that reach Turing's `sample` and
  `maximum_a_posteriori`, were not run.

The scripts, the environment and the logs of record are in
`dev/scripts/m14_stack_spike/`. The run archive is
`/fred/oz022/tkimpson/infercell-kim235-2026-12-01/`. It holds `run1/` and `run2/`, each
with `jobs.tsv`, `COMMIT` and `logs/`. The patched copy of InferCell is `InferCell/`,
and the compile cache and the registry are in `depot/`. `explore/` and `exploreB/` hold
the first, hand-run resolves that `resolve.jl` replaced. Every job ran on an AMD EPYC
7543 node. Each one checked that syn3a-ensemble was at the pin 2075809, with
`code/SpeedyCell` and `data/model` clean.

## 1. The environment

**How it is built.** `make_copy.sh` exports InferCell at ab92b46 to the archive and
applies `compat.patch`. The export holds `src`, `test`, `dev` and `Project.toml`. The
patch widens four compat bounds and changes no source.

`resolve.jl` then starts from KIM-56's Project and Manifest (`fullcell_params_kim56/`,
the environment of KIM-56's digests). It develops the copy by path under
`Pkg.PRESERVE_ALL`, so a package already in the pin's Manifest keeps its version unless
the script frees it by name. The root `Project.toml` and `Manifest.toml` are not
touched.

The run was on the login node and its log is `results/resolve.txt`. It used the
General registry of 2026-12-01 (tree 1664958), which was added to the spike depot for
this purpose (`resolve.jl`'s header).

**InferCell's bounds that move.** Each one was shown needed by a probe that puts it
back, with everything else at the final setting, and fails (`results/resolve.txt`):

| package | InferCell's bound | in compat.patch | in env/ | the probe that fails names |
|---|---|---|---|---|
| SciMLBase | 2 | 2, 3 | 3.57.0 | SpeedyCell's `SciMLBase = "3.57.0"` |
| ForwardDiff | 0.10 | 0.10, 1 | 1.4.6 | the pin's ForwardDiff 1.4.6 |
| OrdinaryDiffEq | 6 | 6, 7 | 7.8.1 | the pin's RecursiveArrayTools 4.5.3 |
| Turing | 0.39 | 0.39 - 0.49 | 0.49.0 | the pin's StatsFuns 2.2.1, which needs Turing ≥ 0.46.1; 0.46 fails on AdvancedPS |

The patch widens each bound to a union, so only the versions the resolver can reach
matter:
- **Turing:** the probes of 0.39 to 0.45 and of 0.46 fail. 0.47 resolves (to 0.47.4),
  and so does 0.49, which the resolver picks as the newest. 0.48 was not probed.
- **Stay inside InferCell's bounds:** JumpProcesses (9.33.1), SciMLSensitivity
  (7.119.14), MCMCChains (7.8.1), Distributions (0.25.131), KernelDensity (0.6.13) and
  StaticArrays (1.9.23).
- **Brought in by Turing 0.49:** DynamicPPL 0.42.14 (InferCell has 0.36.14), Bijectors
  0.16.5 (0.15.4) and Optim 2.3.2 (1.13.3).

**The pin is not held exactly.** With only those four bounds moved, the resolve fails.
- SciMLSensitivity 7 needs Enzyme, and no registered Enzyme accepts the pin's LLVM
  10.1.1 (the first probe in `results/resolve.txt`).
- The newest Enzyme, 0.13.221, needs LLVM ≥ 10.4.3. It is not in the shared depot's
  registry snapshot of 2026-11-15, whose newest Enzyme needs LLVM 9, so the resolve
  needs the newer registry.
- Under the pin's EnzymeCore 0.8.23, no Enzyme newer than 0.13.216 is allowed.

So `resolve.jl` frees LLVM, LLVMExtra_jll and EnzymeCore (and adds Enzyme), and three
of the pin's 177 packages move:
- LLVM 10.1.1 → 10.8.1
- LLVMExtra_jll 0.0.52 → 0.0.61
- EnzymeCore 0.8.23 → 0.8.28

No other package of the pin moves (`results/manifest_diff.txt`). Unlike the compat
bounds, the freed set was not probed member by member, so a smaller set might also
resolve.

Without SciMLSensitivity the pin holds exactly (the last probe in
`results/resolve.txt`). InferCell uses it for one thing, `ForwardDiffSensitivity()`.
That is imported in `src/InferCell.jl`, and it is the default value of the `sensealg`
keyword in three signatures in `src/inference.jl` (lines 65, 127 and 313). Dropping it
is a source change, which this spike does not make.

**What does not compile.** Two package extensions fail to precompile in env/:
DiffEqBase 7.21.3's `DiffEqBaseEnzymeExt` and OptimizationBase 5.9.0's
`OptimizationEnzymeExt` (precompile job 22122224).
- **The error:** both stop on `UndefVarError: has_easy_rule not defined in
  EnzymeCore.EnzymeRules`.
- **The cause:** the pin's EnzymeCore 0.8.23 defines `has_easy_rule` and 0.8.28 does
  not (`src/easyrules.jl` in the two depots). So freeing EnzymeCore for
  SciMLSensitivity is what breaks them.
- **When they load:** only when Enzyme does. The pin never loads Enzyme, so it never
  needed them.
- **The effect:** Julia logs the failure and goes on. InferCell and SpeedyCell both load
  (job 22122224, "InferCell LOADS", "SpeedyCell loads"), but DiffEqBase's Enzyme rules
  are then missing from any process that loads Enzyme.

**Size.** env/ holds 287 packages against the pin's 177. InferCell's root Manifest
(Julia 1.10) has 280 packages with a version. In env/, 78 of them keep their version,
51 are not there, and 151 move (`results/manifest_diff.txt`). 11 of the 151 are
standard libraries that move only with Julia 1.10 → 1.11 (counted from the two
Manifests; Statistics, which also moves, is a registered version held from the pin).

## 2. The digests

`digests.jl` runs two things in one process:
- SpeedyCell's golden run, `run_cell(m, 2; seed=1, minutes=6)`, from its
  `test/early_stop.jl`;
- KIM-56's six cells, `run_cell(m, p; seed=1, minutes=181, ode_failure=:record)` for
  p = 1 to 6, on the published path.

It compares each digest and event count in code with the golden values and with
KIM-56's `results/check.csv`.

It ran in two arms, both at 6291bdf on dave13, with default flags and one thread, as
KIM-56's check did. Two things about the environment they read:
- At 6291bdf, env/ did not yet list InferCell's direct dependencies. ad0144e adds them,
  and the Manifest is the same apart from its hash.
- ad0144e rewrote env/ in the worktree at 22:22, while both jobs were still running.
  Both had finished loading by then: each wrote its `meta.txt` after its imports, at
  22:19 and 22:20. So the rewrite has no effect.

The two arms:
- **InferCell loaded first** (job 22122225). `using InferCell` runs before `import
  SpeedyCell`, which puts 504 modules and 234 extension modules in the process.
  - The extensions that InferCell's dependencies trigger include SciMLBase's Enzyme,
    ReverseDiff, Tracker and Zygote extensions, DiffEqBase's ReverseDiff and Tracker
    ones, and NonlinearSolveBase's and FastPower's Enzyme ones. None of these is in the
    second arm.
  - Julia also tried the two Enzyme extensions that do not compile (§1) and failed, so
    neither is in the process.
- **SpeedyCell alone** (job 22122226), in the same env/: 216 modules and 76 extension
  modules.

| run | digest | events | both arms |
|---|---|---|---|
| golden, procid 2, 6 min | 4eec80217dcaa9cb | 5,168,483 | same |
| procid 1, 181 min | c79dce983bab4e3a | 408,009,519 | same |
| procid 2, 181 min | ce2e7f91d15a1939 | 68,855,337 | same |
| procid 3, 181 min | f2f09c597e3bf64b | 341,724,320 | same |
| procid 4, 181 min | ed6aaff8779dc954 | 86,496,110 | same |
| procid 5, 181 min | b166c83febb06dc2 | 311,918,951 | same |
| procid 6, 181 min | 9adc39134a320405 | 352,929,209 | same |

Both arms print "7 of 7 runs same" and `DIGESTS REPRODUCE`. Each digest and event count
equals the golden value or KIM-56's (job 21873324, on dave50). The outputs are
`results/digests_infercell.csv` and `results/digests_none.csv`. The versions and
extensions loaded are in `results/digests_*_meta.txt`.

So the three moved packages of the pin (LLVM, LLVMExtra_jll, EnzymeCore) and the
extensions InferCell's dependencies load change no digest. The control in KIM-56's own
environment (`spike.sh <outdir> control`) was not needed, since nothing differed.

## 3. InferCell's suite in env/

The two groups of `test/runtests.jl` ran from the patched copy in env/, at ad0144e. They
ran with `Pkg.test`'s flags (`--check-bounds=yes`, `--depwarn=yes`, 4 threads), but
directly in env/ rather than in `Pkg.test`'s sandbox. The summaries and every failure
are in `results/suite_group1.txt` and `results/suite_group2.txt`.

| group | job | node | wall (sacct) | passed | failed | errored |
|---|---|---|---|---|---|---|
| 1 (Aqua through phase 15) | 22122811 | dave13 | 47 min | 29,235 | 24 | 0 |
| 2 (phase 16a on) | 22122812 | dave24 | 96 min | 1,957 | 0 | 0 |

The first pair of jobs, 22122227 and 22122228, was a harness error, not a result. env/
then lacked InferCell's direct dependencies, which `Pkg.test`'s sandbox puts on the
load path.
- Group 1 stopped at `test_orchestrator.jl` on OrdinaryDiffEq, after Aqua and
  `test_parameters.jl` had passed.
- Group 2 stopped at the first file that loads StaticArrays.

ad0144e adds the dependencies to env/, and the Manifest is unchanged apart from its
hash. Aqua's 8 checks pass on the widened compat in both runs.

The 24 failures, by class:

- **Bitwise fixture, 22.** Each one compares against bits recorded on Julia 1.10 and
  the old stack.
  - `test_reference_trajectory.jl:27`, 20 failures. The TX/TL trajectory under Tsit5
    against `test/fixtures/txl_reference.jl` (Julia 1.10.5, commit f5fb809).
    - u0, p and the save times are still byte-identical.
    - Every state after t = 0 differs, by 1e-7 to 5e-5 relative. At t = 2.5 the
      difference is 3e-7 (1.4269917575 against 1.4269922164).
    - All of it is inside the solve's tolerances (abstol 1e-6, reltol 1e-3).
    - With u0 and p unchanged, the difference is in the solve. It was not traced
      further.
  - `test_jump_composition.jl:193–194`, 2 failures. BurstyGeneExpression's seeded SSA
    trajectory against `test/fixtures/ssa_reference.jl`.
    - StochasticGeneExpression's, on the same seed, passes.
    - The event times agree for the early events and diverge later, and the final
      count is 48 against 49.
    - The fixture's header says a JumpProcesses or RNG change "invalidates it
      legitimately", and JumpProcesses moves from 9.23.2 to 9.33.1. That one model
      passes and the other does not leaves the cause open; it was not traced.
- **Tolerance, 2.**
  - `test_corea_pts_transport.jl:498` (7.7). Each carrier sum's residual must stay
    under 100 ulps on every rung of a six-rung tolerance ladder, and one carrier's
    does not. The log truncates the values.
  - `test_corea_validation_14b.jl:214` (14.2 check 1b). In the mutation arm (every
    channel noisy, the old integrator), a moiety's drift must stay within what the
    clamps booked plus 1e-3/Ω, and on one replay it does not. The same bound in the
    partitioned arm (line 202) passes.
- **API break, 0, among the tests that ran.** No test errors. Group 2, which holds the
  mean-field, mixed-likelihood, M0 and prediction tests, passes in full.

**The old-stack baseline.** All four of these tests pass on the old stack: the full
suite was green at ab92b46 in CI run 46571592935 (Julia 1.10). That run was on
GitHub's runners, not EPYC 7543, so the cause of each failure is not isolated to the
stack. 7.7's ulp bound in particular may depend on the CPU. Group 1 also ran 29,259
tests here against 28,398 in that CI run (job 142383796990) at the same source, a
difference this spike does not explain.

**What the suite does not reach.** The integration tests (`INFERCELL_INTEGRATION_TESTS=true`)
were not run. They are parked: `test/run_integration.slurm` records a 6-hour timeout
on the old stack. They are the only tests that call Turing's `sample` or
`maximum_a_posteriori`; no MAP fallback warning and no `MethodError` appear in either
suite log. Turing 0.49's `HISTORY.md` documents breaking changes on the call forms
`src/` uses there. These are untested here, but they are probable source changes:
- **0.45 makes FlexiChains the default chain type.** `src/inference.jl` calls `sample`
  without a `chain_type` in `_infer_nuts` (line 326) and in the mixed route (line 304).
  It then uses the MCMCChains API on the result: `_rename_chain`'s `replacenames`
  (line 102), and `replacenames`, `setinfo` and `chain.info` (lines 306–309).
- **0.41: `initial_params` can no longer be a `Vector`.** `src/inference.jl:305`
  passes `initial_params = ref.x`.
- **0.43 overhauls the optimisation interface.** `reference_theta`
  (`src/mixed_likelihood.jl:387`) calls `maximum_a_posteriori` with a vector
  `initial_params`, vector bounds and Optim keywords. Its `catch` turns any failure into
  a `@warn` and the prior median, so a break there would degrade the mixed route
  quietly instead of failing.

**Deprecations that the new stack prints,** which do not fail yet:
- `u_modified!(integ, bool)` should become `derivative_discontinuity!`. It is imported
  in `src/InferCell.jl` and called in `src/handshake.jl` and `src/mean_field_route.jl`
  (3 call sites).
- `MvNormal(μ, σ::Real)` should become `MvNormal(μ, σ^2 * I)`, in `src/inference.jl:22`
  and in `test/test_observation_noise.jl`.
- `Turing.MatrixReshaped` warns from inside Turing and Bijectors, not from InferCell.

## 4. What InferCell would have to change

For one environment with SpeedyCell at the pin:

1. **Julia 1.10 → 1.11.** InferCell's `julia = "1.10"` already admits 1.11. The change
   is the toolchain: CI, `test/run_tests.slurm` (`module load julia/1.10.5`) and the
   root Manifest's `julia_version`.
2. **Four compat bounds:** SciMLBase 3, ForwardDiff 1, OrdinaryDiffEq 7, and Turing
   0.47 or 0.49 (0.48 was not probed). `compat.patch` writes Turing as "0.39 - 0.49", which still admits
   versions that do not resolve. Only 0.49.0 has been run.
3. **The root Manifest.** 151 of its 280 versioned packages move (140 without the
   standard libraries) and 51 drop out. The largest moves are:
   - Turing 0.39.6 → 0.49.0
   - DynamicPPL 0.36 → 0.42
   - Bijectors 0.15 → 0.16
   - Optim 1 → 2
   - DiffEqBase 6 → 7
   - LinearSolve 3 → 5
   - OrdinaryDiffEqCore 3 → 4
4. **Turing's sampling and MAP call sites, probably.** These are the sites in §3:
   - the chain type after `sample`;
   - `initial_params` given as a vector;
   - `maximum_a_posteriori`'s interface.

   They are untested here and are the likeliest API breaks.
5. **SciMLSensitivity, a choice.**
   - **Keep it:** the combined environment moves three of the pin's packages. The
     digests do not change, but DiffEqBase's and OptimizationBase's Enzyme extensions
     stay broken.
   - **Drop it:** the pin holds exactly. This means removing one import and the default
     `sensealg = ForwardDiffSensitivity()` in three signatures. The gradient tests would
     have to show the replacement gives the same derivatives.
6. **Two fixtures.**
   - `txl_reference.jl` is to be regenerated on the new stack, through its
     `dev/scripts/make_txl_reference` script.
   - `ssa_reference.jl` is to be diagnosed first, since only one of its two models
     moves, and then regenerated through its `make_ssa_reference` script.

   Of the fixtures KIM-236 names:
   - The predict point-mass test (`test_predict_trajectory.jl`) and `corea_dataset`'s
     reproducibility tests (`test_corea_mixed.jl`) pass, but they compare two runs
     within one process. So they say nothing about agreement with values recorded on
     the old stack.
   - Two of the suite's comparisons with values recorded on the old stack do pass:
     KIM-99's frozen reduced-model log density, to 1e-8, with its gradient, to rtol
     1e-8 (`test_corea_mixed.jl`, "the reduced model's density is the frozen one"),
     and KIM-68's predict reference (`test_predict_reference.jl`).
   - The `m0_dataset(16_200_001)` hash is not checked by the suite, so this spike says
     nothing about it.
7. **Two tolerances to diagnose**, not loosen blind: 7.7's 100-ulp ladder and 14.2's
   drift bound in the mutation arm. Run the old stack on EPYC 7543 first, to separate
   the stack from the CPU.
8. **Two deprecations to clear:** `u_modified!` (three call sites) and the scalar-σ
   `MvNormal`.

No InferCell source had to change for the package to load and the unit suite to run.
Every unit test that ran on the new stack either passed or failed on a recorded bit
pattern or a bound.

## 5. Recommendation

KIM-236, the stack upgrade, can go ahead as planned, after v0.3.0 (KIM-54), on this
spike's versions.
- **Gate 4:** the environment does not stand in the way of its primary check, digest
  equality with SpeedyCell at the pin. 7 of 7 digests hold with InferCell in the process
  (job 22122225).
- **Size:** the upgrade is large in the Manifest, at 151 package moves. In code it is
  four bounds, two fixtures, two tolerances and two deprecations, plus, probably, the
  Turing call sites of §3. Those have not been run.

Within KIM-236:
- **Turing first.** Before anything else, run one short `sample` through `_infer_nuts`
  and the mixed route and one `reference_theta`, and check for `reference_theta`'s
  fallback warning. The integration tests are parked, so this is the cheapest look at
  the likeliest breaks.
- **SciMLSensitivity.** Drop it, if the gradient tests allow it. Then the combined
  Manifest holds the pin exactly and the two Enzyme extensions are no longer in play.
  If the tests do not allow it, keep it. This spike shows that the three moved
  packages leave the digests unchanged.
- **Turing's version.** Take Turing 0.49.0, the version this suite ran on, rather than
  0.47, which resolves but was not run.
- **Fixtures and tolerances.** List the bitwise fixtures in a Decision log entry before
  regenerating them, as KIM-236's Done when asks, and regenerate from a worktree at a
  pushed commit. Diagnose the two tolerance failures before changing either bound.
- **Digests again.** Rerun this spike's `digests` job on the upgraded root environment
  before the port starts, since the digests here ran in a spike environment.

## Reproduce

The jobs use the committed `env/`. Run them from a clean worktree at a pushed commit,
at the repo root. The copy's path is fixed in `env/Manifest.toml`, so a rerun reuses
the archive's copy, which `make_copy.sh` checks. On the login node:

```bash
dev/scripts/m14_stack_spike/make_copy.sh
D=/fred/oz022/tkimpson/infercell-kim235-2026-12-01/depot
JULIA_DEPOT_PATH=$D:/fred/oz022/tkimpson/infercell-kim183-2026-11-26/depot:/fred/oz022/tkimpson/julia_depot \
  JULIA_PKG_PRECOMPILE_AUTO=0 /fred/oz022/tkimpson/julia-1.11.9/bin/julia \
  --project=dev/scripts/m14_stack_spike/env -e 'using Pkg; Pkg.instantiate()'
dev/scripts/m14_stack_spike/spike.sh /fred/oz022/tkimpson/infercell-kim235-rerun-$(date +%F)
```

`Pkg.instantiate` restores any package a depot has lost. The scripts are as of the
merge; the runs of record used `digests.jl` at 6291bdf and `resolve.jl` at ad0144e.
Later commits to them add guards and comments, and move into `resolve.jl` the
`JULIA_PKG_PRECOMPILE_AUTO=0` that the run of record set from outside. LowPrecSSA comes from a
private repository over SSH, as in KIM-56.

A rerun writes compile caches into the archive's `depot/`, since `spike.slurm` puts it
first in `JULIA_DEPOT_PATH`. `spike.slurm` checks that the tree is clean only when a job
starts, so leave the worktree alone while jobs run.

**Redoing the resolve.** This needs the registry in the archive's depot.
- Run `resolve.jl` as its header says: on the login node, with Julia 1.11.9 and the
  same depot stack, and with its log sent outside the tree.
- It rewrites `env/` and `results/manifest_diff.txt` from KIM-56's Manifest. Copy its
  log to `results/resolve.txt` when committing the new `env/`, so the log and the
  environment of record stay together.
- The resolver's conflict messages come out in a different order from run to run.
  `spike.sh` will refuse the dirty tree until the new `env/` is committed.
- On a fresh registry the resolve may pick newer versions of the packages outside the
  pin.

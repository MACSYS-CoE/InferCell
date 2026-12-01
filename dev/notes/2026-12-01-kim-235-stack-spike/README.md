# KIM-235: can one environment hold InferCell and SpeedyCell at the pin?

**Verdict.** Yes. One Julia 1.11.9 environment holds InferCell and SpeedyCell
at the pin 2075809, and the pin's digests reproduce bit for bit in it. That covers
SpeedyCell's golden digest 0x4eec80217dcaa9cb and KIM-56's six 181-minute digests,
7 of 7 runs, event counts included. They reproduce with InferCell loaded in the same
process (job 22122225) and without it (job 22122226), on EPYC 7543. Gate 4's primary
check is within reach, and the stop rule does not fire.

What it takes:
- InferCell: four compat bounds widened and no source change. SciMLBase 2 → 3,
  ForwardDiff 0.10 → 1, OrdinaryDiffEq 6 → 7, Turing 0.39 → 0.47 to 0.49, of which
  the resolver picks 0.49.0.
- The pin: 174 of its 177 package versions hold. LLVM, LLVMExtra_jll and EnzymeCore
  move, forced by SciMLSensitivity's Enzyme dependency, and change no digest. Without
  SciMLSensitivity the pin holds exactly.
- InferCell's suite in that environment: 31,192 passed and 24 failed, with no errors.
  Group 1 is job 22122811 and group 2 is job 22122812. No failure comes from an API
  break. 22 are bitwise fixtures recorded on the old stack, and 2 are numerical
  tolerances.

The scripts, the environment and the logs of record are in
`dev/scripts/m14_stack_spike/`. The run archive is
`/fred/oz022/tkimpson/infercell-kim235-2026-12-01/` (`run1/` and `run2/`, each with
`jobs.tsv`, `COMMIT` and `logs/`; the patched copy of InferCell is `InferCell/`, and
the compile cache is `depot/`). Every job ran on an AMD EPYC 7543 node and checked that
syn3a-ensemble was at the pin 2075809 with `code/SpeedyCell` and `data/model` clean.

## 1. The environment

**How it is built.** `make_copy.sh` exports InferCell at ab92b46 (`src`, `test`, `dev`,
`Project.toml`) to the archive and applies `compat.patch`. The patch widens four compat
bounds and changes no source. `resolve.jl` then starts from KIM-56's Project and
Manifest (`fullcell_params_kim56/`, the environment of KIM-56's digests) and develops
the copy by path under `Pkg.PRESERVE_ALL`. So a package already in the pin's Manifest
keeps its version unless the script frees it by name. The root `Project.toml` and
`Manifest.toml` are not touched. The run is on the login node, on the registry snapshot
of 2026-12-01 (tree 1664958), and its log is `results/resolve.txt`.

**InferCell's bounds that move.** Each one was shown needed by a probe that puts it
back, with everything else at the final setting, and fails (`results/resolve.txt`):

| package | InferCell's bound | needed | in env/ | the probe that fails names |
|---|---|---|---|---|
| SciMLBase | 2 | 3 | 3.57.0 | SpeedyCell's `SciMLBase = "3.57.0"` |
| ForwardDiff | 0.10 | 1 | 1.4.6 | the pin's ForwardDiff 1.4.6 |
| OrdinaryDiffEq | 6 | 7 | 7.8.1 | the pin's RecursiveArrayTools 4.5.3 |
| Turing | 0.39 | 0.47 to 0.49 | 0.49.0 | the pin's StatsFuns 2.2.1 (needs Turing ≥ 0.46.1); 0.46 fails on AdvancedPS |

The resolver picks Turing 0.49.0, the newest. Turing 0.47 also resolves (0.47.4); 0.46
and below do not. JumpProcesses (9.33.1), SciMLSensitivity (7.119.14), MCMCChains
(7.8.1), Distributions (0.25.131), KernelDensity (0.6.13) and StaticArrays (1.9.23)
stay inside InferCell's bounds. Turing 0.49 brings DynamicPPL 0.42.14 (InferCell has
0.36.14), Bijectors 0.16.5 (0.15.4) and Optim 2.3.2 (1.13.3).

**The pin is not held exactly.** With only those four bounds moved, the resolve fails:

- SciMLSensitivity 7 needs Enzyme, and no registered Enzyme accepts the pin's LLVM
  10.1.1 (the first probe in `results/resolve.txt`). The newest, 0.13.221, needs LLVM
  ≥ 10.4.3. It is not in the shared depot's registry snapshot of 2026-11-15, whose
  newest Enzyme needs LLVM 9, so the resolve needs today's registry. Under the pin's
  EnzymeCore 0.8.23 no Enzyme newer than 0.13.216 is allowed.
- So `resolve.jl` frees three of the pin's 177 packages: LLVM 10.1.1 → 10.8.1,
  LLVMExtra_jll 0.0.52 → 0.0.61, EnzymeCore 0.8.23 → 0.8.28. No other package of the
  pin moves (`results/manifest_diff.txt`).
- Without SciMLSensitivity the pin holds exactly (the last probe in
  `results/resolve.txt`). InferCell uses it for one thing: `ForwardDiffSensitivity()`,
  imported in `src/InferCell.jl` and passed at three call sites in `src/inference.jl`.
  Dropping it is a source change, which this spike does not make.

**What does not compile.** Two package extensions fail to precompile in env/, both on
`UndefVarError: has_easy_rule not defined in EnzymeCore.EnzymeRules`: DiffEqBase 7.21.3's
`DiffEqBaseEnzymeExt` and OptimizationBase 5.9.0's `OptimizationEnzymeExt` (precompile
job 22122224). They load only when Enzyme does. The pin never loads Enzyme, so the pin
never needed them; the registry allows the pair, but the code does not agree. Julia
logs the failure and goes on: InferCell and SpeedyCell both load (job 22122224, "InferCell
LOADS", "SpeedyCell loads").

**Size.** env/ holds 287 packages against the pin's 177. Of the 280 packages with a
version in InferCell's root Manifest (Julia 1.10), 78 keep their version in env/, 151
move and 51 are not there (`results/manifest_diff.txt`).

## 2. The digests

`digests.jl` runs, in one process, SpeedyCell's golden run (`run_cell(m, 2; seed=1,
minutes=6)`, from its `test/early_stop.jl`) and KIM-56's six cells
(`run_cell(m, p; seed=1, minutes=181, ode_failure=:record)`, p = 1 to 6, the published
path). It compares each digest and event count in code with the golden values and with
KIM-56's `results/check.csv`. It ran in two arms, both at 6291bdf on dave13, with default flags and one thread, as
KIM-56's check did. (At 6291bdf env/ did not yet list InferCell's direct dependencies;
ad0144e adds them, and the Manifest is the same apart from its hash.)

- **InferCell loaded first** (job 22122225). `using InferCell` before `import
  SpeedyCell`: 504 modules and 234 extension modules in the process. The extensions
  that InferCell's dependencies trigger include SciMLBase's Enzyme, ReverseDiff,
  Tracker and Zygote extensions, DiffEqBase's ReverseDiff and Tracker ones, and
  NonlinearSolveBase's and FastPower's Enzyme ones. None of these is in the second arm.
  DiffEqBase's Enzyme extension is not loaded in either arm (§1).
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
equals the golden value or KIM-56's (job 21873324). The outputs are
`results/digests_infercell.csv` and `results/digests_none.csv`, with the versions and
extensions loaded in `results/digests_*_meta.txt`.

So the three moved packages of the pin (LLVM, LLVMExtra_jll, EnzymeCore) and the
extensions InferCell's dependencies load change no digest. The control in KIM-56's own
environment (`spike.sh <outdir> control`) was not needed, since nothing differed.

## 3. InferCell's suite in env/

The two groups of `test/runtests.jl` ran from the patched copy in env/, with
`Pkg.test`'s flags (`--check-bounds=yes`, `--depwarn=yes`, 4 threads), at ad0144e. The
summaries and every failure are in `results/suite_group1.txt` and
`results/suite_group2.txt`.

| group | job | node | wall | passed | failed | errored |
|---|---|---|---|---|---|---|
| 1 (Aqua through phase 15) | 22122811 | dave13 | 46 min | 29,235 | 24 | 0 |
| 2 (phase 16a on) | 22122812 | dave24 | 96 min | 1,957 | 0 | 0 |

The first pair of jobs, 22122227 and 22122228, stopped at the first test file that
loads StaticArrays. env/ then lacked InferCell's direct dependencies, which `Pkg.test`'s
sandbox puts on the load path, so this was a harness error, not a result. ad0144e adds
them to env/, and the Manifest is unchanged apart from its hash. Aqua's 8 checks pass
on the widened compat in both runs.

The 24 failures, by class:

- **Bitwise fixture, 22.** Each one compares against bits recorded on Julia 1.10 and
  the old stack.
  - `test_reference_trajectory.jl:27`, 20 failures. The TX/TL trajectory under Tsit5
    against `test/fixtures/txl_reference.jl` (Julia 1.10.5, commit f5fb809). u0, p
    and the save times are still byte-identical. Every state after t = 0 differs,
    from 3e-7 relative at t = 2.5 (1.4269917575 against 1.4269922164) up to about
    5e-5 later, inside the solve's tolerances (abstol 1e-6, reltol 1e-3). With u0
    and p unchanged, the difference is in the solve; it was not traced further.
  - `test_jump_composition.jl:193–194`, 2 failures. One of the two seeded SSA
    trajectories against `test/fixtures/ssa_reference.jl`. The event times agree for
    the early events and diverge later, and the final count is 48 against 49. The
    fixture's own header says a JumpProcesses or RNG change "invalidates it
    legitimately", and JumpProcesses moves from 9.23.2 to 9.33.1. The cause was not
    traced further.
- **Tolerance, 2.**
  - `test_corea_pts_transport.jl:498` (7.7). Each carrier sum's residual must stay
    under 100 ulps on every rung of a six-rung tolerance ladder, and one carrier's
    does not. The log truncates the values.
  - `test_corea_validation_14b.jl:214` (14.2 check 1b). In the mutation arm (every
    channel noisy, the old integrator), a moiety's drift must stay within what the
    clamps booked plus 1e-3/Ω, and on one replay it does not. The same bound in the
    partitioned arm (line 205) passes.
- **API break, 0.** No test errors. Group 2, which holds the mean-field, mixed-likelihood,
  M0 and prediction tests, passes in full.

On the old stack all four of these tests pass: the full suite was green at ab92b46 in
CI run 46571592935 (Julia 1.10, GitHub's runners, not EPYC 7543). The integration tests
(`INFERCELL_INTEGRATION_TESTS=true`) were not run here.

Deprecations that the new stack prints, which do not fail yet:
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
2. **Four compat bounds**, as in `compat.patch`: SciMLBase 3, ForwardDiff 1,
   OrdinaryDiffEq 7, and Turing at 0.47 to 0.49. Only 0.49.0 has been run.
3. **The root Manifest.** 151 of its 280 versioned packages move and 51 drop out. The
   largest moves are Turing 0.39.6 → 0.49.0, DynamicPPL 0.36 → 0.42, Bijectors 0.15 →
   0.16, Optim 1 → 2, DiffEqBase 6 → 7, LinearSolve 3 → 5 and OrdinaryDiffEqCore 3 → 4.
4. **SciMLSensitivity, a choice.** Keep it, and the combined environment moves three of
   the pin's packages. That gives no digest change, but two Enzyme extensions (DiffEqBase's,
   OptimizationBase's) fail to compile at the pin's DiffEqBase. Or drop it, and the pin
   holds exactly. Dropping it is one import and three `sensealg = ForwardDiffSensitivity()`
   call sites in `src/inference.jl`, and the gradient tests would have to show the
   replacement gives the same derivatives.
5. **Two fixtures to regenerate** on the new stack: `txl_reference.jl` and
   `ssa_reference.jl`, through their `dev/scripts/make_*_reference` scripts. Of the
   fixtures KIM-236 names, the predict point-mass test (`test_predict_trajectory.jl`)
   and `corea_dataset`'s reproducibility tests (`test_corea_mixed.jl`) pass here. The
   `m0_dataset(16_200_001)` hash is not checked by the suite, so this spike says
   nothing about it.
6. **Two tolerances to diagnose**, not loosen blind: 7.7's 100-ulp ladder and 14.2's
   drift bound in the mutation arm.
7. **Two deprecations to clear**: `u_modified!` (three call sites) and the scalar-σ
   `MvNormal`.

No InferCell source had to change for the suite to load and run. Every test that ran
on the new stack either passed or failed on a recorded bit pattern or a bound.

## 5. Recommendation

KIM-236, the stack upgrade, can go ahead as planned, after v0.3.0 (KIM-54), on this
spike's versions. Gate 4's primary check, digest equality with SpeedyCell at the pin, is
reachable from an environment that also holds InferCell: 7 of 7 digests hold with
InferCell in the process (job 22122225). The upgrade is small in code and large in
the Manifest: four bounds, two fixtures, two tolerances and two deprecations, under
151 package moves.

Within KIM-236:
- Drop SciMLSensitivity, if the gradient tests allow it. Then the combined Manifest
  holds the pin exactly. If they do not allow it, keep SciMLSensitivity; this spike
  shows the three moved packages leave the digests unchanged.
- Take Turing 0.49.0, the version this suite ran on, rather than 0.47, which resolves
  but was not run.
- List the two bitwise fixtures in a Decision log entry before regenerating them, as
  KIM-236's Done when asks, and regenerate from a worktree at a pushed commit.
  Diagnose the two tolerance failures before changing either bound.
- Run the integration tests, which this spike did not.
- Rerun this spike's `digests` job on the upgraded root environment before the port
  starts, since the digests here ran in a spike environment.

## Reproduce

The jobs use the committed `env/`. From a clean worktree at a pushed commit, at the
repo root (the copy's path is fixed in `env/Manifest.toml`, so a rerun reuses the
archive's copy, which `make_copy.sh` checks):

```bash
dev/scripts/m14_stack_spike/make_copy.sh
dev/scripts/m14_stack_spike/spike.sh /fred/oz022/tkimpson/infercell-kim235-rerun-$(date +%F)
```

To redo the resolve, run `resolve.jl` on the login node with the depot stack of
`spike.slurm` and send its log outside the tree. It rewrites `env/` from KIM-56's
Manifest. The resolver's conflict messages come out in a different order from run to
run, and on a later registry it may pick newer versions of the packages outside the
pin, so `spike.sh` will then refuse the dirty tree until `env/` is committed.

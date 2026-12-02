# KIM-242: the exact sampler on M13, its checks and its cost

All runs are from detached worktrees under
`/fred/oz022/tkimpson/infercell-night-2026-12-02/KIM-242/`, on milan's Zen3 nodes,
submitted by `launch.sh`, which records every job in `jobs.tsv` there.

## Item 3: M0 is unchanged, bitwise

`m0_sweeps.jl run` ran 3 sweeps of `_infer_exact` on `m0_dataset(16_200_001)` from
`Xoshiro(24_200_000)`, at N = 20 and 5 threads. The sha256 of the draws:

| Tree | Job | Draws sha256 |
|---|---|---|
| main, 3776257 (shared depot, submitted first) | 22147893 | `49db0c83b53b53467815df75a33f9b91a0c5f6525f655a7682a71408567e7e9c` |
| main, 3776257 (private depot) | 22150166 | `49db0c83b53b53467815df75a33f9b91a0c5f6525f655a7682a71408567e7e9c` |
| branch, 62618ba | 22150580 | `49db0c83b53b53467815df75a33f9b91a0c5f6525f655a7682a71408567e7e9c` |

The hash is of floats, so it holds on this machine and Manifest. Elsewhere,
compare the two trees with `m0_sweeps.jl compare <main.jls> <branch.jls>`. The
commands, run from a worktree at the stated commit with `RUN` as the outdir:

    launch.sh $RUN $RUN/wt-3776257 5 04:00:00 16G m0base  dev/scripts/m13_exact/m0_sweeps.jl run $RUN/m0_base2.jls
    launch.sh $RUN $RUN/wt-62618ba 5 04:00:00 16G m0item3 dev/scripts/m13_exact/m0_sweeps.jl run $RUN/m0_item3.jls

## Item 4: Geweke on the scaled-down M13 passes the frozen rule

The rule was frozen at 6954422 and pushed before any run. Each of the first two
moments of ln θ for the 8 parameters (`M13_TARGETS` and σ_b) must lie within
|z| ≤ 3, Bonferroni over 16. `geweke_lib.jl` defines the statistic and the scaling:
- 2 cells, 2 windows, N = 8;
- a 3-site walk;
- charging at 1e-3 of the D14 constant.

The run was 64 successive-conditional chains of 40 steps, at 62618ba: jobs
22150548–22150563, merged by job 22168612 against 200,000 prior draws. The chains
are 1 to 64, in 16 one-core jobs of 4. Chain i is seeded `Xoshiro(242_400_000 + i)`.
For k = 0, …, 15:

    launch.sh $RUN $RUN/wt-62618ba 1 06:00:00 8G gw13_$k dev/scripts/m13_exact/geweke.jl chains $RUN/geweke_m13 $((4k + 1)) 4 40 m13
    launch.sh $RUN $RUN/wt-62618ba 1 06:00:00 8G gw0_$k  dev/scripts/m13_exact/geweke.jl chains $RUN/geweke_m0  $((4k + 1)) 4 40 control

then

    geweke.jl merge $RUN/geweke_m13
    geweke.jl merge $RUN/geweke_m0 200000 control

Each run keeps its own outdir, since `merge` pools every chain file it finds there.

| Parameter | z, mean of ln θ | z, mean of (ln θ)² | SC mean | MC mean | corr(start, last) |
|---|---|---|---|---|---|
| S_JCVISYN3A_0607 | 0.63 | 0.44 | 2.0372 | 2.0208 | −0.043 |
| S_JCVISYN3A_0779 | 0.26 | 0.24 | 1.5341 | 1.5296 | 0.054 |
| krnadeg | −0.17 | −0.03 | 1.2499 | 1.2543 | −0.008 |
| k_b | −0.85 | 0.88 | −4.641 | −4.6055 | −0.085 |
| k_chg | −1.35 | 1.36 | −18.8293 | −18.7171 | 0.683 |
| kcatF_R_ENO | 0.49 | 0.48 | 4.1342 | 4.1307 | −0.099 |
| kcatF_R_FBA | 0.19 | 0.19 | 4.0962 | 4.0912 | 0.106 |
| sigma_b | −0.14 | −0.64 | −1.6244 | −1.6115 | 0.157 |

**Verdict: PASS.** The largest |z| is 1.36 over the 16 tests. A fork copies a gene in
5,145 of the 10,240 windows (0.502), so the piecewise bridge carries half the
windows. Each step takes 21.6 s.

**What the pass does not show.**
- **k_chg.** It barely moves along a chain: the correlation between a chain's
  start and its last step is 0.683, against at most 0.16 for every other
  parameter. The spread of its 64 chain means (about 0.66 on ln k_chg) is close to
  its prior SD (0.69). So its z values mostly restate the start draws, and the
  test has little power on k_chg's own conditional, even at 1e-3 of D14's
  charging rate.
- **Block 3.** Each step redraws the paths exactly, so a bias in block 3 reaches
  θ only through one sweep's change of path and cannot build up across steps. The
  run did not record how often block 3 changed a window.
- **Charging's law.** The second-by-second proposal exists for charging, and its
  law is tested separately, against the SSA, by the slow test in
  `test/test_m13_exact.jl` (`INFERCELL_SLOW_TESTS=true`, below).

So the pass shows the sampler keeps the joint on M13's parameters as far as this
power reaches: the promoters, krnadeg, k_b, the forward constants and σ_b, with
forks in half the windows. It is weak evidence for k_chg.

**The M0 control** is the same harness on M0 at the same scale, and is not under
the rule. It ran in jobs 22150564–22150579, merged by 22168613. None of its 12
|z| exceeds 3. The largest is krnadeg's, at 2.35 and 2.28.

## Item 5: the cost at M0's production settings

Two M13 datasets, `m13_dataset(24_200_001)` and `m13_dataset(24_200_002)`, each 50
cells and 10 windows, at N = 20 and 5 threads, at 6036825. Each was built in a
one-core job, and then the init and 5 sweeps ran in a 5-thread job. CPU-s per
sweep is the wall time times 5 allocated cores. sacct gives only job totals, and
those agree with the sum: 5 × (init + sweeps) is 48,780 and 36,020 CPU-s, against
sacct's 49,265 and 36,405. For s in 24200001 and 24200002:

    d=$(launch.sh $RUN $RUN/wt-6036825 1 02:00:00 16G szdata_$s dev/scripts/m13_exact/m13_sweeps.jl data $RUN/sizing $s 50)
    KIM242_DEPEND=$d launch.sh $RUN $RUN/wt-6036825 5 08:00:00 32G szrun_$s dev/scripts/m13_exact/m13_sweeps.jl run $RUN/sizing $s 50 5

| Dataset | Data job (CPU-s) | Sweep job (CPU-s, sacct) | Init, wall s | Sweeps, wall s | Mean CPU-s per sweep |
|---|---|---|---|---|---|
| 24_200_001 | 22150888 (3,619) | 22150889 (49,265) | 1,001 | 1,521, 1,497, 1,918, 1,886, 1,933 | 8,755 (2.43 CPU-h) |
| 24_200_002 | 22150890 (1,705) | 22150891 (36,405) | 741 | 1,070, 1,228, 1,510, 1,448, 1,207 | 6,463 (1.80 CPU-h) |

Block 3 takes 666–922 s of a sweep's wall time, and block 1 takes 404–1,074 s.
Block 1 replays every cell's roughly 66,000 charging events at each slice
evaluation. The mean over both datasets is 7,609 CPU-s (2.11 CPU-h) a sweep.
That is 2.7× M0's 0.77 CPU-h (F10, 557 s at 5 threads).

**Projections**, at 2.11 CPU-h a sweep (the two datasets' range in brackets), for
sweeps alone:

| Run | Sweeps | CPU-h | Over 1,000? |
|---|---|---|---|
| One posterior | 656 | 1,390 (1,180–1,600) | **yes** |
| Exact SBC over 50 replicates | 32,800 | 69,300 (58,900–79,800) | **yes** |
| V6-style reference (4 chains × 1,650) | 6,600 | 13,950 (11,850–16,050) | **yes** |

**Mixing risk.** ESS was not measured, and 656 sweeps is M0's length.
- **k_chg:** about 3.3M charging firings per 50-cell dataset, all latent. Given the
  paths, block 2 pins k_chg to a relative width of about 1/√n, about 0.06%, so the
  pair (k_chg, paths) moves by about that much per sweep. Over sweeps 1 to 5, k_chg
  moved from 1.057e-5 to 1.056e-5 on the first dataset (0.1%) and from 8.920e-6 to
  8.907e-6 on the second (0.15%).
- **k_b:** at most about 2e5 latent bindings per dataset. That assumes roughly 7
  a second (half of KIM-241's 14 walk events a second) over the whole horizon in
  every cell, though bindings stop at initiation. So 0.2% is a lower bound on the
  step, not a measurement. What was measured: over sweeps 1 to 5, k_b ranged over
  0.6% on the first dataset and 2.9% on the second, so its steps are larger than
  that bound. Both runs started from a prior draw.

If the posterior widths of these two are much wider than those steps, the chain
needs far more than 656 sweeps for them. That would multiply every line above.
The same slow mixing shows on the Geweke run's k_chg, at 1e-3 of the charging.

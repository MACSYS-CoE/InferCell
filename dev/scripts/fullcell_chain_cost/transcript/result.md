# KIM-228: the transcript factor's gradient through its pool inputs

2026-11-30. Linear: [KIM-228](https://linear.app/kimpson/issue/KIM-228), a sub-issue of
KIM-194, milestone M11. It feeds KIM-194's projection of days per chain, and T1. Outputs
and logs are in `/fred/oz022/tkimpson/infercell-kim228-2026-11-30/`. Each stage's markdown
is copied into `results/run1/`, `results/serial-rerun/` and `results/fix/`, with its
`jobs.tsv` and `COMMIT`. `SHA256SUMS` in the output directory covers the `.jls` files.
Every number below cites its job.

## The answer

Under R1 the transcript factor reads its rates from the mean-field pools, so today every
one of the block's B partials rides through all 455 genes. Taking ∂ℓ/∂pools once instead,
and contracting it with the mean field's pool Jacobian, costs one pass at any B:

| | pool gradient, s | R1-shaped width-10 pass, s | ratio | job |
|---|---|---|---|---|
| serial, whole factor (the run of record) | 52.57 | 74.44 | 1.42× | 22009008 (dave301) |
| serial, whole factor (node shared with another job) | 71.07 | 148.24 | 2.09× | 22002728 (dave301) |
| 1 worker, gene by gene | 52.31 | 69.34 | 1.33× | 22002729 (dave128) |
| 16 workers, gene by gene | 7.28 | 17.05 | 2.34× | 22002729 (dave128) |
| 1 worker, repeat | 54.63 | 72.22 | 1.32× | 22043294 (dave26) |
| 16 workers, repeat | 8.32 | 15.83 | 1.90× | 22043294 (dave26) |

Medians: 5 calls for the pool gradient and 3 for the width-10 pass, each after a full GC.
Each pair ran in the same job. The pool gradient agrees with the width-10 pass to
3.27e-14 serial (22009008) and 1.80e-14 at 16 workers (22043294), against the 1e-8
tolerance (check (b)).

- **The threaded stage ran twice.** Job 22043294 reran it after PR #221's review found
  that check (c) compared only the width-10 pass's values. Its 16-worker medians, 8.32 s
  and 15.83 s, differ from 22002729's 7.28 s and 17.05 s by 14% and 7%, in opposite
  directions. The table below uses 22002729. With 22043294's medians, the 16-worker gain
  over the measured R1-shaped pass at B = 20 is 3.8× rather than 4.7×.
- **The serial run of record is job 22009008.** Job 22002728 ran earlier in the day on
  the same node, dave301. sacct shows another job (21996621) on that node from 15:19 to
  17:20, which covers all of 22002728 (16:13–17:01) and the first 10 minutes of
  22009008 (17:10–17:45). In 22002728 KIM-185's width-12 pass took 272.18 s, against
  198.97 s in 22009008 and 194.11 s in KIM-185's own job 21665221. 22002728's ratio (2.09×) is not the one to carry
  forward. In 22009008 the first two pool-gradient calls took 72.67 s and 65.83 s; the
  other three took 51.93–52.57 s, and the median of the five is 52.57 s.
- **The pool gradient's cost does not depend on B.** A width-10 pass covers 10 partials,
  so B partials take ⌈B/10⌉ passes. Multiplying out (argued; only one pass was timed):

| B | width-10 passes, serial (s) | pool gradient, serial (s) | width-10 passes, 16 workers (s) | pool gradient, 16 workers (s) | KIM-195's rows, serial / 16 workers (s) |
|---|---|---|---|---|---|
| 10 | 1 × 74.44 = 74.4 | 52.6 | 1 × 17.05 = 17.1 | 7.3 | 194.1 / 28.5 |
| 20 | 2 × 74.44 = 148.9 | 52.6 | 2 × 17.05 = 34.1 | 7.3 | 388.2 / 56.9 |
| 40 | 4 × 74.44 = 297.8 | 52.6 | 4 × 17.05 = 68.2 | 7.3 | 776.4 / 113.8 |

- **KIM-195's rows overstated the B-wide pass.** They used KIM-185's width-12 pass
  (194.11 s, job 21665221) for a width-10 pass and took 28.5 s at 16 workers by argument
  (KIM-195 §4). That pass seeds log S and log krnadeg, so μ carries duals too. The
  R1-shaped pass, with only the pools as duals, measures 74.44 s serial and 17.05 s at 16
  workers. Against KIM-195's rows the pool gradient is 7.4× faster serial at B = 20
  (388.2 → 52.6 s) and 7.8× at 16 workers (56.9 → 7.3 s). Of the 335.6 s saved serial,
  239.3 s (71%) is the comparator: two measured R1-shaped passes take 148.9 s, not
  388.2 s. Against the measured R1-shaped pass the pool gradient is 2.8× faster serial
  and 4.7× at 16 workers.
- **Not included.** The pool Jacobian itself (∂pools/∂θ, the mean field's side, KIM-227),
  and the contraction (a 212 × B product, negligible). For an adjoint route, ∂ℓ/∂P is
  the source term and no Jacobian is formed. KIM-194 makes the projection.
- **Threading.** The pool gradient scales 7.19× on 16 workers and the width-10 pass
  4.07× (job 22002729); 6.57× and 4.56× in job 22043294. The pool gradient allocates
  106 GiB against 366 GiB for the width-10 pass (job 22009008).

## How

Window m of gene g reads g's rates only through k[g, m] and k[g, m + 1], and μ_g, which
is not a pool. So one pass per window with ForwardDiff Dual width 2 on (k_m, k_{m+1})
gives every ∂ℓ/∂k[g, j] (455 × 53). Then ∂k[g, j]/∂P_j, a 4-vector, comes from
ForwardDiff through `rate_constants`, and ∂ℓ/∂P_j = Σ_g ∂ℓ/∂k[g, j] · ∂k[g, j]/∂P_j.

- **The loop mirrors src's `_cell_loglik`.** It uses the same window distribution, the
  same per-(window, start count, cap) cache over cells, and `_check_rates` first. It calls
  src's **internal** `InferCell._window_distribution`, because through the public
  `transcript_loglik` the windows are summed inside the call. `src/` is not edited. Check
  (b) compares the result with src's public call, so a change in src cannot pass
  silently.
- **`pool_gradient(bs, d, x, P; workers)`** returns the value, ∂ℓ/∂k and ∂ℓ/∂P. KIM-194
  can contract it with a pool Jacobian or feed it to an adjoint. ∂ℓ/∂P at the truth is
  in `results/run1/pool_gradient.tsv`; job 22009008's is identical byte for byte.
- **KIM-185's factor and data** come from including its driver. Its last line gained a
  program guard (Decision log 2026-11-30), and nothing else changed. Its data stage
  reran at 059b0be (job 22002727), and its `data.jls` equals this commit's in the 11
  fields that `results/run1/pg_data.md` names.

## The checks

The tolerances were fixed in `pool_gradient.jl`'s header before any run.

| check | result | tolerance | job |
|---|---|---|---|
| identity: KIM-185's density at the truth | −1557198.882524, rel. diff 2.10e-13 | < 1e-11 | 22002728, 22009008 |
| item 1: pool inputs | 212 = 4 NTPs × 53 switch times | — | 22002728 |
| item 1: `rate_constants` ignores time | rates bitwise equal with switch times moved 17 s | bitwise | 22002728 |
| item 1: θ through fixed pools (structural) | value unchanged, partials exactly 0 | exact | 22002728 |
| (a) central differences, 5 inputs, as frozen | **FAIL**: 4 of 5 pass (1.09e-7 to 5.41e-7); (ATP, switch 53) 6.06e-6 | ≤ 1e-6 | 22002728, 22009008 |
| (a) as amended, post-hoc: the windows that read the input, Richardson at h/\|P\| = 3e-3 and 1e-3 | **PASS**: worst 3.78e-8 at (GTP, 13); (ATP, 53) 1.06e-8 | ≤ 1e-6 | 22043293 |
| (b) contraction against width-10, serial | 3.27e-14; worst column 5.59e-13; value 2.69e-15 | ≤ 1e-8; value ≤ 1e-12 | 22002728, 22009008 |
| (b) on the gene-by-gene pass, 16 workers | 1.80e-14; worst column 2.69e-13; value 2.99e-16 | the same | 22043294 |
| gene-by-gene width-10 sum against whole factor | 1.87e-14 partials, 2.39e-15 value | < 1e-12, < 1e-13 | 22002729, 22043294 |
| (c) threaded against one worker | bit for bit at W = 4 and 16: the value, ∂ℓ/∂k and ∂ℓ/∂P, and the width-10 pass's value and partials | bitwise | 22043294 |

Jobs 22002728 and 22009008 report FAILED in Slurm. The driver raises on check (a), after it
has written all its outputs. Job 22002729 ran check (b) on the one-worker results, and its
check (c) compared the width-10 pass by value only, since ForwardDiff's `==` compares
values; job 22043294 reran both as stated above.

### Check (a), and why it failed

As frozen: central differences of ℓ at h = 1e-4 · |P_j|, with one Richardson step, each
difference summed gene by gene, ≤ 1e-6 relative on every input. At (ATP, switch 53),
D(h) and D(h/2) fall on opposite sides of AD (−7.56e-6 and +2.66e-6, as (D − AD) / |AD|),
and Richardson amplifies
the scatter to 6.06e-6. Truncation error would keep its sign and shrink fourfold.

Job 22009007 (commit ecfab1f, `fd_diagnose.jl`) asks why. Its reading rules were written
in its header after 22002728 and before it ran. The FD check itself is unchanged and stays
FAIL. Job 22009007 keyed the windows' cache on (window, start count) only, while src keys
it on the cap too, and caps differ over cells for 453 of the 455 genes. Job 22043293
(commit ed3677b) reran it with the cap in the key. Its "full" column equals 22009007's
bit for bit at all 35 steps; the "windows" numbers below are 22043293's.

- **Same function.** In both jobs the pool gradient and D(h) at 1e-4 equal job 22002728's
  bit for bit.
- **(i) The step series** on ℓ, h / |P_j| from 1e-2 down to 1e-5. From 1e-2 to 1e-3 the
  error falls 8.5- to 11-fold for each threefold step on four inputs, as h² truncation
  does. At (GTP, 13) it is 9.97e-4, 8.97e-5 and 9.96e-6. At (ATP, 53) it falls only
  5.5-fold from 3e-3 to 1e-3 (8.10e-6 to 1.48e-6), and below 1e-3 it never drops under
  1.35e-6. Below 1e-3 the error stops falling on every input; at 1e-5 it is 2.5e-7 to
  8.2e-6 across the five.
- **(ii) The windows alone.** Only windows j − 1 and j read k[:, j]. So differencing those
  windows' terms alone is the same difference as differencing ℓ, without the other
  windows' terms in the sum.
  - At (ATP, 53), h / |P| = 1e-4, it falls from −7.56e-6 on the full sum to −2.97e-8
    (job 22043293). With the cache keyed as src keys it, both differences are of the same
    terms, summed differently, so the failure is roundoff in the full sum.
  - The rule's other clause, that the windows' D(h) be within 1e-7 at some step on all
    five inputs, is **not met**. The best values are 1.35e-7 at (ATP, 1), 4.89e-7 at
    (GTP, 13), 1.93e-7 at (CTP, 27), 1.92e-9 at (UTP, 40) and 2.97e-8 at (ATP, 53).
- **(iii) Unit seeds through src's public call.** The five entries match the pool
  gradient's to 1.13e-13 or better. This is AD against AD.
- **A kink is ruled out by construction.** `_propagate`'s term count depends on the primal
  Λt, so ℓ is piecewise in the rates. But the dropped tail is below 1e-16, which is far
  under the noise.
- **The amended check (post-hoc; Decision log 2026-11-30, "KIM-228: check (a)'s finite
  differences met on the windows that read the input"): a Richardson step on the
  truncation branch.** This is (9 D(h/3) − D(h)) / 8 at h / |P| = 3e-3 and 1e-3, on the
  windows alone, with the same 1e-6 tolerance. It was chosen after reading jobs 22002728
  and 22009007. `fd_diagnose.jl` computes it; the numbers are job 22043293's
  (`results/fix/pg_fd_diag.md`).
  - On the windows alone: within 3.78e-8 of AD on all five inputs, the worst at
    (GTP, 13); 1.06e-8 at (ATP, 53). PASS.
  - On the full sum, for comparison: within 6.49e-7 on all five.

## Divergences from the issue's wording

1. **Item 1's input list.** In KIM-185's stand-in, the factor reads:
   - the 4 NTPs at 53 switch times;
   - per gene, S_g and μ_g = krnadeg / len_g;
   - the constant `rnap_conc`;
   - the data.

   It reads no own-protein counts and no `CellV`, which the full cell's transcription reads
   (KIM-177: 29 own-protein promoters, and `CellV` on all 486 rules). The method goes
   through ∂ℓ/∂k, so any further rate input changes only the rate-law step
   (∂k/∂input), not the factor's pass. That is argued, not measured.

   "Depends on θ only through the pools" holds only when the block holds neither S_g nor
   krnadeg. So item 1 is met structurally: by the enumerated list, and by the check that
   a θ entering only through fixed pools leaves ℓ unchanged.
2. **"KIM-185's full-width pass" as the comparator.** KIM-185's width-12 pass seeds log S
   and log krnadeg, so it cannot agree with a pool gradient. The 1e-8 comparator is the
   R1-shaped pass: the pools as Dual width 10, seeded by a fixed stand-in Jacobian J
   (212 × 10, `Xoshiro(22_800_001)`), through `rate_constants` and src's public
   `transcript_loglik`. KIM-185's width-12 pass was re-timed in the same job only to tie
   back: 198.97 s (22009008) against its 194.11 s.
3. **Check (a) failed as frozen** (above). Tom's call was to amend it post-hoc, to the
   windows-only Richardson step, which passes at 3.78e-8 (job 22043293). The frozen FAIL
   stays in this record.

## Files

- `pool_gradient.jl`: the driver, with stages `data | serial | threaded`. The checks are
  frozen in its header.
- `pool_gradient.sh`: the Slurm launcher, with modes `data | serial | threaded | all |
  fd_diag`.
- `check_pool_gradient.jl`: the same checks on a 3-gene toy, for the login node.
- `fd_diagnose.jl`: the diagnosis of check (a), jobs 22009007 and 22043293, and the
  amended check (a).
- `results/run1/`: jobs 22002727–22002729 at 059b0be, and 22009007 at ecfab1f.
- `results/serial-rerun/`: job 22009008 at ecfab1f. The driver is unchanged from 059b0be;
  ecfab1f adds only `fd_diagnose.jl` and the launcher mode. Its `data.jls` is a symlink,
  made by hand, to run1's.
- `results/fix/`: jobs 22043293 (fd_diag) and 22043294 (threaded) at ed3677b, after PR
  #221's review. Its `data.jls` and `pg_serial.jls` are symlinks, made by hand, to run1's
  (jobs 22002727 and 22002728).

| run | jobs | commit | nodes |
|---|---|---|---|
| smoke (SMOKE=1, plumbing only) | 22000759–22000761 | 059b0be | gina10 (data) |
| data, serial, threaded | 22002727, 22002728, 22002729 | 059b0be | gina11, dave301, dave128 |
| check (a) diagnosis | 22009007 | ecfab1f | dave128 |
| serial rerun (the run of record for serial seconds) | 22009008 | ecfab1f | dave301 |
| check (a) diagnosis with the cap key; threaded rerun | 22043293, 22043294 | ed3677b | dave102, dave26 |

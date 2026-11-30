# KIM-228: why check (a) failed at (ATP, 53) in job 22002728

Commit `ecfab1f`, job 22009007, on dave128 (AMD EPYC 7543 32-Core Processor), 16 threads. SMOKE = false. The reading rules are in `fd_diagnose.jl`'s header, written before this job ran. Check (a) as frozen stays FAIL (job 22002728); nothing here changes it.

The pool gradient here equals job 22002728's bit for bit: true.

## (i) and (ii): signed relative error of D(h) against AD

Full: ℓ's differences summed gene by gene, as in check (a). Windows: only the windows that read k[:, j].

| pool | switch | h / P | full | windows | full = job 22002728's D(h) |
|---|---|---|---|---|---|
| M_atp_c | 1 | 1e-02 | -1.21e-05 | -1.21e-05 |  |
| M_atp_c | 1 | 3e-03 | -1.10e-06 | -1.09e-06 |  |
| M_atp_c | 1 | 1e-03 | -1.12e-07 | -1.39e-07 |  |
| M_atp_c | 1 | 3e-04 | +3.43e-07 | +3.35e-07 |  |
| M_atp_c | 1 | 1e-04 | +3.97e-08 | +8.33e-07 | true |
| M_atp_c | 1 | 3e-05 | -9.20e-07 | -1.93e-06 |  |
| M_atp_c | 1 | 1e-05 | +8.17e-06 | +6.74e-06 |  |
| M_gtp_c | 13 | 1e-02 | +9.97e-04 | +9.97e-04 |  |
| M_gtp_c | 13 | 3e-03 | +8.97e-05 | +8.97e-05 |  |
| M_gtp_c | 13 | 1e-03 | +9.96e-06 | +1.00e-05 |  |
| M_gtp_c | 13 | 3e-04 | +7.98e-07 | +9.36e-07 |  |
| M_gtp_c | 13 | 1e-04 | +7.52e-07 | +9.68e-07 | true |
| M_gtp_c | 13 | 3e-05 | -2.56e-07 | -4.15e-07 |  |
| M_gtp_c | 13 | 1e-05 | -1.60e-06 | +3.71e-06 |  |
| M_ctp_c | 27 | 1e-02 | +5.33e-05 | +5.33e-05 |  |
| M_ctp_c | 27 | 3e-03 | +4.80e-06 | +4.78e-06 |  |
| M_ctp_c | 27 | 1e-03 | +5.64e-07 | +5.55e-07 |  |
| M_ctp_c | 27 | 3e-04 | +2.08e-07 | +4.19e-08 |  |
| M_ctp_c | 27 | 1e-04 | +3.43e-07 | +3.11e-07 | true |
| M_ctp_c | 27 | 3e-05 | +4.51e-07 | -5.17e-07 |  |
| M_ctp_c | 27 | 1e-05 | +7.08e-06 | +3.43e-07 |  |
| M_utp_c | 40 | 1e-02 | -4.54e-05 | -4.54e-05 |  |
| M_utp_c | 40 | 3e-03 | -4.08e-06 | -4.09e-06 |  |
| M_utp_c | 40 | 1e-03 | -4.52e-07 | -4.83e-07 |  |
| M_utp_c | 40 | 3e-04 | -2.71e-07 | -2.31e-07 |  |
| M_utp_c | 40 | 1e-04 | -3.90e-07 | -1.41e-07 | true |
| M_utp_c | 40 | 3e-05 | -1.67e-06 | +7.17e-07 |  |
| M_utp_c | 40 | 1e-05 | -2.54e-07 | -1.61e-06 |  |
| M_atp_c | 53 | 1e-02 | -9.06e-05 | -9.06e-05 |  |
| M_atp_c | 53 | 3e-03 | -8.10e-06 | -8.14e-06 |  |
| M_atp_c | 53 | 1e-03 | -1.48e-06 | -9.04e-07 |  |
| M_atp_c | 53 | 3e-04 | -2.09e-06 | -8.20e-08 |  |
| M_atp_c | 53 | 1e-04 | -7.56e-06 | +6.91e-08 | true |
| M_atp_c | 53 | 3e-05 | -1.35e-06 | -1.11e-06 |  |
| M_atp_c | 53 | 1e-05 | -4.88e-06 | -1.26e-06 |  |

## (iii): unit seeds through src's public call

| pool | switch | src, Dual width 5 | pool gradient | rel. diff |
|---|---|---|---|---|
| M_atp_c | 1 | -2.999283884482e-01 | -2.999283884482e-01 | 4.35e-14 |
| M_gtp_c | 13 | 3.582143688728e+00 | 3.582143688728e+00 | 1.13e-13 |
| M_ctp_c | 27 | -1.497273317726e+00 | -1.497273317726e+00 | 3.26e-14 |
| M_utp_c | 40 | -4.162302301997e-01 | -4.162302301997e-01 | 2.31e-14 |
| M_atp_c | 53 | -7.686713860042e-02 | -7.686713860042e-02 | 1.62e-15 |

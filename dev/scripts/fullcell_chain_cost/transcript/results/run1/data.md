# KIM-185 item 1: synthetic transcripts for the full model's genes

Commit `059b0be`, job 22002727, on gina11 (AMD EPYC 7543 32-Core Processor), Julia 1.10.5. SMOKE = false.

- **Counts `y`:** 200 cells × 455 genes × 52 windows (`200×455×52 Array{Int64, 3}`), saves every 60 s from 60.0 to 3120.0 s. Initial counts `y0`: 455 genes, shared by every cell.
- **Rates `k`:** 455 × 53 (genes × windows + 1); death rates `μ`: 455.
- **Free coordinates:** 455 log promoter strengths + log krnadeg = 456.
- **Truth:** log S drawn from Normal(log S_ref, log 2), seed 18500001; krnadeg = 4.26926 (KIM-92's truth). S / S_ref: median 0.986.
- **Gene lengths:** median 852.0, range 114–5388 nt.
- **S_ref:** median 0.617, range 0.0556–7.53.
- **Birth rate k (truth):** median 0.000658 /s, range 1.02e-05–0.0602. Counts: mean 0.309, max 17; y0 mean 0.295, max 5.
- **Caps** over genes × cells: min 20.0, median 50.0, 90% 87.0, 99% 140.0, max 172.0.
- **Death rate:** the reduced model's law, krnadeg / len. The full model's own first-order mRNA degradation constant over it: median 0.821, range 0.821–0.821 (reported, not used).
- **Check 1:** the 17 reduced genes in the full model's tables have the extract's lengths and base counts, and S_ref matches ptn_count/180 to a max relative difference of 1.15e-11.
- **Check 2:** a single-gene `CoreATranscription`'s `rate_constants` reproduces the 17-gene plug-in rebuild at KIM-92's truth to a max relative difference of 0.00e+00.
- **Tables:** syn3a-ensemble commit `2075809cbb825140cb31a7bec8bc3529770c8e13`; sha256 `reactions.csv` 63fbeca180fe8bdebec646df0ddbffb0149958fc2ff9fc3e6ec8803cd24c6aaf, `species.csv` c1acb80878e8a500a86e0e1d9e195a491b46a01c337788c0a6554df19cbe6ec9.

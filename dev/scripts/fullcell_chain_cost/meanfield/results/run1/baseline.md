# KIM-227 `baseline`

- job 21911127 on dave2, AMD EPYC 7543 32-Core Processor; Julia 1.11.9; LinearSolve 3.87.0
- InferCell 44959e1d59729728a991445db296fd2be4628a27; syn3a-ensemble 2075809cbb825140cb31a7bec8bc3529770c8e13 (data/model unmodified)
- threads 1, BLAS threads 1, GC threads 1
- KIM-195's model and objective (route_cost_meanfield.jl, included unchanged); window 0–3150.0 s in minute segments; Rodas5P, KLUFactorization (primal), DualSparseKLU (dual)

Blocks from KIM-195's ranking (run2/ranking.jls); recomputed here, its top 40 equal to KIM-195's: true.

| block | B | KIM-195 gradient, median (s) | repeats (s) | this loop, median (s) | repeats (s) | job 21842557 median (s) | steps per pass: KIM-195 / this loop / job 21842557 | loop gradient == KIM-195's | vs job 21842557, max\|Δ\|/max\|g\| | primal at θ* |
|---|---|---|---|---|---|---|---|---|---|---|
| GE | 20 | 305.416 | 304.717, 305.416, 306.908 | 303.852 | 303.852, 1819.863, 303.558 | 358.796 | [14296, 14187] / [14296, 14187] / [14296, 14187] | true | 4.01e-09 | 22.945 s, steps 16487 (rejected 1155), f 132002, J 15332, W 16487, solves 131896 |
| MET | 20 | 360.239 | 360.343, 360.239, 358.269 | 357.704 | 357.704, 356.615, 357.976 | 426.150 | [17129, 16798] / [17129, 16798] / [17129, 16798] | true | 5.80e-14 | 21.217 s, steps 15823 (rejected 1088), f 126690, J 14735, W 15823, solves 126584 |

One pass at each width (this loop, the first `width` parameters, one repeat):

| block | width | seconds | stats |
|---|---|---|---|
| GE | 1 | 36.941 | steps 15236 (rejected 1148), f 121994, J 14088, W 15236, solves 121888 |
| GE | 2 | 43.783 | steps 14547 (rejected 1129), f 116482, J 13418, W 14547, solves 116376 |
| GE | 5 | 71.758 | steps 14097 (rejected 1194), f 112882, J 12903, W 14097, solves 112776 |
| GE | 10 | 149.723 | steps 14296 (rejected 1244), f 114474, J 13052, W 14296, solves 114368 |
| MET | 1 | 46.288 | steps 19059 (rejected 1283), f 152578, J 17776, W 19059, solves 152472 |
| MET | 2 | 56.555 | steps 18818 (rejected 1286), f 150650, J 17532, W 18818, solves 150544 |
| MET | 5 | 91.013 | steps 17623 (rejected 1314), f 141090, J 16309, W 17623, solves 140984 |
| MET | 10 | 181.323 | steps 17129 (rejected 1293), f 137138, J 15836, W 17129, solves 137032 |

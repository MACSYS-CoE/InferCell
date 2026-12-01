# KIM-231 against KIM-186's collapse-share ranking (default width)

KIM-186's ranking is binned first-order S of the collapse share over all 1,000 draws (`fullcell_variance/results/rule.md`); this one is |beta| of an L1 logistic on the viable flag. The estimators differ, so an overlap does not separate a different outcome from a different estimator. Chance overlap of two random top-k lists of 838 is k²/838.

| k | L1 top k (nonzero) | overlap | chance | shared constants |
|---|---|---|---|---|
| 4 | 4 | 2 | 0.02 | FBA.kcatF, URIabc.kcatF |
| 10 | 10 | 4 | 0.12 | FBA.kcatF, URIabc.kcatF, translation_rate_restart.py:riboKcat, RNDR1.kcatF |
| 50 | 50 | 5 | 2.98 | FBA.kcatF, URIabc.kcatF, GLCpts3.Const1, translation_rate_restart.py:riboKcat, RNDR1.kcatF |

Doubling time's block (6 constants, KIM-186): 3 selected in the all-draws fit at the default width: FBA.kcatF (rank 1), MinCell_restart.py:rnaPolKcat (rank 63), translation_rate_restart.py:riboKcat (rank 3)

# KIM-234 `factor`

- commit `3a8377b9d880c4e831df903e2c8bc837b71170cf`; job 24583629 on dave14
- Julia 1.11.9, OrdinaryDiffEq 7.8.1, LinearSolve 5.18.2, ForwardDiff 1.4.6
- threads 17, GC threads 9

(g): KIM-185's stand-in factor (200 cells, 455 genes, 52 windows) at its own pools. Criteria (fixed before any number): value against KIM-185's density to 1.0e-11; ∂ℓ/∂k and ∂ℓ/∂P against KIM-228's pool_gradient.jl and its archived tsv to 1.0e-10·max|ref|; 16 workers bitwise equal to 1.

- value -1556729.128587, plus KIM-185's log_prior -469.753937, against its density -1557198.882524: 2.10e-13 relative (amended post hoc after job 24581061, which left the prior out)
- value against KIM-228's pool_gradient value: 0.00e+00 relative
- ∂ℓ/∂k against KIM-228's: 0.00e+00; ∂ℓ/∂P against KIM-228's: 0.00e+00; against `dev/scripts/fullcell_chain_cost/transcript/results/run1/pool_gradient.tsv`: 2.31e-15
- 16 workers equal 1 worker bit for bit: true
- seconds: src 1 worker 15.48, 16 workers 2.28 (again 2.17); KIM-228's pool_gradient on 16 workers 2.66

**PASS**

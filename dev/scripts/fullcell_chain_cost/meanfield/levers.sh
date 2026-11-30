#!/bin/bash
# KIM-227: submit the mean-field levers (levers.jl), from a detached worktree at a
# pushed commit.
#   dev/scripts/fullcell_chain_cost/meanfield/levers.sh <outdir> [what]
# what (a group of stages) = baseline (default) | reference | where | tol | procs | adjoint_a6
#        (item 8: time_adjoint_a6_GE, _MET, _BOTH) | a lever (colour, vnorm, colour_vnorm, adjoint): the
#        stages, after a precompile job. reference is two jobs, GE and MET, each with its
#        ten tight passes on ten threads. A lever L is check_L (3 threads, one a block),
#        and time_L_GE, _MET and _BOTH after it. tol is one job per lever, block (GE,
#        MET) and tolerance pair k (TOLS in levers.jl, k = 1..9; TOL_KS to choose, default 1..8; TOL_MEM for memory, 32G for k = 9); the levers are LEVERS in
#        the environment (default "none", this loop at its defaults). procs is one job
#        per lever and block (GE, MET, BOTH), each a master and 40 worker processes
#        (procs.jl; 10 under SMOKE): np+1 cpus, one thread each, 5 GB a worker.
# SMOKE=1 in the environment: a plumbing pass (300 s window, 2 repeats).
# Julia 1.11.9, KIM-195's environment (dev/scripts/fullcell_route_cost), unchanged.
# Job ids go to <outdir>/jobs.tsv, logs to <outdir>/logs.
set -euo pipefail
outdir=$(realpath -m "$1")
what=${2:-baseline}
case $what in baseline|reference|where|colour|vnorm|colour_vnorm|adjoint|adjoint_a6|tol|procs) ;; *) echo "unknown: $what" >&2; exit 1 ;; esac
cd "$(dirname "$(realpath "$0")")/../../../.."
source dev/scripts/launcher_guard.sh
smoke=${SMOKE:-0}
env=dev/scripts/fullcell_route_cost
script=dev/scripts/fullcell_chain_cost/meanfield/levers.jl
if [ "$smoke" = 1 ]; then t=02:00:00; else t=48:00:00; fi
jl='export PATH=/fred/oz022/tkimpson/julia-1.11.9/bin:$PATH; export JULIA_PKG_OFFLINE=true; julia --project='"$env"
ex="--export=ALL,SMOKE=$smoke,OPENBLAS_NUM_THREADS=1"
pre=$(sub "$ex" --cpus-per-task=1 --mem=16G --time=01:00:00 --job-name=kim227_pre \
          --wrap "$jl -e 'using OrdinaryDiffEq, LinearSolve, SparseArrays, ForwardDiff, SciMLBase; include(\"$env/model.jl\"); load_model()'")
record precompile "$pre"
job() {   # $1 stage, $2 cpus, $3 extra dependency (afterok), $4 memory (default 16G)
    local id cpus=$2 wrap mem=${4:-16G}
    if [ "$cpus" -gt 1 ] && [[ $1 != procs_* ]]; then   # procs_: the cpus are its worker processes
        wrap="$jl --threads=$cpus --gcthreads=$cpus,1 $script $1 $outdir"
    else
        wrap="$jl $script $1 $outdir"
    fi
    id=$(sub "$ex" --dependency=afterok:$pre${3:+:$3} --cpus-per-task=$cpus --mem=$mem --time=$t \
             --job-name=kim227_$1 --wrap "$wrap")
    record "$1" "$id"
    echo "$id"
}
case $what in
baseline) job baseline 1 >/dev/null ;;
where) job where 1 >/dev/null ;;
reference) job reference_GE 10 >/dev/null; job reference_MET 10 >/dev/null ;;
procs) np=$([ "$smoke" = 1 ] && echo 10 || echo 40)
       for L in ${LEVERS:-none}; do for p in GE MET BOTH; do
         job procs_${L}_$p $((np + 1)) "" $((np * 5 + 16))G >/dev/null; done; done ;;
adjoint_a6) for p in GE MET BOTH; do job time_adjoint_a6_$p 1 >/dev/null; done ;;
tol) for L in ${LEVERS:-none}; do for p in GE MET; do for k in ${TOL_KS:-1 2 3 4 5 6 7 8}; do
         job tol_${L}_${p}_$k 1 "" ${TOL_MEM:-16G} >/dev/null; done; done; done ;;
*) cid=$(job check_$what 3)
   for p in GE MET BOTH; do job time_${what}_$p 1 "$cid" >/dev/null; done ;;
esac
echo "submitted $what at $(git rev-parse --short HEAD), SMOKE=$smoke:"
cat "$outdir/jobs.tsv"

#!/bin/bash
# KIM-194: submit the composite gradient's stages (combined.jl), from a detached worktree
# at a pushed commit.
#   dev/scripts/fullcell_chain_cost/combined/combined.sh <outdir> [what]
# what = all (default: precompile, then check, then time and cells after check passes)
#        | check | time | cells | factor (each after a precompile job)
#   precompile  one cpu: loads both sides, KIM-185's data.jls and KIM-195's model
#   check       17 threads (the factor on 16 workers): checks (a)–(d)
#   time        one whole milan node (all 64 cores reserved), 17 threads
#   cells       one whole milan node (all 64 cores reserved), 17 threads
#   factor      one whole milan node (all 64 cores reserved), 17 threads (post hoc)
# SMOKE=1 in the environment: a plumbing pass (300 s window, 3 cells, 12 genes).
# Julia 1.11.9 and this directory's environment. The depot's first entry is on /fred
# (JULIA_DEPOT_PATH, default /fred/oz022/tkimpson/julia-depot-kim194), since the home
# quota was full on 2026-12-03 (job 22223141: "Disk quota exceeded" in precompile); the
# package sources come from ~/.julia, named after it (an empty trailing entry would
# expand to the defaults without the user depot: job 22223345, "ForwardDiff ... is
# required but does not seem to be installed").
# Job ids go to <outdir>/jobs.tsv, logs to <outdir>/logs.
set -euo pipefail
outdir=$(realpath -m "$1")
what=${2:-all}
case $what in all|check|time|cells|factor) ;; *) echo "unknown: $what" >&2; exit 1 ;; esac
cd "$(dirname "$(realpath "$0")")/../../../.."
source dev/scripts/launcher_guard.sh
smoke=${SMOKE:-0}
depot=${KIM194_DEPOT:-/fred/oz022/tkimpson/julia-depot-kim194}
mkdir -p "$depot"
env=dev/scripts/fullcell_chain_cost/combined
script=$env/combined.jl
if [ "$smoke" = 1 ]; then t=04:00:00; tt=04:00:00; else t=24:00:00; tt=12:00:00; fi
jl='export PATH=/fred/oz022/tkimpson/julia-1.11.9/bin:$PATH; export JULIA_DEPOT_PATH='"$depot:$HOME/.julia:"' ; export JULIA_PKG_OFFLINE=true; julia --project='"$env"
ex="--export=ALL,SMOKE=$smoke,OPENBLAS_NUM_THREADS=1"
pre=$(sub "$ex" --cpus-per-task=1 --mem=24G --time=02:00:00 --job-name=kim194_pre \
          --wrap "$jl -e 'include(\"$script\"); MF.load_model(); println(\"precompiled\")'")
record precompile "$pre"
th='--threads=17 --gcthreads=8,1'
check() {
    local id
    id=$(sub "$ex" --dependency=afterok:$pre --cpus-per-task=17 --mem=48G --time=$t --job-name=kim194_check \
             --wrap "$jl $th $script check $outdir")
    record check "$id"; echo "$id"
}
whole() {   # $1 stage, $2 extra dependency
    local id
    id=$(sub "$ex" --dependency=afterok:$pre${2:+:$2} --cpus-per-task=64 --mem=240G --time=$tt --job-name=kim194_$1 \
             --wrap "$jl $th $script $1 $outdir")
    record "$1" "$id"; echo "$id"
}
case $what in
all) cid=$(check); whole time "$cid" >/dev/null; whole cells "$cid" >/dev/null ;;
check) check >/dev/null ;;
time|cells|factor) whole "$what" >/dev/null ;;
esac
echo "submitted $what at $(git rev-parse --short HEAD), SMOKE=$smoke:"
cat "$outdir/jobs.tsv"

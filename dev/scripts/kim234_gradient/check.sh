#!/bin/bash
# KIM-234: submit check.jl's stages from a detached worktree at a pushed commit.
#   dev/scripts/kim234_gradient/check.sh <outdir> [what]
# what = checks (default: precompile, then dual, fd, devcmp and factor; time after all
#        four pass) | dual | fd | devcmp | factor | time (each after a precompile job)
#   precompile  one cpu: loads InferCell on main's stack
#   dual        3 threads (two dual passes side by side)
#   fd          17 threads (the central differences, one solve each)
#   fddiag      11 threads (post hoc: (e2)'s failed row at five steps)
#   devcmp      1 thread (KIM-227's script and src's VJP, one after the other)
#   factor      17 threads (16 workers)
#   time        one whole milan node (all 64 cores reserved), --threads=17 --gcthreads=8,1
# SMOKE=1 in the environment: a plumbing pass (see check.jl's header).
# Julia 1.11.9 and the repo's environment (test/julia_env.sh). Job ids go to
# <outdir>/jobs.tsv, logs to <outdir>/logs.
set -euo pipefail
outdir=$(realpath -m "$1")
what=${2:-checks}
case $what in checks|dual|fd|fddiag|devcmp|factor|time) ;; *) echo "unknown: $what" >&2; exit 1 ;; esac
cd "$(dirname "$(realpath "$0")")/../../.."
source dev/scripts/launcher_guard.sh
smoke=${SMOKE:-0}
script=dev/scripts/kim234_gradient/check.jl
if [ "$smoke" = 1 ]; then t=04:00:00; else t=24:00:00; fi
jl=$run
ex="--export=ALL,SMOKE=$smoke,OPENBLAS_NUM_THREADS=1"
pre=$(sub "$ex" --cpus-per-task=1 --mem=24G --time=02:00:00 --job-name=kim234_pre \
          --wrap "$jl -e 'using InferCell; println(\"precompiled\")'")
record precompile "$pre"
stage() {   # $1 stage, $2 cpus, $3 threads, $4 mem, $5 extra dependency
    local id
    id=$(sub "$ex" --dependency=afterok:$pre${5:+:$5} --cpus-per-task=$2 --mem=$4 --time=$t --job-name=kim234_$1 \
             --wrap "$jl --threads=$3 --gcthreads=$(( $3 > 1 ? $3 / 2 : 1 )),1 $script $1 $outdir")
    record "$1" "$id"; echo "$id"
}
whole() {   # $1 extra dependency
    local id
    id=$(sub "$ex" --dependency=afterok:$pre${1:+:$1} --cpus-per-task=64 --mem=240G --time=$t --job-name=kim234_time \
             --wrap "$jl --threads=17 --gcthreads=8,1 $script time $outdir")
    record time "$id"; echo "$id"
}
case $what in
checks)
    a=$(stage dual 3 3 32G); b=$(stage fd 17 17 96G); c=$(stage devcmp 1 1 24G); d=$(stage factor 17 17 48G)
    whole "$a:$b:$c:$d" >/dev/null ;;
dual) stage dual 3 3 32G >/dev/null ;;
fd) stage fd 17 17 96G >/dev/null ;;
fddiag) stage fddiag 11 11 64G >/dev/null ;;
devcmp) stage devcmp 1 1 24G >/dev/null ;;
factor) stage factor 17 17 48G >/dev/null ;;
time) whole >/dev/null ;;
esac
echo "submitted $what at $(git rev-parse --short HEAD), SMOKE=$smoke:"
cat "$outdir/jobs.tsv"

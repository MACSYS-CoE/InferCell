#!/bin/bash
# KIM-245: submit one stage of check.jl as one Slurm job, from this tree at a pushed
# commit, on milan's Zen3 nodes, on Julia 1.11.9 (test/julia_env.sh):
#
#   dev/scripts/m13_exact_check/launch.sh <outdir> <name> <cpus> <time> <mem> <stage> [args...]
#
# Runs `julia --project --threads=<cpus> dev/scripts/m13_exact_check/check.jl <stage>
# [args...] <outdir>` in this tree's root, so the script and the project are one tree.
# The job id and this tree's commit go to <outdir>/jobs.tsv under <name> (a chain
# resumed after an amendment commit runs at the new commit, so the commit is per
# job), logs to <outdir>/logs. Submit from a detached worktree at a pushed commit
# outside the run's outdir: a dependent job reads check.jl when it starts.
# KIM245_DEPEND=<afterok list, colon-separated> holds the job until those finish
# cleanly. dev/scripts/launcher_guard.sh refuses an outdir inside a worktree, a dirty
# tree and an unpushed HEAD. Prints the job id.
set -euo pipefail
outdir=$(realpath -m "$1"); name=$2; cpus=$3; time=$4; mem=$5; shift 5
cd "$(dirname "$0")/../../.."
source dev/scripts/launcher_guard.sh
head=$(git rev-parse HEAD)
job=$(sub --job-name="kim245_$name" --cpus-per-task="$cpus" --mem="$mem" --time="$time" \
      ${KIM245_DEPEND:+--dependency=afterok:$KIM245_DEPEND} \
      --wrap "echo commit $head host \$(hostname); $run --threads=$cpus dev/scripts/m13_exact_check/check.jl $* $outdir")
record "$name" "$job	$head"
echo "$job"

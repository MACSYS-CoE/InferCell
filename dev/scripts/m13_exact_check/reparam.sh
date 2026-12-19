#!/bin/bash
# KIM-245, exploratory: submit one stage of reparam.jl as one Slurm job, from this tree
# at a pushed commit, as launch.sh does for check.jl:
#
#   dev/scripts/m13_exact_check/reparam.sh <dest> <name> <cpus> <time> <mem> <stage> [args...]
#
# Runs `julia --project --threads=<cpus> dev/scripts/m13_exact_check/reparam.jl <stage>
# [args...] <dest>`. Job ids and the commit go to <dest>/jobs.tsv, logs to <dest>/logs.
# REPARAM_DEPEND=<afterok list, colon-separated> holds the job until those finish.
set -euo pipefail
outdir=$(realpath -m "$1"); name=$2; cpus=$3; time=$4; mem=$5; shift 5
cd "$(dirname "$0")/../../.."
source dev/scripts/launcher_guard.sh
head=$(git rev-parse HEAD)
job=$(sub --job-name="kim245_rp_$name" --cpus-per-task="$cpus" --mem="$mem" --time="$time" \
      ${REPARAM_DEPEND:+--dependency=afterok:$REPARAM_DEPEND} \
      --wrap "echo commit $head host \$(hostname); $run --threads=$cpus dev/scripts/m13_exact_check/reparam.jl $* $outdir")
record "$name" "$job	$head"
echo "$job"

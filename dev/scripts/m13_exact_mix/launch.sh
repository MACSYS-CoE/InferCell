#!/bin/bash
# KIM-265: submit one of this directory's runs, from a clean tree at a pushed commit.
#
#   dev/scripts/m13_exact_mix/launch.sh <outdir> <project> <threads> <time> <mem> <name> <script> [args...]
#
# Runs `julia --project=<project> --threads=<threads> <script> args...` as one Slurm
# job on milan's Zen3 nodes, logging to <outdir>/logs. <script> is read from this
# tree, so it must be a path under dev/scripts/m13_exact_mix/; <project> is the tree
# whose src runs, a detached worktree at a pushed commit. The job id goes to
# <outdir>/jobs.tsv with this tree's HEAD and the project's. The job runs on this
# tree's stack (test/julia_env.sh, Julia 1.11.9; launcher_guard.sh's `run`).
set -euo pipefail
outdir=$(realpath -m "$1"); project=$(realpath "$2"); threads=$3; time=$4; mem=$5; name=$6
script=$(realpath "$7"); shift 7
cd "$(dirname "$0")/../../.."
source dev/scripts/launcher_guard.sh
case "$script" in "$(pwd)"/dev/scripts/m13_exact_mix/*) ;; *)
    echo "the script must be under this tree's dev/scripts/m13_exact_mix/" >&2; exit 1;; esac
head=$(git rev-parse --short HEAD)
phead=$(git -C "$project" rev-parse --short HEAD)
job=$(sub --job-name="$name" --cpus-per-task="$threads" --mem="$mem" --time="$time" \
      --wrap "echo script tree $head project $project at $phead; $run=$project --threads=$threads $script $*")
record "$name" "$job	script@$head	project@$phead"
echo "$job"

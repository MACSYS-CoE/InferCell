#!/bin/bash
# KIM-242: submit one of this directory's runs, from a clean tree at a pushed commit.
#
#   dev/scripts/m13_exact/launch.sh <outdir> <project> <threads> <time> <mem> <name> <script> [args...]
#
# Runs `julia --project=<project> --threads=<threads> <script> args...` as one Slurm
# job on milan's Zen3 nodes, logging to <outdir>/logs. <script> is read from this
# tree, so it must be a path under dev/scripts/m13_exact/; <project> is the tree
# whose src runs, which for step 0's baseline is a detached worktree at main's
# commit. The job id goes to <outdir>/jobs.tsv with this tree's HEAD and the
# project's.
#
# Examples (step 0, then item 3):
#   launch.sh $RUN $RUN/wt-3776257 5 03:00:00 16G m0base dev/scripts/m13_exact/m0_sweeps.jl run $RUN/m0_base.jls
#   launch.sh $RUN $RUN/wt-<sha>   5 03:00:00 16G m0item3 dev/scripts/m13_exact/m0_sweeps.jl run $RUN/m0_item3.jls
set -euo pipefail
outdir=$(realpath -m "$1"); project=$(realpath "$2"); threads=$3; time=$4; mem=$5; name=$6
script=$(realpath "$7"); shift 7
cd "$(dirname "$0")/../../.."
source dev/scripts/launcher_guard.sh
case "$script" in "$(pwd)"/dev/scripts/m13_exact/*) ;; *)
    echo "the script must be under this tree's dev/scripts/m13_exact/" >&2; exit 1;; esac
head=$(git rev-parse --short HEAD)
phead=$(git -C "$project" rev-parse --short HEAD)
# A private depot first: the shared one's caches still serve every dependency, and
# InferCell compiles here, so a job does not wait on another session's compile lock.
depot="${KIM242_DEPOT:-$outdir/depot-slurm}"
mkdir -p "$depot"
env="export EBROOTJULIA=/apps/modules/software/Julia/1.10.5; export PATH=\"\$EBROOTJULIA/bin:\$PATH\"; export JULIA_PKG_OFFLINE=1; export JULIA_DEPOT_PATH=\"$depot:\$HOME/.julia:\""
job=$(sub --job-name="$name" --cpus-per-task="$threads" --mem="$mem" --time="$time" \
      --wrap "$env; echo script tree $head project $project at $phead; $run=$project --threads=$threads $script $*")
record "$name" "$job	script@$head	project@$phead"
echo "$job"

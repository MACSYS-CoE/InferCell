#!/bin/bash
# KIM-237: submits check.slurm (the event-stream check) on KIM-235's node set, the EPYC
# 7543 nodes. From the worktree root at a pushed commit:
#
#   dev/scripts/ssa_vendor_check/launch.sh <outdir>
#
# dev/scripts/launcher_guard.sh refuses an outdir inside a worktree, a dirty tree and an
# unpushed HEAD, and makes <outdir>/logs. The job id goes to <outdir>/jobs.tsv, the
# commit to <outdir>/COMMIT. Item 1's check needs no job: run diff_upstream.sh.
set -euo pipefail
outdir=$(realpath -m "$1")
for f in jobs.tsv COMMIT; do
    [ ! -e "$outdir/$f" ] || { echo "$outdir already holds $f from another run; use a new outdir" >&2; exit 1; }
done
source "$(dirname "$0")/../launcher_guard.sh"
# As KIM-235's spike.sh: the gina nodes are excluded as well, leaving the EPYC 7543 nodes.
X="gina[1-18,301-305],$excluded"
git rev-parse HEAD >> "$outdir/COMMIT"
id=$(sbatch --parsable --partition=milan --exclude="$X" --ntasks=1 --cpus-per-task=1 --mem=16G \
            --time=01:30:00 --output="$outdir/logs/%x_%j.log" --export=ALL,OUT="$outdir" \
            dev/scripts/ssa_vendor_check/check.slurm)
record event_stream "$id"
cat "$outdir/jobs.tsv"

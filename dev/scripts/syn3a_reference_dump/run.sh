#!/bin/bash
# KIM-233: submit the references the whole-cell mean field's tests read, from the
# worktree root at a pushed commit, on milan's Zen3 nodes:
#
#   dev/scripts/syn3a_reference_dump/run.sh <outdir>
#
# Three jobs, each one CPU, independent:
#   root     one_minute_kim195.jl in InferCell's root environment (Julia 1.11.9, its
#            depot): the one-minute fixture item 1 gates at 1e-10 relative;
#   pinned   the same in dev/scripts/fullcell_route_cost's own environment and the
#            default depot, as route_cost_meanfield.sh ran it: reported, not gated;
#   dump     reference_dump.jl in KIM-56's environment (SpeedyCell at the pin), with
#            the depot <outdir>/../depot stacked on KIM-183's: item 4's dumps.
# Outputs: <outdir>/one_minute_root.txt, <outdir>/one_minute_pinned.txt,
# <outdir>/dump/; job ids in <outdir>/jobs.tsv, logs in <outdir>/logs, the commit in
# <outdir>/COMMIT. dev/scripts/launcher_guard.sh refuses an outdir inside a worktree, a
# dirty tree and an unpushed HEAD.
set -euo pipefail
outdir=$(realpath -m "$1")
[ ! -e "$outdir/jobs.tsv" ] || { echo "$outdir already holds a run's jobs.tsv" >&2; exit 1; }
source "$(dirname "$0")/../launcher_guard.sh"
git rev-parse HEAD > "$outdir/COMMIT"
d=dev/scripts/syn3a_reference_dump
jl='export PATH=/fred/oz022/tkimpson/julia-1.11.9/bin:$PATH; export JULIA_PKG_OFFLINE=true OPENBLAS_NUM_THREADS=1;'
depot=$(dirname "$outdir")/depot
id=$(sub --cpus-per-task=1 --mem=16G --time=01:00:00 --job-name=kim233_root \
         --wrap "source test/julia_env.sh; OPENBLAS_NUM_THREADS=1 julia --project $d/one_minute_kim195.jl $outdir/one_minute_root.txt root")
record root "$id"
id=$(sub --cpus-per-task=1 --mem=16G --time=01:00:00 --job-name=kim233_pinned \
         --wrap "$jl unset JULIA_DEPOT_PATH; julia --project=dev/scripts/fullcell_route_cost $d/one_minute_kim195.jl $outdir/one_minute_pinned.txt pinned")
record pinned "$id"
id=$(sub --cpus-per-task=1 --mem=16G --time=01:00:00 --job-name=kim233_dump \
         --wrap "$jl export JULIA_DEPOT_PATH=$depot:/fred/oz022/tkimpson/infercell-kim183-2026-11-26/depot:/fred/oz022/tkimpson/julia_depot; julia --project=dev/scripts/fullcell_params_kim56 $d/reference_dump.jl $outdir/dump")
record dump "$id"
echo "submitted at $(git rev-parse --short HEAD):"
cat "$outdir/jobs.tsv"

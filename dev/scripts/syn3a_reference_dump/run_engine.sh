#!/bin/bash
# KIM-261: submit engine_dump.jl, the reference the native engine's component tests
# (test/syn3a/engine/test_syn3a_engine.jl) read, from the worktree root at a pushed
# commit, on milan's Zen3 nodes:
#
#   dev/scripts/syn3a_reference_dump/run_engine.sh <outdir>
#
# One job, one CPU: engine_dump.jl in KIM-56's environment (SpeedyCell at the pin), on
# KIM-183's depot, which holds the compiled SpeedyCell (KIM-233's depot comes first in
# the path, as in run.sh, but holds nothing this job uses). Outputs <outdir>/dump/engine_{defaults,theta}.txt;
# the job id in <outdir>/jobs.tsv, its log in <outdir>/logs, the commit in
# <outdir>/COMMIT. dev/scripts/launcher_guard.sh refuses an outdir inside a worktree, a
# dirty tree and an unpushed HEAD.
set -euo pipefail
outdir=$(realpath -m "$1")
[ ! -e "$outdir/jobs.tsv" ] || { echo "$outdir already holds a run's jobs.tsv" >&2; exit 1; }
source "$(dirname "$0")/../launcher_guard.sh"
git rev-parse HEAD > "$outdir/COMMIT"
d=dev/scripts/syn3a_reference_dump
jl='export PATH=/fred/oz022/tkimpson/julia-1.11.9/bin:$PATH; export JULIA_PKG_OFFLINE=true OPENBLAS_NUM_THREADS=1;'
depot=/fred/oz022/tkimpson/infercell-kim233-2026-12-05/depot:/fred/oz022/tkimpson/infercell-kim183-2026-11-26/depot:/fred/oz022/tkimpson/julia_depot
id=$(sub --cpus-per-task=1 --mem=16G --time=01:00:00 --job-name=kim261_dump \
         --wrap "$jl export JULIA_DEPOT_PATH=$depot; julia --project=dev/scripts/fullcell_params_kim56 $d/engine_dump.jl $outdir/dump")
record dump "$id"
echo "submitted at $(git rev-parse --short HEAD):"
cat "$outdir/jobs.tsv"

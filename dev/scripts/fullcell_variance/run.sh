#!/bin/bash
# KIM-186: submit one stage of the variance decomposition. Run it from the worktree
# root, at a pushed commit, in a clean detached worktree:
#
#   dev/scripts/fullcell_variance/run.sh <outdir> vd      # stage 1, draw-level only
#   dev/scripts/fullcell_variance/run.sh <outdir> pilot   # one case's spread (R=50, KIND=sparse or diffuse)
#   dev/scripts/fullcell_variance/run.sh <outdir> check   # prereg §5's gate
#   dev/scripts/fullcell_variance/run.sh <outdir> rule    # §4 on KIM-58's draws
#
# The stages run in this order, each after the last has been read; `rule` refuses to run
# unless the check's PASS is in <outdir>/results. The module map is the committed
# results/modules.tsv. dev/scripts/launcher_guard.sh refuses an outdir inside a worktree,
# a dirty tree and an unpushed HEAD, and makes <outdir>/logs. Every commit that submits
# is appended to <outdir>/COMMIT and every job id to <outdir>/jobs.tsv.
set -euo pipefail
outdir=$(realpath -m "$1"); stage=${2:?stage: vd, pilot, check or rule}
source "$(dirname "$0")/../launcher_guard.sh"
kim58=/fred/oz022/tkimpson/infercell-kim58-2026-11-29
res="$outdir/results"
here=dev/scripts/fullcell_variance
mkdir -p "$res"
cmp -s "$here/results/modules.tsv" "$res/modules.tsv" 2>/dev/null ||
    { [ ! -e "$res/modules.tsv" ] || { echo "$res/modules.tsv differs from the committed map" >&2; exit 1; }
      cp "$here/results/modules.tsv" "$res/"; }
git rev-parse HEAD >> "$outdir/COMMIT"
case $stage in
    vd)    id=$(sub --job-name=kim186-vd --mem=8G --time=02:00:00 \
                    --wrap="python3 -I $here/vd.py $kim58 $res") ;;
    pilot) id=$(sub --job-name=kim186-pilot --mem=8G --time=06:00:00 \
                    --wrap="$run $here/synthetic_check.jl $res pilot ${R:-50} ${KIND:-sparse}") ;;
    check) id=$(sub --job-name=kim186-check --mem=8G --time=04:00:00 \
                    --wrap="$run $here/synthetic_check.jl $res") ;;
    rule)  id=$(sub --job-name=kim186-rule --mem=16G --time=06:00:00 \
                    --wrap="$run $here/rule.jl $kim58 $res") ;;
    *) echo "unknown stage $stage" >&2; exit 1 ;;
esac
record "$stage" "$id"
echo "$stage $id"

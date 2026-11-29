#!/bin/bash
# KIM-58: progress of a prior-predictive run. Read-only; safe on the login node.
#
#   dev/scripts/fullcell_prior_predictive/progress.sh <outdir>
#
# Per width: tasks done (done_d*.txt), cell rows written so far, and the sacct states of
# each array job in <outdir>/jobs.tsv.
set -euo pipefail
outdir=$(realpath "$1")
[ -f "$outdir/jobs.tsv" ] || { echo "no jobs.tsv in $outdir" >&2; exit 1; }
set=$(awk 'NR == 1 { print $2 }' "$outdir/draws/meta.txt" 2>/dev/null || echo "?")
nd=$(awk 'NR == 1 { print $4 }' "$outdir/draws/meta.txt" 2>/dev/null || echo "?")
nc=$(awk 'NR == 1 { print $6 }' "$outdir/draws/meta.txt" 2>/dev/null || echo "?")
echo "set $set: $nd draws x $nc cells per width"
for w in half default double; do
    dir="$outdir/cells/$w"
    [ -d "$dir" ] || continue
    done_n=$(find "$dir" -name 'done_d*.txt' | wc -l)
    rows=$(find "$dir" -name 'cells_d*.csv' -exec tail -q -n +2 {} + 2>/dev/null | grep -c . || true)
    echo "$w: tasks done $done_n/$nd, cell rows $rows/$((nd * nc))"
done
while IFS=$'\t' read -r name id; do
    case "$name" in task_*|resume_*) ;; *) continue ;; esac
    echo "$name ($id):"
    sacct -n -X -j "$id" -o State%20 | sort | uniq -c | sed 's/^/   /'
done < "$outdir/jobs.tsv"

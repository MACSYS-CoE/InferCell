#!/bin/bash
# KIM-225: submit dev/scripts/corea_replicates_transcript_only/tx_only.jl, from a worktree
# at a pushed commit. The arms and the reading rule are frozen in README.md.
#
#   tx_only.sh <outdir> kim92            item 1: the cut arm on KIM-92's dataset, then kim92cmp
#   tx_only.sh <outdir> cut              the cut arm on 17200005 and 17200011, one array task each
#   SMOKE=1 tx_only.sh <outdir> smoke    3 MAP iterations of the cut arm on 17200005, then
#                                        kim92cmp's plumbing on a smoke cut fit of KIM-92's dataset
#
# Job ids are appended to <outdir>/jobs.tsv, and logs go to <outdir>/logs.
set -euo pipefail
outdir=$(realpath -m "$1")
what=${2:?say what to submit: kim92, cut or smoke}
source "$(dirname "$0")/../launcher_guard.sh"
smoke=${SMOKE:-0}
script=dev/scripts/corea_replicates_transcript_only/tx_only.jl
ex="--export=ALL,SMOKE=$smoke"
# KIM-178's fitted MAP took 4,558–5,322 s and its −H 1,866 s on 005 and 011 (fit.md,
# array 21770002); the transcript-only solve costs the same as the joint (KIM-116 item 2).
if [ "$smoke" = 1 ]; then t_cut=04:00:00; else t_cut=1-00:00:00; fi
case "$what" in smoke) [ "$smoke" = 1 ] || { echo "'smoke' needs SMOKE=1" >&2; exit 1; } ;;
                *) [ "$smoke" = 1 ] && { echo "SMOKE=1 is for 'smoke' only" >&2; exit 1; } ;; esac

pre=$(sub "$ex" --cpus-per-task=1 --mem=16G --time=01:00:00 --job-name=kim225_pre \
          --wrap "$run -e 'using InferCell'")
record precompile "$pre"
git rev-parse HEAD >> "$outdir/COMMIT"

case "$what" in
kim92)
    f=$(sub "$ex" --dependency=afterok:$pre --cpus-per-task=1 --mem=32G --time=$t_cut \
            --job-name=kim225_kim92_cut --wrap "$run $script fit $outdir kim92 cut")
    record kim92_cut "$f"
    record kim92cmp "$(sub "$ex" --dependency=afterok:$f --cpus-per-task=1 --mem=16G --time=01:00:00 \
                           --job-name=kim225_kim92cmp --wrap "$run $script kim92cmp $outdir")" ;;
cut)
    record cut "$(sub "$ex" --dependency=afterok:$pre --array=0-1 --cpus-per-task=1 --mem=32G \
                      --time=$t_cut --job-name=kim225_cut --output="$outdir/logs/%x_%A_%a.log" \
                      --wrap "$run $script fit $outdir \$((17200005 + 6 * SLURM_ARRAY_TASK_ID)) cut")" ;;
smoke)
    record smoke_cut "$(sub "$ex" --dependency=afterok:$pre --cpus-per-task=1 --mem=32G --time=$t_cut \
                            --job-name=kim225_smoke_cut --wrap "$run $script fit $outdir 17200005 cut")"
    f=$(sub "$ex" --dependency=afterok:$pre --cpus-per-task=1 --mem=32G --time=$t_cut \
            --job-name=kim225_smoke_kim92 --wrap "$run $script fit $outdir kim92 cut")
    record smoke_kim92_cut "$f"
    record smoke_kim92cmp "$(sub "$ex" --dependency=afterok:$f --cpus-per-task=1 --mem=16G \
                                 --time=01:00:00 --job-name=kim225_smoke_kim92cmp \
                                 --wrap "$run $script kim92cmp $outdir")" ;;
*) echo "unknown: $what" >&2; exit 1 ;;
esac
cat "$outdir/jobs.tsv"

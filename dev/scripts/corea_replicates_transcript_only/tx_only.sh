#!/bin/bash
# KIM-225: submit dev/scripts/corea_replicates_transcript_only/tx_only.jl, from a worktree
# at a pushed commit. The arms and the reading rule are frozen in README.md.
#
#   tx_only.sh <outdir> kim92            item 1: the cut arm on KIM-92's dataset, then kim92cmp
#   tx_only.sh <outdir> cut              the cut arm on 17200005 and 17200011, one array task each
#   tx_only.sh <outdir> rates            item 2's unit checks and the rates diagnostic, no fit
#   tx_only.sh <outdir> frozen           frozen_mf, ens_meanpool and ens_meanrate on KIM-92's dataset,
#                                        17200005 and 17200011: nine array tasks, after `rates` passes
#   tx_only.sh <outdir> read             the table and the reading rule, over what <outdir> holds
#   SMOKE=1 tx_only.sh <outdir> smoke    3 MAP iterations of the cut arm on 17200005, then
#                                        kim92cmp's plumbing on a smoke cut fit of KIM-92's dataset
#   SMOKE=1 tx_only.sh <outdir> smoke2   rates on KIM-92's dataset and 17200005, the three frozen
#                                        arms on 17200005 at 3 MAP iterations, then read
#
# Job ids are appended to <outdir>/jobs.tsv, and logs go to <outdir>/logs.
set -euo pipefail
outdir=$(realpath -m "$1")
what=${2:?say what to submit: kim92, cut, rates, frozen, read, smoke or smoke2}
source "$(dirname "$0")/../launcher_guard.sh"
smoke=${SMOKE:-0}
script=dev/scripts/corea_replicates_transcript_only/tx_only.jl
ex="--export=ALL,SMOKE=$smoke"
# KIM-178's fitted MAP took 4,558–5,322 s and its −H 1,866 s on 005 and 011 (fit.md,
# array 21770002); the transcript-only solve costs the same as the joint (KIM-116 item 2).
# The frozen arms solve nothing: KIM-116's plug-in gradient was 11.3 s (item 2). In the
# smokes the optimiser stopped within its 3 iterations on every arm, and each MAP passed the
# Newton check unpolished (arrays 21900107, 21904229). The cut's MAP took 6,815 s (KIM-92,
# 21900022) and 10,567 s (005, 21900021), and its −H 3,508 s. The limits cover that with room
# for three Newton steps. They are kept under a day: from 2026-11-29 a rolling drain holds
# milan's nodes, and jobs at 2–3 days sat in BadConstraints (21908760, 21908763, 21908766).
if [ "$smoke" = 1 ]; then t_cut=04:00:00; t_frz=04:00:00; else t_cut=20:00:00; t_frz=12:00:00; fi
case "$what" in smoke|smoke2) [ "$smoke" = 1 ] || { echo "'smoke' needs SMOKE=1" >&2; exit 1; } ;;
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
rates)
    record rates "$(sub "$ex" --dependency=afterok:$pre --cpus-per-task=1 --mem=32G --time=06:00:00 \
                        --job-name=kim225_rates --wrap "$run $script rates $outdir")" ;;
frozen)
    # Task i: dataset i ÷ 3 of (kim92, 17200005, 17200011), arm i mod 3 of the frozen three.
    r=$(sub "$ex" --dependency=afterok:$pre --cpus-per-task=1 --mem=32G --time=06:00:00 \
            --job-name=kim225_rates --wrap "$run $script rates $outdir")
    record rates "$r"
    record frozen "$(sub "$ex" --dependency=afterok:$r --array=0-8 --cpus-per-task=1 --mem=32G \
                         --time=$t_frz --job-name=kim225_frozen --output="$outdir/logs/%x_%A_%a.log" \
                         --wrap "ds=(kim92 17200005 17200011); arms=(frozen_mf ens_meanpool ens_meanrate); \
                                 $run $script fit $outdir \${ds[\$((SLURM_ARRAY_TASK_ID / 3))]} \${arms[\$((SLURM_ARRAY_TASK_ID % 3))]}")" ;;
read)
    record read "$(sub "$ex" --dependency=afterok:$pre --cpus-per-task=1 --mem=16G --time=01:00:00 \
                       --job-name=kim225_read --wrap "$run $script read $outdir")" ;;
smoke2)
    r=$(sub "$ex" --dependency=afterok:$pre --cpus-per-task=1 --mem=32G --time=04:00:00 \
            --job-name=kim225_smoke_rates --wrap "$run $script rates $outdir")
    record smoke_rates "$r"
    f=$(sub "$ex" --dependency=afterok:$r --array=0-2 --cpus-per-task=1 --mem=32G --time=$t_frz \
            --job-name=kim225_smoke_frozen --output="$outdir/logs/%x_%A_%a.log" \
            --wrap "arms=(frozen_mf ens_meanpool ens_meanrate); \
                    $run $script fit $outdir 17200005 \${arms[\$SLURM_ARRAY_TASK_ID]}")
    record smoke_frozen "$f"
    record smoke_read "$(sub "$ex" --dependency=afterany:$f --cpus-per-task=1 --mem=16G --time=01:00:00 \
                             --job-name=kim225_smoke_read --wrap "$run $script read $outdir")" ;;
*) echo "unknown: $what" >&2; exit 1 ;;
esac
cat "$outdir/jobs.tsv"

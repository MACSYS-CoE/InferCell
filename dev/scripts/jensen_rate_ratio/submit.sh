#!/bin/bash
# Submit KIM-225 Jensen rate-ratio R(θ_ref) free-pool validation on KIM-178's
# 10 reduced-model replicates (+ KIM-92) and optional cut_R arms (KIM-92, 005, 011).
#
# Usage:
#   bash dev/scripts/jensen_rate_ratio/submit.sh <outdir> <stage>
#   stage:
#     all      precompile -> decomp + joint_R (11 tasks) + cut_R (3 tasks) -> read
#     joint    precompile -> joint_R (11 tasks) -> read
#     cut      precompile -> cut_R (3 tasks) -> read
#     decomp   precompile -> decomp
#     read     precompile -> read
set -euo pipefail

outdir=$(realpath -m "$1")
what=${2:?say what to submit: all, joint, cut, decomp, or read}
smoke=${SMOKE:-0}

# Refuse output dir inside any git worktree.
case "$outdir/" in */.worktrees/*|*/.claude/worktrees/*)
    echo "outdir $outdir is inside a worktree" >&2; exit 1;; esac
while read -r wt; do
    case "$outdir/" in "$wt"/*) echo "outdir $outdir is inside worktree $wt" >&2; exit 1;; esac
done < <(git worktree list --porcelain | sed -n 's/^worktree //p')

mkdir -p "$outdir/logs"

feats=$(sinfo -h -N -o '%N %f')
excluded=$({ printf '%s\n' dave148 dave149 gina18
             awk '$2 ~ /(^|,)turin(,|$)/ { print $1 }' <<< "$feats"; } | sort -u | paste -sd, -)
nodes=(--partition=milan --exclude="$excluded")
sub() { sbatch --parsable "${nodes[@]}" --ntasks=1 --output="$outdir/logs/%x_%j.log" "$@"; }
record() { printf '%s\t%s\n' "$1" "$2" >> "$outdir/jobs.tsv"; }

run='source test/julia_env.sh; OPENBLAS_NUM_THREADS=1 julia --project'
script=dev/scripts/jensen_rate_ratio/validate_R.jl
ex="--export=ALL,SMOKE=$smoke"

if [ "$smoke" = 1 ]; then t_fit=04:00:00; else t_fit=18:00:00; fi

git rev-parse HEAD >> "$outdir/COMMIT"

pre=$(sub "$ex" --cpus-per-task=1 --mem=16G --time=01:00:00 --job-name=jrr_pre \
          --wrap "$run -e 'using InferCell'")
record precompile "$pre"

case "$what" in
all)
    d=$(sub "$ex" --dependency=afterok:$pre --cpus-per-task=1 --mem=32G --time=02:00:00 \
            --job-name=jrr_decomp --wrap "$run $script decomp $outdir")
    record decomp "$d"
    j=$(sub "$ex" --dependency=afterok:$pre --array=0-10 --cpus-per-task=1 --mem=32G \
            --time=$t_fit --job-name=jrr_joint --output="$outdir/logs/%x_%A_%a.log" \
            --wrap "ds=(kim92 17200002 17200003 17200004 17200005 17200006 17200007 17200008 17200009 17200010 17200011); \
                    $run $script fit $outdir \${ds[\$SLURM_ARRAY_TASK_ID]} joint_R")
    record joint_R "$j"
    c=$(sub "$ex" --dependency=afterok:$pre --array=0-2 --cpus-per-task=1 --mem=32G \
            --time=$t_fit --job-name=jrr_cut --output="$outdir/logs/%x_%A_%a.log" \
            --wrap "ds=(kim92 17200005 17200011); \
                    $run $script fit $outdir \${ds[\$SLURM_ARRAY_TASK_ID]} cut_R")
    record cut_R "$c"
    r=$(sub "$ex" --dependency=afterany:$j:$c --cpus-per-task=1 --mem=16G --time=01:00:00 \
            --job-name=jrr_read --wrap "$run $script read $outdir")
    record read "$r" ;;
joint)
    j=$(sub "$ex" --dependency=afterok:$pre --array=0-10 --cpus-per-task=1 --mem=32G \
            --time=$t_fit --job-name=jrr_joint --output="$outdir/logs/%x_%A_%a.log" \
            --wrap "ds=(kim92 17200002 17200003 17200004 17200005 17200006 17200007 17200008 17200009 17200010 17200011); \
                    $run $script fit $outdir \${ds[\$SLURM_ARRAY_TASK_ID]} joint_R")
    record joint_R "$j"
    r=$(sub "$ex" --dependency=afterany:$j --cpus-per-task=1 --mem=16G --time=01:00:00 \
            --job-name=jrr_read --wrap "$run $script read $outdir")
    record read "$r" ;;
cut)
    c=$(sub "$ex" --dependency=afterok:$pre --array=0-2 --cpus-per-task=1 --mem=32G \
            --time=$t_fit --job-name=jrr_cut --output="$outdir/logs/%x_%A_%a.log" \
            --wrap "ds=(kim92 17200005 17200011); \
                    $run $script fit $outdir \${ds[\$SLURM_ARRAY_TASK_ID]} cut_R")
    record cut_R "$c"
    r=$(sub "$ex" --dependency=afterany:$c --cpus-per-task=1 --mem=16G --time=01:00:00 \
            --job-name=jrr_read --wrap "$run $script read $outdir")
    record read "$r" ;;
decomp)
    d=$(sub "$ex" --dependency=afterok:$pre --cpus-per-task=1 --mem=32G --time=02:00:00 \
            --job-name=jrr_decomp --wrap "$run $script decomp $outdir")
    record decomp "$d" ;;
read)
    r=$(sub "$ex" --dependency=afterok:$pre --cpus-per-task=1 --mem=16G --time=01:00:00 \
            --job-name=jrr_read --wrap "$run $script read $outdir")
    record read "$r" ;;
*) echo "unknown stage: $what" >&2; exit 1 ;;
esac

cat "$outdir/jobs.tsv"

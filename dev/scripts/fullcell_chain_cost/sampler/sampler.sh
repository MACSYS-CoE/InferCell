#!/bin/bash
# KIM-229: submit the sampler arms (dev/scripts/fullcell_chain_cost/sampler/sampler.jl),
# from the repo root of a worktree at a pushed commit.
#   sampler.sh <outdir> check     precompile, then the target check, arm 0's baseline and
#                                 the PSIS check (check_psis.jl), each its own job
#   sampler.sh <outdir> starts    the Laplace starts and importance draws
#   sampler.sh <outdir> armA      arm A's warm-up, then its K chains as an array
#   sampler.sh <outdir> armB      arm B's K chains as an array
#   sampler.sh <outdir> is        arm C's NTASK density tasks as an array
#   sampler.sh <outdir> merge     the summary (after every arm)
#   sampler.sh <outdir> resume    SMOKE only: arm B's chain 1 stopped after one segment
#                                 (CKPT_STOP=1), then resumed in a second job
#   sampler.sh <outdir> all       every stage, chained by dependencies (needs `check` done)
# A stage whose output exists returns at once, so a resubmission only runs what is
# missing. With SMOKE=1 it is a plumbing pass at tiny sizes. Job ids go to
# <outdir>/jobs.tsv, logs to <outdir>/logs. AFTER=<jobid> makes the first job of a mode
# wait for it.
set -euo pipefail
outdir=$(realpath -m "$1")
what=${2:?say what to submit: check, starts, armA, armB, is, merge, resume or all}
source "$(dirname "$0")/../../launcher_guard.sh"
smoke=${SMOKE:-0}
script=dev/scripts/fullcell_chain_cost/sampler/sampler.jl
if [ "$smoke" = 1 ]; then
    K=${K:-2}; ntask=${NTASK:-2}
    t_check=02:00:00; t_warm=04:00:00; t_chain=04:00:00; t_is=02:00:00
else
    K=${K:-16}; ntask=${NTASK:-16}
    # A gradient is ~40–48 s (KIM-92). The warm-up is 75 iterations and a chain 100;
    # one depth-10 iteration (1,023 steps) alone is ~13 h, so each has 3 days.
    t_check=04:00:00; t_warm=3-00:00:00; t_chain=3-00:00:00; t_is=03:00:00
fi
ex="--export=ALL,SMOKE=$smoke,K=$K,NTASK=$ntask,NDRAW=${NDRAW:-},NADAPT_A=${NADAPT_A:-},NIS=${NIS:-},CKPT_EVERY=${CKPT_EVERY:-},CKPT_STOP="
after() { if [ -n "$1" ]; then echo "--dependency=afterok:$1"; fi; }
mem=16G

check() {
    local pre
    pre=$(sub "$ex" $(after "${AFTER:-}") --cpus-per-task=1 --mem=16G --time=01:00:00 \
              --job-name=kim229_pre --wrap "$run -e 'using InferCell, Turing'")
    record precompile "$pre"
    record check "$(sub "$ex" --dependency=afterok:$pre --cpus-per-task=1 --mem=$mem --time=$t_check \
                        --job-name=kim229_check --wrap "$run $script check $outdir")"
    record baseline "$(sub "$ex" --dependency=afterok:$pre --cpus-per-task=1 --mem=$mem \
                           --time=01:00:00 --job-name=kim229_baseline --wrap "$run $script baseline $outdir")"
    record check_psis "$(sub "$ex" --dependency=afterok:$pre --cpus-per-task=1 --mem=8G --time=00:30:00 \
                             --job-name=kim229_psis \
                             --wrap "$run dev/scripts/fullcell_chain_cost/sampler/check_psis.jl")"
}
starts() {   # $1: a job to wait for -> $starts_job
    starts_job=$(sub "$ex" $(after "$1") --cpus-per-task=1 --mem=$mem --time=01:00:00 \
                     --job-name=kim229_starts --wrap "$run $script starts $outdir")
    record starts "$starts_job"
}
armA() {   # $1: a job to wait for -> $a_job
    local w
    w=$(sub "$ex" $(after "$1") --cpus-per-task=1 --mem=$mem --time=$t_warm \
            --job-name=kim229_warmup --wrap "$run $script warmup $outdir")
    record warmup "$w"
    a_job=$(sub "$ex" --dependency=afterok:$w --array=1-$K --cpus-per-task=1 --mem=$mem --time=$t_chain \
                --job-name=kim229_chainA --wrap "$run $script chain $outdir A \$SLURM_ARRAY_TASK_ID")
    record chainA "$a_job"
}
armB() {   # $1: a job to wait for -> $b_job
    b_job=$(sub "$ex" $(after "$1") --array=1-$K --cpus-per-task=1 --mem=$mem --time=$t_chain \
                --job-name=kim229_chainB --wrap "$run $script chain $outdir B \$SLURM_ARRAY_TASK_ID")
    record chainB "$b_job"
}
is() {   # $1: a job to wait for -> $is_job
    is_job=$(sub "$ex" $(after "$1") --array=1-$ntask --cpus-per-task=1 --mem=$mem --time=$t_is \
                 --job-name=kim229_is --wrap "$run $script is $outdir \$SLURM_ARRAY_TASK_ID")
    record is "$is_job"
}
merge() {   # $1: jobs to wait for (colon-separated), or empty
    record merge "$(sub "$ex" $(after "$1") --cpus-per-task=1 --mem=$mem --time=01:00:00 \
                        --job-name=kim229_merge --wrap "$run $script merge $outdir")"
}
resume() {
    local first
    [ "$smoke" = 1 ] || { echo "'resume' is for SMOKE=1 only" >&2; exit 1; }
    first=$(sub "${ex%CKPT_STOP=}CKPT_STOP=1" $(after "${AFTER:-}") --cpus-per-task=1 --mem=$mem \
                --time=$t_chain --job-name=kim229_resume1 --wrap "$run $script chain $outdir B 1")
    record resume_stop "$first"
    record resume_go "$(sub "$ex" --dependency=afterany:$first --cpus-per-task=1 --mem=$mem \
                            --time=$t_chain --job-name=kim229_resume2 --wrap "$run $script chain $outdir B 1")"
}

need() { [ -f "$outdir/$1.jls" ] || { echo "$outdir/$1.jls is missing" >&2; exit 1; }; }

case $what in
check) check ;;
starts) starts "${AFTER:-}" ;;
armA) need starts; armA "${AFTER:-}" ;;
armB) need starts; armB "${AFTER:-}" ;;
is) need starts; is "${AFTER:-}" ;;
merge) merge "${AFTER:-}" ;;
resume) need starts; resume ;;
all) need check; need baseline
     starts "${AFTER:-}"; armA "$starts_job"; armB "$starts_job"; is "$starts_job"
     merge "$a_job:$b_job:$is_job" ;;
*) echo "unknown mode $what" >&2; exit 1 ;;
esac
cat "$outdir/jobs.tsv"

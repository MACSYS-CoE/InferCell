#!/bin/bash
# KIM-226: submit the stages before the posteriors (esl.jl).
#   dev/scripts/m0_emulated_sl/launch_design.sh <outdir outside the worktrees> preflight
#   dev/scripts/m0_emulated_sl/launch_design.sh <outdir outside the worktrees> design
# preflight: one job, the checks and the sizing read that precede the freeze.
# design: the design array (one task per point), then fit, heldout and check, each
# after the last. Run from a worktree at a pushed commit; design also needs the tag
# prereg/kim-226 on origin. SMOKE=1 runs everything small. Job ids go to
# <outdir>/jobs.tsv (appended), which the merge reads for sacct.
set -euo pipefail
outdir=$(realpath -m "$1"); mode=$2
source "$(dirname "$0")/../launcher_guard.sh"
smoke=${SMOKE:-0}
drv=dev/scripts/m0_emulated_sl/esl.jl
ex="--export=ALL,SMOKE=$smoke,ESL_REPS=${ESL_REPS:-}"
pre=$(sub $ex --time=01:00:00 --mem=8G --job-name=kim226_pre --wrap "$run -e 'using InferCell'")
record precompile "$pre"
case $mode in
preflight)
    j=$(sub $ex --dependency=afterok:$pre --time=04:00:00 --mem=16G --job-name=kim226_preflight \
            --wrap "$run $drv preflight $outdir")
    record preflight "$j" ;;
design)
    if [ "$smoke" != 1 ]; then
        git ls-remote --exit-code --tags origin prereg/kim-226 >/dev/null ||
            { echo "no tag prereg/kim-226 on origin: freeze first (prereg.md)" >&2; exit 1; }
    fi
    n=$([ "$smoke" = 1 ] && echo 30 || echo 250)
    d=$(sub $ex --dependency=afterok:$pre --array=1-$n --time=$([ "$smoke" = 1 ] && echo 00:30:00 || echo 03:00:00) \
            --mem=16G --job-name=kim226_design --output="$outdir/logs/%x_%A_%a.log" \
            --wrap "$run $drv design $outdir \$SLURM_ARRAY_TASK_ID")
    record design "$d"
    f=$(sub $ex --dependency=afterok:$d --time=04:00:00 --mem=16G --job-name=kim226_fit --wrap "$run $drv fit $outdir")
    h=$(sub $ex --dependency=afterok:$f --time=04:00:00 --mem=16G --job-name=kim226_heldout --wrap "$run $drv heldout $outdir")
    c=$(sub $ex --dependency=afterok:$pre --time=02:00:00 --mem=16G --job-name=kim226_check --wrap "$run $drv check $outdir")
    record fit "$f"; record heldout "$h"; record check "$c" ;;
*) echo "mode is preflight or design" >&2; exit 1 ;;
esac
cat "$outdir/jobs.tsv"

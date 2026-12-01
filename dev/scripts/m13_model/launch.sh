#!/bin/bash
# KIM-241: the M13 forward ensemble, the walk arms, the M0 fingerprint on this
# branch and the dataset check, from a clean worktree at a pushed commit.
#
#   dev/scripts/m13_model/launch.sh <outdir>
#
# Jobs (all on milan, one core each):
#   cells   an array of 20 tasks × 50 full M13 cells, 600 s each (~40 s of wall a cell on one core);
#   walk    three arms (D₀·e^{−0.05}, D₀, D₀·e^{+0.05}) × 1,000 walks to initiation;
#   merge   after both, the summary (ensemble.jl merge) into <outdir>/summary.md;
#   fp      m0_dataset(16_200_001) and its M13 switches-off build, fingerprinted;
#   data    m13_dataset(24_100_001) twice, hashed, with the wall time per cell.
set -euo pipefail
outdir=$(realpath -m "$1")
cd "$(dirname "$0")/../../.."
source dev/scripts/launcher_guard.sh
head=$(git rev-parse --short HEAD)
echo "HEAD $head" > "$outdir/HEAD"
env='export EBROOTJULIA=/apps/modules/software/Julia/1.10.5; export PATH="$EBROOTJULIA/bin:$PATH"; export JULIA_PKG_OFFLINE=1'
s=dev/scripts/m13_model
cells=$(sub --job-name=m13_cells --array=1-20 --mem=8G --time=02:00:00 \
        --wrap "$env; $run $s/ensemble.jl cells $outdir \$SLURM_ARRAY_TASK_ID 50")
record cells "$cells"
walk=$(sub --job-name=m13_walk --array=0-2 --mem=4G --time=01:00:00 \
       --wrap "$env; $run $s/ensemble.jl walk $outdir \$((SLURM_ARRAY_TASK_ID - 1)) 1000")
record walk "$walk"
merge=$(sub --job-name=m13_merge --dependency=afterok:$cells:$walk --mem=4G --time=00:20:00 \
        --wrap "$env; $run $s/ensemble.jl merge $outdir > $outdir/summary.md")
record merge "$merge"
fp=$(sub --job-name=m13_fp --mem=8G --time=00:40:00 \
     --wrap "$env; ( $run $s/m0_fingerprint.jl $outdir/fp_m0_$head.tsv m0 ) && ( $run $s/m0_fingerprint.jl $outdir/fp_m13off_$head.tsv m13off )")
record fp "$fp"
data=$(sub --job-name=m13_data --mem=8G --time=02:30:00 \
       --wrap "$env; $run $s/dataset_check.jl > $outdir/dataset_check.txt")
record data "$data"
cat "$outdir/jobs.tsv"

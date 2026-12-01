#!/bin/bash
# KIM-231: rank the 838 constants by how well they separate KIM-59's viable draws.
#
#   mkdir -p /fred/oz022/tkimpson/infercell-kim231-2026-12-01/logs
#   sbatch -o /fred/oz022/tkimpson/infercell-kim231-2026-12-01/logs/%j.out \
#     dev/scripts/fullcell_viability_ranking/ranking.slurm
#
# Submit from the worktree root, at a clean, pushed commit. It reads KIM-58's archive
# read-only, checks u.csv against SHA256SUMS, and writes
# dev/scripts/fullcell_viability_ranking/results/.
#SBATCH --job-name=kim231-ranking
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=02:00:00

set -euo pipefail
DIR=$SLURM_SUBMIT_DIR/dev/scripts/fullcell_viability_ranking
[ -f "$DIR/ranking.py" ] || { echo "submit from the worktree root" >&2; exit 1; }
st=$(git -C "$SLURM_SUBMIT_DIR" status --porcelain -- dev/scripts/fullcell_viability_ranking/ranking.py \
  dev/scripts/fullcell_viability_ranking/ranking.slurm dev/scripts/fullcell_viability \
  dev/scripts/fullcell_variance/results)
[ -z "$st" ] || { echo "uncommitted changes in the inputs or script; run from a clean commit" >&2; exit 1; }
export PATH=/fred/oz022/tkimpson/miniconda3/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ARCHIVE=${ARCHIVE:-/fred/oz022/tkimpson/infercell-kim58-2026-11-29}
echo "host $(hostname)"
echo "infercell_git $(git -C "$SLURM_SUBMIT_DIR" rev-parse HEAD)"
echo "slurm_job $SLURM_JOB_ID"
echo "archive $ARCHIVE"
python3 -I "$DIR/ranking.py" "$ARCHIVE" "$DIR/results" "$SLURM_CPUS_PER_TASK"
{
  echo "infercell_git $(git -C "$SLURM_SUBMIT_DIR" rev-parse HEAD)"
  echo "slurm_job $SLURM_JOB_ID"
  echo "host $(hostname)"
  echo "date $(date -Iseconds)"
  echo "archive $ARCHIVE"
  echo "archive_sha256sums $(sha256sum "$ARCHIVE/SHA256SUMS" | cut -d' ' -f1)"
} > "$DIR/results/meta.txt"

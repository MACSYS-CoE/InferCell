#!/bin/bash
# KIM-59: viability under the priors, recounted from KIM-58's archive.
#
#   mkdir -p /fred/oz022/tkimpson/infercell-kim59-2026-11-30/logs
#   sbatch -o /fred/oz022/tkimpson/infercell-kim59-2026-11-30/logs/%j.out \
#     dev/scripts/fullcell_viability/viability.slurm
#
# Submit from the worktree root, at a clean commit. It reads the archive read-only, checks
# every file against SHA256SUMS, and writes dev/scripts/fullcell_viability/results/.
#SBATCH --job-name=kim59-viability
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00

set -euo pipefail
DIR=$SLURM_SUBMIT_DIR/dev/scripts/fullcell_viability
[ -f "$DIR/viability.py" ] || { echo "submit from the worktree root" >&2; exit 1; }
st=$(git -C "$SLURM_SUBMIT_DIR" status --porcelain -- dev/scripts/fullcell_viability/viability.py dev/scripts/fullcell_viability/viability.slurm)
[ -z "$st" ] || { echo "uncommitted changes in the script; run from a clean commit" >&2; exit 1; }
export PATH=/fred/oz022/tkimpson/miniconda3/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ARCHIVE=${ARCHIVE:-/fred/oz022/tkimpson/infercell-kim58-2026-11-29}
echo "host $(hostname)"
echo "infercell_git $(git -C "$SLURM_SUBMIT_DIR" rev-parse HEAD)"
echo "slurm_job $SLURM_JOB_ID"
echo "archive $ARCHIVE"
python3 -I "$DIR/viability.py" "$ARCHIVE" "$DIR/results"
{
  echo "infercell_git $(git -C "$SLURM_SUBMIT_DIR" rev-parse HEAD)"
  echo "slurm_job $SLURM_JOB_ID"
  echo "host $(hostname)"
  echo "date $(date -Iseconds)"
  echo "archive $ARCHIVE"
  echo "archive_sha256sums $(sha256sum "$ARCHIVE/SHA256SUMS" | cut -d' ' -f1)"
} > "$DIR/results/meta.txt"

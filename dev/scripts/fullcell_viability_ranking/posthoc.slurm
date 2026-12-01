#!/bin/bash
# KIM-231 post-hoc (PR #223 review): the |beta| permutation null, then the smoke test on
# synthetic labels, both archived.
#
#   sbatch -o /fred/oz022/tkimpson/infercell-kim231-2026-12-01/logs/%j.out \
#     dev/scripts/fullcell_viability_ranking/posthoc.slurm
#
# Submit from the worktree root, at a clean, pushed commit. It writes
# results/posthoc_beta_null.md, results/smoke.out and results/posthoc_meta.txt, and no
# other file in results/ (those are job 22093964's).
#SBATCH --job-name=kim231-posthoc
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=01:00:00

set -euo pipefail
D=dev/scripts/fullcell_viability_ranking
DIR=$SLURM_SUBMIT_DIR/$D
[ -f "$DIR/posthoc_beta_null.py" ] || { echo "submit from the worktree root" >&2; exit 1; }
st=$(git -C "$SLURM_SUBMIT_DIR" status --porcelain -- $D/ranking.py $D/posthoc_beta_null.py \
  $D/posthoc.slurm $D/smoke.py $D/results dev/scripts/fullcell_viability dev/scripts/fullcell_variance/results)
[ -z "$st" ] || { echo "uncommitted changes in the inputs or scripts; run from a clean commit" >&2; exit 1; }
export PATH=/fred/oz022/tkimpson/miniconda3/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ARCHIVE=${ARCHIVE:-/fred/oz022/tkimpson/infercell-kim58-2026-11-29}
echo "host $(hostname)"
echo "infercell_git $(git -C "$SLURM_SUBMIT_DIR" rev-parse HEAD)"
echo "slurm_job $SLURM_JOB_ID"
python3 -I "$DIR/posthoc_beta_null.py" "$ARCHIVE" "$DIR/results" "$SLURM_CPUS_PER_TASK"
smoke=0
python3 -I "$DIR/smoke.py" "$ARCHIVE" "$SLURM_CPUS_PER_TASK" > "$DIR/results/smoke.out" 2>&1 || smoke=$?
echo "smoke exit $smoke" | tee -a "$DIR/results/smoke.out"
{
  echo "infercell_git $(git -C "$SLURM_SUBMIT_DIR" rev-parse HEAD)"
  echo "slurm_job $SLURM_JOB_ID"
  echo "host $(hostname)"
  echo "date $(date -Iseconds)"
  echo "archive $ARCHIVE"
  echo "archive_sha256sums $(sha256sum "$ARCHIVE/SHA256SUMS" | cut -d' ' -f1)"
  echo "smoke_exit $smoke"
} > "$DIR/results/posthoc_meta.txt"

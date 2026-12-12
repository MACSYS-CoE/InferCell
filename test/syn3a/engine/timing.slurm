#!/bin/bash
# KIM-261 item 4: the native engine's cell cycle timed under prereg/kim-259's rule
# (spec/prereg/kim-259.md): milan, off gina[1-18,301-305], dave148 and dave149, one CPU,
# -t 1, one BLAS thread, aborting off an EPYC 7543. Submit from a clean tree at a pushed
# commit, from the repo root:
#
#   L=/fred/oz022/tkimpson/infercell-kim261-<date>; mkdir -p $L/logs
#   sbatch --partition=milan --exclude="gina[1-18,301-305],dave148,dave149" --cpus-per-task=1 \
#     --mem=8G --time=00:45:00 --job-name=kim261-timing --output=$L/logs/%x_%j.log \
#     --export=ALL,OUT=$L/timing/infercell test/syn3a/engine/timing.slurm
#
# REF_MINUTES: KIM-259's job-22312920 records of the spike (bit-identical to SpeedyCell),
# which the per-minute records are compared with (reported, not gated); set it empty to
# skip the comparison.
#SBATCH --ntasks=1

set -euo pipefail
lscpu | grep -q "AMD EPYC 7543" || { echo "not an EPYC 7543 node: $(hostname)" >&2; exit 1; }
echo "host $(hostname)"; lscpu | grep 'Model name'
cd "$SLURM_SUBMIT_DIR"
[ -f test/syn3a/engine/timing.jl ] || { echo "submit from the repo root" >&2; exit 1; }
echo "git $(git rev-parse HEAD)"
git status --porcelain -- src test Project.toml Manifest.toml
source test/julia_env.sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
: "${OUT:?set OUT}"
export REF_MINUTES=${REF_MINUTES-/fred/oz022/tkimpson/infercell-kim259-2026-12-05/timing/infercell/infercell_minutes.csv}
julia -t 1 --project test/syn3a/engine/timing.jl

#!/bin/bash
# KIM-259: the native-engine spike on milan EPYC 7543 nodes (rule: spec/prereg/kim-259.md).
# Submit from the worktree root at a pushed commit, with the node flags of KIM-183:
#
#   L=/fred/oz022/tkimpson/infercell-kim259-2026-12-05
#   X="gina[1-18,301-305],dave148,dave149"
#   S=dev/scripts/syn3a_engine_spike/spike.slurm
#   check:  sbatch --partition=milan --exclude="$X" --cpus-per-task=1 --mem=8G --time=00:45:00 \
#             --job-name=kim259-check --output=$L/logs/%x_%j.log --export=ALL,SPIKE_MODE=check,OUT=$L/check $S
#   timing: sbatch --partition=milan --exclude="$X" --cpus-per-task=1 --mem=8G --time=01:30:00 \
#             --job-name=kim259-timing --output=$L/logs/%x_%j.log --export=ALL,SPIKE_MODE=timing,OUT=$L/timing $S
#
# check:  item 2, the spike at x0 against KIM-195's model.jl (check_x0.jl).
# timing: item 3, one job, two arms on the same node, one after the other:
#   1. InferCell (this directory's environment and InferCell's depot): timing.jl, procids
#      1, 3 and 5 to minute 105 after a warm-up cell;
#   2. SpeedyCell, for context: KIM-183's timing_cycle.jl, unchanged, in its own
#      environment and depot, procids 1-5 (1, 3 and 5 are read), seed 1, to minute 105.
#SBATCH --ntasks=1

set -euo pipefail
lscpu | grep -q "AMD EPYC 7543" || { echo "not an EPYC 7543 node: $(hostname)" >&2; exit 1; }
echo "host $(hostname)"; lscpu | grep 'Model name'
REPO=$SLURM_SUBMIT_DIR
SPIKE=$REPO/dev/scripts/syn3a_engine_spike
[ -f "$SPIKE/engine.jl" ] || { echo "submit from the worktree root" >&2; exit 1; }
echo "git $(git -C "$REPO" rev-parse HEAD)"
git -C "$REPO" status --porcelain -- dev/scripts/syn3a_engine_spike src dev/scripts/fullcell_timing_cycle
export PATH=/fred/oz022/tkimpson/julia-1.11.9/bin:$PATH
export JULIA_PKG_OFFLINE=true
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
IC_DEPOT=/fred/oz022/tkimpson/infercell-depot-1.11:/fred/oz022/tkimpson/julia_depot
SC_DEPOT=/fred/oz022/tkimpson/infercell-kim183-2026-11-26/depot:/fred/oz022/tkimpson/julia_depot
: "${OUT:?set OUT}"
mkdir -p "$OUT"
case "${SPIKE_MODE:-}" in
  check)
    JULIA_DEPOT_PATH=$IC_DEPOT julia -t 1 --project="$SPIKE" "$SPIKE/check_x0.jl" "$OUT/check_x0.txt" ;;
  timing)
    JULIA_DEPOT_PATH=$IC_DEPOT PROCIDS=1,3,5 SEED=1 MINUTES=106 OUT=$OUT/infercell/infercell \
      julia -t 1 --project="$SPIKE" "$SPIKE/timing.jl"
    JULIA_DEPOT_PATH=$SC_DEPOT MODE=serial PROCIDS=1-5 SEED=1 MINUTES=106 OUT=$OUT/speedycell/speedycell \
      julia -t 1 --project="$REPO/dev/scripts/fullcell_timing_cycle" "$REPO/dev/scripts/fullcell_timing_cycle/timing_cycle.jl" ;;
  *) echo "SPIKE_MODE must be check or timing" >&2; exit 1 ;;
esac

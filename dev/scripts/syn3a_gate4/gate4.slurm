#!/bin/bash
# KIM-239 (gate 4): one job. Submitted by run.sh from the worktree root; see README.md.
#   MODE=precompile   build both engines' package caches
#   MODE=cells        cells.jl, with ENGINE, ARM, OUT, DRAWS (an array task, or TASK)
# Refuses any CPU but an EPYC 7543, the CPU KIM-56, KIM-58 and KIM-261 ran on.
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
set -euo pipefail
D=dev/scripts/syn3a_gate4
[ -f "$D/gate4.slurm" ] || { echo "submit from the worktree root" >&2; exit 1; }
lscpu | grep -q "AMD EPYC 7543" || { echo "not an EPYC 7543 node: $(hostname)" >&2; exit 1; }
echo "host $(hostname)  infercell_git $(git rev-parse HEAD)"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
SC_PROJECT=dev/scripts/fullcell_prior_predictive    # KIM-58's environment: SpeedyCell at the pin
on_infercell() { ( source test/julia_env.sh; julia --startup-file=no -t 1 --project=. "$@" ); }
on_speedycell() { (
    export PATH=/fred/oz022/tkimpson/julia-1.11.9/bin:$PATH JULIA_PKG_OFFLINE=true
    export JULIA_DEPOT_PATH=${DEPOT:?set DEPOT}:/fred/oz022/tkimpson/infercell-kim183-2026-11-26/depot:/fred/oz022/tkimpson/julia_depot
    julia --startup-file=no -t 1 --project="$SC_PROJECT" "$@" ); }
case "${MODE:-}" in
  precompile)
    on_infercell -e 'using InferCell; println("InferCell loads")'
    on_speedycell -e 'using Pkg; Pkg.precompile(); using SpeedyCell.Cell; println("SpeedyCell loads")' ;;
  cells)
    "on_${ENGINE:?}" "$D/cells.jl" ;;
  *) echo "MODE must be precompile or cells" >&2; exit 1 ;;
esac

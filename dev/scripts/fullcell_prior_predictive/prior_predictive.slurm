#!/bin/bash
# KIM-58: the prior predictive of the full cell. Submitted by run.sh; see README.md.
#
# MODE=precompile   precompile the environment into the run's own depot
# MODE=draws        draws.jl (SET, OUT)
# MODE=check        check.jl (PART, DRAWS_A, DRAWS_B, OUT)
# MODE=task         run_draw.jl, one array task per draw (SET, WIDTH, DRAWS, OUT)
#
# Julia 1.11.9, since SpeedyCell needs 1.11 (InferCell's suite is on julia/1.10.5). The
# depot is the run's own (DEPOT), stacked on KIM-183's and on the shared one that holds
# LowPrecSSA, as in KIM-56's params_check.slurm. syn3a-ensemble is read-only and pinned:
# adapter.jl (loaded by run_draw.jl and check.jl) refuses any other commit or a dirty
# code/SpeedyCell or data/model. This job refuses a dirty environment directory and any CPU
# but an EPYC 7543, the CPU on which KIM-56 and KIM-180 ran.
#SBATCH --ntasks=1

set -euo pipefail
ENV_DIR=$SLURM_SUBMIT_DIR/dev/scripts/fullcell_prior_predictive
[ -f "$ENV_DIR/prior_predictive.slurm" ] || { echo "submit from the worktree root" >&2; exit 1; }
lscpu | grep -q "AMD EPYC 7543" || { echo "not an EPYC 7543 node: $(hostname)" >&2; exit 1; }
echo "host $(hostname)"; lscpu | grep 'Model name'
export PATH=/fred/oz022/tkimpson/julia-1.11.9/bin:$PATH
export JULIA_DEPOT_PATH=${DEPOT:?set DEPOT}:/fred/oz022/tkimpson/infercell-kim183-2026-11-26/depot:/fred/oz022/tkimpson/julia_depot
export JULIA_PKG_OFFLINE=true
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
st=$(git -C "$SLURM_SUBMIT_DIR" status --porcelain -- dev/scripts/fullcell_prior_predictive dev/scripts/fullcell_params_kim56 src/organisms/syn3a/data)
[ -z "$st" ] || { echo "uncommitted changes in the scripts or the prior table; run from a clean worktree" >&2; exit 1; }
echo "infercell_git $(git -C "$SLURM_SUBMIT_DIR" rev-parse HEAD)"
J=(julia --startup-file=no -t 1 --project="$ENV_DIR")
case "${MODE:-}" in
  precompile)
    julia --startup-file=no --project="$ENV_DIR" -e 'using Pkg; Pkg.precompile(); using SpeedyCell.Cell, InteractiveUtils; versioninfo()' ;;
  draws)
    "${J[@]}" "$ENV_DIR/draws.jl" ;;
  check)
    "${J[@]}" "$ENV_DIR/check.jl" ;;
  task)
    "${J[@]}" "$ENV_DIR/run_draw.jl" ;;
  *) echo "MODE must be precompile, draws, check or task" >&2; exit 1 ;;
esac

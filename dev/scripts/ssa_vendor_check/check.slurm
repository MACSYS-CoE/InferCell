#!/bin/bash
# KIM-237, item 3: event_stream.jl in two steps, in one job on one node. Submit with
# launch.sh, from the worktree root at a pushed commit.
#   1. Julia 1.11.9 in KIM-235's environment (dev/scripts/m14_stack_spike/env):
#      `both`, InferCell.SSA's files and LowPrecSSA at cb0abb6 side by side.
#   2. Julia 1.10.5, InferCell's version: `vendored`, compared with step 1.
# Refuses a node that is not an EPYC 7543 (KIM-235's compile cache was built there), and
# uncommitted changes in src/ssa or this directory. event_stream.jl checks the pin.
# OUT (exported by launch.sh) is the output directory. New compile-cache files go to a
# private depot in it, first in JULIA_DEPOT_PATH, so KIM-235's archive is only read.
#SBATCH --job-name=kim237-ssa
#SBATCH --ntasks=1

set -euo pipefail
: "${OUT:?set OUT}"
ROOT=$SLURM_SUBMIT_DIR
[ -f "$ROOT/dev/scripts/ssa_vendor_check/check.slurm" ] || { echo "submit from the worktree root" >&2; exit 1; }
lscpu | grep -q "AMD EPYC 7543" || { echo "not an EPYC 7543 node: $(hostname)" >&2; exit 1; }
echo "host $(hostname)"; lscpu | grep 'Model name'
st=$(git -C "$ROOT" status --porcelain -- src/ssa dev/scripts/ssa_vendor_check)
[ -z "$st" ] || { echo "uncommitted changes in src/ssa or dev/scripts/ssa_vendor_check" >&2; exit 1; }
echo "infercell_git $(git -C "$ROOT" rev-parse HEAD)"
SPIKE=/fred/oz022/tkimpson/infercell-kim235-2026-12-01
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export JULIA_PKG_OFFLINE=true JULIA_PKG_PRECOMPILE_AUTO=0
script=$ROOT/dev/scripts/ssa_vendor_check/event_stream.jl

echo "== step 1: Julia 1.11.9, LowPrecSSA and the vendored files"
(
    export PATH=/fred/oz022/tkimpson/julia-1.11.9/bin:$PATH
    export JULIA_DEPOT_PATH=$OUT/depot:$SPIKE/depot:/fred/oz022/tkimpson/infercell-kim183-2026-11-26/depot:/fred/oz022/tkimpson/julia_depot
    julia --startup-file=no -t 1 --project="$ROOT/dev/scripts/m14_stack_spike/env" "$script" both "$OUT"
)

echo "== step 2: Julia 1.10.5, the vendored files alone"
(
    export EBROOTJULIA=/apps/modules/software/Julia/1.10.5
    export PATH=$EBROOTJULIA/bin:$PATH
    export JULIA_DEPOT_PATH=$OUT/depot110
    julia --startup-file=no -t 1 "$script" vendored "$OUT"
)
echo "finished $(date)"

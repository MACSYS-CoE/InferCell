#!/bin/bash
# KIM-235: the jobs of the stack spike, in the combined environment env/ (InferCell's
# patched copy and SpeedyCell at the pin, both by path; see resolve.jl). Submit with
# spike.sh, from the worktree root at a pushed commit. Every job refuses a node that is
# not an EPYC 7543 (byte identity is only claimed there, as in KIM-56), syn3a-ensemble
# off the pin or dirty, uncommitted changes in this directory, and a copy not built
# from INFERCELL_BASE and compat.patch.
#
# MODE
#   precompile  Pkg.precompile() of env/, tolerant: a package that fails is reported
#               and the job goes on. Then whether InferCell loads, and, if it does, the
#               same with --check-bounds=yes for the suite.
#   digests     digests.jl, with LOAD=infercell or LOAD=none.
#   control     digests.jl with LOAD=none in KIM-56's own environment
#               (fullcell_params_kim56), on the same node type: separates node drift
#               from the environment if the digests differ.
#   suite       InferCell's test/runtests.jl from the copy, INFERCELL_TEST_GROUP=GROUP,
#               with Pkg.test's flags (--check-bounds=yes, 4 threads).
#SBATCH --job-name=kim235
#SBATCH --ntasks=1

set -euo pipefail
SYN3A=/fred/oz022/tkimpson/syn3a-ensemble
SPIKE=/fred/oz022/tkimpson/infercell-kim235-2026-12-01
COPY=$SPIKE/InferCell
# sbatch copies the script, so $0 is not in the repo; use the submit directory.
ENV_DIR=$SLURM_SUBMIT_DIR/dev/scripts/m14_stack_spike
[ -f "$ENV_DIR/spike.slurm" ] || { echo "submit from the worktree root" >&2; exit 1; }
lscpu | grep -q "AMD EPYC 7543" || { echo "not an EPYC 7543 node: $(hostname)" >&2; exit 1; }
echo "host $(hostname)"; lscpu | grep 'Model name'
SYN3A_PIN=$(cat "$ENV_DIR/SYN3A_PIN")
head=$(git -C "$SYN3A" rev-parse HEAD)
[ "$head" = "$(git -C "$SYN3A" rev-parse "$SYN3A_PIN^{commit}")" ] ||
    { echo "syn3a-ensemble is at $head, not $SYN3A_PIN" >&2; exit 1; }
st=$(git -C "$SYN3A" status --porcelain -- code/SpeedyCell data/model)
[ -z "$st" ] || { echo "syn3a-ensemble code/SpeedyCell or data/model is not clean" >&2; exit 1; }
echo "syn3a_ensemble_git $head (pin $SYN3A_PIN, code/SpeedyCell and data/model clean)"
st=$(git -C "$ENV_DIR" status --porcelain -- . ../fullcell_params_kim56)
[ -z "$st" ] || { echo "$ENV_DIR has uncommitted changes; run from a clean worktree" >&2; exit 1; }
echo "infercell_git $(git -C "$ENV_DIR" rev-parse HEAD) ($ENV_DIR clean)"
stamp="base $(cat "$ENV_DIR/INFERCELL_BASE") patch $(sha256sum < "$ENV_DIR/compat.patch" | cut -c1-64)"
[ "$(cat "$COPY/.kim235_source")" = "$stamp" ] || { echo "$COPY was not built from $stamp" >&2; exit 1; }
echo "copy $COPY ($stamp)"

export PATH=/fred/oz022/tkimpson/julia-1.11.9/bin:$PATH
export JULIA_DEPOT_PATH=$SPIKE/depot:/fred/oz022/tkimpson/infercell-kim183-2026-11-26/depot:/fred/oz022/tkimpson/julia_depot
export JULIA_PKG_OFFLINE=true JULIA_PKG_PRECOMPILE_AUTO=0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
J=(julia --startup-file=no)
case "${MODE:-}" in
  precompile)
    export JULIA_NUM_PRECOMPILE_TASKS=${SLURM_CPUS_PER_TASK:-1}
    load='try; @eval using InferCell; println("InferCell LOADS"); true; catch e; println("InferCell DOES NOT LOAD:"); showerror(stdout, e); println(); false; end'
    pre='using Pkg; try; Pkg.precompile(); catch e; println("Pkg.precompile reported failures:"); showerror(stdout, e); println(); end'
    rc=0
    "${J[@]}" --project="$ENV_DIR/env" -e "$pre; import SpeedyCell; println(\"SpeedyCell loads\"); using InteractiveUtils; versioninfo(); ok = $load; exit(ok ? 0 : 3)" || rc=$?
    case $rc in
      0) "${J[@]}" --project="$ENV_DIR/env" --check-bounds=yes -e "$pre; $load" ;;
      3) echo "InferCell does not load; the check-bounds precompile is skipped" ;;
      *) echo "precompile failed before InferCell was tried (exit $rc)" >&2; exit "$rc" ;;
    esac ;;
  digests)
    "${J[@]}" -t 1 --project="$ENV_DIR/env" "$ENV_DIR/digests.jl" ;;
  control)
    LOAD=none "${J[@]}" -t 1 --project="$ENV_DIR/../fullcell_params_kim56" "$ENV_DIR/digests.jl" ;;
  suite)
    INFERCELL_TEST_GROUP=${GROUP:?set GROUP} "${J[@]}" -t 4 --check-bounds=yes --depwarn=yes --warn-overwrite=yes \
        --project="$ENV_DIR/env" "$COPY/test/runtests.jl" ;;
  *) echo "MODE must be precompile, digests, control or suite" >&2; exit 1 ;;
esac

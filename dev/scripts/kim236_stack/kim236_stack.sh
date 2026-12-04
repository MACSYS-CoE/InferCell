#!/bin/bash
# KIM-236: the runs that compare the old stack with the new one. Submit from the root
# of a clean worktree at a pushed commit. The commit decides the stack: before
# KIM-236's Manifest commit it is Julia 1.10.5 and the old root Manifest, after it
# Julia 1.11.9 and the pin's SciML generation, through launcher_guard.sh's `run`.
#
#   dev/scripts/kim236_stack/kim236_stack.sh <outdir> hashes   precompile, then one job
#                                                               per baseline.jl mode
#   dev/scripts/kim236_stack/kim236_stack.sh <outdir> suite    the unit suite, groups 1
#                                                               and 2 (test/run_tests.slurm,
#                                                               3 h wall)
#   dev/scripts/kim236_stack/kim236_stack.sh <outdir> grad     KIM-99's grad stage
#                                                               (route_ii_speed_kim99.jl)
#   dev/scripts/kim236_stack/kim236_stack.sh <outdir> all      all three
#
# The hash, grad and precompile jobs refuse a node that is not an AMD EPYC 7543, the CPU
# KIM-99 timed and KIM-235 reproduced the digests on. The suite job runs
# test/run_tests.slurm as is on the guard's milan nodes; its log names the node.
# Job ids go to <outdir>/jobs.tsv, logs to <outdir>/logs.
set -euo pipefail
outdir=$(realpath -m "$1")
what=${2:?say what to submit: hashes, suite, grad or all}
case $what in hashes|suite|grad|all) ;; *) echo "unknown: $what" >&2; exit 1 ;; esac
cd "$(dirname "$(realpath "$0")")/../../.."
source dev/scripts/launcher_guard.sh
script=dev/scripts/kim236_stack/baseline.jl
epyc='lscpu | grep -q "AMD EPYC 7543" || { echo "not an EPYC 7543 node: $(hostname)" >&2; exit 3; }; '

hashes() {
    local pre id
    pre=$(sub --cpus-per-task=1 --mem=16G --time=01:00:00 --job-name=kim236_pre \
              --wrap "$epyc$run -e 'using InferCell'")
    record precompile "$pre"
    # Walls: m0 ~2 min, the small ones under a minute; the pilot's 200 cells to
    # 6300 s are the long one.
    for mode in m0 corea_small predict pilot_file corea_pilot; do
        local wall=01:00:00
        [ "$mode" = corea_pilot ] && wall=06:00:00
        id=$(sub --dependency=afterok:$pre --cpus-per-task=1 --mem=16G --time=$wall \
                 --job-name=kim236_$mode \
                 --wrap "$epyc$run $script $mode $outdir/$mode.tsv")
        record "$mode" "$id"
    done
}
suite() {
    local id
    id=$(sub --time=03:00:00 --job-name=kim236_suite test/run_tests.slurm)
    record suite "$id"
}
grad() {
    # KIM-99's grad stage as its launcher submits it (1 CPU, 32G), here with the
    # EPYC 7543 check, so the old and new stacks are timed on the same CPU class.
    local pre id
    pre=$(sub --cpus-per-task=1 --mem=16G --time=01:00:00 --job-name=kim236_gpre \
              --wrap "$epyc$run -e 'using InferCell'")
    record grad_precompile "$pre"
    mkdir -p "$outdir/grad"
    id=$(sub --dependency=afterok:$pre --cpus-per-task=1 --mem=32G --time=1-00:00:00 \
             --job-name=kim236_grad \
             --wrap "$epyc$run dev/scripts/route_ii_speed_kim99.jl grad $outdir/grad")
    record grad "$id"
}
case $what in
hashes) hashes ;;
suite) suite ;;
grad) grad ;;
all) hashes; suite; grad ;;
esac
echo "submitted $what at $(git rev-parse --short HEAD):"
cat "$outdir/jobs.tsv"

#!/bin/bash
# KIM-235: submits the spike's jobs (spike.slurm) on EPYC 7543 nodes. From the worktree
# root at a pushed commit, after make_copy.sh and resolve.jl:
#
#   dev/scripts/m14_stack_spike/spike.sh <outdir> [all|suite|control]
#
# all (the default): precompile, then, whatever it reports (afterany: InferCell may not
# load, and that is a result), the digests with LOAD=infercell and LOAD=none and the
# suite's groups 1 and 2. suite: the two suite groups alone, on the compile cache an
# earlier precompile left. control: the digests in KIM-56's own environment, for when
# the spike's differ. dev/scripts/launcher_guard.sh refuses an outdir inside a worktree, a
# dirty tree and an unpushed HEAD, and makes <outdir>/logs. Job ids go to
# <outdir>/jobs.tsv, the commit to <outdir>/COMMIT.
set -euo pipefail
outdir=$(realpath -m "$1")
what=${2:-all}
for f in jobs.tsv COMMIT; do
    [ ! -e "$outdir/$f" ] || { echo "$outdir already holds $f from another run; use a new outdir" >&2; exit 1; }
done
source "$(dirname "$0")/../launcher_guard.sh"
# KIM-56's node set: the EPYC 7543 nodes, so the gina nodes are excluded as well.
X="gina[1-18,301-305],$excluded"
slurm=dev/scripts/m14_stack_spike/spike.slurm
common=(--partition=milan --exclude="$X" --ntasks=1 --output="$outdir/logs/%x_%j.log")
git rev-parse HEAD >> "$outdir/COMMIT"
case $what in
  all)
    pre=$(sbatch --parsable "${common[@]}" --cpus-per-task=8 --mem=32G --time=06:00:00 --job-name=kim235-pre \
                 --export=ALL,MODE=precompile "$slurm")
    record precompile "$pre"
    for load in infercell none; do
        id=$(sbatch --parsable "${common[@]}" --dependency=afterany:$pre --cpus-per-task=1 --mem=16G --time=03:00:00 \
                    --job-name=kim235-dig-$load --export=ALL,MODE=digests,LOAD=$load,OUT="$outdir/digests_$load" "$slurm")
        record "digests_$load" "$id"
    done
    for g in 1 2; do
        id=$(sbatch --parsable "${common[@]}" --dependency=afterany:$pre --cpus-per-task=4 --mem=32G --time=06:00:00 \
                    --job-name=kim235-suite$g --export=ALL,MODE=suite,GROUP=$g "$slurm")
        record "suite_$g" "$id"
    done ;;
  suite)
    for g in 1 2; do
        id=$(sbatch --parsable "${common[@]}" --cpus-per-task=4 --mem=32G --time=06:00:00 \
                    --job-name=kim235-suite$g --export=ALL,MODE=suite,GROUP=$g "$slurm")
        record "suite_$g" "$id"
    done ;;
  control)
    id=$(sbatch --parsable "${common[@]}" --cpus-per-task=1 --mem=16G --time=03:00:00 --job-name=kim235-control \
                --export=ALL,MODE=control,OUT="$outdir/digests_control" "$slurm")
    record control "$id" ;;
  *) echo "the second argument must be all, suite or control" >&2; exit 1 ;;
esac
cat "$outdir/jobs.tsv"

#!/bin/bash
# KIM-239 (gate 4): submit the runs, from the root of a clean worktree at a pushed commit.
#   run.sh <outdir> smoke                          KIM-56's six cells on both engines, and 5 cells
#                                                  by the draws path (their digests are not compared)
#   run.sh <outdir> production                     the paired check; needs prereg/kim-239 on origin
#   run.sh <outdir> fallback                       the two-sample test's ensembles, in production's outdir
#   run.sh <outdir> resume <engine> <arm> <ids>    run lost tasks again, once, at twice the time
# Job ids go to <outdir>/jobs.tsv, the commit to <outdir>/COMMIT.
set -euo pipefail
outdir=$(realpath -m "$1"); stage=${2:?stage: smoke, production, fallback or resume}; shift 2
source "$(dirname "$0")/../launcher_guard.sh"
X="gina[1-18,301-305],$excluded"                    # KIM-183's node set: the EPYC 7543 nodes
KIM58=/fred/oz022/tkimpson/infercell-kim58-2026-11-29
PILOT=/fred/oz022/tkimpson/infercell-kim58-pilot-2026-11-29
job() {   # name, time, dependency or "", the job's environment, then sbatch arguments
    local name=$1 time=$2 dep=$3 env=$4; shift 4
    local id
    id=$(sbatch --parsable --partition=milan --exclude="$X" --ntasks=1 --cpus-per-task=1 --mem=6G --time="$time" \
         --job-name="kim239-$name" --output="$outdir/logs/%x_%A_%a.log" ${dep:+--dependency=afterok:$dep} "$@" \
         --export=ALL,DEPOT="$outdir/depot",OUT="$outdir/cells",DRAWS="${DRAWSDIR:-$KIM58/draws/default}","$env" \
         dev/scripts/syn3a_gate4/gate4.slurm)
    [ -n "$id" ] || { echo "sbatch gave no job id for $name" >&2; exit 1; }
    record "$name" "$id"
    echo "$id"
}
arm() { job "$1-$2" "$4" "$5" "MODE=cells,ENGINE=$1,ARM=$2" --array="$3" >/dev/null; }
new() { for f in COMMIT jobs.tsv cells; do [ ! -e "$outdir/$f" ] || { echo "$outdir/$f exists; use a new outdir" >&2; exit 1; }; done
        git rev-parse HEAD > "$outdir/COMMIT"; }
same() { [ "$(head -1 "$outdir/COMMIT")" = "$(git rev-parse HEAD)" ] || { echo "not at the run's commit" >&2; exit 1; }; }
tagged() {
    local t; t=$(git ls-remote --tags origin 'prereg/kim-239^{}' prereg/kim-239 | tail -1 | cut -f1)
    [ -n "$t" ] && git merge-base --is-ancestor "$t" HEAD || { echo "prereg/kim-239 is not on origin, or not in this commit's history" >&2; exit 1; }
}
case "$stage" in
  smoke)
    new
    pre=$(job precompile 01:30:00 "" MODE=precompile)
    for e in infercell speedycell; do arm $e smoke 0 01:00:00 "$pre"; done
    DRAWSDIR="$PILOT/draws/g1.3" arm infercell smoke_draw 0 01:00:00 "$pre" ;;
  production)
    tagged; new
    pre=$(job precompile 01:30:00 "" MODE=precompile)
    arm infercell draws 0-49 04:00:00 "$pre"
    arm infercell controls 0 00:30:00 "$pre"
    for e in infercell speedycell; do arm $e defaults 0-19 02:00:00 "$pre"; done ;;
  fallback)
    tagged; same
    arm speedycell fb_A 0-50 04:00:00 ""; arm speedycell fb_B 0-50 04:00:00 ""; arm infercell fb_C 0-50 04:00:00 "" ;;
  resume)
    same; arm "${1:?engine}" "${2:?arm}" "${3:?task ids}" 08:00:00 "" ;;
  *) echo "unknown stage $stage" >&2; exit 1 ;;
esac
cat "$outdir/jobs.tsv"

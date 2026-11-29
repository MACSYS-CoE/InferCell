#!/bin/bash
# KIM-58: submit the prior predictive's jobs. Run it from the worktree root, at a pushed
# commit, in a clean detached worktree:
#
#   dev/scripts/fullcell_prior_predictive/run.sh <outdir> smoke
#   dev/scripts/fullcell_prior_predictive/run.sh <outdir> pilot
#   dev/scripts/fullcell_prior_predictive/run.sh <outdir> production <width>...   (half, default, double)
#   dev/scripts/fullcell_prior_predictive/run.sh <outdir> resume <width> <array ids>   (README.md, failure rule)
#
# smoke       precompile; the smoke set's draws, twice; check (draws and cells); then one
#             array per width, 10 tasks of 5 cells each. Smoke seeds never enter a result.
# pilot       precompile; the pilot set's draws, twice; check (draws); then one array per
#             pilot width (the ladder g1.05 … g1.5 and the module split ode2, cme2), 20
#             tasks of 5 cells each. The arrays wait on the check. Pilot seeds never enter a
#             result (Decision log 2026-11-29, "gSD 2 kills most cells…").
# production  precompile; the production draws, twice; check (draws); then one array per
#             width named, 0–999, throttled to THROTTLE tasks at once (default 600). The
#             arrays wait on the check.
# resume      resubmit the named array tasks of one width once, with TIME doubled.
#             A task skips the cells it already wrote.
#
# Settings, from the environment: TASK_TIME (default 02:00:00 smoke, 08:00:00 production),
# TASK_MEM (default 8G), THROTTLE. dev/scripts/launcher_guard.sh refuses an outdir inside
# a worktree, a dirty tree and an unpushed HEAD, and makes <outdir>/logs. Job ids are
# appended to <outdir>/jobs.tsv, and the commit to <outdir>/COMMIT once the launcher's
# outdir checks (no earlier draws, COMMIT or jobs.tsv; for resume, the run's commit) pass.
set -euo pipefail
outdir=$(realpath -m "$1"); stage=${2:?stage: smoke, pilot, production or resume}; shift 2
source "$(dirname "$0")/../launcher_guard.sh"
# KIM-183's node set: the EPYC 7543 nodes, so the gina nodes are excluded as well.
X="gina[1-18,301-305],$excluded"
slurm=dev/scripts/fullcell_prior_predictive/prior_predictive.slurm
common=(--partition=milan --exclude="$X" --ntasks=1 --cpus-per-task=1 --output="$outdir/logs/%x_%A_%a.log")
D="$outdir/depot"
mem=${TASK_MEM:-8G}

pre_and_draws() {   # $1 = set; prints "<precompile id> <check dependency>"
    local set=$1
    for f in draws draws_rerun COMMIT jobs.tsv; do
        [ ! -e "$outdir/$f" ] || { echo "$outdir/$f exists; use a new outdir" >&2; exit 1; }
    done
    git rev-parse HEAD >> "$outdir/COMMIT"   # only once the outdir checks above pass
    pre=$(sbatch --parsable "${common[@]}" --mem=8G --time=01:00:00 --job-name=kim58-pre \
                 --output="$outdir/logs/%x_%j.log" --export=ALL,MODE=precompile,DEPOT="$D" "$slurm")
    record precompile "$pre"
    dr=$(sbatch --parsable "${common[@]}" --mem=4G --time=00:30:00 --job-name=kim58-draws \
                --output="$outdir/logs/%x_%j.log" --dependency=afterok:$pre \
                --export=ALL,MODE=draws,SET=$set,OUT="$outdir/draws",DEPOT="$D" "$slurm")
    record "draws_$set" "$dr"
    dr2=$(sbatch --parsable "${common[@]}" --mem=4G --time=00:30:00 --job-name=kim58-draws2 \
                 --output="$outdir/logs/%x_%j.log" --dependency=afterok:$pre \
                 --export=ALL,MODE=draws,SET=$set,OUT="$outdir/draws_rerun",DEPOT="$D" "$slurm")
    record "draws_rerun_$set" "$dr2"
}

array() {   # $1 = set, $2 = width, $3 = array spec, $4 = time, $5 = dependency
    local id
    id=$(sbatch --parsable "${common[@]}" --mem="$mem" --time="$4" --array="$3" --job-name="kim58-$1-$2" \
                ${5:+--dependency=$5} \
                --export=ALL,MODE=task,SET=$1,WIDTH=$2,DRAWS="$outdir/draws",OUT="$outdir/cells",DEPOT="$D" "$slurm")
    record "task_$1_$2" "$id"
}

case "$stage" in
  smoke)
    pre_and_draws smoke
    chk=$(sbatch --parsable "${common[@]}" --mem=8G --time=01:30:00 --job-name=kim58-check \
                 --output="$outdir/logs/%x_%j.log" --dependency=afterok:$dr:$dr2 \
                 --export=ALL,MODE=check,PART=all,DRAWS_A="$outdir/draws",DRAWS_B="$outdir/draws_rerun",OUT="$outdir/check",DEPOT="$D" \
                 "$slurm")
    record check "$chk"
    # The smoke arrays wait on the draws only, so a failed cell check does not hide their cost.
    for w in half default double; do array smoke "$w" 0-9 "${TASK_TIME:-02:00:00}" "afterok:$dr:$dr2"; done ;;
  pilot)
    pre_and_draws pilot
    chk=$(sbatch --parsable "${common[@]}" --mem=4G --time=00:30:00 --job-name=kim58-check \
                 --output="$outdir/logs/%x_%j.log" --dependency=afterok:$dr:$dr2 \
                 --export=ALL,MODE=check,PART=draws,DRAWS_A="$outdir/draws",DRAWS_B="$outdir/draws_rerun",OUT="$outdir/check",DEPOT="$D" \
                 "$slurm")
    record check_draws "$chk"
    for w in g1.05 g1.1 g1.2 g1.3 g1.5 ode2 cme2; do array pilot "$w" 0-19 "${TASK_TIME:-02:00:00}" "afterok:$chk"; done ;;
  production)
    [ $# -ge 1 ] || { echo "name the widths: half, default, double" >&2; exit 1; }
    pre_and_draws production
    chk=$(sbatch --parsable "${common[@]}" --mem=4G --time=00:30:00 --job-name=kim58-check \
                 --output="$outdir/logs/%x_%j.log" --dependency=afterok:$dr:$dr2 \
                 --export=ALL,MODE=check,PART=draws,DRAWS_A="$outdir/draws",DRAWS_B="$outdir/draws_rerun",OUT="$outdir/check",DEPOT="$D" \
                 "$slurm")
    record check_draws "$chk"
    for w in "$@"; do
        case "$w" in half|default|double) ;; *) echo "unknown width $w" >&2; exit 1 ;; esac
        array production "$w" "0-999%${THROTTLE:-600}" "${TASK_TIME:-08:00:00}" "afterok:$chk"
    done ;;
  resume)
    w=${1:?width}; ids=${2:?array ids, e.g. 3,17,402}
    [ -e "$outdir/draws/meta.txt" ] || { echo "no draws in $outdir" >&2; exit 1; }
    first=$(head -1 "$outdir/COMMIT")
    [ "$first" = "$(git rev-parse HEAD)" ] || { echo "resume at the run's commit $first, not $(git rev-parse HEAD)" >&2; exit 1; }
    git rev-parse HEAD >> "$outdir/COMMIT"
    set=$(awk 'NR == 1 { print $2 }' "$outdir/draws/meta.txt")
    t=${TASK_TIME:?set TASK_TIME to twice the original limit}
    array "$set" "$w" "$ids" "$t" "" ;;
  *) echo "stage must be smoke, pilot, production or resume" >&2; exit 1 ;;
esac
cat "$outdir/jobs.tsv"

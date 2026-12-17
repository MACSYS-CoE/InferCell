#!/bin/bash
# KIM-245: rule (a)'s rerun on PM (prereg amendment of 2026-12-18), the whole fan-out:
#
#   dev/scripts/m13_exact_check/sbc_pm.sh <out>
#
# <out>/data must already hold sbc_1 … sbc_50 (the run's, copied with their SHA-256).
# Per dataset, one prep job and, after it, NCHAIN_PM = 2 chain jobs; then one sbc job
# after every chain. Every job runs sbc_pm.jl from this tree at a pushed commit
# (launcher_guard.sh), records its id and the commit in <out>/jobs.tsv and logs to
# <out>/logs. Submit from a detached worktree outside <out>: a dependent job reads
# the script when it starts.
set -euo pipefail
outdir=$(realpath -m "$1")
cd "$(dirname "$0")/../../.."
source dev/scripts/launcher_guard.sh
head=$(git rev-parse HEAD)
for r in $(seq 1 50); do
    [ -f "$outdir/data/sbc_$r.jls" ] || { echo "no data for sbc_$r in $outdir/data" >&2; exit 1; }
done
job() {   # job <name> <cpus> <time> <mem> <afterok list or -> <stage> [args...]
    local name=$1 cpus=$2 time=$3 mem=$4 dep=$5; shift 5
    local id
    id=$(sub --job-name="kim245_pm_$name" --cpus-per-task="$cpus" --mem="$mem" --time="$time" \
         $([ "$dep" != - ] && echo "--dependency=afterok:$dep") \
         --wrap "echo commit $head host \$(hostname); $run --threads=$cpus dev/scripts/m13_exact_check/sbc_pm.jl $* $outdir")
    record "$name" "$id	$head"
    echo "$id"
}
chains=()
for r in $(seq 1 50); do
    p=$(job "prep_sbc_$r" 1 2-00:00:00 32G - prep "sbc_$r")
    for c in 1 2; do
        chains+=("$(job "chain_sbc_${r}_$c" 1 3-00:00:00 16G "$p" chain "sbc_$r" "$c")")
    done
done
s=$(job sbc 1 04:00:00 16G "$(IFS=:; echo "${chains[*]}")" sbc)
echo "rule (a) rerun submitted at $(git rev-parse --short HEAD): ${#chains[@]} chains, sbc job $s"

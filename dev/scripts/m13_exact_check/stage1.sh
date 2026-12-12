#!/bin/bash
# KIM-245, the first stage after the prereg amendment of 2026-12-13:
#
#   dev/scripts/m13_exact_check/stage1.sh r1 <outdir>
#   dev/scripts/m13_exact_check/stage1.sh exact <outdir>
#
# r1:    R1 in full, apart from SBC fits 1 and 2 (the cost pilot's, already run):
#        data sbc_3 … sbc_50, one core each; then each arm's prep and 2 chains on every
#        SBC dataset, and its prep and 4 chains on each of the 3 reference datasets,
#        whose data are already in <outdir>.
# exact: the 12 exact chains, resumed from their checkpoints in <outdir> and run to
#        STAGE1_SWEEPS sweeps, at 5 threads. They resume if cut short.
#
# Every job runs launch.sh, from this tree at a pushed commit, recorded in jobs.tsv.
set -euo pipefail
mode=$1
out=$(realpath -m "$2")
L="$(dirname "$0")/launch.sh"
STAGE1_SWEEPS=60
case "$mode" in
r1)
    for r in $(seq 3 50); do
        d=$("$L" "$out" "data_sbc_$r" 1 06:00:00 16G data sbc "$r")
        for arm in ca pm; do
            p=$(KIM245_DEPEND=$d "$L" "$out" "prep_${arm}_sbc_$r" 1 2-00:00:00 32G prep "$arm" "sbc_$r")
            for c in 1 2; do
                KIM245_DEPEND=$p "$L" "$out" "chain_${arm}_sbc_${r}_$c" 1 5-00:00:00 16G \
                    chain "$arm" "sbc_$r" "$c" > /dev/null
            done
        done
    done
    for k in 1 2 3; do
        i=$(awk -F'\t' -v k="$k" 'NR > 1 && $4 == "chosen" { n++; if (n == k) print $1 }' "$out/ref_selected.tsv")
        [ -n "$i" ] && [ -f "$out/data/ref_$i.jls" ] || { echo "no data for reference $k" >&2; exit 1; }
        for arm in ca pm; do
            p=$("$L" "$out" "prep_${arm}_ref_$i" 1 2-00:00:00 32G prep "$arm" "ref_$i")
            for c in 1 2 3 4; do
                KIM245_DEPEND=$p "$L" "$out" "chain_${arm}_ref_${i}_$c" 1 5-00:00:00 16G \
                    chain "$arm" "ref_$i" "$c" > /dev/null
            done
        done
    done ;;
exact)
    for k in 1 2 3; do
        for c in 1 2 3 4; do
            "$L" "$out" "exact_${k}_${c}_s$STAGE1_SWEEPS" 5 5-00:00:00 24G \
                exact "$k" "$c" "$STAGE1_SWEEPS" > /dev/null
        done
    done ;;
*) echo "mode is r1 or exact" >&2; exit 1 ;;
esac
echo "stage 1 ($mode) submitted at $(git rev-parse --short HEAD)"

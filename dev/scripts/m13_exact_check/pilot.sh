#!/bin/bash
# KIM-245 item 2a: the pilot (prereg §5), submitted as one dependency graph:
#
#   dev/scripts/m13_exact_check/pilot.sh <outdir>
#
#   data ref_1 … ref_NCAND      the reference candidates, one core each
#   select                      the 3 reference datasets, after every candidate
#   exact k c, k = 1…3, c = 1…4 the first PILOT_SWEEPS sweeps of the 12 exact chains, at
#                               5 threads (KIM-242's measured 2.11 CPU-h a sweep)
#   data sbc_1, sbc_2           the R1 cost pilot's datasets
#   prep ca|pm sbc_r            θ_ref, the 800-cell ensemble, δ and S
#   chain ca|pm sbc_r c         2 NUTS chains per fit
#
# Nothing else launches until `check.jl project` reads these against the cap.
set -euo pipefail
out=$(realpath -m "$1")
L="$(dirname "$0")/launch.sh"
NCAND=${NCAND:-16}
PILOT_SWEEPS=10
cands=()
for i in $(seq 1 "$NCAND"); do
    cands+=("$("$L" "$out" "data_ref_$i" 1 06:00:00 16G data ref "$i")")
done
sel=$(KIM245_DEPEND=$(IFS=:; echo "${cands[*]}") "$L" "$out" select 1 00:30:00 8G select)
for k in 1 2 3; do
    for c in 1 2 3 4; do
        KIM245_DEPEND=$sel "$L" "$out" "exact_${k}_${c}_s$PILOT_SWEEPS" 5 2-00:00:00 32G \
            exact "$k" "$c" "$PILOT_SWEEPS" > /dev/null
    done
done
for r in 1 2; do
    d=$("$L" "$out" "data_sbc_$r" 1 06:00:00 16G data sbc "$r")
    for arm in ca pm; do
        p=$(KIM245_DEPEND=$d "$L" "$out" "prep_${arm}_sbc_$r" 1 2-00:00:00 32G prep "$arm" "sbc_$r")
        for c in 1 2; do
            KIM245_DEPEND=$p "$L" "$out" "chain_${arm}_sbc_${r}_$c" 1 5-00:00:00 16G \
                chain "$arm" "sbc_$r" "$c" > /dev/null
        done
    done
done
echo "pilot submitted at $(git rev-parse --short HEAD):"
cat "$out/jobs.tsv"

#!/bin/bash
# M10 (KIM-97) Slurm launcher for the 5-rung observation-degradation ladder.
#
# Usage:
#   dev/scripts/m10_degradation_ladder/launch.sh <outdir> <what>
# what:
#   prep       thin d.ds.transcripts once at SYN3A_M10_PCAP -> thinned_transcripts.jls
#   pilot      precompile -> prep -> pass1 + laplace across all 5 rungs
#   chains     4 parallel NUTS chains per rung across all 5 rungs (1 core/chain)
#   predict    pred_traj + pred_int (Laplace & NUTS) across all 5 rungs
#   score      unified scoring & Figure 5 TSVs (score.jl)
#   all        full end-to-end DAG across all 5 rungs -> score
#   <r>        full pipeline for single rung r in {1..5} (prep -> pass1 -> laplace -> chains -> predict)
set -euo pipefail
if [ $# -lt 1 ]; then
    echo "Usage: $0 <outdir> [prep|pilot|chains|predict|score|all|1|2|3|4|5]" >&2
    exit 1
fi
outdir=$(realpath -m "$1")
what=${2:-pilot}
cd "$(dirname "$(realpath "$0")")/../../.."
source dev/scripts/launcher_guard.sh

smoke=${SMOKE:-0}
pipe=dev/scripts/m10_degradation_ladder/pipeline.jl
score_jl=dev/scripts/m10_degradation_ladder/score.jl
jl=$run
ex_base="--export=ALL,SMOKE=$smoke,OPENBLAS_NUM_THREADS=1"

nch=$([ "$smoke" = 1 ] && echo 2 || echo 4)
nblk_int=$([ "$smoke" = 1 ] && echo 1 || echo 2)
cpus_traj=$([ "$smoke" = 1 ] && echo 32 || echo 64)
mem_traj=$([ "$smoke" = 1 ] && echo 64G || echo 128G)

wall_prep=$([ "$smoke" = 1 ] && echo "00:15:00" || echo "00:30:00")
wall_p1=$([ "$smoke" = 1 ] && echo "00:45:00" || echo "04:00:00")
wall_lap=$([ "$smoke" = 1 ] && echo "00:45:00" || echo "04:00:00")
wall_ch=$([ "$smoke" = 1 ] && echo "02:00:00" || echo "48:00:00")
wall_traj=$([ "$smoke" = 1 ] && echo "00:45:00" || echo "04:00:00")
wall_int=$([ "$smoke" = 1 ] && echo "00:45:00" || echo "04:00:00")
wall_score=$([ "$smoke" = 1 ] && echo "00:30:00" || echo "01:00:00")

sub_pre() {
    local id
    id=$(sub "$ex_base" --cpus-per-task=1 --mem=24G --time=02:00:00 --job-name=m10_pre \
             --wrap "$jl -e 'using InferCell; println(\"precompiled\")'")
    record precompile "$id"
    echo "$id"
}

sub_prep() {
    local dep=${1:-}
    local depflag=""
    [ -n "$dep" ] && depflag="--dependency=afterok:$dep"
    local id
    id=$(sub "$ex_base" $depflag --cpus-per-task=2 --mem=16G --time="$wall_prep" --job-name=m10_prep \
             --wrap "$jl --threads=2 $pipe prep $outdir")
    record prep "$id"
    echo "$id"
}

sub_stage() {
    local name=$1 cpus=$2 mem=$3 wall=$4 dep=$5 args=$6
    local depflag=""
    [ -n "$dep" ] && depflag="--dependency=afterok:$dep"
    local gc=$(( cpus > 1 ? (cpus > 16 ? 8 : cpus / 2) : 1 ))
    local id
    id=$(sub "$ex_base" $depflag --cpus-per-task=$cpus --mem=$mem --time=$wall --job-name=m10_$name \
             --wrap "$jl --threads=$cpus --gcthreads=$gc,1 $pipe $args")
    record "$name" "$id"
    echo "$id"
}

sub_chain() {
    local r=$1 k=$2 dep=${3:-}
    local depflag=""
    [ -n "$dep" ] && depflag="--dependency=afterok:$dep"
    local id
    id=$(sub "$ex_base" $depflag --cpus-per-task=1 --mem=16G --time="$wall_ch" --job-name=m10_r${r}_ch${k} \
             --wrap "$jl --threads=1 $pipe chain $outdir $r $k")
    record "r${r}_chain_${k}" "$id"
    echo "$id"
}

sub_pred_int() {
    local r=$1 method=$2 bidx=$3 nblk=$4 dep=${5:-}
    local depflag=""
    [ -n "$dep" ] && depflag="--dependency=afterok:$dep"
    local ex_int="--export=ALL,SMOKE=$smoke,BLOCK_IDX=$bidx,N_BLOCKS=$nblk,OPENBLAS_NUM_THREADS=1"
    local name="r${r}_int_${method}_b${bidx}"
    local id
    id=$(sub "$ex_int" $depflag --cpus-per-task=32 --mem=64G --time="$wall_int" --job-name=m10_$name \
             --wrap "$jl --threads=32 --gcthreads=8,1 $pipe pred_int $outdir $r $method")
    record "$name" "$id"
    echo "$id"
}

sub_score() {
    local dep=${1:-}
    local depflag=""
    [ -n "$dep" ] && depflag="--dependency=afterok:$dep"
    local id
    id=$(sub "$ex_base" $depflag --cpus-per-task=4 --mem=32G --time="$wall_score" --job-name=m10_score \
             --wrap "$jl --threads=4 --gcthreads=2,1 $score_jl $outdir")
    record score "$id"
    echo "$id"
}

submit_rung_predict() {
    local r=$1 dep_lap=${2:-} dep_nuts=${3:-}
    local pdeps=""
    for method in laplace nuts; do
        local mdep=""
        [ "$method" = "laplace" ] && mdep="$dep_lap" || mdep="$dep_nuts"
        local jt
        jt=$(sub_stage "r${r}_traj_${method}" "$cpus_traj" "$mem_traj" "$wall_traj" "$mdep" "pred_traj $outdir $r $method")
        pdeps="${pdeps:+$pdeps:}$jt"
        for b in $(seq 1 "$nblk_int"); do
            local ji
            ji=$(sub_pred_int "$r" "$method" "$b" "$nblk_int" "$mdep")
            pdeps="${pdeps:+$pdeps:}$ji"
        done
    done
    echo "$pdeps"
}

case "$what" in
precompile)
    sub_pre >/dev/null
    ;;
prep)
    sub_prep "" >/dev/null
    ;;
pilot)
    pre=$(sub_pre)
    j_prep=$(sub_prep "$pre")
    for r in 1 2 3 4 5; do
        j_p1=$(sub_stage "r${r}_pass1"   32 64G "$wall_p1"  "$j_prep" "pass1 $outdir $r")
        sub_stage        "r${r}_laplace" 32 96G "$wall_lap" "$j_p1"   "laplace $outdir $r" >/dev/null
    done
    ;;
chains)
    for r in 1 2 3 4 5; do
        for k in $(seq 1 "$nch"); do
            sub_chain "$r" "$k" "" >/dev/null
        done
    done
    ;;
predict)
    for r in 1 2 3 4 5; do
        submit_rung_predict "$r" "" "" >/dev/null
    done
    ;;
score)
    sub_score "" >/dev/null
    ;;
all)
    pre=$(sub_pre)
    j_prep=$(sub_prep "$pre")
    all_pdeps=""
    for r in 1 2 3 4 5; do
        j_p1=$(sub_stage "r${r}_pass1"   32 64G "$wall_p1"  "$j_prep" "pass1 $outdir $r")
        j_lp=$(sub_stage "r${r}_laplace" 32 96G "$wall_lap" "$j_p1"   "laplace $outdir $r")
        cdeps=""
        for k in $(seq 1 "$nch"); do
            jc=$(sub_chain "$r" "$k" "$j_lp")
            cdeps="${cdeps:+$cdeps:}$jc"
        done
        rpdeps=$(submit_rung_predict "$r" "$j_lp" "$cdeps")
        all_pdeps="${all_pdeps:+$all_pdeps:}$rpdeps"
    done
    sub_score "$all_pdeps" >/dev/null
    ;;
1|2|3|4|5)
    r=$what
    pre=$(sub_pre)
    j_prep=$(sub_prep "$pre")
    j_p1=$(sub_stage "r${r}_pass1"   32 64G "$wall_p1"  "$j_prep" "pass1 $outdir $r")
    j_lp=$(sub_stage "r${r}_laplace" 32 96G "$wall_lap" "$j_p1"   "laplace $outdir $r")
    cdeps=""
    for k in $(seq 1 "$nch"); do
        jc=$(sub_chain "$r" "$k" "$j_lp")
        cdeps="${cdeps:+$cdeps:}$jc"
    done
    submit_rung_predict "$r" "$j_lp" "$cdeps" >/dev/null
    ;;
*)
    echo "Unknown mode: $what" >&2
    exit 1
    ;;
esac

echo "Submitted M10 ($what) at $(git rev-parse --short HEAD), SMOKE=$smoke:"
cat "$outdir/jobs.tsv"

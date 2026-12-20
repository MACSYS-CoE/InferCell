#!/bin/bash
# M15 Slurm launcher for targeted full-cell inference.
# Usage:
#   dev/scripts/m15_fullcell_inference/launch.sh <outdir> <what>
# what:
#   pilot      precompile → dataset → pass1 → laplace  (cheap ~25 min end-to-end)
#   chains     4 parallel NUTS chains (after laplace)
#   ppc        native-engine PPC (after chains)
#   summarize  summary tables & diagnostics (after ppc)
#   all        full pipeline with Slurm afterok dependencies
#   <stage>    single stage (dataset | pass1 | laplace | ppc | summarize)
set -euo pipefail
outdir=$(realpath -m "$1")
what=${2:-pilot}
cd "$(dirname "$(realpath "$0")")/../../.."
source dev/scripts/launcher_guard.sh

smoke=${SMOKE:-0}
use_r=${USE_RATE_RATIO:-auto}
script=dev/scripts/m15_fullcell_inference/pipeline.jl
jl=$run
ex="--export=ALL,SMOKE=$smoke,USE_RATE_RATIO=$use_r,OPENBLAS_NUM_THREADS=1"

sub_pre() {
    local id
    id=$(sub "$ex" --cpus-per-task=1 --mem=24G --time=02:00:00 --job-name=m15_pre \
             --wrap "$jl -e 'using InferCell; println(\"precompiled\")'")
    record precompile "$id"
    echo "$id"
}

sub_stage() {
    local name=$1 cpus=$2 mem=$3 wall=$4 dep=$5 args=$6
    local depflag=""
    [ -n "$dep" ] && depflag="--dependency=afterok:$dep"
    local gc=$(( cpus > 1 ? (cpus > 16 ? 8 : cpus / 2) : 1 ))
    local id
    id=$(sub "$ex" $depflag --cpus-per-task=$cpus --mem=$mem --time=$wall --job-name=m15_$name \
             --wrap "$jl --threads=$cpus --gcthreads=$gc,1 $script $args $outdir")
    record "$name" "$id"
    echo "$id"
}

sub_chain() {
    local k=$1 dep=$2
    local depflag=""
    [ -n "$dep" ] && depflag="--dependency=afterok:$dep"
    local wall=$([ "$smoke" = 1 ] && echo "02:00:00" || echo "48:00:00")
    local id
    id=$(sub "$ex" $depflag --cpus-per-task=2 --mem=16G --time=$wall --job-name=m15_ch$k \
             --wrap "$jl --threads=2 --gcthreads=1,1 $script chain $outdir $k")
    record "chain_$k" "$id"
    echo "$id"
}

case "$what" in
pilot)
    pre=$(sub_pre)
    j_ds=$(sub_stage dataset 32 64G 02:00:00 "$pre" "dataset")
    j_p1=$(sub_stage pass1   32 64G 04:00:00 "$j_ds" "pass1")
    j_lp=$(sub_stage laplace 32 96G 04:00:00 "$j_p1" "laplace")
    ;;
chains)
    nch=$([ "$smoke" = 1 ] && echo 2 || echo 4)
    for k in $(seq 1 $nch); do sub_chain "$k" "" >/dev/null; done
    ;;
ppc)
    sub_stage ppc 64 128G 06:00:00 "" "ppc" >/dev/null
    ;;
summarize)
    sub_stage summarize 2 16G 01:00:00 "" "summarize" >/dev/null
    ;;
all)
    pre=$(sub_pre)
    j_ds=$(sub_stage dataset 32 64G 02:00:00 "$pre" "dataset")
    j_p1=$(sub_stage pass1   32 64G 04:00:00 "$j_ds" "pass1")
    j_lp=$(sub_stage laplace 32 96G 04:00:00 "$j_p1" "laplace")
    nch=$([ "$smoke" = 1 ] && echo 2 || echo 4)
    cdeps=""
    for k in $(seq 1 $nch); do
        jc=$(sub_chain "$k" "$j_lp")
        cdeps="${cdeps:+$cdeps:}$jc"
    done
    j_ppc=$(sub_stage ppc 64 128G 06:00:00 "$cdeps" "ppc")
    sub_stage summarize 2 16G 01:00:00 "$j_ppc" "summarize" >/dev/null
    ;;
dataset|pass1|laplace)
    cpus=32; mem=64G; wall=04:00:00
    [ "$what" = "laplace" ] && mem=96G
    sub_stage "$what" "$cpus" "$mem" "$wall" "" "$what" >/dev/null
    ;;
*)
    echo "Unknown mode: $what" >&2; exit 1 ;;
esac

echo "Submitted M15 ($what) at $(git rev-parse --short HEAD), SMOKE=$smoke, USE_RATE_RATIO=$use_r:"
cat "$outdir/jobs.tsv"

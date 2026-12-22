#!/bin/bash
# M17 (KIM-190) Slurm launcher for surrogate module swap.
# Usage:
#   dev/scripts/m17_surrogate_swap/launch.sh <outdir> <what>
# Env overrides:
#   PARTITION=auto|milan|skylake   (auto picks milan if up, else skylake)
#   PRIMARY_ARM=auto|active_gp|...
#   MISSPEC_ARM=misspec_narrow|misspec_cliff
set -euo pipefail
if [ $# -lt 1 ]; then
    echo "Usage: $0 <outdir> [precompile|train_data|fit_infer|stage12|fwd_traj|fwd_int|misspec_ppc|score|stage3]" >&2
    exit 1
fi
outdir=$(realpath -m "$1")
what=${2:-stage12}
cd "$(dirname "$(realpath "$0")")/../../.."

case "$outdir/" in */.worktrees/*|*/.claude/worktrees/*)
    echo "outdir $outdir is inside a worktree" >&2; exit 1;; esac
mkdir -p "$outdir/logs"

part=${PARTITION:-auto}
if [ "$part" = "auto" ]; then
    milan_state=$(sinfo -h -p milan -o '%a' | head -n 1 || true)
    if [ "$milan_state" = "up" ]; then
        part=milan
    else
        part=skylake
    fi
fi

if [ "$part" = "milan" ]; then
    feats=$(sinfo -h -N -o '%N %f') || { echo "sinfo failed" >&2; exit 1; }
    excluded=$({ printf '%s\n' dave148 dave149 gina18
                 awk '$2 ~ /(^|,)turin(,|$)/ { print $1 }' <<< "$feats"; } | sort -u | paste -sd, -)
    nodes=(--partition=milan --exclude="$excluded")
else
    nodes=(--partition="$part")
fi

sub() { sbatch --parsable "${nodes[@]}" --ntasks=1 --output="$outdir/logs/%x_%j.log" "$@"; }
record() { printf '%s\t%s\n' "$1" "$2" >> "$outdir/jobs.tsv"; }
jl='source test/julia_env.sh && OPENBLAS_NUM_THREADS=1 julia --project'

smoke=${SMOKE:-0}
primary_arm=${PRIMARY_ARM:-auto}
misspec_arm=${MISSPEC_ARM:-misspec_narrow}
ti_script=dev/scripts/m17_surrogate_swap/train_and_infer.jl
fwd_script=dev/scripts/m17_surrogate_swap/forward_eval.jl
score_script=dev/scripts/m17_surrogate_swap/score_m17.jl

sub_pre() {
    local id
    id=$(sub --export=ALL,SMOKE=$smoke,OPENBLAS_NUM_THREADS=1 \
             --cpus-per-task=1 --mem=24G --time=01:00:00 --job-name=m17_pre \
             --wrap "$jl -e 'using InferCell; println(\"precompiled\")'")
    record precompile "$id"
    echo "$id"
}

sub_ti() {
    local stage=$1 cpus=$2 mem=$3 wall=$4 dep=$5
    local depflag=""
    [ -n "$dep" ] && depflag="--dependency=afterok:$dep"
    local gc=$(( cpus > 1 ? (cpus > 16 ? 8 : cpus / 2) : 1 ))
    local id
    id=$(sub --export=ALL,SMOKE=$smoke,OPENBLAS_NUM_THREADS=1 $depflag \
             --cpus-per-task=$cpus --mem=$mem --time=$wall --job-name=m17_$stage \
             --wrap "$jl --threads=$cpus --gcthreads=$gc,1 $ti_script $stage $outdir")
    record "$stage" "$id"
    echo "$id"
}

sub_fwd() {
    local name=$1 stage=$2 cpus=$3 mem=$4 wall=$5 dep=$6 bidx=$7 nblk=$8
    local depflag=""
    [ -n "$dep" ] && depflag="--dependency=afterok:$dep"
    local gc=$(( cpus > 1 ? (cpus > 16 ? 8 : cpus / 2) : 1 ))
    local ex="--export=ALL,SMOKE=$smoke,PRIMARY_ARM=$primary_arm,MISSPEC_ARM=$misspec_arm,BLOCK_IDX=$bidx,N_BLOCKS=$nblk,OPENBLAS_NUM_THREADS=1"
    local id
    id=$(sub "$ex" $depflag --cpus-per-task=$cpus --mem=$mem --time=$wall --job-name=m17_$name \
             --wrap "$jl --threads=$cpus --gcthreads=$gc,1 $fwd_script $stage $outdir")
    record "$name" "$id"
    echo "$id"
}

sub_score() {
    local dep=$1
    local depflag=""
    [ -n "$dep" ] && depflag="--dependency=afterok:$dep"
    local ex="--export=ALL,SMOKE=$smoke,PRIMARY_ARM=$primary_arm,MISSPEC_ARM=$misspec_arm,OPENBLAS_NUM_THREADS=1"
    local id
    id=$(sub "$ex" $depflag --cpus-per-task=4 --mem=32G --time=01:00:00 --job-name=m17_score \
             --wrap "$jl --threads=4 --gcthreads=2,1 $score_script $outdir")
    record score "$id"
    echo "$id"
}

if [ "$part" = "milan" ]; then
    cpus_traj=64; mem_traj=128G; nblk_traj=$([ "$smoke" = 1 ] && echo 1 || echo 2); wall_traj=03:00:00
    cpus_int=32;  mem_int=64G;   nblk_int=$([ "$smoke" = 1 ] && echo 1 || echo 4);  wall_int=04:00:00
    cpus_mis=32;  mem_mis=64G;   wall_mis=02:00:00
else
    # Skylake nodes have 36 CPUs / 191 GB RAM; split into smaller blocks for fast queueing & wall time
    cpus_traj=32; mem_traj=64G;  nblk_traj=$([ "$smoke" = 1 ] && echo 1 || echo 4); wall_traj=05:00:00
    cpus_int=32;  mem_int=64G;   nblk_int=$([ "$smoke" = 1 ] && echo 1 || echo 8);  wall_int=05:00:00
    cpus_mis=32;  mem_mis=64G;   wall_mis=03:00:00
fi

case "$what" in
precompile)
    sub_pre >/dev/null ;;
train_data)
    sub_ti train_data 32 64G 02:00:00 "" >/dev/null ;;
fit_infer)
    sub_ti fit_infer 16 64G 02:00:00 "" >/dev/null ;;
stage12)
    j1=$(sub_ti train_data 32 64G 02:00:00 "")
    sub_ti fit_infer 16 64G 02:00:00 "$j1" >/dev/null ;;
fwd_traj)
    for b in $(seq 1 "$nblk_traj"); do
        sub_fwd "surr_traj_b$b" surr_traj "$cpus_traj" "$mem_traj" "$wall_traj" "" "$b" "$nblk_traj" >/dev/null
    done ;;
fwd_int)
    for b in $(seq 1 "$nblk_int"); do
        sub_fwd "surr_int_b$b" surr_int "$cpus_int" "$mem_int" "$wall_int" "" "$b" "$nblk_int" >/dev/null
    done ;;
misspec_ppc)
    sub_fwd misspec_ppc misspec_ppc "$cpus_mis" "$mem_mis" "$wall_mis" "" 1 1 >/dev/null ;;
score)
    sub_score "" >/dev/null ;;
stage3)
    deps=""
    for b in $(seq 1 "$nblk_traj"); do
        j=$(sub_fwd "surr_traj_b$b" surr_traj "$cpus_traj" "$mem_traj" "$wall_traj" "" "$b" "$nblk_traj")
        deps="${deps:+$deps:}$j"
    done
    for b in $(seq 1 "$nblk_int"); do
        j=$(sub_fwd "surr_int_b$b" surr_int "$cpus_int" "$mem_int" "$wall_int" "" "$b" "$nblk_int")
        deps="${deps:+$deps:}$j"
    done
    j=$(sub_fwd misspec_ppc misspec_ppc "$cpus_mis" "$mem_mis" "$wall_mis" "" 1 1)
    deps="${deps:+$deps:}$j"
    sub_score "$deps" >/dev/null ;;
*)
    echo "Unknown mode: $what" >&2; exit 1 ;;
esac

echo "Submitted M17 ($what) on partition=$part at $(git rev-parse --short HEAD), SMOKE=$smoke, PRIMARY_ARM=$primary_arm, MISSPEC_ARM=$misspec_arm:"
cat "$outdir/jobs.tsv"

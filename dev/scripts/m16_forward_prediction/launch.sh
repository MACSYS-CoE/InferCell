#!/bin/bash
# M16 M4 Slurm launcher for confirmatory forward prediction, scoring, and plotting.
# Usage:
#   dev/scripts/m16_forward_prediction/launch.sh <outdir> <what>
# what:
#   precompile   precompile InferCell on Milan
#   oracle       oracle_traj + oracle_int
#   prior_traj   prior 105 min trajectory arm (1 block)
#   post_traj    posterior 105 min trajectory arm (2 blocks)
#   prior_int    prior 180 min doubling + CHOLt@0.55 arm (2 blocks)
#   post_int     posterior 180 min doubling + CHOLt@0.55 arm (4 blocks)
#   score        scoring & TSV summaries (score.jl)
#   all          precompile → (oracle, prior_traj, post_traj, prior_int, post_int) → score
set -euo pipefail
if [ $# -lt 1 ]; then
    echo "Usage: $0 <outdir> [precompile|oracle|oracle_traj|oracle_int|prior_traj|post_traj|prior_int|post_int|score|all]" >&2
    exit 1
fi
outdir=$(realpath -m "$1")
what=${2:-all}
cd "$(dirname "$(realpath "$0")")/../../.."

if [ -n "$(git branch -r --contains HEAD)" ]; then
    source dev/scripts/launcher_guard.sh
else
    case "$outdir/" in */.worktrees/*|*/.claude/worktrees/*)
        echo "outdir $outdir is inside a worktree" >&2; exit 1;; esac
    wts=$(git worktree list --porcelain) || { echo "git worktree list failed" >&2; exit 1; }
    while read -r wt; do
        case "$outdir/" in "$wt"/*) echo "outdir $outdir is inside the worktree $wt" >&2; exit 1;; esac
    done < <(printf '%s\n' "$wts" | sed -n 's/^worktree //p')
    st=$(git status --porcelain -- :/src :/test :/dev/scripts :/Project.toml :/Manifest.toml) ||
        { echo "git status failed" >&2; exit 1; }
    if [ -n "$st" ]; then
        echo "the tree is dirty; commit changes before launching" >&2; exit 1
    fi
    echo "WARNING: HEAD $(git rev-parse --short HEAD) is local (not on a remote branch); launching locally committed code." >&2
    mkdir -p "$outdir/logs"
    feats=$(sinfo -h -N -o '%N %f') || { echo "sinfo failed" >&2; exit 1; }
    excluded=$({ printf '%s\n' dave148 dave149 gina18
                 awk '$2 ~ /(^|,)turin(,|$)/ { print $1 }' <<< "$feats"; } | sort -u | paste -sd, -)
    nodes=(--partition=milan --exclude="$excluded")
    sub() { sbatch --parsable "${nodes[@]}" --ntasks=1 --output="$outdir/logs/%x_%j.log" "$@"; }
    record() { printf '%s\t%s\n' "$1" "$2" >> "$outdir/jobs.tsv"; }
    run='if [ -f test/julia_env.sh ]; then source test/julia_env.sh; else unset JULIA_DEPOT_PATH JULIA_PKG_OFFLINE; module load julia/1.10.5; fi; OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-1} julia --project'
fi

smoke=${SMOKE:-0}
pipe=dev/scripts/m16_forward_prediction/pipeline.jl
score_jl=dev/scripts/m16_forward_prediction/score.jl
jl=$run

sub_pre() {
    local id
    id=$(sub --export=ALL,SMOKE=$smoke,OPENBLAS_NUM_THREADS=1 \
             --cpus-per-task=1 --mem=24G --time=01:00:00 --job-name=m16_m4_pre \
             --wrap "$jl -e 'using InferCell; println(\"precompiled\")'")
    record precompile "$id"
    echo "$id"
}

sub_stage() {
    local name=$1 stage=$2 cpus=$3 mem=$4 wall=$5 dep=$6 bidx=$7 nblk=$8
    local depflag=""
    [ -n "$dep" ] && depflag="--dependency=afterok:$dep"
    local gc=$(( cpus > 1 ? (cpus > 16 ? 8 : cpus / 2) : 1 ))
    local ex="--export=ALL,SMOKE=$smoke,BLOCK_IDX=$bidx,N_BLOCKS=$nblk,OPENBLAS_NUM_THREADS=1"
    local id
    id=$(sub "$ex" $depflag --cpus-per-task=$cpus --mem=$mem --time=$wall --job-name=m16_$name \
             --wrap "$jl --threads=$cpus --gcthreads=$gc,1 $pipe $stage $outdir")
    record "$name" "$id"
    echo "$id"
}

sub_score() {
    local dep=$1
    local depflag=""
    [ -n "$dep" ] && depflag="--dependency=afterok:$dep"
    local wall=$([ "$smoke" = 1 ] && echo "00:30:00" || echo "01:00:00")
    local ex="--export=ALL,SMOKE=$smoke,OPENBLAS_NUM_THREADS=1"
    local id
    id=$(sub "$ex" $depflag --cpus-per-task=4 --mem=32G --time=$wall --job-name=m16_score \
             --wrap "$jl --threads=4 --gcthreads=2,1 $score_jl $outdir")
    record score "$id"
    echo "$id"
}

cpus_traj=$([ "$smoke" = 1 ] && echo 32 || echo 64)
mem_traj=$([ "$smoke" = 1 ] && echo 64G || echo 128G)
wall_otraj=$([ "$smoke" = 1 ] && echo "00:30:00" || echo "03:00:00")
wall_traj=$([ "$smoke" = 1 ] && echo "00:30:00" || echo "03:00:00")
wall_int=$([ "$smoke" = 1 ] && echo "00:30:00" || echo "04:00:00")

nblk_post_traj=$([ "$smoke" = 1 ] && echo 1 || echo 2)
nblk_prior_int=$([ "$smoke" = 1 ] && echo 1 || echo 2)
nblk_post_int=$([ "$smoke" = 1 ] && echo 1 || echo 4)

case "$what" in
precompile)
    sub_pre >/dev/null
    ;;
oracle_traj)
    sub_stage oracle_traj oracle_traj 32 64G "$wall_otraj" "" 1 1 >/dev/null
    ;;
oracle_int)
    sub_stage oracle_int oracle_int 32 64G "$wall_int" "" 1 1 >/dev/null
    ;;
oracle)
    sub_stage oracle_traj oracle_traj 32 64G "$wall_otraj" "" 1 1 >/dev/null
    sub_stage oracle_int  oracle_int  32 64G "$wall_int"   "" 1 1 >/dev/null
    ;;
prior_traj)
    sub_stage prior_traj prior_traj "$cpus_traj" "$mem_traj" "$wall_traj" "" 1 1 >/dev/null
    ;;
post_traj)
    for b in $(seq 1 "$nblk_post_traj"); do
        sub_stage "post_traj_b$b" post_traj "$cpus_traj" "$mem_traj" "$wall_traj" "" "$b" "$nblk_post_traj" >/dev/null
    done
    ;;
prior_int)
    for b in $(seq 1 "$nblk_prior_int"); do
        sub_stage "prior_int_b$b" prior_int 32 64G "$wall_int" "" "$b" "$nblk_prior_int" >/dev/null
    done
    ;;
post_int)
    for b in $(seq 1 "$nblk_post_int"); do
        sub_stage "post_int_b$b" post_int 32 64G "$wall_int" "" "$b" "$nblk_post_int" >/dev/null
    done
    ;;
score)
    sub_score "" >/dev/null
    ;;
all)
    pre=$(sub_pre)
    deps=""
    j=$(sub_stage oracle_traj oracle_traj 32 64G "$wall_otraj" "$pre" 1 1); deps="$j"
    j=$(sub_stage oracle_int  oracle_int  32 64G "$wall_int"   "$pre" 1 1); deps="$deps:$j"
    j=$(sub_stage prior_traj  prior_traj  "$cpus_traj" "$mem_traj" "$wall_traj" "$pre" 1 1); deps="$deps:$j"
    for b in $(seq 1 "$nblk_post_traj"); do
        j=$(sub_stage "post_traj_b$b" post_traj "$cpus_traj" "$mem_traj" "$wall_traj" "$pre" "$b" "$nblk_post_traj")
        deps="$deps:$j"
    done
    for b in $(seq 1 "$nblk_prior_int"); do
        j=$(sub_stage "prior_int_b$b" prior_int 32 64G "$wall_int" "$pre" "$b" "$nblk_prior_int")
        deps="$deps:$j"
    done
    for b in $(seq 1 "$nblk_post_int"); do
        j=$(sub_stage "post_int_b$b" post_int 32 64G "$wall_int" "$pre" "$b" "$nblk_post_int")
        deps="$deps:$j"
    done
    sub_score "$deps" >/dev/null
    ;;
*)
    echo "Unknown mode: $what" >&2; exit 1 ;;
esac

echo "Submitted M16 M4 ($what) at $(git rev-parse --short HEAD), SMOKE=$smoke:"
cat "$outdir/jobs.tsv"

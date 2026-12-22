#!/bin/bash
# M16 M2 Slurm launcher for exploratory target/dose scan & Prior/Posterior variance audit.
# Usage:
#   dev/scripts/m16_forward_prediction/scan_launch.sh <outdir> <what>
# what:
#   m2a          precompile → m2a target/dose screen (~7 active CPU-h)
#   m2a_fine     fine-dose screen at u_true_pub (~6 active CPU-h)
#   m2a_lipid    lipid/membrane/uptake & kcat_cap screen at u_true_pub (~3-4 active CPU-h)
#   m2b          m2b_block (2 blocks) + m2b_full838 (2 blocks) + m2b_post (4 blocks) → m2_summarize
#   m2b_block    6D prior draws × 20 cells × (baseline + top targets) in 2 blocks
#   m2b_full838  838D prior draws × 20 cells × (baseline + top targets) in 2 blocks
#   m2b_post     80 M15 posterior draws × 50 cells × (baseline + top targets) in 4 blocks
#   m2_summarize summarize m2b results (paired/unpaired ΔT, s², linear_indices, mc_share, VRF)
#   all          precompile → m2a → m2b_* → m2_summarize
set -euo pipefail
if [ $# -lt 1 ]; then
    echo "Usage: $0 <outdir> [m2a|m2a_fine|m2a_lipid|m2b|m2b_block|m2b_full838|m2b_post|m2_summarize|all]" >&2
    exit 1
fi
outdir=$(realpath -m "$1")
what=${2:-m2a}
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
targets=${M2B_TARGETS:-}
script=dev/scripts/m16_forward_prediction/scan.jl
jl=$run

sub_pre() {
    local id
    id=$(sub --export=ALL,SMOKE=$smoke,OPENBLAS_NUM_THREADS=1 \
             --cpus-per-task=1 --mem=24G --time=01:00:00 --job-name=m16_m2_pre \
             --wrap "$jl -e 'using InferCell; println(\"precompiled\")'")
    record precompile "$id"
    echo "$id"
}

sub_stage() {
    local name=$1 stage=$2 cpus=$3 mem=$4 wall=$5 dep=$6 bidx=$7 nblk=$8
    local depflag=""
    [ -n "$dep" ] && depflag="--dependency=afterok:$dep"
    local gc=$(( cpus > 1 ? (cpus > 16 ? 8 : cpus / 2) : 1 ))
    local ex="--export=ALL,SMOKE=$smoke,M2B_TARGETS=$targets,BLOCK_IDX=$bidx,N_BLOCKS=$nblk,OPENBLAS_NUM_THREADS=1"
    local id
    id=$(sub "$ex" $depflag --cpus-per-task=$cpus --mem=$mem --time=$wall --job-name=m16_$name \
             --wrap "$jl --threads=$cpus --gcthreads=$gc,1 $script $stage $outdir")
    record "$name" "$id"
    echo "$id"
}

submit_m2b() {
    local dep=$1
    local nblk_prior=$([ "$smoke" = 1 ] && echo 1 || echo 2)
    local nblk_post=$([ "$smoke" = 1 ] && echo 1 || echo 4)
    local wall_m2b=$([ "$smoke" = 1 ] && echo "00:30:00" || echo "03:00:00")
    local j deps=""
    for b in $(seq 1 "$nblk_prior"); do
        j=$(sub_stage "m2b_block_b$b" m2b_block 32 64G "$wall_m2b" "$dep" "$b" "$nblk_prior")
        deps="${deps:+$deps:}$j"
    done
    for b in $(seq 1 "$nblk_prior"); do
        j=$(sub_stage "m2b_full838_b$b" m2b_full838 32 64G "$wall_m2b" "$dep" "$b" "$nblk_prior")
        deps="${deps:+$deps:}$j"
    done
    for b in $(seq 1 "$nblk_post"); do
        j=$(sub_stage "m2b_post_b$b" m2b_post 32 64G "$wall_m2b" "$dep" "$b" "$nblk_post")
        deps="${deps:+$deps:}$j"
    done
    sub_stage m2_summarize m2_summarize 2 16G 00:30:00 "$deps" 1 1 >/dev/null
}

case "$what" in
m2a)
    pre=$(sub_pre)
    wall_a=$([ "$smoke" = 1 ] && echo "00:30:00" || echo "02:00:00")
    sub_stage m2a m2a 32 64G "$wall_a" "$pre" 1 1 >/dev/null
    ;;
m2a_fine|m2a_lipid)
    wall_a=$([ "$smoke" = 1 ] && echo "00:30:00" || echo "02:00:00")
    sub_stage "$what" "$what" 32 64G "$wall_a" "" 1 1 >/dev/null
    ;;
m2b)
    submit_m2b ""
    ;;
m2b_block|m2b_full838)
    nblk_prior=$([ "$smoke" = 1 ] && echo 1 || echo 2)
    wall_m2b=$([ "$smoke" = 1 ] && echo "00:30:00" || echo "03:00:00")
    for b in $(seq 1 "$nblk_prior"); do
        sub_stage "${what}_b$b" "$what" 32 64G "$wall_m2b" "" "$b" "$nblk_prior" >/dev/null
    done
    ;;
m2b_post)
    nblk_post=$([ "$smoke" = 1 ] && echo 1 || echo 4)
    wall_m2b=$([ "$smoke" = 1 ] && echo "00:30:00" || echo "03:00:00")
    for b in $(seq 1 "$nblk_post"); do
        sub_stage "m2b_post_b$b" m2b_post 32 64G "$wall_m2b" "" "$b" "$nblk_post" >/dev/null
    done
    ;;
m2_summarize)
    sub_stage m2_summarize m2_summarize 2 16G 00:30:00 "" 1 1 >/dev/null
    ;;
all)
    pre=$(sub_pre)
    wall_a=$([ "$smoke" = 1 ] && echo "00:30:00" || echo "02:00:00")
    j_a=$(sub_stage m2a m2a 32 64G "$wall_a" "$pre" 1 1)
    submit_m2b "$j_a"
    ;;
*)
    echo "Unknown mode: $what" >&2; exit 1 ;;
esac

echo "Submitted M16 M2 ($what) at $(git rev-parse --short HEAD), SMOKE=$smoke, M2B_TARGETS=${targets:-<auto from m2a>}:"
cat "$outdir/jobs.tsv"

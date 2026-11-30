#!/bin/bash
# KIM-228: submit pool_gradient.jl's stages to Slurm, from a clean worktree at a pushed commit.
#   dev/scripts/fullcell_chain_cost/transcript/pool_gradient.sh <mode> <outdir>
# Modes:
#   data       KIM-185's data stage at this commit, and the identity check (one CPU)
#   serial     item 1, the serial timings and checks (a) and (b) (one CPU), after data.jls
#   threaded   the timings on W workers (THREADS CPUs, default 32), after data.jls
#   all        data, then serial and threaded side by side
#   fd_diag    fd_diagnose.jl on 16 CPUs, after a serial stage has written pg_serial.jls
# Job ids go to <outdir>/jobs.tsv, logs to <outdir>/logs, each submission's commit to
# <outdir>/COMMIT. SMOKE=1 and WORKERS pass through to the jobs.
set -euo pipefail
mode=${1:?give the mode}
outdir=$(realpath -m "${2:?give the output directory}")
cd "$(dirname "$(realpath "$0")")/../../../.."   # the repo root, wherever this is run from
source dev/scripts/launcher_guard.sh
script=dev/scripts/fullcell_chain_cost/transcript/pool_gradient.jl
git rev-parse HEAD >> "$outdir/COMMIT"
smoke=${SMOKE:-0}
threads=${THREADS:-32}
workers=${WORKERS:-}
env=(--export=ALL,SMOKE="$smoke",WORKERS="$workers",OPENBLAS_NUM_THREADS=1,JULIA_PKG_OFFLINE=1)
jl='export EBROOTJULIA=/apps/modules/software/Julia/1.10.5; export PATH="$EBROOTJULIA/bin:$PATH"; julia --project'
after() { [ -n "$1" ] && echo "--dependency=afterok:$1" || true; }

submit() {  # name cpus mem time dependency julia-flags stage
    local j
    j=$(sub --cpus-per-task="$2" --mem="$3" --time="$4" --job-name="kim228_$1" "${env[@]}" $(after "$5") \
            --wrap "$jl $6 $script $7 $outdir")
    record "$1" "$j"
    echo "$j"
}
data() { submit data 1 8G 02:00:00 "${1:-}" "" data; }
serial() { submit serial 1 24G 06:00:00 "${1:-}" "" serial; }
fd_diag() {
    local j
    j=$(sub --cpus-per-task=16 --mem=32G --time=02:00:00 --job-name=kim228_fd_diag "${env[@]}" \
            --wrap "$jl --threads=16 --gcthreads=8,1 dev/scripts/fullcell_chain_cost/transcript/fd_diagnose.jl $outdir")
    record fd_diag "$j"
    echo "$j"
}
threaded() { submit threaded "$threads" 48G 04:00:00 "${1:-}" "--threads=$threads --gcthreads=$((threads / 2 > 0 ? threads / 2 : 1)),1" threaded; }

case "$mode" in
    data) data ;;
    serial) serial ;;
    threaded) threaded ;;
    fd_diag) fd_diag ;;
    all)
        d=$(data)
        serial "$d"
        threaded "$d" ;;
    *) echo "unknown mode $mode" >&2; exit 1 ;;
esac

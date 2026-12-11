#!/bin/bash
#SBATCH --job-name=kim262-doubling
#SBATCH --partition=milan
#SBATCH --exclude=dave148,dave149,gina18
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=test/syn3a_doubling_%j.log

# KIM-262: the full cell's doubling time over whole cycles (test_syn3a_doubling.jl).
# Run from the repo root:  sbatch test/syn3a/api/doubling.slurm
set -euo pipefail
source test/julia_env.sh
export OPENBLAS_NUM_THREADS=1
echo "Node: $(hostname) ($(lscpu | sed -n 's/^Model name: *//p'))"
echo "HEAD: $(git rev-parse --short HEAD)$(test -z "$(git status --porcelain -- src test Project.toml Manifest.toml)" || echo ' (tree dirty)')"
julia --project --threads=8 test/syn3a/api/test_syn3a_doubling.jl
echo "Finished at $(date)"

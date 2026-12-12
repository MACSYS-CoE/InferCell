#!/bin/bash
#SBATCH --job-name=infercell_syn3a
#SBATCH --partition=milan
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=test/syn3a_%j.log

# KIM-261: the full syn3A engine's gated group (INFERCELL_SYN3A_TESTS), outside
# Pkg.test's 3 h wall: whole cell cycles against SpeedyCell's digests, equal seeds, and
# serial == 8 threads (test/syn3a/engine/test_syn3a_cycle.jl), and the component checks
# with the ODE step gated, as bounds checks are at their default here
# (test_syn3a_engine.jl). About 15 minutes.
# Run from the repo root:  sbatch test/run_syn3a_tests.slurm
# The turin (Zen5) nodes refuse a cache compiled on Zen3, as launcher_guard.sh says;
# add --exclude for them if the partition reaches one.

source test/julia_env.sh   # Julia 1.11.9 and its depot (KIM-236)
export INFERCELL_SYN3A_TESTS=true OPENBLAS_NUM_THREADS=1

echo "Running InferCell's syn3A engine group at $(date)"
echo "Node: $(hostname) ($(lscpu | sed -n 's/^Model name: *//p'))"
echo "HEAD: $(git rev-parse --short HEAD)$(test -z "$(git status --porcelain -- src test Project.toml Manifest.toml)" || echo ' (tree dirty)')"
echo ""

julia --project --threads=8 -e 'using Test; include("test/syn3a/engine/test_syn3a_engine.jl"); include("test/syn3a/engine/test_syn3a_cycle.jl")'

echo ""
echo "Finished at $(date)"

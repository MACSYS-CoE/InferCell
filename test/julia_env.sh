# Sourced by every Slurm script and by dev/scripts/launcher_guard.sh's `run`, from the
# repo root: Julia 1.11.9 and its depot (KIM-236). The cluster has no 1.11 module, so
# the binary is called by path. The depot is on /fred, so it survives ~/.julia being
# emptied; its first entry holds the General registry and the packages this Manifest
# needs, and the second is the shared 1.11 depot it reuses.
#
# Compute nodes have no network. Install from the login node first, with precompiling
# left to the job:
#   source test/julia_env.sh; JULIA_PKG_OFFLINE=false JULIA_PKG_PRECOMPILE_AUTO=0 \
#     julia --project -e 'using Pkg; Pkg.instantiate()'
# Pkg.test also needs the test-only packages (Aqua) in the depot:
#   JULIA_PKG_OFFLINE=false julia -e 'using Pkg; Pkg.activate(temp = true); Pkg.add("Aqua")'
export PATH=/fred/oz022/tkimpson/julia-1.11.9/bin:$PATH
export JULIA_DEPOT_PATH=/fred/oz022/tkimpson/infercell-depot-1.11:/fred/oz022/tkimpson/julia_depot
export JULIA_PKG_OFFLINE=${JULIA_PKG_OFFLINE:-true}

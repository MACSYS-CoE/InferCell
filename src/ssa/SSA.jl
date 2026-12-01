# --- vendored: begin header ---
# From LowPrecSSA (Tom Kimpson), code/LowPrecSSA/src/LowPrecSSA.jl in
# github.com/tomkimpson/wcm-rdme-lowprec at commit cb0abb6 (KIM-237). MIT licence, as
# InferCell's (LICENSE). Below this header the file is upstream's with whole lines
# removed and the module renamed from LowPrecSSA to SSA, and nothing else:
# dev/scripts/ssa_vendor_check/diff_upstream.sh checks that. InferCell includes this
# module but does not `using` it: refer to it as `InferCell.SSA`.
# --- vendored: end header ---
module SSA

export Reaction, Network, nreactions, nspecies, with_precision, propensity, dependents
export rng_key
export load_lm_export

include("rng.jl")
include("network.jl")
include("models.jl")
include("ssa.jl")
include("threaded.jl")
include("io.jl")

end

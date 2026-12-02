# --- vendored: begin header ---
# From LowPrecSSA (Tom Kimpson), code/LowPrecSSA/src/LowPrecSSA.jl in
# github.com/tomkimpson/wcm-rdme-lowprec at commit cb0abb6 (KIM-237). MIT licence, as
# InferCell's (LICENSE). Below this header the file is upstream's with whole lines
# removed and the module renamed from LowPrecSSA to SSA, and nothing else:
# dev/scripts/ssa_vendor_check/diff_upstream.sh checks that. InferCell includes this
# module but does not `using` it: refer to it as `InferCell.SSA`. Upstream's export lines
# are removed too, so every name is qualified (`SSA.propensity`), and docs/make.jl's
# `checkdocs = :exports` does not require these docstrings in the manual.
# --- vendored: end header ---
module SSA

include("rng.jl")
include("network.jl")
include("models.jl")
include("ssa.jl")
include("threaded.jl")
include("io.jl")

end

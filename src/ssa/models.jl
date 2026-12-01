# --- vendored: begin header ---
# From LowPrecSSA (Tom Kimpson), code/LowPrecSSA/src/models.jl in
# github.com/tomkimpson/wcm-rdme-lowprec at commit cb0abb6 (KIM-237). MIT licence, as
# InferCell's (LICENSE). Below this header the file is upstream's with whole lines
# removed, and nothing else: dev/scripts/ssa_vendor_check/diff_upstream.sh
# checks that.
# --- vendored: end header ---
"""
    Model

A network with initial counts and species names.
"""
struct Model{N<:Network}
    name::String
    net::N
    x0::Vector{Int32}
    species::Vector{String}
end

Model(name, reactions, x0, species) = Model(name, Network(reactions, length(species)), Int32.(x0), species)

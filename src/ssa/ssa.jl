# --- vendored: begin header ---
# From LowPrecSSA (Tom Kimpson), code/LowPrecSSA/src/ssa.jl in
# github.com/tomkimpson/wcm-rdme-lowprec at commit cb0abb6 (KIM-237). MIT licence, as
# InferCell's (LICENSE). Below this header the file is upstream's with whole lines
# removed, and nothing else: dev/scripts/ssa_vendor_check/diff_upstream.sh
# checks that.
# --- vendored: end header ---
# Precision (spec D4): propensities are stored as `Tprop` (the network's rate type);
# a₀, partial sums, the selection threshold and τ are `Tacc`; time is Float64; counts
# are Int32. Uniforms are 32-bit or wider (D5), from `event_uniforms`.

# Fire reaction j in trajectory i, then recompute its dependents' propensities.
Base.@propagate_inbounds function fire!(X, A, net, i, j)
    for p in net.nptr[j]:(net.nptr[j+1]-Int32(1))
        X[i, net.nspec[p]] += net.ndelta[p]
    end
    for p in net.dptr[j]:(net.dptr[j+1]-Int32(1))
        k = net.dlist[p]
        A[i, k] = propensity(net, X, i, k)
    end
end

# Sum of block b's propensities, in order.
Base.@propagate_inbounds function block_sum(A, i, b, B, M, ::Type{Tacc}) where {Tacc}
    s = zero(Tacc)
    for j in ((b - 1) * B + 1):min(b * B, M)
        s += Tacc(A[i, j])
    end
    return s
end

"""
    affected_blocks(net, blocksize) -> (bptr, blist)

CSR lists of the blocks holding each reaction's dependents.
"""
function affected_blocks(net::Network, blocksize::Integer)
    lists = [sort!(unique((Int.(dependents(net, j)) .- 1) .÷ blocksize .+ 1)) for j in 1:nreactions(net)]
    return csr_ptr(length.(lists)), Int32.(reduce(vcat, lists; init=Int[]))
end

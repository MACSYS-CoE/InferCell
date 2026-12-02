# --- vendored: begin header ---
# From LowPrecSSA (Tom Kimpson), code/LowPrecSSA/src/threaded.jl in
# github.com/tomkimpson/wcm-rdme-lowprec at commit cb0abb6 (KIM-237). MIT licence, as
# InferCell's (LICENSE). Below this header the file is upstream's with whole lines
# removed, and nothing else: dev/scripts/ssa_vendor_check/diff_upstream.sh
# checks that.
# --- vendored: end header ---
# One trajectory's state seen as a 1 × n matrix, so the kernels' helpers
# (`propensity`, `fire!`, `block_sum`) run unchanged with trajectory index 1.
struct OneRow{T,V<:AbstractVector{T}} <: AbstractMatrix{T}
    v::V
end
Base.size(r::OneRow) = (1, length(r.v))
Base.@propagate_inbounds Base.getindex(r::OneRow, i::Integer, j::Integer) = r.v[j]
Base.@propagate_inbounds Base.setindex!(r::OneRow, x, i::Integer, j::Integer) = (r.v[j] = x; r)

# The waiting time and the uniforms, as in the kernels. Returns (t_next, u2).
@inline function next_time(t, a0::Tacc, key, ev, tscale) where {Tacc}
    if a0 > zero(Tacc)
        u1, u2 = event_uniforms(Tacc, key, ev)
        return t + tscale * Float64(-log(u1) / a0), u2
    end
    return Inf, zero(Tacc)
end

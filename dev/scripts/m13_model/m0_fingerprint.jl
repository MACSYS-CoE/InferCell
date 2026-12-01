# KIM-241 item 1: M0's dataset must not move when the M13 switches are off.
#
# Hashes every field of `m0_dataset(16_200_001)` (50 cells, M0's 600 s) that carries
# data, field by field, with SHA-256 over the raw Float64/Int bytes. Run it at
# main's commit and on the branch, and compare the two files: every line must
# match (bitwise).
#
#   julia --project dev/scripts/m13_model/m0_fingerprint.jl <out.tsv> [m0 | m13off]
#
# `m0` (the default) hashes `m0_dataset`, so it runs unchanged at any commit since
# M0's bulk observations landed (2026-10-05). `m13off` hashes the same replicate
# built through M13 with both switches off, `m13_dataset(16_200_001; replication =
# false, charging = :ode)`, on a commit that has it. ~2 CPU-min each.

using InferCell
using SHA

const REPLICATE = 16_200_001
const FIELDS = (:truth, :seeds, :noise_seed, :times, :species, :latent, :genes,
                :transcripts, :observed, :observed_species, :sigma, :bulk, :bulk_seed)

h(x::AbstractArray{<:Real}) = bytes2hex(sha256(reinterpret(UInt8, vec(collect(Float64, x)))))
h(x::AbstractArray) = bytes2hex(sha256(join(string.(vec(x)), ",")))
h(x::Real) = h([x])
h(x) = bytes2hex(sha256(repr(x)))

function main(out, mode = "m0")
    ds = mode == "m0" ? m0_dataset(REPLICATE) :
         mode == "m13off" ? m13_dataset(REPLICATE; replication = false, charging = :ode) :
         error("mode must be m0 or m13off, not $mode")
    rows = Tuple{String, String}[]
    for f in FIELDS
        v = getproperty(ds, f)
        if f === :truth
            push!(rows, ("truth.names", h(string.(first.(v.values)))))
            v = last.(v.values)
        end
        push!(rows, (String(f), h(v)))
    end
    open(out, "w") do io
        foreach(r -> println(io, r[1], '\t', r[2]), rows)
    end
    foreach(r -> println(r[1], '\t', r[2]), rows)
end

main(ARGS...)

# KIM-241: hash m13_dataset(seed) field by field, to show two commits build the same
# M13 data (used to show the review's last code commits changed no behaviour).
#
#   julia --project=<worktree at a commit> dev/scripts/m13_model/m13_fingerprint.jl \
#       <out.tsv> <ncells> <seed> [<seed> …]

using InferCell
using SHA

const FIELDS = (:seeds, :noise_seed, :times, :species, :latent, :genes, :transcripts,
                :observed, :observed_species, :sigma, :bulk, :bulk_seed)

h(x::AbstractArray{<:Real}) = bytes2hex(sha256(reinterpret(UInt8, vec(collect(Float64, x)))))
h(x::AbstractArray) = bytes2hex(sha256(join(string.(vec(x)), ",")))
h(x::Real) = h([x])
h(x) = bytes2hex(sha256(repr(x)))

function main(out, ncells, seeds...)
    open(out, "w") do io
        for s in parse.(Int, seeds)
            ds = m13_dataset(s; ncells = parse(Int, ncells))
            println(io, s, "\ttruth.names\t", h(string.(first.(ds.truth.values))))
            println(io, s, "\ttruth\t", h(last.(ds.truth.values)))
            for f in FIELDS
                println(io, s, '\t', f, '\t', h(getproperty(ds, f)))
            end
            flush(io)
        end
    end
    print(read(out, String))
end

main(ARGS...)

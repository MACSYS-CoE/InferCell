# KIM-241 item 4: `m13_dataset(seed)` is a function of its seed, and what a 600 s
# M13 cell costs.
#
# Builds `m13_dataset(24_100_001)` (50 cells, 600 s) twice in one process and
# hashes every data field of each with SHA-256 (the fingerprint's hashes); all must
# match. Reports the wall seconds per 600 s cell of the second build (the first
# carries compilation), beside cost_pilot_kim38's 1.74 s for M0.
#
#   julia --project dev/scripts/m13_model/dataset_check.jl

using InferCell
using SHA
using Printf

const SEED = 24_100_001
const FIELDS = (:seeds, :noise_seed, :times, :species, :latent, :genes, :transcripts,
                :observed, :observed_species, :sigma, :bulk, :bulk_seed)

h(x::AbstractArray{<:Real}) = bytes2hex(sha256(reinterpret(UInt8, vec(collect(Float64, x)))))
h(x::AbstractArray) = bytes2hex(sha256(join(string.(vec(x)), ",")))
h(x::Real) = h([x])
h(x) = bytes2hex(sha256(repr(x)))

fingerprint(ds) = vcat(["truth.names" => h(string.(first.(ds.truth.values))),
                        "truth" => h(last.(ds.truth.values))],
                       [String(f) => h(getproperty(ds, f)) for f in FIELDS])

function main()
    t1 = @elapsed a = m13_dataset(SEED)
    t2 = @elapsed b = m13_dataset(SEED)
    fa, fb = fingerprint(a), fingerprint(b)
    for (x, y) in zip(fa, fb)
        println(x[1], '\t', x[2], '\t', x[2] == y[2] ? "equal" : "DIFFERENT")
    end
    println("all fields equal: ", fa == fb)
    println("truth: ", a.truth.values)
    @printf("sigma %.6g\n", a.sigma)
    n = length(a.seeds)
    @printf("wall s: first build %.1f, second %.1f; second per 600 s cell %.2f s (M0: 1.74 s)\n",
            t1, t2, t2 / n)
    G = [findfirst(==(gene_state(g)), a.species) for g in M13_FORK_GENES]
    final = a.latent[:, G, end]
    @printf("cells with ptsG copied by 600 s: %d of %d; GAPD: %d of %d\n",
            count(>(1), final[:, 1]), n, count(>(1), final[:, 2]), n)
end

main()

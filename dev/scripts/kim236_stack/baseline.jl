# KIM-236: fingerprints of the outputs the stack upgrade must not move, written so
# that a run on the old stack (Julia 1.10.5, the root Manifest before KIM-236) and a
# run on the new one (Julia 1.11.9, the pin's SciML generation) can be compared line
# by line. A line that differs is a fixture that moved.
#
#   julia --project dev/scripts/kim236_stack/baseline.jl <mode> <out.tsv>
#
# Modes (each its own job; the Spec's correctness checks name the first four):
#   m0           every data field of `m0_dataset(16_200_001)` (50 cells, M0's 600 s);
#                the same fields as KIM-241's `m13_model/m0_fingerprint.jl`
#   corea_small  `corea_dataset(17_200_001; ncells = 2, horizon = 120.0)`, the
#                reproducibility test's call (test/test_corea_mixed.jl)
#   corea_pilot  KIM-92's pilot dataset rebuilt from its recipe: `corea_dataset(
#                17_200_001; ncells = 200, horizon = COREA_CYCLE_S, fit_to =
#                COREA_FIT_S, targets = COREA_TARGETS)`; KIM-99's timing reads it
#   pilot_file   the same dataset as KIM-92 serialized it (dataset.jls, 2026-11-10);
#                on the old stack it should equal corea_pilot line for line
#   predict      test_predict_trajectory.jl's point mass at the truth on the reduced
#                model (2 cells, 120 s, do(ptsG) at dose 0.3, Xoshiro(7)): the seeds,
#                each cell's q and failure, and each cell's trajectory
#
# Hashes are SHA-256 over the raw Float64 bytes of numeric arrays, so equal lines mean
# bitwise-equal values. The header records the commit, Julia version, host and CPU.

using InferCell
using SHA
using Random
using Serialization

const FIELDS = (:truth, :seeds, :noise_seed, :times, :species, :latent, :genes,
                :transcripts, :observed, :observed_species, :sigma, :bulk, :bulk_seed)
const PILOT_FILE = "/fred/oz022/tkimpson/infercell-kim92-pilot-2026-11-10/dataset.jls"

h(x::AbstractArray{<:Real}) = bytes2hex(sha256(reinterpret(UInt8, vec(collect(Float64, x)))))
h(x::AbstractArray) = bytes2hex(sha256(join(string.(vec(x)), ",")))
h(x::Real) = h([x])
h(x) = bytes2hex(sha256(repr(x)))

function dataset_rows(ds)
    rows = Tuple{String, String}[]
    for f in FIELDS
        hasproperty(ds, f) || continue
        v = getproperty(ds, f)
        if f === :truth
            push!(rows, ("truth.names", h(string.(first.(v.values)))))
            v = last.(v.values)
        end
        push!(rows, (String(f), h(v)))
    end
    return rows
end

function predict_rows()
    M = LAC_EXPORT_METER
    tx = [transcript_state(:JCVISYN3A_0779), transcript_state(:JCVISYN3A_0607)]
    ms = d11_models()
    nominal = nominal_parameter_values(metered(ms))
    rng = Xoshiro(94)
    θ = [nominal[t] * exp(0.05 * randn(rng)) for t in COREA_TARGETS]
    pd = PosteriorDraws(COREA_TARGETS, permutedims(θ), [0.3], [1], [1], nothing,
                        Dict(vcat(COREA_TARGETS .=> θ, :sigma_b => 0.3)), (kind = :test,))
    S = vcat([M, :M_gtp_c], tx)
    kd = Knockdown(; param = promoter_param(:JCVISYN3A_0779), dose = 0.3)
    full = predict(ms, pd; horizon = 120.0, n_cells = 2, rng = Xoshiro(7), threads = false,
                   trajectory = S, intervention = kd)
    rows = Tuple{String, String}[("theta", h(θ)), ("seeds", h(full.seeds))]
    for (i, c) in enumerate(full.cells[1, 1])
        push!(rows, ("cell$i.q", h(c.q)))
        push!(rows, ("cell$i.failure", string(c.failure)))
        push!(rows, ("cell$i.trajectory", h(c.trajectory.values)))
    end
    return rows
end

function rows_for(mode)
    mode == "m0" && return dataset_rows(m0_dataset(16_200_001))
    mode == "corea_small" && return dataset_rows(corea_dataset(17_200_001; ncells = 2,
                                                               horizon = 120.0))
    mode == "corea_pilot" && return dataset_rows(corea_dataset(17_200_001; ncells = 200,
                                                               horizon = COREA_CYCLE_S,
                                                               fit_to = COREA_FIT_S,
                                                               targets = COREA_TARGETS))
    mode == "pilot_file" && return dataset_rows(deserialize(PILOT_FILE).result)
    mode == "predict" && return predict_rows()
    error("unknown mode $mode: m0, corea_small, corea_pilot, pilot_file or predict")
end

function main(mode, out)
    commit = strip(read(`git rev-parse HEAD`, String))
    cpu = Sys.cpu_info()[1].model
    t = @elapsed rows = rows_for(mode)
    open(out, "w") do io
        println(io, "# mode=$mode commit=$commit julia=$VERSION host=$(gethostname()) ",
                "cpu=$(strip(cpu)) job=$(get(ENV, "SLURM_JOB_ID", "none")) seconds=$(round(t; digits = 1))")
        foreach(r -> println(io, r[1], '\t', r[2]), rows)
    end
    print(read(out, String))
end

main(ARGS...)

# KIM-286: where does translation respond to k_chg? Forward runs of the scaled-down M13
# (dev/scripts/m13_exact/geweke_lib.jl) at several centres of k_chg.
#
#   julia --project dev/scripts/m13_exact_mix/testbed_probe.jl <out.tsv> <scales> [windows] [seeds]
#
# `scales` is a comma-separated list of k_chg's prior centre as a fraction of the D14
# constant (geweke_lib.jl's is 1e-3). For each, one cell runs at ln k_chg = centre + q·s,
# q in −2:1:2 and s the prior SD, every other parameter at its prior centre. It
# reports the charged pool at each 60 s rebuild, GAPD's translation constant there
# over its nominal value, and the firings of charging and translation.

include(joinpath(@__DIR__, "..", "m13_exact", "geweke_lib.jl"))
using Printf

function probe_models(scale)
    AbstractSubModel[m isa TrnaChargingJump ?
                     TrnaChargingJump(; k_chg = scale * derive_k_chg_count()) : m
                     for m in m13_models(; walk = GEWEKE_WALK)]
end

function main(out, scales, windows = "4", nseeds = "1")
    scales = parse.(Float64, split(scales, ","))
    windows, nseeds = parse.(Int, (windows, nseeds))
    io = open(out, "w")
    header = ["scale", "q", "seed", "window", "chg_mM", "k_ratio", "n_chg", "n_tl", "seconds"]
    println(io, join(header, '\t'))
    for scale in scales
        models = probe_models(scale)
        build = (; tspan) -> InferCell.build_problem(models; tspan, complete = true)
        ds = (; seeds = [1], genes = M0_GENES, transcripts = zeros(Int, 1, length(M0_GENES), windows),
              bulk = ones(length(M0_PANEL), windows))
        g = gibbs_setup(ds; models, build, targets = M13_TARGETS, N = 2, horizon = 60.0 * windows)
        ik = findfirst(==(:k_chg), g.cme)
        row = findfirst(==(:M_trna_chg_c), M0_PANEL)
        gene = only(x for x in read_transcription_genes() if x.locus === :JCVISYN3A_0607)
        res = read_translation_residues()[gene.locus]
        k(c) = translation_rate_constant(gene.length, res, c)
        for q in -2:2, seed in 1:nseeds
            cme = [exp(params(p)[1]) for p in g.cme_priors]
            cme[ik] *= exp(q * params(g.cme_priors[ik])[2])
            u = [params(InferCell._parameter_by_name(g.models, f).prior)[1] for f in g.forwards]
            d = restore(only(InferCell._gibbs_bases(g, cme, u; threads = false)))
            record_path!(d)
            Random.seed!(286_000 + seed)
            t0 = time()
            pools = Float64[]
            for _ in 1:windows
                for _ in 1:g.window
                    handshake_step!(d)
                end
                push!(pools, d.ode.u[g.rows[row]])
            end
            secs = time() - t0
            path = recorded_path(d)
            lab = String.(path.labels[path.reactions])
            for w in 1:windows
                inw = (path.times .>= 60 * (w - 1)) .& (path.times .< 60w)
                nchg = count(startswith("TrnaChargingJump"), lab[inw])
                ntl = count(startswith("CoreATranslation_"), lab[inw])
                println(io, join((scale, q, seed, w, round(pools[w]; sigdigits = 4),
                                  round(k(pools[w]) / k(0.2); sigdigits = 4), nchg, ntl,
                                  round(secs; digits = 1)), '\t'))
            end
            flush(io)
        end
    end
    close(io)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS...)
end

# KIM-242 item 4: the heavy Geweke run on the scaled-down M13 (geweke_lib.jl says
# what is tested, how it is scaled and the frozen rule).
#
#   julia --project dev/scripts/m13_exact/geweke.jl chains <outdir> <first> <count> <L> [control]
#   julia --project dev/scripts/m13_exact/geweke.jl merge <outdir> [M] [control]
#
# `control` runs and merges the M0 control instead (geweke_lib.jl's `geweke_setup`),
# which is not under the rule: its verdict line is max |z| alone.
#
# `chains` runs successive-conditional chains <first> to <first + count − 1>, each
# L steps from its own seed (GEWEKE_SEED + its index), and writes one file per
# chain. `merge` reads every chain file, draws M (default 200,000) θ from the prior
# (the marginal-conditional simulator), and prints z for the 16 tests, the rule's
# verdict and two diagnostics that are not part of the rule: the fraction of
# windows in which a fork copies a gene, and each parameter's correlation between a
# chain's start and its last step.

include(joinpath(@__DIR__, "geweke_lib.jl"))
using Serialization

const GEWEKE_SEED = 242_400_000

function run_chains(outdir, first, count, L, mode = "m13")
    first, count, L = parse.(Int, (first, count, L))
    mkpath(outdir)
    g = geweke_setup(; control = mode == "control")
    for i in first:(first + count - 1)
        t = time()
        draws, diag = geweke_chain(Xoshiro(GEWEKE_SEED + i), g, L)
        secs = time() - t
        serialize(joinpath(outdir, "chain_$(lpad(i, 4, '0')).jls"),
                  (; i, L, draws, diag, seconds = secs, names = geweke_names(g)))
        println("chain $i: $L steps in ", round(secs; digits = 1), " s; forked ", diag.forked, "/",
                diag.windows, " windows")
        flush(stdout)
    end
end

function merge_chains(outdir, M = "200000", mode = "m13")
    M = parse(Int, M)
    control = mode == "control"
    files = filter(f -> startswith(basename(f), "chain_") && endswith(f, ".jls"),
                   readdir(outdir; join = true))
    xs = deserialize.(files)
    g = geweke_setup(; control)
    names = geweke_names(g)
    all(x -> x.names == names, xs) || error("the chains' parameter names differ from the setup's")
    rng = Xoshiro(GEWEKE_SEED - 1)
    prior = reduce(vcat, (permutedims(geweke_theta(geweke_prior(rng, g)...)) for _ in 1:M))
    chains = [x.draws[2:end, :] for x in xs]           # the start row is the prior draw itself
    z = geweke_z(chains, prior)
    println("Geweke, scaled-down M13: R = $(length(xs)) chains of L = $(first(xs).L) steps, ",
            "M = $M prior draws")
    println("| parameter | z (mean of ln θ) | z (mean of (ln θ)²) | SC mean | MC mean | corr(start, last) |")
    println("|---|---|---|---|---|---|")
    for j in eachindex(names)
        sc = mean(mean(c[:, j]) for c in chains)
        r = cor([x.draws[1, j] for x in xs], [x.draws[end, j] for x in xs])
        println("| ", names[j], " | ", round(z[j, 1]; digits = 2), " | ", round(z[j, 2]; digits = 2),
                " | ", round(sc; digits = 4), " | ", round(mean(prior[:, j]); digits = 4), " | ",
                round(r; digits = 3), " |")
    end
    forked = sum(x.diag.forked for x in xs)
    windows = sum(x.diag.windows for x in xs)
    println("max |z| = ", round(maximum(abs, z); digits = 2), " over ", length(z), " tests")
    println("windows with a fork: $forked / $windows (", round(forked / windows; digits = 3), ")")
    println("seconds per step: ", round(sum(x.seconds for x in xs) / sum(x.L for x in xs); digits = 1))
    if control
        println("M0 control (not under the rule): ", count(abs.(z) .> GEWEKE_ZMAX), " of ",
                length(z), " |z| above $GEWEKE_ZMAX")
    else
        println("VERDICT (frozen rule, every |z| ≤ $GEWEKE_ZMAX over $GEWEKE_NTESTS): ",
                geweke_pass(z) ? "PASS" : "FAIL")
    end
end

function main(mode, args...)
    mode == "chains" ? run_chains(args...) : mode == "merge" ? merge_chains(args...) :
        error("mode must be chains or merge, not $mode")
end

main(ARGS...)

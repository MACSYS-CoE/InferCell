# KIM-286: how large is the planted translation error (`sabotage_tl`) on a test bed
# where translation responds to k_chg, and how well do before/after pairs see it?
#
#   julia --project dev/scripts/m13_exact_mix/testbed_size.jl <out.tsv> <scale> <windows> <first> <count> [seed0]
#
# The test bed is the scaled-down M13 with k_chg's prior centred at `scale` times the
# D14 constant (geweke_lib.jl's is 1e-3) and `windows` 60 s windows. For each state
# (θ from the prior, then (X, y) from p(X, y | θ), seeded seed0 + i):
# - `size` rows: sabotage_tl_size.jl's Δ = log α_correct − log α_sabotage at 4
#   proposals, none accepted;
# - one `pair` row: PAIR_PROPOSALS steps of `sabotage_tl`'s move alone from that
#   state, with each statistic before and after. A move that leaves the joint
#   invariant changes no statistic's mean, so z = mean(after − before) / SE.
# Only the sabotage is paired here. The correct move's pairs are not run or read
# before the rule is frozen.

include(joinpath(@__DIR__, "sabotage_tl_size.jl"))

const PAIR_SEED = 286_100_000
const PAIR_PROPOSALS = 4

function testbed_setup(scale, windows; ncells = 2, seed = 1)
    models = AbstractSubModel[m isa TrnaChargingJump ?
                              TrnaChargingJump(; k_chg = scale * derive_k_chg_count()) : m
                              for m in m13_models(; walk = GEWEKE_WALK)]
    build = (; tspan) -> InferCell.build_problem(models; tspan, complete = true)
    seeds = Int.(rand(Xoshiro(seed), UInt32, ncells))
    ds = (; seeds, genes = M0_GENES, transcripts = zeros(Int, ncells, length(M0_GENES), windows),
          bulk = ones(length(M0_PANEL), windows))
    return gibbs_setup(ds; models, build, targets = M13_TARGETS, N = 8, horizon = 60.0 * windows)
end

# The statistics of (θ, X): z = (ln k_chg − μ)/s, z², and translation's firings n per
# cell as ln(1 + n), and their product with z.
function pair_stats(s, mv, tl, μ, sd)
    labels = first(s.bases).events.labels
    z = (log(s.cme[mv.k]) - μ) / sd
    n = sum(count(in(tl), join_path(p, labels).reactions) for p in s.paths)
    l = log1p(n / length(s.paths))
    return (z, z^2, l, z * l)
end

function size_main(out, scale, windows, first_, count_, seed0 = string(PAIR_SEED))
    scale = parse(Float64, scale)
    windows, first_, count_, seed0 = parse.(Int, (windows, first_, count_, seed0))
    g = testbed_setup(scale, windows)
    open(out, "w") do io
        println(io, "kind\ti\tj\tx\tdelta\tac\ta_tl\tb1\tb2\tb3\tb4\ta1\ta2\ta3\ta4\taccepted\tseconds")
        for i in first_:(first_ + count_ - 1)
            t0 = time()
            rng = Xoshiro(seed0 + i)
            st = score_state(rng, g)
            (; gl, s, mv, labels) = st
            μ, sd = params(gl.cme_priors[mv.k])
            for j in 1:4
                r = score_proposal(rng, st)
                println(io, join(("size", i, j, st.x, r.δ, r.ac, r.as[:tl], fill("NA", 9)...,
                                  round(time() - t0; digits = 1)), '\t'))
            end
            t0 = time()
            tl = _tl_channels(gl, mv, labels)
            narrow = InferCell.block2_reactions(gl.models, labels, gl.tmap, :k_chg)
            before = pair_stats(s, mv, tl, μ, sd)
            acc = _sabotage_tl_move!(s, gl, mv, narrow; proposals = PAIR_PROPOSALS)
            after = pair_stats(s, mv, tl, μ, sd)
            println(io, join(("pair", i, 0, st.x, "NA", "NA", "NA", before..., after..., acc,
                              round(time() - t0; digits = 1)), '\t'))
            flush(io)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    size_main(ARGS...)
end

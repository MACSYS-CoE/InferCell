# KIM-265 item 1, the probe: before any pilot, how the joint move's log target
# changes with the step on KIM-245's real pilot state, and what one move costs.
#
#   julia --project=<tree> --threads=5 dev/scripts/m13_exact_mix/probe.jl <kim245_run> <k> <c> <out.md>
#
# It resumes KIM-245's exact chain c on its k-th selected reference dataset at its
# last checkpoint (sweep 10), and for each joint target (k_chg, k_b) and each step
# δ in ±0.01, ±0.03, ±0.1, ±0.3 on ln θ re-times every cell's path and reports
# Δ = log target(θ e^δ) − log target(θ), with its parts (centred paths, bulk, prior),
# the S firings before and after, and the seconds. A random-walk step of scale w is
# accepted at about E[min(1, e^Δ)], so these say what w the move can use. Read-only on
# KIM-245's run directory; it writes only <out.md>.
#
# It uses KIM-245's frozen check.jl at the tag (prereg/kim-245, 1b9e203) for the
# setup, the file layout and the coordinates, from the tree beside the run.

const KIM245_TREE = "/fred/oz022/tkimpson/infercell-kim245-2026-12-06/tree"
const KIM245_COMMIT = "1b9e203"
let head = strip(read(`git -C $KIM245_TREE rev-parse --short HEAD`, String))
    head == KIM245_COMMIT || error("KIM-245's tree is at $head, not $KIM245_COMMIT")
end
include(joinpath(KIM245_TREE, "dev", "scripts", "m13_exact_check", "check.jl"))
using Distributions: Normal, logpdf, params

const PROBE_STEPS = (-0.3, -0.1, -0.03, -0.01, 0.01, 0.03, 0.1, 0.3)

function probe(run, k, c, outfile)
    k, c = parse.(Int, (k, c))
    i = selected(run)[k]
    d = deserialize(data_file(run, "ref_$i"))
    g = exact_setup(d.ds)
    saved = deserialize(exact_file(run, i, c))
    s = gibbs_resume(saved.state, g)
    labels = first(s.bases).events.labels
    T = size(g.bulk, 2)
    C = length(s.paths)
    io = open(outfile, "w")
    say(io, "# KIM-265 probe: the joint move on KIM-245's ref_$i chain $c at sweep $(s.sweep)\n")
    say(io, "Commit $COMMIT (this tree), KIM-245's check.jl at $KIM245_COMMIT; job $(slurm_job()), ",
        "$(Threads.nthreads()) threads, $(now()). $C cells, $T windows.\n")
    for mv in joint_moves(g)
        x = log(s.cme[mv.k])
        seeds = [UInt64(1000 + cc) for cc in 1:C]
        ext = Vector{Any}(undef, C)
        te = @elapsed InferCell._each(C, true) do cc
            ext[cc] = InferCell._nc_extract(s.bases[cc], join_path(s.paths[cc], labels),
                                             mv.channels, T, g.window, g.rows, Xoshiro(seeds[cc]))
        end
        lp0 = [e[4] for e in ext]
        lat0 = [e[5] for e in ext]
        nS0 = sum(length(e[1].points[ss]) - 1 for e in ext for ss in eachindex(mv.channels))
        cur = joint_log_target(g, mv, x, lp0, lat0, s.σ)
        ss0, n0 = InferCell._nc_bulk(g, lat0)
        μ, sd = params(g.cme_priors[mv.k])
        say(io, "## $(mv.name): ln θ = $(round(x; digits = 4)), $(length(mv.channels)) channels, ",
            "$nS0 firings in S over the cells\n")
        say(io, @sprintf("Clock extraction: %.1f s. Current target %.3f (centred paths %.3f, bulk %.3f).\n",
                         te, cur, sum(lp0), InferCell._log_lognormal(ss0, n0, s.σ)))
        say(io, "| δ | Δ log target | Δ centred paths | Δ bulk | Δ prior | S firings | seconds |")
        say(io, "|---|---|---|---|---|---|---|")
        for δ in PROBE_STEPS
            cme1 = copy(s.cme)
            cme1[mv.k] = exp(x + δ)
            lp1 = zeros(C)
            lat1 = Vector{Matrix{Float64}}(undef, C)
            nS1 = zeros(Int, C)
            tr = @elapsed begin
                bases1 = InferCell._gibbs_bases(g, cme1, s.u; threads = true)
                InferCell._each(C, true) do cc
                    e = ext[cc]
                    tt, rr, lp1[cc], lat1[cc] =
                        InferCell._nc_retime(bases1[cc], e[2], e[3], mv.channels, e[1], T,
                                             g.window, g.rows)
                    nS1[cc] = count(in(mv.channels), rr)
                end
            end
            prop = joint_log_target(g, mv, x + δ, lp1, lat1, s.σ)
            ss1, n1 = InferCell._nc_bulk(g, lat1)
            say(io, @sprintf("| %+.2f | %.3f | %.3f | %.3f | %.3f | %d | %.1f |", δ, prop - cur,
                             sum(lp1) - sum(lp0),
                             InferCell._log_lognormal(ss1, n1, s.σ) - InferCell._log_lognormal(ss0, n0, s.σ),
                             logpdf(Normal(μ, sd), x + δ) - logpdf(Normal(μ, sd), x), sum(nS1), tr))
        end
        say(io)
    end
    close(io)
end

probe(ARGS...)

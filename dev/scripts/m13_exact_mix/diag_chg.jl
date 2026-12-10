# KIM-265: where the roughness in k_chg's joint-move target comes from
# (probe_result.md: on KIM-245's ref_3 chain 1, Δ is −7.2 at δ = −0.01 and +2.8 at +0.01).
#
#   julia --project=<tree> --threads=5 dev/scripts/m13_exact_mix/diag_chg.jl <kim245_run> <k> <c> <out.md>
#
# For each δ on a fine grid it re-times k_chg's paths as the move does. Then it splits
# Δ (centred paths) by reaction and by module: per reaction, Δ of Σ log λ at its
# firings, and Δ of its exposure ∫ λ dt. It also gives Δ of the bulk term. It writes
# only <out.md>.
#
# KIM-268: S is whatever joint_moves gives, now charging plus translation and
# translocation. The grid runs to ±0.3 (the probe gate), and each row also gives the
# move's own Δ log target (joint_log_target), its prior part, the S firings and the
# seconds, so the same job sets the scale.
#
# An optional fifth argument replaces the grid with a comma-separated list of δ, for
# example "0,-1e-4,1e-4". At δ = 0 the row also says how many cells' re-timed paths
# equal their current paths exactly, and the largest time difference: re-timing at
# δ = 0 must give back the path it started from.

const KIM245_TREE = "/fred/oz022/tkimpson/infercell-kim245-2026-12-06/tree"
const KIM245_COMMIT = "1b9e203"
let head = strip(read(`git -C $KIM245_TREE rev-parse --short HEAD`, String))
    head == KIM245_COMMIT || error("KIM-245's tree is at $head, not $KIM245_COMMIT")
end
include(joinpath(KIM245_TREE, "dev", "scripts", "m13_exact_check", "check.jl"))
using Distributions: Normal, logpdf, params

const DIAG_STEPS = (-0.3, -0.2, -0.1, -0.05, -0.03, -0.02, -0.01, -0.005, -0.002, -0.001,
                    0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3)

# Per reaction: Σ log λ at its firings and its exposure, over a replay of `path`.
function per_reaction(base, path, nsteps)
    d = restore(base)
    rates, affects = d.events.rates, d.events.affects
    nr = length(rates)
    ls, ex = zeros(nr), zeros(nr)
    pt, pk = path.times, path.reactions
    nxt = 1
    for _ in 1:nsteps
        _, drained, clipped = InferCell._exchange!(d)
        target = d.jump.t + d.interval
        t = d.jump.t
        while nxt <= length(pt) && pt[nxt] < target
            τ, r = pt[nxt], pk[nxt]
            u, p = d.jump.u, d.jump.p
            for j in 1:nr
                ex[j] += rates[j](u, p, t) * (τ - t)
            end
            λ = rates[r](u, p, τ)
            ls[r] += λ > 0 ? log(λ) : -Inf
            affects[r](d.jump)
            t = τ
            nxt += 1
        end
        u, p = d.jump.u, d.jump.p
        for j in 1:nr
            ex[j] += rates[j](u, p, t) * (target - t)
        end
        d.jump.tprev = d.jump.t
        d.jump.t = target
        InferCell._close_handshake!(d, drained, clipped)
    end
    return ls, ex
end

_module(label) = (s = String(label); s[1:(findlast('_', s) - 1)])

function diag(run, k, c, outfile, steps = nothing)
    k, c = parse.(Int, (k, c))
    grid = steps === nothing ? DIAG_STEPS : Tuple(parse.(Float64, split(steps, ',')))
    i = selected(run)[k]
    d = deserialize(data_file(run, "ref_$i"))
    g = exact_setup(d.ds)
    s = gibbs_resume(deserialize(exact_file(run, i, c)).state, g)
    labels = first(s.bases).events.labels
    T = size(g.bulk, 2)
    C = length(s.paths)
    nsteps = T * g.window
    mv = only(m for m in joint_moves(g) if m.name === :k_chg)
    paths0 = [join_path(s.paths[cc], labels) for cc in 1:C]
    ext = Vector{Any}(undef, C)
    InferCell._each(C, true) do cc
        ext[cc] = InferCell._nc_extract(s.bases[cc], paths0[cc], mv.channels, T, g.window,
                                         g.rows, Xoshiro(1000 + cc))
    end
    pr0 = Vector{Any}(undef, C)
    InferCell._each(C, true) do cc
        pr0[cc] = per_reaction(s.bases[cc], paths0[cc], nsteps)
    end
    ls0 = sum(p[1] for p in pr0)
    ex0 = sum(p[2] for p in pr0)
    ss0, n0 = InferCell._nc_bulk(g, [e[5] for e in ext])
    x = log(s.cme[mv.k])
    μ, sd = params(g.cme_priors[mv.k])
    t0 = joint_log_target(g, mv, x, [e[4] for e in ext], [e[5] for e in ext], s.σ)
    nS0 = sum(count(in(mv.channels), p.reactions) for p in paths0)
    centred = setdiff(1:length(labels), mv.channels)
    mods = unique(_module.(labels[centred]))
    io = open(outfile, "w")
    say(io, "# k_chg's joint-move target on KIM-245's ref_$i chain $c, split by reaction\n")
    say(io, "S = ", join(string.(labels[mv.channels]), ", "), " ($nS0 firings over the cells).\n")
    say(io, "Commit $COMMIT, job $(slurm_job()), $(now()). ln k_chg = $(round(log(s.cme[mv.k]); digits = 4)). ",
        "Per module, Δ(Σ log λ) − Δ(exposure), summed over the cells; then the reactions ",
        "with the largest |Δ| at δ = ±0.01.\n")
    say(io, "| δ | Δ target | Δ prior | Δ centred | Δ bulk | ", join(mods, " | "),
        " | S firings | seconds |")
    say(io, "|---|---|---|---|---|", repeat("---|", length(mods)), "---|---|")
    per_r = Dict{Float64, Vector{Float64}}()
    detail = Dict{Float64, Tuple{Vector{Float64}, Vector{Float64}}}()
    for δ in grid
        t_start = time()
        cme1 = copy(s.cme)
        cme1[mv.k] *= exp(δ)
        bases1 = InferCell._gibbs_bases(g, cme1, s.u; threads = true)
        pr1 = Vector{Any}(undef, C)
        lat1 = Vector{Matrix{Float64}}(undef, C)
        lp1 = zeros(C)
        nS1 = zeros(Int, C)
        same = falses(C)
        dtmax = zeros(C)
        InferCell._each(C, true) do cc
            e = ext[cc]
            tt, rr, lp, lat1[cc] = InferCell._nc_retime(bases1[cc], e[2], e[3], mv.channels,
                                                         e[1], T, g.window, g.rows)
            # A -Inf proposal's path stops at the impossible firing, so its
            # per-reaction terms would be finite and wrong.
            isfinite(lp) || error("δ = $δ: cell $cc's proposal has zero density")
            lp1[cc] = lp
            nS1[cc] = count(in(mv.channels), rr)
            p0 = paths0[cc]
            if length(tt) == length(p0.times)
                same[cc] = rr == p0.reactions && tt == p0.times
                dtmax[cc] = maximum(abs.(tt .- p0.times); init = 0.0)
            else
                dtmax[cc] = Inf
            end
            pr1[cc] = per_reaction(bases1[cc], JumpPath(tt, rr, labels), nsteps)
        end
        ls1 = sum(p[1] for p in pr1)
        ex1 = sum(p[2] for p in pr1)
        dr = (ls1 .- ls0) .- (ex1 .- ex0)
        per_r[δ] = dr
        detail[δ] = (ls1 .- ls0, ex1 .- ex0)
        ss1, n1 = InferCell._nc_bulk(g, lat1)
        dmod = [sum(dr[j] for j in centred if _module(labels[j]) == m) for m in mods]
        t1 = joint_log_target(g, mv, x + δ, lp1, lat1, s.σ)
        dprior = logpdf(Normal(μ, sd), x + δ) - logpdf(Normal(μ, sd), x)
        say(io, @sprintf("| %+.3f | %.3f | %.3f | %.3f | %.3f | ", δ, t1 - t0, dprior,
                         sum(dr[centred]),
                         InferCell._log_lognormal(ss1, n1, s.σ) - InferCell._log_lognormal(ss0, n0, s.σ)),
            join([@sprintf("%.3f", v) for v in dmod], " | "),
            @sprintf(" | %d | %.1f |", sum(nS1), time() - t_start))
        δ == 0 && say(io, "\nAt δ = 0: $(count(same)) of $C cells' re-timed paths equal the current ",
                      "path exactly; the largest |Δt| over matched-length cells is ",
                      @sprintf("%.3g", maximum(filter(isfinite, dtmax); init = 0.0)), " s; ",
                      "$(count(isinf, dtmax)) cells have a different number of firings; ",
                      "S firings $(sum(nS1)) against $nS0.\n")
    end
    for δ in (-0.01, 0.01)
        haskey(per_r, δ) || continue
        dr = per_r[δ]
        top = sort(centred; by = j -> -abs(dr[j]))[1:min(12, length(centred))]
        say(io, "\n## δ = $δ: the 12 centred reactions with the largest |Δ|\n")
        say(io, "| reaction | firings | Δ Σ log λ | Δ exposure | Δ |")
        say(io, "|---|---|---|---|---|")
        for j in top
            nf = sum(count(==(j), p.reactions) for p in paths0)
            say(io, @sprintf("| %s | %d | %.3f | %.3f | %.3f |", labels[j], nf, detail[δ][1][j],
                             detail[δ][2][j], dr[j]))
        end
    end
    close(io)
end

diag(ARGS...)

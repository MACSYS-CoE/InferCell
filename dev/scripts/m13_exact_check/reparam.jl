# KIM-245, exploratory and not part of the prereg: Tom's test of 2026-12-16 after the
# SBC diagnosis (diag_sbc.jl). PM only, on six SBC fits. Two changes to R1's chains:
#
#   1. NUTS runs in ũ, where each fork gene's promoter coordinate is shifted by its
#      log mean dosage at k_b: u_S = ũ_S − h_g(u_kb), h_g(v) = log Ḡ_g(e^v) − log Ḡ_g(low).
#      A shear in k_b alone, so log|det J| = 0 and the target is unchanged: any fixed
#      h_g gives the same posterior, a poor one only mixes worse. h_g is a PCHIP fit to
#      route (ii)'s horizon-mean dosage on a grid of k_b, the rest at the prior median.
#   2. θ_ref is the better (at δ = S = 0, as prep's) of two bounded MAPs, started with
#      log k_b at −3.2 and at −1.6, the rest at the prior median.
#
# δ and S are the run's PM prep's (from its own θ_ref), not recomputed: its 800-cell
# ensemble is a serial 8–12 h. Stages:
#
#   stageA <fit> <run> <dest>       the table and its premise check (dosage depends on
#                                   k_b alone), the two MAPs and a third from θ*, and the
#                                   log density across the switch with ũ held fixed
#   chain <fit> <c> <run> <dest>    one NUTS chain in ũ: c = 1, 2 about the chosen θ_ref,
#                                   c = 3, 4 about the other side's MAP
#   report <run> <dest>             R̂, ESS, ranks and switch crossings
#
#   julia --project --threads=1 dev/scripts/m13_exact_check/reparam.jl <stage> ...
#
# QUICK=1: a 7-point table, no MAPs, the equality check only (login-node smoke).

include(joinpath(@__DIR__, "check.jl"))
using InferCell: mixed_logdensity, mixed_box, mixed_prior_median, mixed_prior_sd, route_dosage,
                 mixed_jittered_start, _state_at, _dosage_rows
using Turing: @model, @addlogprob!, Flat, filldist
using Turing.DynamicPPL: logjoint
using ForwardDiff

const QUICK = get(ENV, "QUICK", "0") == "1"
const ARM = "pm"
const IKB = findfirst(==(:k_b), PNAMES)
const GENES = M13_FORK_GENES
const IPROM = [findfirst(==(promoter_param(g)), PNAMES) for g in GENES]
const KB_STARTS = (-3.2, -1.6)
const NCHAIN_RP = 4
const ARM_RP = 2                                   # mixed_chain_seeds' arm: unused by ca (0), pm (1)

rp_dir(dest, fit) = joinpath(dest, fit)
emit(io, xs...) = (println(io, xs...); println(xs...); flush(stdout))

# ------------------------------------------------------------ the dosage table

"""Each fork gene's horizon-mean dosage from route (ii) at x, or `nothing`."""
function horizon_dosage(s, x)
    n = length(s.names)
    r = _mixed_solve(s, exp.(x[1:n]))
    r === nothing && return nothing
    rows = _dosage_rows(s)
    T = s.saves[end]
    G = (_state_at(r.sol, T)[rows] .- _state_at(r.sol, 0.0)[rows]) ./ T
    return [G[findfirst(==(g), s.loci)] for g in GENES]
end

"""A monotone cubic (PCHIP, Fritsch–Carlson), constant outside its knots; Dual-safe."""
struct Pchip
    x::Vector{Float64}
    y::Vector{Float64}
    d::Vector{Float64}
end
function Pchip(x, y)
    n = length(x)
    h = diff(x); δ = diff(y) ./ h
    d = zeros(n)
    d[1] = δ[1]; d[n] = δ[end]
    for k in 2:(n - 1)
        if δ[k - 1] * δ[k] > 0
            w1 = 2h[k] + h[k - 1]; w2 = h[k] + 2h[k - 1]
            d[k] = (w1 + w2) / (w1 / δ[k - 1] + w2 / δ[k])
        end
    end
    return Pchip(collect(x), collect(y), d)
end
function (p::Pchip)(v)
    pv = ForwardDiff.value(v)
    pv <= p.x[1] && return p.y[1] + zero(v)
    pv >= p.x[end] && return p.y[end] + zero(v)
    k = searchsortedlast(p.x, pv)
    h = p.x[k + 1] - p.x[k]
    t = (v - p.x[k]) / h
    return (1 + 2t) * (1 - t)^2 * p.y[k] + t * (1 - t)^2 * h * p.d[k] +
           t^2 * (3 - 2t) * p.y[k + 1] + t^2 * (t - 1) * h * p.d[k + 1]
end

function to_x(y, tab)
    return map(1:length(y)) do i
        j = findfirst(==(i), IPROM)
        j === nothing ? y[i] : y[i] - tab[j](y[IKB])
    end
end
function to_y(x, tab)
    y = collect(Float64, x)
    for j in eachindex(IPROM)
        y[IPROM[j]] = x[IPROM[j]] + tab[j](x[IKB])
    end
    return y
end

"""The table: h_g on a grid of log k_b, dense across the switch, the rest at the prior
median. Returns (grid, logG, tab), logG relative to its value at the grid's first point."""
function dosage_table(s)
    lo, hi = mixed_box(s)
    grid = QUICK ? collect(range(-3.4, -1.4; length = 7)) :
           sort(unique(round.(vcat(range(lo[IKB], -3.0; length = 12), range(-3.0, -1.8; length = 49),
                                   range(-1.8, hi[IKB]; length = 12)); digits = 6)))
    x0 = mixed_prior_median(s)
    keep = Float64[]; G = Vector{Float64}[]
    for v in grid
        x = copy(x0); x[IKB] = v
        g = horizon_dosage(s, x)
        g === nothing && continue
        push!(keep, v); push!(G, log.(g))
    end
    L = reduce(hcat, G)                          # genes × grid
    L = L .- L[:, 1]
    tab = [Pchip(keep, L[j, :]) for j in eachindex(GENES)]
    return keep, L, tab
end

# The switch's midpoint in h (gene 1): a state is "initiating" above it.
side(tab, v) = tab[1](v) > tab[1].y[end] / 2 ? :init : :noinit

# ------------------------------------------------------------ the model in ũ

@model function _rp_model(s, tab)
    y ~ filldist(Flat(), P)
    @addlogprob! mixed_logdensity(s, to_x(y, tab))
end

# ------------------------------------------------------------ stage A

function stage_a(fit, run, dest)
    mkpath(rp_dir(dest, fit))
    io = open(joinpath(rp_dir(dest, fit), "stageA.md"), "w")
    d = deserialize(data_file(run, fit))
    p = deserialize(prep_file(run, ARM, fit))
    s0 = r1_setup(d.ds, ARM)
    s1 = r1_setup(d.ds, ARM; delta = p.delta, S = p.S)
    xs = truth_x(d.ds)
    emit(io, "# $fit (PM): reparameterisation stage A\n")
    emit(io, "Commit $COMMIT, job $(slurm_job()), $(now()). $(count(d.initiated)) of $(length(d.initiated)) cells initiate. ",
         "δ, S from the run's PM prep (θ_ref log k_b $(round(p.ref.x[IKB]; digits = 3))).\n")

    t = @elapsed grid, L, tab = dosage_table(s0)
    emit(io, "## Table\n")
    emit(io, @sprintf("%d grid points in %.0f s. h at the top of the grid: %s (log Ḡ; %s).\n", length(grid), t,
                      join([@sprintf("%.3f", L[j, end]) for j in eachindex(GENES)], ", "), join(GENES, ", ")))
    emit(io, "| log k_b | ", join(["h $g" for g in GENES], " | "), " |")
    emit(io, "|---|", repeat("---|", length(GENES)))
    for k in eachindex(grid)
        (QUICK || -3.0 <= grid[k] <= -1.8 || k % 3 == 0) || continue
        emit(io, @sprintf("| %.3f | ", grid[k]), join([@sprintf("%.4f", L[j, k]) for j in eachindex(GENES)], " | "), " |")
    end

    # The premise: dosage depends on k_b alone. Log Ḡ at the other coordinates at θ* and
    # at θ_ref (the run's), against the table, across the switch.
    emit(io, "\n## Premise: log Ḡ at other coordinates, minus the table, at the same k_b\n")
    emit(io, "| others at | log k_b | ", join(["Δ $g" for g in GENES], " | "), " |")
    emit(io, "|---|---|", repeat("---|", length(GENES)))
    worst = 0.0
    for (lab, xo) in (("θ*", xs), ("θ_ref (run)", p.ref.x))
        for v in (QUICK ? (-2.3,) : (-2.6, -2.45, -2.3, -2.15, -2.0, -1.6))
            x = copy(xo); x[IKB] = v
            g = horizon_dosage(s0, x)
            g === nothing && (emit(io, "| $lab | $v | no solve |"); continue)
            Δ = [log(g[j]) - (tab[j](v) + log(horizon_dosage_base(s0, grid[1])[j])) for j in eachindex(GENES)]
            worst = max(worst, maximum(abs, Δ))
            emit(io, @sprintf("| %s | %.2f | ", lab, v), join([@sprintf("%+.4f", δ) for δ in Δ], " | "), " |")
        end
    end
    emit(io, @sprintf("\nLargest |Δ| %.4f.\n", worst))

    # The reparameterised model's log joint equals mixed_logdensity at θ*.
    m = _rp_model(s1, tab)
    ys = to_y(xs, tab)
    lj = logjoint(m, (; y = ys))
    ld = mixed_logdensity(s1, xs)
    rt = maximum(abs, to_x(ys, tab) .- xs)
    emit(io, @sprintf("Equality at θ*: log joint in ũ %.6f, mixed_logdensity %.6f, difference %.2e; round trip %.1e.\n",
                      lj, ld, lj - ld, rt))

    QUICK && (close(io); return)

    # The two MAPs (δ = S = 0, as prep), and a third from θ* for reference.
    emit(io, "## MAPs (bounded, δ = S = 0, from the prior median with log k_b set; and from θ*)\n")
    emit(io, "| start | method | log k_b | side | Ḡ (", join(GENES, ", "), ") | log density δ=S=0 | with δ, S | seconds |")
    emit(io, "|---|---|---|---|---|---|---|---|")
    maps = Dict{String, Any}()
    for (lab, x0) in (("k_b -3.2", (z = mixed_prior_median(s0); z[IKB] = KB_STARTS[1]; z)),
                      ("k_b -1.6", (z = mixed_prior_median(s0); z[IKB] = KB_STARTS[2]; z)),
                      ("θ*", xs))
        t = @elapsed r = reference_theta(s0; x0, maxiters = MAP_ITERS)
        g = horizon_dosage(s0, r.x)
        l0 = mixed_logdensity(s0, r.x); l1 = mixed_logdensity(s1, r.x)
        maps[lab] = (; r..., l0, l1, side = side(tab, r.x[IKB]), G = g, seconds = t)
        emit(io, @sprintf("| %s | %s | %.3f | %s | %s | %.2f | %.2f | %.0f |", lab, r.method, r.x[IKB],
                          side(tab, r.x[IKB]), g === nothing ? "-" : join([@sprintf("%.3f", v) for v in g], ", "),
                          l0, l1, t))
    end
    a, b = maps["k_b -3.2"], maps["k_b -1.6"]
    pick = a.l0 >= b.l0 ? "k_b -3.2" : "k_b -1.6"
    other = pick == "k_b -3.2" ? "k_b -1.6" : "k_b -3.2"
    pick1 = a.l1 >= b.l1 ? "k_b -3.2" : "k_b -1.6"
    truth_side = side(tab, xs[IKB])
    emit(io, "\nθ_ref = the MAP from $pick ($(maps[pick].side)); truth's side $(truth_side). ",
         pick1 == pick ? "The same pick under δ, S." : "**Under δ, S the pick flips to $pick1.**",
         @sprintf(" Run's θ_ref: log k_b %.3f, %s, log density δ=S=0 %.2f, with δ, S %.2f.\n",
                  p.ref.x[IKB], side(tab, p.ref.x[IKB]), mixed_logdensity(s0, p.ref.x), mixed_logdensity(s1, p.ref.x)))

    # The log density across k_b with ũ held at each MAP's.
    emit(io, "## Log density (δ, S) across log k_b, ũ held fixed\n")
    vs = collect(range(-4.0, -0.5; length = 22))
    emit(io, "| log k_b | ũ from θ_ref ($(maps[pick].side)) | ũ from the other ($(maps[other].side)) |")
    emit(io, "|---|---|---|")
    prof = zeros(length(vs), 2)
    for (k, v) in enumerate(vs), (c, lab) in enumerate((pick, other))
        y = to_y(maps[lab].x, tab); y[IKB] = v
        prof[k, c] = mixed_logdensity(s1, to_x(y, tab))
    end
    for k in eachindex(vs)
        emit(io, @sprintf("| %.3f | %.2f | %.2f |", vs[k], prof[k, 1], prof[k, 2]))
    end
    close(io)
    atomic_serialize(joinpath(rp_dir(dest, fit), "stageA.jls"),
                     (; fit, grid, L, tab, maps, pick, other, pick1, truth_side, vs, prof,
                      commit = COMMIT, job = slurm_job()))
end

# Ḡ at the table's first grid point, the rest at the prior median (the table's origin).
const _BASE = Dict{Float64, Vector{Float64}}()
function horizon_dosage_base(s, v)
    get!(_BASE, v) do
        x = mixed_prior_median(s); x[IKB] = v
        horizon_dosage(s, x)
    end
end

# ------------------------------------------------------------ chains

function rp_chain(fit, c, run, dest)
    c = parse(Int, c)
    1 <= c <= NCHAIN_RP || error("chains 1…$NCHAIN_RP")
    A = deserialize(joinpath(rp_dir(dest, fit), "stageA.jls"))
    d = deserialize(data_file(run, fit))
    p = deserialize(prep_file(run, ARM, fit))
    s = r1_setup(d.ds, ARM; delta = p.delta, S = p.S)
    tab = A.tab
    centre = A.maps[c <= 2 ? A.pick : A.other].x
    seed = mixed_chain_seeds(d.ds, NCHAIN_RP; arm = ARM_RP)[c]
    rng = Xoshiro(seed)
    st = mixed_jittered_start(rng, s, centre; scale = JITTER_SD)
    y0 = to_y(st.x, tab)
    t0 = time()
    function report(rng, model, sampler, transition, state, iteration; kwargs...)
        iteration % PRINT_EVERY == 0 || return
        kb = try state.z.θ[IKB] catch; NaN end
        @printf("%s   step %d, %.0f s, log k_b %.3f (%s)\n", now(), iteration, time() - t0, kb,
                isnan(kb) ? "?" : side(tab, kb))
        flush(stdout)
    end
    t = @elapsed chain = sample(rng, _rp_model(s, tab), NUTS(NADAPT, TARGET_ACCEPT; max_depth = MAX_DEPTH), NDRAW;
                                initial_params = InitFromParams((; y = y0)), progress = false,
                                callback = report, chain_type = Chains)
    Y = Array(chain[:, [Symbol("y[$q]") for q in 1:P], 1])
    X = reduce(vcat, [permutedims(to_x(Y[k, :], tab)) for k in axes(Y, 1)])
    atomic_serialize(joinpath(rp_dir(dest, fit), "chain_$c.jls"),
                     (; fit, c, seed, centre = c <= 2 ? A.pick : A.other, start = st.x, X, Y,
                      numerical_error = sum(chain[:numerical_error]), seconds = t, commit = COMMIT,
                      job = slurm_job()))
    @printf("%s chain %s/%d: seed %d, from %s, %d + %d steps in %.0f s, %d divergent\n", now(), fit, c, seed,
            c <= 2 ? A.pick : A.other, NADAPT, NDRAW, t, sum(chain[:numerical_error]))
end

# ------------------------------------------------------------ report

function crossings(sides)
    n = 0
    for k in 2:length(sides)
        sides[k] != sides[k - 1] && (n += 1)
    end
    return n
end

function rp_report(run, dest)
    io = open(joinpath(dest, "report.md"), "w")
    emit(io, "# KIM-245 reparameterisation test (PM): report\n")
    emit(io, "Commit $COMMIT, $(now()). Chains 1–2 start about the chosen θ_ref, 3–4 about the other side's MAP.\n")
    old = Dict(split(l, '\t')[1] => split(l, '\t') for l in readlines(joinpath(run, "ranks_pm.tsv"))[2:end])
    for fit in sort(filter(f -> isfile(joinpath(dest, f, "stageA.jls")), readdir(dest)))
        A = deserialize(joinpath(dest, fit, "stageA.jls"))
        d = deserialize(data_file(run, fit))
        xs = truth_x(d.ds)
        emit(io, "## $fit ($(count(d.initiated)) of $(length(d.initiated)) cells initiate; truth $(A.truth_side))\n")
        emit(io, @sprintf("θ_ref from %s, %s; log density δ=S=0 %.2f against the other's %.2f; from θ* %.2f (%s).\n",
                          A.pick, A.maps[A.pick].side, A.maps[A.pick].l0, A.maps[A.other].l0, A.maps["θ*"].l0,
                          A.maps["θ*"].side))
        cs = filter(c -> isfile(joinpath(dest, fit, "chain_$c.jls")), 1:NCHAIN_RP)
        isempty(cs) && (emit(io, "No chains yet.\n"); continue)
        R = Dict(c => deserialize(joinpath(dest, fit, "chain_$c.jls")) for c in cs)
        emit(io, "| chain | from | start side | end side | share init | crossings | divergent | hours |")
        emit(io, "|---|---|---|---|---|---|---|---|")
        for c in cs
            sd = [side(A.tab, v) for v in R[c].X[:, IKB]]
            emit(io, @sprintf("| %d | %s | %s | %s | %.2f | %d | %d | %.1f |", c, R[c].centre,
                              side(A.tab, R[c].start[IKB]), sd[end], mean(sd .== :init), crossings(sd),
                              R[c].numerical_error, R[c].seconds / 3600))
        end
        for (lab, set) in (("chains 1–2 (protocol)", intersect(cs, [1, 2])), ("all chains", cs))
            length(set) >= 2 || continue
            X = cat([R[c].X for c in set]...; dims = 3)
            rh, es = diagnostics(X)
            flat = pooled(X)
            idx = round.(Int, range(1, size(flat, 1); length = L))
            rk = [count(<(xs[q]), flat[idx, q]) for q in 1:P]
            emit(io, "\n$lab: R̂ max $(round(maximum(rh); digits = 3)), bulk ESS min $(round(minimum(es); digits = 0)).\n")
            emit(io, "| coordinate | truth | mean | SD | R̂ | ESS | rank /$L | old rank (run, PM) |")
            emit(io, "|---|---|---|---|---|---|---|---|")
            for q in 1:P
                o = haskey(old, fit) ? old[fit][3 + q] : "-"
                emit(io, @sprintf("| %s | %.3f | %.3f | %.3f | %.3f | %.0f | %d | %s |", PNAMES[q], xs[q],
                                  mean(flat[:, q]), std(flat[:, q]), rh[q], es[q], rk[q], o))
            end
        end
        emit(io)
    end
    close(io)
end

function rp_main(args)
    st = args[1]
    st == "stageA" ? stage_a(args[2], args[3], args[4]) :
    st == "chain" ? rp_chain(args[2], args[3], args[4], args[5]) :
    st == "report" ? rp_report(args[2], args[3]) :
    error("unknown stage $st")
end

abspath(PROGRAM_FILE) == (@__FILE__) && rp_main(ARGS)

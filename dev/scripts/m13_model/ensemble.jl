# KIM-241 items 2 and 3: the M13 forward ensemble at the operating point.
#
# Stages (each writes a TSV into <outdir>; `merge` reads them back):
#
#   cells <outdir> <task> <ncells>
#       Full M13 cells (build_m13 at the nominal values, M13_WALK), 600 s each, cell
#       seeds 241_000_000 + (task−1)·ncells + j. Per cell: the initiation time and
#       the two fork steps' times (exact, from the event log), the events by module,
#       the lowest uncharged-tRNA and ATP counts at any handshake, the clamp count,
#       the charging product's per-save terms and the wall seconds of the handshake
#       loop (with the event bookkeeping; a task's first cell also compiles).
#
#   walk <outdir> <arm> <ncells>
#       The walk module alone (DnaAOriginWalk, its own `reactions`) by Gillespie, run
#       to initiation with no horizon, at D₀·e^{arm·0.05} rounded (arm = −1, 0, +1),
#       seeds 241_100_000 + 10_000·(arm+1) + j. Nothing in the walk reads the rest of
#       the cell, so this is the same chain the full model runs, uncensored.
#
#   merge <outdir>
#       The estimands, fixed before the ensemble ran (walk_design.jl's header):
#       el = (log T̄₊ − log T̄₋)/(log D₊ − log D₋), with T̄ the walk arms' mean
#       initiation times and SE by the delta method; the in-window initiation
#       fraction from the full cells; event rates per cell-second; the charging
#       product's covariance share; the lowest pool counts and the clamps.
#
#   julia --project dev/scripts/m13_model/ensemble.jl <stage> <args…>

using InferCell
using Random
using Statistics
using Printf

const HORIZON = Int(M0_HORIZON_S)
const SAVE = 60

function cells(outdir, task, ncells)
    ms = m13_models()
    jn = InferCell._block_names(ms, :jump)
    on = InferCell._block_names(ms, :ode)
    it, ia = findfirst(==(:M_trna_c), on), findfirst(==(:M_atp_c), on)
    f = CHARGING_COUNT_FACTOR
    path = joinpath(outdir, @sprintf("cells_%03d.tsv", task))
    io = open(path, "w")
    cols = ["seed", "t_init", "t_fork1", "t_fork2", "ev_total", "ev_charging", "ev_walk",
            "ev_other", "min_trna", "min_atp", "n_clipped", "clip_trna_chg", "clip_trna",
            "clip_atp", "clip_gtp", "clip_other", "cpu_s"]
    clip_pools = (:M_trna_chg_c, :M_trna_c, :M_atp_c, :M_gtp_c)
    append!(cols, ["nt_$s" for s in SAVE:SAVE:HORIZON])
    append!(cols, ["na_$s" for s in SAVE:SAVE:HORIZON])
    println(io, join(cols, '\t'))
    for j in 1:ncells
        seed = 241_000_000 + (task - 1) * ncells + j
        Random.seed!(seed)
        d = build_m13()
        Random.seed!(seed)
        labels = d.events.labels
        walk = findall(l -> startswith(String(l), "DnaAOriginWalk_"), labels)
        sites = only(m for m in ms if m isa DnaAOriginWalk).sites
        # The walk's reactions: production, sites−1 bindings, sites−1 unbindings,
        # initiation, fork step 1, fork step 2.
        r_init = walk[1 + 2 * (sites - 1) + 1]
        r_f1, r_f2 = walk[end - 1], walk[end]
        charging = findfirst(==(:TrnaChargingJump_1), labels)
        d.events.recording = true
        t_init = t_f1 = t_f2 = NaN
        ev = Dict(:total => 0, :charging => 0, :walk => 0)
        mint, mina = Inf, Inf
        clips = zeros(Int, length(clip_pools) + 1)
        nt, na = Float64[], Float64[]
        cpu = @elapsed for k in 1:HORIZON
            handshake_step!(d)
            for (t, r) in zip(d.events.times, d.events.reactions)
                ev[:total] += 1
                r == charging && (ev[:charging] += 1)
                r in walk && (ev[:walk] += 1)
                r == r_init && (t_init = t)
                r == r_f1 && (t_f1 = t)
                r == r_f2 && (t_f2 = t)
            end
            # Which pools a debit clamped at this handshake.
            for b in d.debits
                b.clipped || continue
                pool = b.pool_idx == 0 ? :chemostat : on[b.pool_idx]
                clips[something(findfirst(==(pool), clip_pools), length(clips))] += 1
            end
            empty!(d.events.times)
            empty!(d.events.reactions)
            mint = min(mint, d.ode.u[it] * d.factor)
            mina = min(mina, d.ode.u[ia] * d.factor)
            if k % SAVE == 0
                push!(nt, floor(d.ode.u[it] * f + 1e-6))
                push!(na, floor(d.ode.u[ia] * f + 1e-6))
            end
        end
        row = Any[seed, t_init, t_f1, t_f2, ev[:total], ev[:charging], ev[:walk],
                  ev[:total] - ev[:charging] - ev[:walk], mint, mina, d.n_clipped,
                  clips..., cpu]
        append!(row, nt)
        append!(row, na)
        println(io, join(row, '\t'))
        flush(io)
        @printf("cell %d/%d seed %d: init %.1f s, charging %d, cpu %.2f s\n", j, ncells,
                seed, t_init, ev[:charging], cpu)
        flush(stdout)
    end
    close(io)
end

# Gillespie on the walk module's own reactions, to initiation.
function walk_arm(outdir, arm, ncells)
    D0 = round(Int, M13_WALK.D0 * exp(0.05 * arm))
    m = DnaAOriginWalk(; D0)
    rx = reactions(m)
    ifork = findfirst(==(:fork_1), states(m))
    u0 = Int[]
    for s in states(m)
        push!(u0, Int(only(q.value for q in parameters(m) if q.name === Symbol(s, "0"))))
    end
    p = [M13_WALK.k_b]
    λ = zeros(length(rx))
    path = joinpath(outdir, @sprintf("walk_%+d.tsv", arm))
    open(path, "w") do io
        println(io, "seed\tD0\tT\tevents")
        for j in 1:ncells
            seed = 241_100_000 + 10_000 * (arm + 1) + j
            rng = Xoshiro(seed)
            u = copy(u0)
            t = 0.0
            n = 0
            while u[ifork] == 0
                for (i, r) in enumerate(rx)
                    λ[i] = r.rate(u, p, t, nothing)
                end
                tot = sum(λ)
                t += randexp(rng) / tot
                c = rand(rng) * tot
                i = something(findfirst(>=(c), cumsum(λ)), findlast(>(0), λ))
                rx[i].affect!(u, nothing)
                i == 1 || (n += 1)                  # production is not a walk event
            end
            println(io, seed, '\t', D0, '\t', t, '\t', n)
        end
    end
end

readtsv(path) = (ls = readlines(path); h = split(ls[1], '\t');
                 rows = [split(l, '\t') for l in ls[2:end]];
                 Dict(Symbol(c) => [parse(Float64, r[k]) for r in rows] for (k, c) in enumerate(h)))

function cat_tsv(files)
    parts = readtsv.(files)
    Dict(k => reduce(vcat, (p[k] for p in parts)) for k in keys(parts[1]))
end

function summarize(outdir)
    c = cat_tsv(sort(filter(f -> startswith(basename(f), "cells_"), readdir(outdir; join = true))))
    n = length(c[:seed])
    println("## M13 forward ensemble at the operating point (KIM-241)\n")
    println("M13_WALK = ", M13_WALK, "\n")
    println("Full cells: $n, 600 s each.\n")
    init = .!isnan.(c[:t_init])
    pin = mean(init)
    @printf("- In-window initiation fraction: %.4f (%d of %d), binomial SE %.4f. Threshold ≥ 0.8.\n",
            pin, count(init), n, sqrt(pin * (1 - pin) / n))
    @printf("- ptsG copied by 600 s: %.4f; GAPD copied by 600 s: %.4f.\n",
            mean(.!isnan.(c[:t_fork1])), mean(.!isnan.(c[:t_fork2])))
    @printf("- Initiation time among initiating cells: mean %.1f s, median %.1f s.\n",
            mean(c[:t_init][init]), median(c[:t_init][init]))
    secs = n * HORIZON
    @printf("- Events per cell-second: all %.2f; charging %.2f; walk (binding, unbinding, initiation, forks) %.3f; the rest %.3f.\n",
            sum(c[:ev_total]) / secs, sum(c[:ev_charging]) / secs, sum(c[:ev_walk]) / secs,
            sum(c[:ev_other]) / secs)
    @printf("- Charging events per cell: mean %.0f, max %.0f; cells above 1e5: %d of %d.\n",
            mean(c[:ev_charging]), maximum(c[:ev_charging]), count(>(1e5), c[:ev_charging]), n)
    @printf("- Lowest uncharged tRNA at any handshake: %.3f particles; lowest ATP: %.1f.\n",
            minimum(c[:min_trna]), minimum(c[:min_atp]))
    @printf("- Handshakes with a clamped debit: total %d over %d cells. Clamped debits by pool: charged tRNA %d, uncharged tRNA %d, ATP %d, GTP %d, other %d.\n",
            Int(sum(c[:n_clipped])), n, Int(sum(c[:clip_trna_chg])), Int(sum(c[:clip_trna])),
            Int(sum(c[:clip_atp])), Int(sum(c[:clip_gtp])), Int(sum(c[:clip_other])))
    @printf("- Wall s per 600 s cell, with the event bookkeeping and each task's compiling first cell: mean %.2f, median %.2f (cost_pilot_kim38's M0: 1.74 s warm median).\n",
            mean(c[:cpu_s]), median(c[:cpu_s]))
    println("\nCharging's product at each save: E[N_trna·N_atp] against E[N_trna]·E[N_atp].\n")
    println("| t (s) | E[N_trna] | E[N_atp] | E[N_trna·N_atp] | relative gap |")
    println("|---|---|---|---|---|")
    for s in SAVE:SAVE:HORIZON
        a, b = c[Symbol("nt_$s")], c[Symbol("na_$s")]
        ep = mean(a .* b)
        @printf("| %d | %.1f | %.0f | %.4g | %.4f |\n", s, mean(a), mean(b), ep,
                (ep - mean(a) * mean(b)) / ep)
    end

    w = Dict(arm => readtsv(joinpath(outdir, @sprintf("walk_%+d.tsv", arm))) for arm in (-1, 0, 1))
    println("\n## Elasticity of initiation time to DnaA (walk alone, to initiation)\n")
    println("| arm | D₀ | cells | mean T (s) | CV | P(T ≤ 600) | walk events per passage |")
    println("|---|---|---|---|---|---|---|")
    for arm in (-1, 0, 1)
        T = w[arm][:T]
        @printf("| %+d | %d | %d | %.1f | %.3f | %.4f | %.1f |\n", arm, Int(w[arm][:D0][1]),
                length(T), mean(T), std(T) / mean(T), mean(T .<= HORIZON), mean(w[arm][:events]))
    end
    Tp, Tm = w[1][:T], w[-1][:T]
    Dp, Dm = w[1][:D0][1], w[-1][:D0][1]
    Δ = log(Dp) - log(Dm)
    el = (log(mean(Tp)) - log(mean(Tm))) / Δ
    se = sqrt(var(Tp) / length(Tp) / mean(Tp)^2 + var(Tm) / length(Tm) / mean(Tm)^2) / Δ
    @printf("\n- d log E[T] / d log D₀ = %.3f, SE %.3f (delta method). Threshold: within ±2 of −11, i.e. [−13, −9].\n",
            el, se)
    p0 = mean(w[0][:T] .<= HORIZON)
    @printf("- In-window fraction, walk alone at D₀: %.4f; full cells: %.4f; difference %.4f, combined SE %.4f.\n",
            p0, pin, p0 - pin, sqrt(p0 * (1 - p0) / length(w[0][:T]) + pin * (1 - pin) / n))
end

function main(args)
    stage = args[1]
    outdir = args[2]
    mkpath(outdir)
    if stage == "cells"
        cells(outdir, parse(Int, args[3]), parse(Int, args[4]))
    elseif stage == "walk"
        walk_arm(outdir, parse(Int, args[3]), parse(Int, args[4]))
    elseif stage == "merge"
        summarize(outdir)
    else
        error("unknown stage $stage")
    end
end

main(ARGS)

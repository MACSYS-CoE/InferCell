# KIM-245: gate 3's rule (a), rerun on PM alone with the reparameterised sampler
# (prereg amendment of 2026-12-18, Decision log (from 2026-12-05) entry 2026-12-18).
#
# The 50 SBC datasets are the run's (copied with their SHA-256 into <out>/data). R1 at
# PM, as check.jl's prep and chain, with three changes, tried first by reparam.jl
# (commit c45820b, jobs 23755830–63):
#   1. θ_ref is the better, by log density at δ = S = 0, of two bounded MAPs started
#      from the prior median with log k_b at −3.2 and at −1.6.
#   2. δ and S come from the 800-cell reference ensemble at that θ_ref.
#   3. NUTS runs in ũ, where each fork gene's promoter coordinate is shifted by its log
#      mean dosage at k_b (reparam.jl's PCHIP table, built here per dataset). The shift
#      is a shear in k_b, so the target is unchanged.
# Stages, each one Slurm job (sbc_pm.sh):
#
#   prep <fit> <out>        the dosage table, the two MAPs, θ_ref, the ensemble, δ and S
#   chain <fit> <c> <out>   one NUTS chain in ũ, NADAPT_PM + NDRAW_PM, from a start
#                           jittered about θ_ref; seeds mixed_chain_seeds(ds, 2; arm = 3)
#   sbc <out>               rule (a) on PM: check.jl's ranks, bands and split, unchanged
#
#   julia --project --threads=1 dev/scripts/m13_exact_check/sbc_pm.jl <stage> ... <out>
#
# SMOKE=1 (check.jl's toy sizes and seeds) with QUICK=1 (a 7-point table) is the
# login-node plumbing check; the toy data are built by check.jl's data stage.

include(joinpath(@__DIR__, "reparam.jl"))

const NADAPT_PM = SMOKE ? 2 : 200
const NDRAW_PM = SMOKE ? 3 : 350                 # Tom, 2026-12-18: ESS ≥ 100 on initiating datasets
const NCHAIN_PM = 2
const ARM_PM = 3                                 # mixed_chain_seeds' arm: 0 ca, 1 pm (first run), 2 reparam.jl

pm_dir(out, fit) = joinpath(out, "pm", fit)

function pm_prep(fit, out)
    d = deserialize(data_file(out, fit))
    s0 = r1_setup(d.ds, ARM)
    t_tab = @elapsed grid, Lg, tab = dosage_table(s0)
    maps = map(KB_STARTS) do v
        x0 = mixed_prior_median(s0); x0[IKB] = v
        t = @elapsed r = reference_theta(s0; x0, maxiters = MAP_ITERS)
        (; r..., start_kb = v, l0 = mixed_logdensity(s0, r.x), side = side(tab, r.x[IKB]), seconds = t)
    end
    # A MAP that fell back to the prior median (k_b on the switch) loses to one that converged.
    conv = [m.method == :map for m in maps]
    k = conv[1] != conv[2] ? (conv[1] ? 1 : 2) : (maps[1].l0 >= maps[2].l0 ? 1 : 2)
    ref = maps[k]
    values = mixed_theta_values(s0, ref.x)
    r = _mixed_solve(s0, exp.(ref.x[1:length(s0.names)]))
    r === nothing && error("route (ii) cannot run at θ_ref, so δ and S cannot be formed")
    m_ref = mean_field_log_bulk(s0, r.sol)
    seeds = reference_seeds(d.ds, NREF)
    t_ens = @elapsed cells = reference_ensemble(values, seeds; models = m13_models(), horizon = HORIZON)
    dS = delta_and_S(cells, m_ref; C = NCELLS)
    atomic_serialize(joinpath(pm_dir(out, fit), "prep.jls"),
                     (; fit, grid, Lg, tab, maps, pick = k, ref, values, m_ref, seeds, delta = dS.delta,
                      S = dS.S, commit = COMMIT, job = slurm_job(), smoke = SMOKE,
                      seconds = (table = t_tab, ensemble = t_ens)))
    @printf("%s prep pm/%s: table %d points in %.0f s; MAPs from log k_b %s: %s, log density %s (%s); θ_ref from %.1f, log k_b %.3f; %d reference cells in %.0f s\n",
            now(), fit, length(grid), t_tab, join(KB_STARTS, ", "), join([m.method for m in maps], ", "),
            join([@sprintf("%.2f", m.l0) for m in maps], ", "), join([m.side for m in maps], ", "),
            ref.start_kb, ref.x[IKB], NREF, t_ens)
    flush(stdout)
end

function pm_chain(fit, c, out)
    c = parse(Int, c)
    1 <= c <= NCHAIN_PM || error("chains 1…$NCHAIN_PM")
    d = deserialize(data_file(out, fit))
    p = deserialize(joinpath(pm_dir(out, fit), "prep.jls"))
    s = r1_setup(d.ds, ARM; delta = p.delta, S = p.S)
    tab = p.tab
    seed = mixed_chain_seeds(d.ds, NCHAIN_PM; arm = ARM_PM)[c]
    rng = Xoshiro(seed)
    st = mixed_jittered_start(rng, s, p.ref.x; scale = JITTER_SD)
    y0 = to_y(st.x, tab)
    t0 = time()
    function report(rng, model, sampler, transition, state, iteration; kwargs...)
        iteration % PRINT_EVERY == 0 || return
        kb = try state.z.θ[IKB] catch; NaN end
        @printf("%s   step %d, %.0f s, log k_b %.3f (%s)\n", now(), iteration, time() - t0, kb,
                isnan(kb) ? "?" : side(tab, kb))
        flush(stdout)
    end
    t = @elapsed chain = sample(rng, _rp_model(s, tab), NUTS(NADAPT_PM, TARGET_ACCEPT; max_depth = MAX_DEPTH),
                                NDRAW_PM; initial_params = InitFromParams((; y = y0)), progress = false,
                                callback = report, chain_type = Chains)
    Y = Array(chain[:, [Symbol("y[$q]") for q in 1:P], 1])
    X = reduce(vcat, [permutedims(to_x(Y[k, :], tab)) for k in axes(Y, 1)])
    nerr = sum(chain[:numerical_error])
    atomic_serialize(joinpath(pm_dir(out, fit), "chain_$c.jls"),
                     (; fit, c, seed, start = st.x, start_tries = st.tries, X, Y, numerical_error = nerr,
                      seconds = t, nadapt = NADAPT_PM, ndraw = NDRAW_PM, names = PNAMES, commit = COMMIT,
                      job = slurm_job()))
    @printf("%s chain pm/%s/%d: seed %d, %d + %d steps in %.0f s, %d divergent\n", now(), fit, c, seed,
            NADAPT_PM, NDRAW_PM, t, nerr)
    flush(stdout)
end

"""PM's draws on a fit: draws × P × chains, log scale, PNAMES' order."""
pm_draws(out, fit) = cat([deserialize(joinpath(pm_dir(out, fit), "chain_$c.jls")).X for c in 1:NCHAIN_PM]...;
                         dims = 3)

function pm_sbc(out)
    io = open(joinpath(out, "sbc.md"), "w")
    say(io, "# KIM-245 rule (a), rerun: R1 at PM, reparameterised, on $(NSBC) M13 datasets\n")
    say(io, "Commit $COMMIT, $(now()). $NCHAIN_PM chains × ($NADAPT_PM + $NDRAW_PM). L = $L, bands at α = 0.05/$P, ",
        "nsim $BAND_NSIM, Xoshiro($BAND_SEED). Prereg amendment of 2026-12-18.\n")
    fits = ["sbc_$r" for r in 1:NSBC]
    init = [mean(deserialize(data_file(out, f)).initiated) >= SPLIT_INIT_MIN for f in fits]
    R = length(fits)
    ranks = zeros(Int, R, P); rh = zeros(R, P); es = zeros(R, P)
    share = zeros(R); cross = zeros(Int, R, NCHAIN_PM); div = zeros(Int, R)
    rows = String[]
    for (j, f) in enumerate(fits)
        p = deserialize(joinpath(pm_dir(out, f), "prep.jls"))
        X = pm_draws(out, f)
        rh[j, :], es[j, :] = diagnostics(X)
        flat = pooled(X)
        idx = round.(Int, range(1, size(flat, 1); length = L))
        tx = truth_x(deserialize(data_file(out, f)).ds)
        ranks[j, :] = [count(<(tx[q]), flat[idx, q]) for q in 1:P]
        share[j] = mean(side(p.tab, v) == :init for v in flat[:, IKB])
        cross[j, :] = [crossings([side(p.tab, v) for v in X[:, IKB, c]]) for c in 1:NCHAIN_PM]
        div[j] = sum(deserialize(joinpath(pm_dir(out, f), "chain_$c.jls")).numerical_error for c in 1:NCHAIN_PM)
        push!(rows, join(vcat(f, string(fit_seed(f)), string(init[j]), string.(ranks[j, :]),
                              [@sprintf("%.4f", v) for v in rh[j, :]], [@sprintf("%.1f", v) for v in es[j, :]],
                              @sprintf("%.3f", share[j]), string.(cross[j, :]), string(div[j])), '\t'))
    end
    open(joinpath(out, "ranks_pm.tsv"), "w") do o
        println(o, join(vcat("fit", "seed", "initiates", ["rank_$n" for n in PNAMES], ["rhat_$n" for n in PNAMES],
                             ["ess_$n" for n in PNAMES], "share_init", ["crossings_$c" for c in 1:NCHAIN_PM],
                             "divergent"), '\t'))
        foreach(l -> println(o, l), rows)
    end
    bad = [fits[j] for j in 1:R if !(all(rh[j, :] .<= RHAT_MAX) && all(es[j, :] .>= ESS_MIN))]
    say(io, @sprintf("Convergence (reported, not used to drop): worst R̂ %.4f, smallest bulk ESS %.0f; ",
                     maximum(rh), minimum(es)),
        "below R̂ ≤ $RHAT_MAX and ESS ≥ $ESS_MIN: ", isempty(bad) ? "none" : join(bad, ", "),
        " ($(length(bad)) of $R). Divergent transitions: $(sum(div)) in all, on $(count(>(0), div)) datasets.\n")
    b = band_verdicts(io, ranks, R)
    pass = all(b.within)
    say(io, "\n**PM SBC ", pass ? "passes" : "FAILS", "**: ", count(b.within), " of $P within.\n")
    for (lab, keep) in (("initiating", findall(init)), ("not initiating", findall(.!init)))
        length(keep) >= 2 || (say(io, "Split, $lab: $(length(keep)) datasets, not read.\n"); continue)
        say(io, "Split, $lab ($(length(keep)) datasets; information):\n")
        band_verdicts(io, ranks[keep, :], length(keep))
        say(io)
    end
    say(io, "Switch crossings per chain (information): initiating datasets, median ",
        isempty(findall(init)) ? "-" : string(median(vec(cross[init, :]))), "; not initiating, median ",
        isempty(findall(.!init)) ? "-" : string(median(vec(cross[.!init, :]))), ".\n")
    say(io, "\n**Gate 3 (amendment of 2026-12-18): ",
        pass ? "PM passes rule (a). The full cell runs PM, reparameterised." :
               "PM fails rule (a). Work stops for a discussion with Tom.", "**")
    serialize(joinpath(out, "ranks_pm.jls"), (; pnames = PNAMES, fits, init, ranks, rh, es, share, cross, div,
                                               b..., bad, pass))
    close(io)
end

function pm_main(args)
    st = args[1]
    st == "prep" ? pm_prep(args[2], args[3]) :
    st == "chain" ? pm_chain(args[2], args[3], args[4]) :
    st == "sbc" ? pm_sbc(args[2]) :
    error("unknown stage $st")
end

abspath(PROGRAM_FILE) == (@__FILE__) && pm_main(ARGS)

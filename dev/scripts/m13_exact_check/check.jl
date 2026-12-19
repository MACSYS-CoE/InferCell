# KIM-245: gate 3, route R1 against the exact sampler on the M13 model.
#
# The rule, seeds and design are frozen in spec/prereg/kim-245.md at the tag
# prereg/kim-245 (Decision log (from 2026-12-05), entries of 2026-12-05). This
# script is what it names. Stages, each one Slurm job (launch.sh):
#
#   data sbc <r> <out>          m13_dataset(SBC_SEED0 + r), r = 1…50
#   data ref <i> <out>          a candidate reference dataset, m13_dataset(REF_SEED0 + i)
#   select <out>                the 3 reference datasets: the first candidates, in i,
#                               with at least REF_INIT_MIN of their cells initiating
#                               inside the window
#   prep <arm> <fit> <out>      R1 at one arm (ca, pm) on one fit (sbc_<r>, ref_<i>):
#                               θ_ref (the bounded MAP at δ = S = 0), the NREF-cell
#                               reference ensemble at θ_ref, δ and S
#   chain <arm> <fit> <c> <out> one NUTS chain, NADAPT + NDRAW, from a jittered start
#                               about θ_ref
#   exact <k> <c> <sweeps> <out>
#                               the exact sampler's chain c on the k-th selected reference
#                               dataset (k = 1…3, in select's order), resumable: it checkpoints after every sweep and, if the
#                               chain's file exists, continues it to <sweeps>
#   project <out>               the pilot's projection against the hard cap (prereg §5)
#   diagnose <burn> <out>       the exact chains' own R̂, bulk ESS and τ after <burn>
#                               sweeps, and the length and CPU-h projected to ESS_MIN
#                               (prereg amendment of 2026-12-13); reads no R1 output
#   sbc <out>                   rule (a): the rank-ECDF bands, per arm
#   compare <out>               rule (b): R1 against the exact reference. Refuses to run
#                               until the prereg carries the chain-length amendment.
#
#   julia --project [--threads=k] dev/scripts/m13_exact_check/check.jl <stage> ...
#
# SMOKE=1 shrinks everything (3 cells, a 120 s window, 8 reference cells, 5 + 5 NUTS
# steps, 2 SBC datasets, 1 reference dataset with 2 exact chains), for the login-node
# smoke (smoke.jl) before any submission.

using InferCell
using InferCell: _mixed_solve
using Random
using Serialization
using Statistics
using LinearAlgebra
using Printf
using Dates
using Distributions: Binomial, cdf, quantile
using Turing: sample, NUTS, InitFromParams
using MCMCChains
using MCMCChains: MCMCDiagnosticTools
const MDT = MCMCDiagnosticTools

LinearAlgebra.BLAS.set_num_threads(1)

# ------------------------------------------------------------ the frozen design

const SMOKE = get(ENV, "SMOKE", "0") == "1"
const COMMIT = strip(read(`git rev-parse --short HEAD`, String))
const NCELLS = SMOKE ? 3 : 50
const HORIZON = SMOKE ? 120.0 : M0_HORIZON_S
const NREF = SMOKE ? 8 : 800                    # R1's reference ensemble, as on M0
const NADAPT = SMOKE ? 2 : 200
const NDRAW = SMOKE ? 2 : 200
const NCHAIN_SBC = 2                            # AV6's
const NCHAIN_REF = SMOKE ? 2 : 4                # R1 on the reference datasets
const TARGET_ACCEPT = 0.8
const MAX_DEPTH = SMOKE ? 2 : 10                # NUTS tree depth: the default, as on M0
const JITTER_SD = 0.25                          # prior SDs, about θ_ref (AV6)
const MAP_ITERS = SMOKE ? 1 : 200
const PRINT_EVERY = SMOKE ? 1 : 20              # a chain prints its progress every so many steps
const ARM_INDEX = Dict("ca" => 0, "pm" => 1)    # mixed_chain_seeds' `arm`, as in KIM-243

# A smoke uses its own seed ranges, outside every frozen one.
const SBC_SEED0 = SMOKE ? 24_590_000 : 24_500_000 # SBC datasets: SBC_SEED0 + r, r = 1…50
const NSBC = SMOKE ? 2 : 50
const REF_SEED0 = SMOKE ? 24_591_000 : 24_510_000 # reference candidates: REF_SEED0 + i
const NREF_DATASETS = SMOKE ? 1 : 3
const REF_INIT_MIN = SMOKE ? 0.0 : 0.8           # a reference dataset initiates in ≥ 80% of cells
const SPLIT_INIT_MIN = 0.5                      # SBC split: a dataset "initiates" at ≥ half its cells
const EXACT_START_SEED0 = SMOKE ? 24_592_000 : 24_520_000 # exact chain c on ref_i: Xoshiro(… + 10 i + c)
const NCHAIN_EXACT = SMOKE ? 2 : 4
const N_PARTICLES = 20                          # M0's and KIM-242's

# The rules.
const L = 100                                   # SBC draws per replicate after thinning
const BAND_NSIM = 50_000
const BAND_SEED = 24_599_999
const RHAT_MAX = 1.02
const ESS_MIN = 100
const SHIFT_MAX = 0.8                           # rule (b), in exact SD
const CAP_CPUH = 12_000.0
# k_chg's joint-move scale on ln k_chg for reference dataset i (KIM-268 item 4, fixed from
# its probe; `dev/scripts/m13_exact_mix/pilot.jl` KCHG_SCALES). k_b keeps InferCell's
# JOINT_SCALES default (0.1), and each target takes JOINT_PROPOSALS (5) steps a sweep.
# Named by the prereg amendment of 2026-12-13.
const KCHG_SCALES = Dict(1 => 0.1, 2 => 0.1, 3 => 0.03)

# The 8 coordinates, in this order everywhere (the log scale).
const PNAMES = vcat(M13_TARGETS, [:sigma_b])
const P = length(PNAMES)
# M0's shifts on m0_v6, (mean_mixed − mean_V6) / SD_V6, signed, from the table "m0_v6
# against V6" in dev/scripts/av6_89_b7_result.md (the shifts KIM-90 diagnosed), reported
# beside M13's for every shared coordinate, not gated.
const M0_SHIFT = Dict(promoter_param(:JCVISYN3A_0607) => -0.129,
                      promoter_param(:JCVISYN3A_0779) => -0.467, :krnadeg => +0.564,
                      :kcatF_R_ENO => +0.420, :kcatF_R_FBA => -0.093, :sigma_b => +0.055)

slurm_job() = get(ENV, "SLURM_JOB_ID", "none")
say(io, xs...) = (println(io, xs...); println(xs...))

# ------------------------------------------------------------ files

data_file(out, fit) = joinpath(out, "data", "$fit.jls")
r1_dir(out, arm, fit) = joinpath(out, "r1", arm, fit)
prep_file(out, arm, fit) = joinpath(r1_dir(out, arm, fit), "prep.jls")
chain_file(out, arm, fit, c) = joinpath(r1_dir(out, arm, fit), "chain_$c.jls")
exact_file(out, i, c) = joinpath(out, "exact", "ref_$(i)", "chain_$c.jls")
selected_file(out) = joinpath(out, "ref_selected.tsv")

function atomic_serialize(path, x)
    mkpath(dirname(path))
    tmp = path * ".tmp"
    serialize(tmp, x)
    mv(tmp, path; force = true)
end

fit_seed(fit::AbstractString) = startswith(fit, "sbc_") ? SBC_SEED0 + parse(Int, fit[5:end]) :
                                startswith(fit, "ref_") ? REF_SEED0 + parse(Int, fit[5:end]) :
                                error("a fit is sbc_<r> or ref_<i>, not $fit")

# ------------------------------------------------------------ data

"""Per cell, whether it initiated by the window's last save: every origin token gone."""
function initiated(ds)
    idx = findall(s -> startswith(String(s), "oriC_"), ds.species)
    length(idx) == M13_WALK.sites || error("found $(length(idx)) origin states, not $(M13_WALK.sites)")
    occ = dropdims(sum(ds.latent[:, idx, end]; dims = 2); dims = 2)
    all(in((0, 1)), occ) || error("the origin's occupancy is not 0/1: $(unique(occ))")
    return occ .== 0
end

function run_data(kind, n, out)
    kind in ("sbc", "ref") || error("data is sbc or ref, not $kind")
    fit = "$(kind)_$n"
    seed = fit_seed(fit)
    t = @elapsed ds = m13_dataset(seed; ncells = NCELLS, horizon = HORIZON)
    init = initiated(ds)
    atomic_serialize(data_file(out, fit),
                     (; fit, ds, initiated = init, seconds = t, commit = COMMIT, job = slurm_job()))
    @printf("%s data %s: m13_dataset(%d), %d cells, %.0f s, in %.0f s; %d of %d cells initiate\n",
            now(), fit, seed, NCELLS, HORIZON, t, count(init), length(init))
    flush(stdout)
end

function run_select(out)
    files = filter(f -> occursin(r"^ref_\d+\.jls$", f), readdir(joinpath(out, "data")))
    built = sort([parse(Int, match(r"\d+", f).match) for f in files])
    chosen = Int[]
    rows = String[]
    for i in 1:maximum(built)
        i in built || error("candidate ref_$i is not built; the rule takes candidates in order")
        d = deserialize(data_file(out, "ref_$i"))
        frac = mean(d.initiated)
        ok = frac >= REF_INIT_MIN && length(chosen) < NREF_DATASETS
        ok && push!(chosen, i)
        push!(rows, @sprintf("%d\t%d\t%.3f\t%s", i, d.ds.replicate_seed, frac, ok ? "chosen" : "-"))
        length(chosen) == NREF_DATASETS && break
    end
    length(chosen) == NREF_DATASETS ||
        error("only $(length(chosen)) of $(maximum(built)) candidates initiate in ≥ $REF_INIT_MIN; build more")
    open(selected_file(out), "w") do o
        println(o, "i\tseed\tinit_frac\tchosen")
        foreach(r -> println(o, r), rows)
    end
    println(read(selected_file(out), String))
end

selected(out) = [parse(Int, split(l, '\t')[1]) for l in readlines(selected_file(out))[2:end]
                 if split(l, '\t')[4] == "chosen"]

# ------------------------------------------------------------ R1

"""R1's setup at an arm, M13's targets named, never `infer(route = :mixed)`'s M0 default."""
function r1_setup(ds, arm; delta = nothing, S = nothing)
    s = mixed_setup(ds; models = m13_models(), targets = M13_TARGETS, closure = Symbol(arm),
                    delta, S)
    s.names == M13_TARGETS || error("R1's parameters are $(s.names), not M13_TARGETS")
    length(mixed_parameter_names(s)) == P || error("R1 has $(length(mixed_parameter_names(s))) coordinates, not $P")
    return s
end

function run_prep(arm, fit, out)
    haskey(ARM_INDEX, arm) || error("arm is ca or pm, not $arm")
    d = deserialize(data_file(out, fit))
    ds = d.ds
    s0 = r1_setup(ds, arm)
    t_map = @elapsed ref = reference_theta(s0; maxiters = MAP_ITERS)
    values = mixed_theta_values(s0, ref.x)
    r = _mixed_solve(s0, exp.(ref.x[1:length(s0.names)]))
    r === nothing && error("route (ii) cannot run at θ_ref ($(ref.method)), so δ and S cannot be formed")
    m_ref = mean_field_log_bulk(s0, r.sol)
    seeds = reference_seeds(ds, NREF)
    t_ens = @elapsed cells = reference_ensemble(values, seeds; models = m13_models(), horizon = HORIZON)
    dS = delta_and_S(cells, m_ref; C = NCELLS)
    atomic_serialize(prep_file(out, arm, fit),
                     (; arm, fit, ref, values, m_ref, seeds, delta = dS.delta, S = dS.S,
                      commit = COMMIT, job = slurm_job(), smoke = SMOKE,
                      seconds = (map = t_map, ensemble = t_ens)))
    @printf("%s prep %s/%s: θ_ref by %s (log density %.3f) in %.0f s; %d reference cells in %.0f s\n",
            now(), arm, fit, ref.method, ref.logdensity, t_map, NREF, t_ens)
    flush(stdout)
end

nchains(fit) = startswith(fit, "ref_") ? NCHAIN_REF : NCHAIN_SBC

function run_chain(arm, fit, c, out)
    c = parse(Int, c)
    1 <= c <= nchains(fit) || error("$fit has chains 1…$(nchains(fit))")
    d = deserialize(data_file(out, fit))
    p = deserialize(prep_file(out, arm, fit))
    s = r1_setup(d.ds, arm; delta = p.delta, S = p.S)
    seed = mixed_chain_seeds(d.ds, nchains(fit); arm = ARM_INDEX[arm])[c]
    rng = Xoshiro(seed)
    st = mixed_jittered_start(rng, s, p.ref.x; scale = JITTER_SD)
    t0 = time()
    # No checkpoint: a chain that times out is lost, so it reports as it goes.
    report(rng, model, sampler, transition, state, iteration; kwargs...) =
        iteration % PRINT_EVERY == 0 && (@printf("%s   step %d, %.0f s\n", now(), iteration, time() - t0);
                                         flush(stdout))
    t = @elapsed chain = sample(rng, mixed_model(s), NUTS(NADAPT, TARGET_ACCEPT; max_depth = MAX_DEPTH), NDRAW;
                                initial_params = InitFromParams((; x = st.x)), progress = false,
                                callback = report, chain_type = Chains)
    atomic_serialize(chain_file(out, arm, fit, c),
                     (; arm, fit, c, seed, start = st.x, start_tries = st.tries, chain, seconds = t,
                      nadapt = NADAPT, ndraw = NDRAW, names = mixed_parameter_names(s),
                      commit = COMMIT, job = slurm_job()))
    @printf("%s chain %s/%s/%d: seed %d, %d + %d steps in %.0f s, %d divergent\n", now(), arm,
            fit, c, seed, NADAPT, NDRAW, t, sum(chain[:numerical_error]))
    flush(stdout)
end

"""R1's draws on a fit at an arm: draws × P × chains, log scale, PNAMES' order."""
function r1_draws(out, arm, fit)
    X = map(1:nchains(fit)) do c
        r = deserialize(chain_file(out, arm, fit, c))
        Array(r.chain[:, [Symbol("x[$q]") for q in 1:P], 1])
    end
    return cat(X...; dims = 3)
end

truth_x(ds) = (tv = Dict(ds.truth.values); vcat([log(tv[n]) for n in M13_TARGETS], log(ds.sigma)))

# ------------------------------------------------------------ the exact sampler

exact_setup(ds) = gibbs_setup(ds; models = m13_models(), build = build_m13, targets = M13_TARGETS,
                              N = N_PARTICLES, horizon = HORIZON)

"""An exact state's coordinates in PNAMES' order, log scale."""
function exact_x(g, cme, u, σ)
    v = Dict{Symbol, Float64}()
    for (k, n) in enumerate(g.cme)
        v[n] = log(cme[k])
    end
    for (k, n) in enumerate(g.forwards)
        v[n] = u[k]
    end
    v[:sigma_b] = log(σ)
    return [v[n] for n in PNAMES]
end

function run_exact(k, c, sweeps, out)
    k, c, sweeps = parse.(Int, (k, c, sweeps))
    i = selected(out)[k]
    1 <= c <= NCHAIN_EXACT || error("chains are 1…$NCHAIN_EXACT")
    d = deserialize(data_file(out, "ref_$i"))
    g = exact_setup(d.ds)
    Set(vcat(g.cme, g.forwards)) == Set(M13_TARGETS) ||
        error("the exact chain's free set is $(vcat(g.cme, g.forwards)), not M13_TARGETS")
    f = exact_file(out, i, c)
    cpus = parse(Int, get(ENV, "SLURM_CPUS_PER_TASK", string(Threads.nthreads())))
    if isfile(f)
        saved = deserialize(f)
        s = gibbs_resume(saved.state, g)
        meta = saved.meta
        @printf("%s exact ref_%d/%d: resumed at sweep %d\n", now(), i, c, s.sweep)
        flush(stdout)
    else
        # An overdispersed start: θ and σ_b drawn from their priors (V6's).
        rng = Xoshiro(EXACT_START_SEED0 + 10i + c)
        v = Dict(draw_truth(rng, g.models; names = M13_TARGETS, purpose = :calibration).values)
        σ0 = rand(rng, g.sigma_prior)
        cme0 = [v[n] for n in g.cme]
        u0 = [log(v[f]) for f in g.forwards]
        tinit = @elapsed s = gibbs_init(rng, g; cme = cme0, u = u0, σ = σ0)
        meta = (; i, c, start = (cme = cme0, u = u0, σ = σ0), start_x = exact_x(g, cme0, u0, σ0),
                init_seconds = tinit, cme = g.cme, forwards = g.forwards, N = N_PARTICLES,
                truth_x = truth_x(d.ds), commit = COMMIT)
        @printf("%s exact ref_%d/%d: start x = %s; init %.0f s\n", now(), i, c,
                round.(meta.start_x; digits = 3), tinit)
        flush(stdout)
    end
    # gibbs_sweep!'s joint_scales default is JOINT_SCALES itself, read at each call, so
    # k_chg's entry set here is the scale this chain runs (as m13_exact_mix/pilot.jl does).
    haskey(KCHG_SCALES, i) || error("no k_chg scale for ref_$i")
    JOINT_SCALES[:k_chg] = KCHG_SCALES[i]
    @printf("%s exact ref_%d/%d: joint move scales %s, %d proposals a sweep\n", now(), i, c,
            JOINT_SCALES, JOINT_PROPOSALS)
    flush(stdout)
    # Each job's cores and commit, by the sweep it started at.
    jobs = vcat(get(meta, :jobs, NamedTuple[]),
                [(; job = slurm_job(), commit = COMMIT, cpus, threads = Threads.nthreads(),
                  from_sweep = s.sweep, kchg_scale = KCHG_SCALES[i])])
    meta = merge(meta, (; jobs))
    atomic_serialize(f, (; state = gibbs_checkpoint(s), meta))
    while s.sweep < sweeps
        gibbs_sweep!(s, g)
        atomic_serialize(f, (; state = gibbs_checkpoint(s), meta))
        t = s.trace[end]
        @printf("%s sweep %d: %.0f s (b3 %.0f, b1 %.0f, b2 %.2f, rebuild %.1f); x = %s\n", now(),
                s.sweep, sum(t.seconds), t.seconds.b3, t.seconds.b1, t.seconds.b2, t.seconds.rebuild,
                round.(exact_x(g, t.cme, t.u, t.σ); digits = 4))
        flush(stdout)
    end
end

"""Exact chain c on ref_i: (x per sweep, sweeps × P; the start; wall s per sweep; cores)."""
function exact_trace(out, i, c)
    r = deserialize(exact_file(out, i, c))
    tr = r.state.trace
    X = isempty(tr) ? zeros(0, P) :
        permutedims(reduce(hcat, [exact_x((; cme = r.meta.cme, forwards = r.meta.forwards), t.cme, t.u, t.σ)
                                  for t in tr]))
    wall = [sum(t.seconds) for t in tr]
    # The cores held while each sweep ran.
    cpus = map(t -> last(filter(j -> j.from_sweep < t.sweep, r.meta.jobs)).cpus, tr)
    return (; X, start = r.meta.start_x, wall, cpus, truth = r.meta.truth_x, meta = r.meta)
end

# ------------------------------------------------------------ project (prereg §5)

"""CPU-h of a job from sacct, or `nothing` if sacct does not have it."""
function sacct_cpuh(job)
    o = try
        read(`sacct -j $job -n -P -X -o CPUTimeRAW,State`, String)
    catch
        return nothing
    end
    l = split(strip(o), '\n')
    isempty(l) || isempty(l[1]) ? nothing : parse(Float64, split(l[1], '|')[1]) / 3600
end

jobs_tsv(out) = isfile(joinpath(out, "jobs.tsv")) ?
    [split(l, '\t') for l in readlines(joinpath(out, "jobs.tsv")) if !isempty(l)] : []

function run_project(out)
    io = open(joinpath(out, "projection.md"), "w")
    say(io, "# KIM-245 pilot projection (prereg §5)\n")
    say(io, "Commit $COMMIT, $(now()). Every CPU-h below is sacct's CPUTimeRAW of the named jobs.\n")
    refs = selected(out)
    # Exact: per dataset, per coordinate, the step and the spread.
    say(io, "## The exact sampler\n")
    say(io, "step: RMS change of x per sweep over every chain's sweeps (start → 1 → … → last). ",
        "spread: SD over the $(NCHAIN_EXACT) chains of their last x. ballistic: sweeps per chain to ",
        "cross the spread at one step a sweep, spread / step (the lower bound the stop reads). ",
        "diffusive: (spread / step)², for information.\n")
    cost_sweep = Float64[]
    lower_total = 0.0
    diff_total = 0.0
    for i in refs
        trs = [exact_trace(out, i, c) for c in 1:NCHAIN_EXACT]
        for t in trs, k in eachindex(t.wall)
            push!(cost_sweep, t.wall[k] * t.cpus[k] / 3600)
        end
        steps = reduce(vcat, [diff(vcat(permutedims(t.start), t.X); dims = 1) for t in trs])
        step = vec(sqrt.(mean(steps .^ 2; dims = 1)))
        last_x = reduce(vcat, [permutedims(t.X[end, :]) for t in trs])
        spread = vec(std(last_x; dims = 1))
        ballistic = spread ./ step
        diffusive = (spread ./ step) .^ 2
        say(io, "### ref_$i (seed $(REF_SEED0 + i)), sweeps per chain $(join([size(t.X, 1) for t in trs], ", "))\n")
        say(io, "| coordinate | step | spread | ballistic sweeps/chain | diffusive sweeps/chain |")
        say(io, "|---|---|---|---|---|")
        for q in 1:P
            say(io, @sprintf("| %s | %.3g | %.3g | %.3g | %.3g |", PNAMES[q], step[q], spread[q],
                             ballistic[q], diffusive[q]))
        end
        lower_total += NCHAIN_EXACT * maximum(ballistic)
        diff_total += NCHAIN_EXACT * maximum(diffusive)
        say(io)
    end
    cs = median(cost_sweep)
    say(io, @sprintf("Median CPU-h per sweep (wall × cores held): %.3f, over %d sweeps.\n", cs,
                     length(cost_sweep)))
    exact_lower = lower_total * cs
    exact_diff = diff_total * cs
    # R1: per fit and arm, prep + chains, from sacct.
    say(io, "## R1's cost pilot\n")
    jobs = jobs_tsv(out)
    say(io, "| fit | arm | prep CPU-h | chains CPU-h | total | jobs |")
    say(io, "|---|---|---|---|---|---|")
    prep = Dict(arm => Float64[] for arm in ("ca", "pm"))
    chain = Dict(arm => Float64[] for arm in ("ca", "pm"))
    for arm in ("ca", "pm"), r in 1:2
        fit = "sbc_$r"
        pj = [j[2] for j in jobs if j[1] == "prep_$(arm)_$(fit)"]
        cj = [j[2] for j in jobs if startswith(j[1], "chain_$(arm)_$(fit)_")]
        if SMOKE && isempty(pj)
            # No jobs in a smoke: the stages' own seconds, on one core.
            pr = deserialize(prep_file(out, arm, fit))
            pc = (pr.seconds.map + pr.seconds.ensemble) / 3600
            cc = [deserialize(chain_file(out, arm, fit, c)).seconds / 3600 for c in 1:NCHAIN_SBC]
        else
            length(pj) == 1 && length(cj) == NCHAIN_SBC || error("R1 pilot jobs for $arm/$fit: prep $pj, chains $cj")
            pc = sacct_cpuh(only(pj)); cc = [sacct_cpuh(j) for j in cj]
            (pc === nothing || any(isnothing, cc)) && error("sacct has no record for $arm/$fit")
        end
        push!(prep[arm], pc)
        append!(chain[arm], cc)
        say(io, @sprintf("| %s | %s | %.2f | %.2f | %.2f | %s |", fit, arm, pc, sum(cc), pc + sum(cc),
                         join(vcat(pj, cj), ", ")))
    end
    # A fit costs its prep plus its chains: NCHAIN_SBC on an SBC dataset, NCHAIN_REF on a
    # reference dataset. Projected from the pilot's means.
    fitcost(arm, n) = mean(prep[arm]) + n * mean(chain[arm])
    r1_total = sum(NSBC * fitcost(arm, NCHAIN_SBC) + NREF_DATASETS * fitcost(arm, NCHAIN_REF)
                   for arm in ("ca", "pm"))
    data_cpuh = sum(something(sacct_cpuh(j[2]), 0.0) for j in jobs if startswith(j[1], "data_"); init = 0.0)
    pilot_exact = sum(cost_sweep)
    say(io, @sprintf("\nMean CPU-h: prep CA %.2f, PM %.2f; a chain CA %.2f, PM %.2f. ",
                     mean(prep["ca"]), mean(prep["pm"]), mean(chain["ca"]), mean(chain["pm"])),
        @sprintf("R1 in all (%d SBC fits per arm at %d chains, %d reference fits at %d): %.0f CPU-h.\n",
                 NSBC, NCHAIN_SBC, NREF_DATASETS, NCHAIN_REF, r1_total))
    total_lower = r1_total + exact_lower + data_cpuh
    say(io, "## Against the cap\n")
    say(io, @sprintf("| line | CPU-h |\n|---|---|\n| R1 (projected) | %.0f |\n| exact, ballistic lower bound | %.0f |\n| exact, diffusive (information) | %.0f |\n| data built so far | %.1f |\n| exact pilot spent | %.1f |",
                     r1_total, exact_lower, exact_diff, data_cpuh, pilot_exact))
    total_diff = r1_total + exact_diff + data_cpuh
    # Prereg §5: over the cap on the lower bound is a stop; under it on the lower bound
    # but over on the diffusive projection is a stop and a report too, since the lower
    # bound alone does not show the reference can converge.
    verdict = total_lower > CAP_CPUH ? "OVER" : total_diff > CAP_CPUH ? "UNDER ONLY ON THE LOWER BOUND" : "UNDER"
    say(io, @sprintf("\n**Projection: %.0f CPU-h with the exact lower bound, %.0f with the diffusive projection, against the %.0f cap: %s.** ",
                     total_lower, total_diff, CAP_CPUH, verdict),
        verdict == "UNDER" ? "The fan-out may launch; the chain length is fixed by amendment (prereg §6)." :
        "The run stops here and goes to Tom (prereg §5).")
    close(io)
end

# ------------------------------------------------------------ diagnose (amendment 2026-12-13)

"""
The exact chains' own convergence after `burn` sweeps, per reference dataset and
coordinate: rank R̂ and bulk ESS over the common length of the 4 chains; τ, the sweeps
per effective draw, 4 (n − burn) / ESS; and the sweeps per chain projected to reach
ESS_MIN, burn + ESS_MIN τ / 4. A dataset's projection is its largest coordinate's, and its
CPU-h is 4 × that × the median CPU-h per sweep over every traced sweep of the 12 chains.
Reads no R1 output, so it may run before the `exact_length:` amendment.
"""
function run_diagnose(burn, out)
    burn = parse(Int, burn)
    io = open(joinpath(out, "diagnose_b$(burn).md"), "w")
    say(io, "# KIM-245: the exact chains' convergence after $burn sweeps\n")
    say(io, "Commit $COMMIT, $(now()). τ = 4 (n − burn) / bulk ESS, in sweeps; projected sweeps per chain = burn + $ESS_MIN τ / 4. ",
        "Every CPU-h is wall × cores held, over the chains' traced sweeps.\n")
    trs = Dict(i => [exact_trace(out, i, c) for c in 1:NCHAIN_EXACT] for i in selected(out))
    cost_sweep = [t.wall[k] * t.cpus[k] / 3600 for i in keys(trs) for t in trs[i] for k in eachindex(t.wall)]
    cs = median(cost_sweep)
    rows = String[]
    remaining = 0.0
    for i in selected(out)
        n = minimum(size(t.X, 1) for t in trs[i])
        n > burn + 3 || error("ref_$i's chains have $n sweeps, too few after a burn of $burn")
        E = cat((t.X[(burn + 1):n, :] for t in trs[i])...; dims = 3)
        rh, es = diagnostics(E)
        τ = NCHAIN_EXACT * (n - burn) ./ es
        need = burn .+ ESS_MIN .* τ ./ NCHAIN_EXACT
        say(io, "## ref_$i (seed $(REF_SEED0 + i)), $n sweeps per chain, sweeps $(burn + 1)…$n read\n")
        say(io, "| coordinate | R̂ | bulk ESS | τ (sweeps) | sweeps/chain to ESS $ESS_MIN |")
        say(io, "|---|---|---|---|---|")
        for q in 1:P
            say(io, @sprintf("| %s | %.3f | %.1f | %.1f | %.0f |", PNAMES[q], rh[q], es[q], τ[q], need[q]))
        end
        q = argmax(need)
        rest = max(0.0, need[q] - n)
        remaining += NCHAIN_EXACT * rest * cs
        push!(rows, @sprintf("| ref_%d | %s | %.0f | %.0f | %.0f | %.1f |", i, PNAMES[q], need[q],
                             NCHAIN_EXACT * need[q] * cs, NCHAIN_EXACT * rest * cs,
                             rest * median(t.wall[k] for t in trs[i] for k in eachindex(t.wall)) / 86400))
        say(io)
    end
    say(io, @sprintf("Median CPU-h per sweep: %.3f, over %d sweeps.\n", cs, length(cost_sweep)))
    say(io, "| dataset | binding coordinate | sweeps/chain | exact CPU-h in all | CPU-h still to run | wall days still to run |")
    say(io, "|---|---|---|---|---|---|")
    foreach(r -> say(io, r), rows)
    say(io, @sprintf("\n**Exact CPU-h still to run to ESS %d on every coordinate: %.0f.** ", ESS_MIN, remaining),
        "With so few sweeps after burn-in, ESS and τ are themselves noisy: a projection, not a verdict.")
    close(io)
end

# ------------------------------------------------------------ sbc, rule (a)

function ecdf_counts(ranks, L)
    h = zeros(Int, L + 1)
    for r in ranks
        h[r + 1] += 1
    end
    return cumsum(h)[1:L]
end

# AV6's (V7's) simultaneous bands, with this run's frozen generator.
function ecdf_bands(R, L; α, nsim = BAND_NSIM, rng = Xoshiro(BAND_SEED))
    z = (1:L) ./ (L + 1)
    tail(k, p) = (d = Binomial(R, p); 2 * min(cdf(d, k), 1 - cdf(d, k - 1)))
    mins = map(1:nsim) do _
        counts = ecdf_counts(rand(rng, 0:L, R), L)
        minimum(tail(counts[i], z[i]) for i in 1:L)
    end
    γ = quantile(mins, α)
    lo = [quantile(Binomial(R, p), γ / 2) for p in z]
    hi = [quantile(Binomial(R, p), 1 - γ / 2) for p in z]
    return z, lo, hi, γ
end

pooled(X) = reshape(permutedims(X, (1, 3, 2)), :, size(X, 2))
function diagnostics(X)
    Y = permutedims(X, (1, 3, 2))
    return MDT.rhat(Y; kind = :rank), MDT.ess(Y; kind = :bulk)
end

function band_verdicts(io, ranks, R)
    α = 0.05 / P
    z, lo, hi, γ = ecdf_bands(R, L; α)
    within = falses(P)
    say(io, "| coordinate (log) | outside the band at | largest |ECDF − z| | verdict |")
    say(io, "|---|---|---|---|")
    for q in 1:P
        counts = ecdf_counts(ranks[:, q], L)
        outside = [i for i in 1:L if !(lo[i] <= counts[i] <= hi[i])]
        within[q] = isempty(outside)
        say(io, @sprintf("| %s | %s | %.3f | %s |", PNAMES[q],
                         isempty(outside) ? "nowhere" : join(round.(z[outside]; digits = 2), ", "),
                         maximum(abs.(counts ./ R .- z)), within[q] ? "within" : "OUTSIDE"))
    end
    return (; within, z, lo, hi, γ, α)
end

function run_sbc(out)
    io = open(joinpath(out, "sbc.md"), "w")
    say(io, "# KIM-245 rule (a): R1's SBC on $(NSBC) M13 datasets\n")
    say(io, "Commit $COMMIT, $(now()). L = $L, bands at α = 0.05/$P, nsim $BAND_NSIM, Xoshiro($BAND_SEED).\n")
    fits = ["sbc_$r" for r in 1:NSBC]
    init = [mean(deserialize(data_file(out, f)).initiated) >= SPLIT_INIT_MIN for f in fits]
    verdict = Dict{String, Bool}()
    for arm in ("ca", "pm")
        R = length(fits)
        ranks = zeros(Int, R, P); rh = zeros(R, P); es = zeros(R, P)
        rows = String[]
        for (j, f) in enumerate(fits)
            X = r1_draws(out, arm, f)
            rh[j, :], es[j, :] = diagnostics(X)
            flat = pooled(X)
            idx = round.(Int, range(1, size(flat, 1); length = L))
            tx = truth_x(deserialize(data_file(out, f)).ds)
            ranks[j, :] = [count(<(tx[q]), flat[idx, q]) for q in 1:P]
            push!(rows, join(vcat(f, string(fit_seed(f)), string(init[j]), string.(ranks[j, :]),
                                  [@sprintf("%.4f", v) for v in rh[j, :]],
                                  [@sprintf("%.1f", v) for v in es[j, :]]), '\t'))
        end
        open(joinpath(out, "ranks_$arm.tsv"), "w") do o
            println(o, join(vcat("fit", "seed", "initiates", ["rank_$n" for n in PNAMES],
                                 ["rhat_$n" for n in PNAMES], ["ess_$n" for n in PNAMES]), '\t'))
            foreach(l -> println(o, l), rows)
        end
        bad = [fits[j] for j in 1:R if !(all(rh[j, :] .<= RHAT_MAX) && all(es[j, :] .>= ESS_MIN))]
        say(io, "## $(uppercase(arm))\n")
        say(io, @sprintf("Convergence (reported, not used to drop): worst R̂ %.4f, smallest bulk ESS %.0f; ",
                         maximum(rh), minimum(es)),
            "below R̂ ≤ $RHAT_MAX and ESS ≥ $ESS_MIN: ", isempty(bad) ? "none" : join(bad, ", "),
            " ($(length(bad)) of $R).\n")
        b = band_verdicts(io, ranks, R)
        verdict[arm] = all(b.within)
        say(io, "\n**$(uppercase(arm)) SBC ", verdict[arm] ? "passes" : "FAILS", "**: ",
            count(b.within), " of $P within.\n")
        for (lab, keep) in (("initiating", findall(init)), ("not initiating", findall(.!init)))
            length(keep) >= 2 || (say(io, "Split, $lab: $(length(keep)) datasets, not read.\n"); continue)
            say(io, "Split, $lab ($(length(keep)) datasets; information):\n")
            band_verdicts(io, ranks[keep, :], length(keep))
            say(io)
        end
        serialize(joinpath(out, "ranks_$arm.jls"), (; arm, pnames = PNAMES, fits, init, ranks, rh, es,
                                                    b..., bad))
    end
    serialize(joinpath(out, "sbc_verdict.jls"), verdict)
    close(io)
end

# ------------------------------------------------------------ compare, rule (b)

const PREREG = joinpath(@__DIR__, "..", "..", "..", "spec", "prereg", "kim-245.md")

"""The exact chains' (burn, length), from the prereg's chain-length amendment line
`exact_length: <burn> <sweeps>`; an error until the amendment is made."""
function exact_length()
    SMOKE && haskey(ENV, "EXACT_LENGTH") && return Tuple(parse.(Int, split(ENV["EXACT_LENGTH"])))
    for l in readlines(PREREG)
        m = match(r"^exact_length:\s*(\d+)\s+(\d+)\s*$", l)
        m === nothing || return parse(Int, m[1]), parse(Int, m[2])
    end
    error("the prereg has no `exact_length:` amendment yet; rule (b) is not read before it")
end

function run_compare(out)
    burn, len = exact_length()
    io = open(joinpath(out, "compare.md"), "w")
    say(io, "# KIM-245 rule (b): R1 against the exact reference\n")
    say(io, "Commit $COMMIT, $(now()). Exact chains: sweeps $(burn + 1)…$len of $NCHAIN_EXACT chains. ",
        "Shift = (mean_R1 − mean_exact) / SD_exact on the log scale; MCSE of the exact mean in exact SD = 1/√ESS.\n")
    pass = Dict("ca" => true, "pm" => true)
    notread = Int[]
    for i in selected(out)
        trs = [exact_trace(out, i, c) for c in 1:NCHAIN_EXACT]
        all(t -> size(t.X, 1) >= len, trs) || error("ref_$i's exact chains are shorter than $len sweeps")
        E = cat((t.X[(burn + 1):len, :] for t in trs)...; dims = 3)
        erh, ees = diagnostics(E)
        conv = all(erh .<= RHAT_MAX) && all(ees .>= ESS_MIN)
        Ef = pooled(E)
        μe, σe = vec(mean(Ef; dims = 1)), vec(std(Ef; dims = 1))
        say(io, "## ref_$i (seed $(REF_SEED0 + i))\n")
        say(io, "Exact reference converged (R̂ ≤ $RHAT_MAX, bulk ESS ≥ $ESS_MIN on all $P): ",
            conv ? "yes" : "**NO: rule (b) is not read on this dataset**", ".\n")
        conv || push!(notread, i)
        say(io, "| coordinate | truth | exact mean | exact SD | R̂ | ESS | MCSE (SD) | shift CA | shift PM | M0 (KIM-90) |")
        say(io, "|---|---|---|---|---|---|---|---|---|---|")
        sh = Dict{String, Vector{Float64}}()
        for arm in ("ca", "pm")
            μr = vec(mean(pooled(r1_draws(out, arm, "ref_$i")); dims = 1))
            sh[arm] = (μr .- μe) ./ σe
            pass[arm] &= all(abs.(sh[arm]) .<= SHIFT_MAX)
        end
        for q in 1:P
            say(io, @sprintf("| %s | %.4f | %.4f | %.4f | %.4f | %.0f | %.3f | %+.3f | %+.3f | %s |",
                             PNAMES[q], trs[1].truth[q], μe[q], σe[q], erh[q], ees[q], 1 / sqrt(ees[q]),
                             sh["ca"][q], sh["pm"][q],
                             haskey(M0_SHIFT, PNAMES[q]) ? @sprintf("%+.3f", M0_SHIFT[PNAMES[q]]) : "–"))
        end
        say(io)
    end
    sbc = deserialize(joinpath(out, "sbc_verdict.jls"))
    g = Dict(arm => pass[arm] && sbc[arm] for arm in ("ca", "pm"))
    say(io, "## Gate 3\n")
    say(io, "| arm | (a) SBC | (b) every shift ≤ $SHIFT_MAX on every reference dataset | passes |")
    say(io, "|---|---|---|---|")
    for arm in ("ca", "pm")
        say(io, "| $(uppercase(arm)) | $(sbc[arm]) | $(pass[arm]) | $(g[arm]) |")
    end
    outcome = !isempty(notread) ?
              "NOT READ: the exact reference did not converge on $(join(["ref_$i" for i in notread], ", ")) (prereg §1, §6), so gate 3 has no verdict; the table above is information, and the run goes to Tom." :
              g["ca"] ? "CA passes: the full cell runs CA (KIM-263 proceeds)." :
              g["pm"] ? "Only PM passes: the full cell runs PM, and KIM-263 is Canceled." :
              "Neither passes: work stops for a discussion with Tom."
    say(io, "\n**$outcome**")
    close(io)
end

# ------------------------------------------------------------ main

function main(args)
    isempty(args) && error("usage: check.jl <stage> ...")
    stage = args[1]
    stage == "data" ? run_data(args[2], args[3], args[4]) :
    stage == "select" ? run_select(args[2]) :
    stage == "prep" ? run_prep(args[2], args[3], args[4]) :
    stage == "chain" ? run_chain(args[2], args[3], args[4], args[5]) :
    stage == "exact" ? run_exact(args[2], args[3], args[4], args[5]) :
    stage == "project" ? run_project(args[2]) :
    stage == "diagnose" ? run_diagnose(args[2], args[3]) :
    stage == "sbc" ? run_sbc(args[2]) :
    stage == "compare" ? run_compare(args[2]) :
    error("unknown stage $stage")
end

# Run as a script; `include`d (smoke.jl) it only defines the stages.
abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)

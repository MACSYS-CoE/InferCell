# KIM-229: fewer serial gradients per posterior, on the reduced model, against KIM-92's
# posterior. A chain's wall-clock is its serial gradients times the seconds per
# gradient; this measures the first factor for three schemes, beside KIM-92's own
# design, on KIM-92's dataset and target (its `fit_setup`: δ and S from its prep).
#
#   arm 0  KIM-92 as it ran (jobs 20660933–36, 20968974–77): a diagonal warm metric,
#          Stan's windowed adaptation over 200 iterations, 4 chains. Read from its
#          archive; nothing is rerun.
#   arm A  a dense Laplace metric, M⁻¹ = (−H)⁻¹ at the fitted MAP (KIM-178, job
#          21727400), held fixed. One warm-up chain adapts the step size alone (dual
#          averaging, NADAPT_A iterations); then K chains run from K starts with that
#          metric and step size, no further adaptation.
#   arm B  KIM-92's shared warm-up: chain 1's adapted state (its windowed diagonal
#          metric and step size, from chain_1.jls); K chains run from the same K starts
#          as arm A, no further adaptation.
#   arm C  Laplace importance sampling: NIS draws from q = N(MAP, (−H)⁻¹), the target's
#          log density at each (no gradient), Pareto-smoothed (psis.jl).
#
# The K starts are draws from the Laplace approximation, never KIM-92's draws, so they
# are what the full cell would have. Arms A and B share starts and seeds (paired).
#
# Usage: julia --project dev/scripts/fullcell_chain_cost/sampler/sampler.jl <stage> <out> [<args>]
# Submit through sampler.sh, from a worktree at a pushed commit. Stages:
#   check <out>       the target at KIM-178's MAP and at θ_ref reproduces KIM-178's log
#                     densities (to 1e-8 relative); a log density and a gradient timed
#                     (median of 3 after compiling), to check.jls and check.md;
#   baseline <out>    arm 0 from KIM-92's archive, read-only, no model evaluation: warm-up
#                     and kept leapfrog steps, step-size traces, R̂ and bulk ESS by
#                     truncation, to baseline.jls and baseline.md;
#   starts <out>      the Laplace approximation, the warm-up start, the K chain starts and
#                     the NIS importance draws with their log q, to starts.jls; and a
#                     byte-checked copy of KIM-92's chain_1.jls, to kim92_chain_1.jls;
#   warmup <out>      arm A's warm-up chain, checkpointed, to warmup.jls;
#   chain <out> A|B k chain k of K in arm A or B, NDRAW draws, checkpointed, to
#                     chain_<arm>_<k>.jls;
#   is <out> t        arm C's task t of NTASK: the log density at draws t, t + NTASK, …,
#                     each timed, to is_<t>.jls;
#   merge <out>       every arm's table, to summary.md and summary.tsv.
# A finished stage's output is never rewritten: a stage that finds it returns. The
# exception is merge, which reads the others and rewrites summary.* each time it runs.
# SMOKE=1: K = 2 chains of 3 draws, 3 warm-up iterations, tree depth ≤ 3, 8 importance
# draws over 2 tasks. A plumbing pass on the real target, never a result.

include(joinpath(@__DIR__, "..", "..", "pilot_common.jl"))
include(joinpath(@__DIR__, "psis.jl"))
using ForwardDiff
using Printf
using Random
using LinearAlgebra
using Statistics: median, std, mean, quantile, middle
using Distributions: MvNormal, logpdf
using Turing
using Turing: NUTS
using MCMCChains
using MCMCChains: MCMCDiagnosticTools
const MDT = MCMCDiagnosticTools
const DPPL = Turing.DynamicPPL
const AHMC = Turing.Inference.AHMC
const LDP = Turing.Inference.LogDensityProblems
const AMCMC = Turing.Inference.AbstractMCMC

envint(k, default) = (v = strip(get(ENV, k, "")); isempty(v) ? default : parse(Int, v))

# The inputs, read-only.
const KIM92 = "/fred/oz022/tkimpson/infercell-kim92-archive-2026-11-17"
const KIM178 = "/fred/oz022/tkimpson/infercell-kim178-archive-2026-11-28/kim92"
const KIM92_NCHAIN, KIM92_NADAPT = 4, 200

const K = envint("K", SMOKE ? 2 : 16)
const NDRAW = envint("NDRAW", SMOKE ? 3 : 100)
const NADAPT_A = envint("NADAPT_A", SMOKE ? 3 : 75)
const NIS = envint("NIS", SMOKE ? 8 : 4000)
const NTASK = envint("NTASK", SMOKE ? 2 : 16)
const MAX_DEPTH = SMOKE ? 3 : 10            # KIM-92's: Turing's default
const TARGET_ACCEPT = 0.8                   # KIM-92's
const CKPT_EVERY = envint("CKPT_EVERY", SMOKE ? 1 : 5)
const CKPT_STOP = envint("CKPT_STOP", 0)
const RHAT_MAX, ESS_MIN = 1.02, 100         # gate 5's (draft) thresholds, reported not gated
const KS = (4, 8, 16)                       # chain counts read by truncation
# Seeds. The chains take mixed_chain_seeds' arm 3 on KIM-92's dataset, which no earlier
# run used (KIM-92: arms 0–2). The starts and the warm-up take two fixed seeds, checked
# against the dataset's cell seeds and every chain-seed arm.
const CHAIN_ARM = 3
const SEED_STARTS, SEED_WARMUP = 229_000_001, 229_000_002
const LOGDENSITY_RTOL = 1e-8

nuts(nadapt) = NUTS(nadapt, TARGET_ACCEPT; max_depth = MAX_DEPTH)

has(out, name) = isfile(joinpath(out, "$name.jls"))
raw(dir, name) = deserialize(joinpath(dir, "$name.jls"))

# ---------------------------------------------------------------- the target

# KIM-92's `pilot_setup` and `fit_setup`, copied unchanged except that the dataset and
# prep are read from KIM-92's archive.
pilot_setup(ds; kw...) = mixed_setup(ds; models = d11_models(), targets = COREA_TARGETS, kw...)

function fit_setup()
    ds = load(KIM92, "dataset")
    p = load(KIM92, "prep")
    return (; ds, p, s = with_reference(pilot_setup(ds), p.delta, p.S))
end

# KIM-178's fitted MAP and −H there (job 21727400), and the Laplace covariance. As in
# KIM-92's `run_metric`, eigenvalues of −H below the smallest prior precision would be
# floored to it; the count is reported.
function laplace(s)
    m, l = raw(KIM178, "map"), raw(KIM178, "laplace")
    x, H = m.result.fit.x, l.result.H
    sd = mixed_prior_sd(s)
    F = eigen(Symmetric(-H))
    floor_ = minimum(1 ./ sd .^ 2)
    nfloor = count(F.values .< floor_)
    Σ = Symmetric(F.vectors * Diagonal(1 ./ max.(F.values, floor_)) * F.vectors')
    return (; x, H, Σ = Matrix(Σ), nfloor, floor = floor_, eigenvalues = F.values,
            lp_map = m.result.fit.logdensity, lp_ref = m.result.lp_ref,
            map_seconds = m.result.seconds, laplace_seconds = l.result.seconds,
            map_job = m.job, laplace_job = l.job, commit = m.commit)
end

# ---------------------------------------------------------------- check

function timed3(f)
    f()                                          # compile
    ts = [(@elapsed f()) for _ in 1:3]
    return median(ts), ts
end

function run_check(out)
    has(out, "check") && return
    f = fit_setup()
    L = laplace(f.s)
    lp_map = mixed_logdensity(f.s, L.x)
    lp_ref = mixed_logdensity(f.s, f.p.ref.x)
    e_map, e_ref = abs(lp_map / L.lp_map - 1), abs(lp_ref / L.lp_ref - 1)
    t_val, ts_val = timed3(() -> mixed_logdensity(f.s, L.x))
    t_grad, ts_grad = timed3(() -> ForwardDiff.gradient(y -> mixed_logdensity(f.s, y), L.x))
    ok = e_map <= LOGDENSITY_RTOL && e_ref <= LOGDENSITY_RTOL
    io = IOBuffer()
    p(xs...) = println(io, xs...)
    p("# KIM-229 check: the target, and the cost of a density and a gradient\n")
    p(@sprintf("Commit `%s`, job %s, on %s (%s).\n", COMMIT, JOB, RAN_ON.host, RAN_ON.cpu))
    p("| point | log density here | KIM-178 (job 21727400) | relative difference |")
    p("|---|---|---|---|")
    p(@sprintf("| fitted MAP | %.6f | %.6f | %.2g |", lp_map, L.lp_map, e_map))
    p(@sprintf("| θ_ref | %.6f | %.6f | %.2g |", lp_ref, L.lp_ref, e_ref))
    p(@sprintf("\nTolerance %.0e: **%s**.\n", LOGDENSITY_RTOL, ok ? "pass" : "FAIL"))
    p(@sprintf("Log density: median %.2f s (%s). Gradient (ForwardDiff, 21 coordinates): median %.2f s (%s).",
               t_val, join((@sprintf("%.2f", t) for t in ts_val), ", "),
               t_grad, join((@sprintf("%.2f", t) for t in ts_grad), ", ")))
    p(@sprintf("\nThe Laplace covariance floors %d eigenvalue(s) of −H (floor %.3g; smallest eigenvalue %.4g).",
               L.nfloor, L.floor, L.eigenvalues[1]))
    write(joinpath(out, "check.md"), String(take!(io)))
    print(read(joinpath(out, "check.md"), String))
    # check.jls is written only on a pass: `sampler.sh all` needs it, so a failed check
    # stops the arms.
    ok || error("the target does not reproduce KIM-178's log densities")
    save(out, "check", (; lp_map, lp_ref, lp_map_kim178 = L.lp_map, lp_ref_kim178 = L.lp_ref,
                        e_map, e_ref, ok, t_val, ts_val, t_grad, ts_grad, nfloor = L.nfloor);
         stage = "check")
end

# ---------------------------------------------------------------- shared sampler pieces

# KIM-92's `progress_callback`, copied unchanged.
function progress_callback(label, total; every = SMOKE ? 1 : 5, offset = 0, t0 = time())
    return function (rng, model, sampler, transition, state, i; kwargs...)
        i += offset
        (i % every == 0 || i == total) || return nothing
        st = transition.stat
        say(@sprintf("%s: iteration %d of %d, %.1f h; depth %d, %d steps, step size %.3g, lp %.2f",
                     label, i, total, (time() - t0) / 3600, st.tree_depth, st.n_steps,
                     st.step_size, transition.lp))
        return nothing
    end
end

# KIM-92's `fresh_state`, copied unchanged: a saved HMC state with its Hamiltonian
# rebuilt on `model` (the ODE function wrappers do not survive deserialisation).
function fresh_state(rng, model, spl, st)
    ldf = DPPL.LogDensityFunction(model, st.vi,
                                  DPPL.SamplingContext(rng, spl, DPPL.leafcontext(model.context));
                                  adtype = spl.alg.adtype)
    h = AHMC.Hamiltonian(st.hamiltonian.metric, Base.Fix1(LDP.logdensity, ldf),
                         Base.Fix1(LDP.logdensity_and_gradient, ldf))
    z = AHMC.phasepoint(h, st.z.θ, st.z.r)
    return Turing.Inference.HMCState(st.vi, st.i, st.kernel, h, z, st.adaptor)
end

# A VarInfo at x0, linked, and its log density function: the first half of KIM-92's
# `warm_state`, copied unchanged.
function start_vi(rng, model, spl, x0)
    vi = DPPL.default_varinfo(rng, model, spl)
    vi = DPPL.initialize_parameters!!(vi, x0, model)
    vi = last(DPPL.evaluate!!(model, vi, DPPL.DefaultContext()))
    vi = DPPL.link(vi, model)
    theta = vi[:]
    theta ≈ x0 || error("the linked start is not x0: the prior is no longer the identity's")
    ldf = DPPL.LogDensityFunction(model, vi,
                                  DPPL.SamplingContext(rng, spl, DPPL.leafcontext(model.context));
                                  adtype = spl.alg.adtype)
    return vi, theta, ldf
end

hamiltonian(metric, ldf) = AHMC.Hamiltonian(metric, Base.Fix1(LDP.logdensity, ldf),
                                            Base.Fix1(LDP.logdensity_and_gradient, ldf))

# Arm A's warm-up state, after KIM-92's `warm_state`: the dense metric in place of the
# diagonal one, and in place of Stan's windowed adaptor the step-size adaptor alone, so
# the metric is never renewed (AdvancedHMC's `update(h, ::StepSizeAdaptor)` returns h).
# The initial step-size search spends gradients that no iteration's `n_steps` records,
# so it runs on a copy of the Hamiltonian that counts them: `search` is (; grads, seconds),
# the search's own phase point included. The chain's start phase point `z` (one gradient,
# as every chain in every arm spends once) is not counted.
function dense_state(rng, model, spl, x0, Σ)
    vi, theta, ldf = start_vi(rng, model, spl, x0)
    h = hamiltonian(AHMC.DenseEuclideanMetric(copy(Σ)), ldf)
    z = AHMC.phasepoint(rng, theta, h)
    ngrad = Ref(0)
    counted = AHMC.Hamiltonian(h.metric, Base.Fix1(LDP.logdensity, ldf),
                               x -> (ngrad[] += 1; LDP.logdensity_and_gradient(ldf, x)))
    t = @elapsed ϵ = AHMC.find_good_stepsize(rng, counted, theta)
    kernel = Turing.Inference.make_ahmc_kernel(spl.alg, ϵ)
    adaptor = AHMC.StepSizeAdaptor(TARGET_ACCEPT, ϵ)
    adaptor isa AHMC.Adaptation.NesterovDualAveraging ||
        error("expected the dual-averaging step-size adaptor, got $(typeof(adaptor))")
    return Turing.Inference.HMCState(vi, 0, kernel, h, z, adaptor), ϵ, (; grads = ngrad[], seconds = t)
end

# A short chain's state: `base`'s metric, kernel (so its adapted step size) and
# adaptor, at a new position x0 with fresh momentum, at iteration 0. Run with
# nadapts = 0, nothing adapts.
function short_state(rng, model, spl, base, x0)
    vi, theta, ldf = start_vi(rng, model, spl, x0)
    h = hamiltonian(base.hamiltonian.metric, ldf)
    z = AHMC.phasepoint(rng, theta, h)
    return Turing.Inference.HMCState(vi, 0, base.kernel, h, z, base.adaptor)
end

kernel_eps(st) = st.kernel.τ.integrator.ϵ

# KIM-92's `run_chain` loop, generalised: `total` iterations in segments of CKPT_EVERY
# with the state carried across, checkpointed to <ck>.jls after each, resumed from it.
# `init()` builds the first state when there is no checkpoint, returning (state, rng,
# meta); `meta` is saved with the checkpoint and the result.
function run_segments(out, ck, label, model, spl, total, nadapts, init)
    if has(out, ck)
        r0 = raw(out, ck)
        r0.commit_full == COMMIT_FULL || error("checkpoint $ck is from $(r0.commit), this is $COMMIT")
        r = r0.result
        rng, segs, seconds, meta = copy(r.rng), r.segs, r.seconds, r.meta
        state = fresh_state(rng, model, spl, r.state)
        done = sum(size(s, 1) for s in segs)
        say(@sprintf("%s: resumed at iteration %d of %d from %s (job %s)", label, done, total, ck, r0.job))
    else
        state, rng, meta = init()
        segs, done, seconds = MCMCChains.Chains[], 0, 0.0
    end
    t0, nseg = time() - seconds, 0
    while done < total
        n = min(CKPT_EVERY, total - done)
        t = @elapsed seg = AMCMC.mcmcsample(rng, model, spl, n; chain_type = MCMCChains.Chains,
                                            initial_state = state, nadapts,
                                            discard_initial = 0, progress = false, save_state = true,
                                            callback = progress_callback(label, total; offset = done, t0))
        seconds += t
        state = seg.info.samplerstate
        push!(segs, MCMCChains.setrange(seg, (done + 1):(done + n)))
        done += n
        nseg += 1
        save(out, ck, (; segs, state, rng = copy(rng), seconds, meta); stage = "$label checkpoint")
        CKPT_STOP > 0 && nseg >= CKPT_STOP && done < total &&
            (say("$label: stopped after $nseg segments (CKPT_STOP)"); exit(3))
    end
    whole = reduce(vcat, segs)
    chain = MCMCChains.setinfo(whole, merge(whole.info, (; samplerstate = state)))
    size(chain, 1) == total || error("$label holds $(size(chain, 1)) iterations, not $total")
    return chain, state, seconds, meta
end

# ---------------------------------------------------------------- starts

function run_starts(out)
    has(out, "starts") && return
    f = fit_setup()
    L = laplace(f.s)
    used = Set(f.ds.seeds)
    for arm in 0:3
        union!(used, mixed_chain_seeds(f.ds, 16; arm))
    end
    (SEED_STARTS in used || SEED_WARMUP in used) && error("a fixed seed meets a cell or chain seed")
    q = MvNormal(L.x, Symmetric(L.Σ))
    rng = Xoshiro(SEED_STARTS)
    x_warm = rand(rng, q)
    X_chain = rand(rng, q, K)                    # P × K
    X_is = rand(rng, q, NIS)                     # P × NIS
    lq = [logpdf(q, X_is[:, i]) for i in 1:NIS]
    # KIM-92's chain 1, copied and checked byte for byte; the archive is never written.
    src, dst = joinpath(KIM92, "chain_1.jls"), joinpath(out, "kim92_chain_1.jls")
    isfile(dst) || cp(src, dst)
    read(src) == read(dst) || error("$dst is not a byte copy of $src")
    save(out, "starts", (; x_map = L.x, Σ = L.Σ, nfloor = L.nfloor, x_warm, X_chain, X_is, lq,
                         seed = SEED_STARTS, K, NIS); stage = "starts")
    say(@sprintf("starts: %d chain starts and %d importance draws from N(MAP, (−H)⁻¹), seed %d; %d eigenvalue(s) floored",
                 K, NIS, SEED_STARTS, L.nfloor))
end

# ---------------------------------------------------------------- arm A's warm-up

function run_warmup(out)
    has(out, "warmup") && return
    f = fit_setup()
    st = load(out, "starts")
    model, spl = mixed_model(f.s), DPPL.Sampler(nuts(NADAPT_A))
    init = function ()
        rng = Xoshiro(SEED_WARMUP)
        state, eps0, search = dense_state(rng, model, spl, st.x_warm, st.Σ)
        say(@sprintf("warmup: seed %d, log density %.4f at the start; dense Laplace metric, initial step size %.3g after a search of %d gradients (%.0f s)",
                     SEED_WARMUP, mixed_logdensity(f.s, st.x_warm), eps0, search.grads, search.seconds))
        return state, rng, (; eps0, search)
    end
    chain, state, seconds, meta = run_segments(out, "warmup_ckpt", "warmup", model, spl, NADAPT_A,
                                               NADAPT_A, init)
    eps = kernel_eps(state)
    eps == AHMC.getϵ(state.adaptor) || error("the kernel's step size $eps is not the adaptor's final $(AHMC.getϵ(state.adaptor))")
    state.hamiltonian.metric.M⁻¹ == st.Σ || error("the warm-up renewed the metric")
    save(out, "warmup", (; chain, state, seconds, eps0 = meta.eps0, search = meta.search, eps, nadapt = NADAPT_A);
         stage = "warmup")
    say(@sprintf("warmup: %d iterations in %.1f h, %d leapfrog steps; adapted step size %.4g",
                 NADAPT_A, seconds / 3600, sum(chain[:n_steps]), eps))
end

# ---------------------------------------------------------------- arms A and B

function base_state(out, arm)
    if arm == "A"
        return load(out, "warmup").state
    elseif arm == "B"
        r = deserialize(joinpath(out, "kim92_chain_1.jls"))
        r.commit == "de24b27" || error("kim92_chain_1.jls is from $(r.commit), not de24b27")
        return r.result.chain.info.samplerstate
    end
    error("unknown arm $arm")
end

function run_chain(out, arm, k)
    name = "chain_$(arm)_$k"
    has(out, name) && return
    1 <= k <= K || error("chain $k of $K")
    f = fit_setup()
    st = load(out, "starts")
    base = base_state(out, arm)
    eps = kernel_eps(base)
    seed = mixed_chain_seeds(f.ds, 16; arm = CHAIN_ARM)[k]
    model, spl = mixed_model(f.s), DPPL.Sampler(nuts(0))
    x0 = st.X_chain[:, k]
    init = function ()
        rng = Xoshiro(seed)
        state = short_state(rng, model, spl, base, x0)
        say(@sprintf("%s: seed %d, log density %.4f at the start; step size %.4g, metric %s",
                     name, seed, mixed_logdensity(f.s, x0), eps, nameof(typeof(base.hamiltonian.metric))))
        return state, rng, (; seed)
    end
    chain, state, seconds, _ = run_segments(out, "$(name)_ckpt", name, model, spl, NDRAW, 0, init)
    unique(chain[:step_size]) == [eps] || error("$name's step size $(unique(chain[:step_size])) is not the base's $eps")
    state.hamiltonian.metric == base.hamiltonian.metric ||
        state.hamiltonian.metric.M⁻¹ == base.hamiltonian.metric.M⁻¹ || error("$name's metric changed")
    save(out, name, (; arm, k, seed, start = x0, chain, seconds, eps, ndraw = NDRAW); stage = "chain")
    say(@sprintf("%s: %d iterations in %.1f h, %d leapfrog steps", name, NDRAW, seconds / 3600,
                 sum(chain[:n_steps])))
end

# ---------------------------------------------------------------- arm C

function run_is(out, t)
    name = "is_$t"
    has(out, name) && return
    1 <= t <= NTASK || error("task $t of $NTASK")
    f = fit_setup()
    st = load(out, "starts")
    idx = collect(t:NTASK:NIS)
    t_compile = @elapsed mixed_logdensity(f.s, st.x_map)
    lp, sec = fill(NaN, length(idx)), fill(NaN, length(idx))
    errors = Pair{Int, String}[]
    for (j, i) in enumerate(idx)
        sec[j] = @elapsed lp[j] = try
            mixed_logdensity(f.s, st.X_is[:, i])
        catch e
            e isa InterruptException && rethrow()
            push!(errors, i => sprint(showerror, e))
            -Inf
        end
        (j % 25 == 0 || j == length(idx)) &&
            say(@sprintf("is %d: %d of %d, %.0f s so far", t, j, length(idx), sum(sec[1:j])))
    end
    save(out, name, (; t, idx, lp, sec, t_compile, errors); stage = "is")
    say(@sprintf("is %d: %d densities in %.0f s (%.2f s each, median), %d non-finite, %d errors",
                 t, length(idx), sum(sec), median(sec), count(!isfinite, lp), length(errors)))
end

# ---------------------------------------------------------------- diagnostics

# KIM-92's `diagnostics`, copied unchanged: rank-normalised split R̂ and bulk ESS.
function diagnostics(X)
    A = permutedims(X, (1, 3, 2))                 # draws × chains × parameters
    return MDT.rhat(A), MDT.ess(A; kind = :bulk)
end

# What drives the rank-normalised R̂ above: its bulk and tail (folded) halves, the tail
# ESS, and the ESS of the squared centred draws (how well each chain pins its spread).
function rhat_parts(X)
    A = permutedims(X, (1, 3, 2))
    sq = similar(A)
    for p in axes(A, 3)
        sq[:, :, p] .= (A[:, :, p] .- mean(A[:, :, p])) .^ 2
    end
    return (; bulk = MDT.rhat(A; kind = :bulk), tail = MDT.rhat(A; kind = :tail),
            ess_tail = MDT.ess(A; kind = :tail), ess_sq = MDT.ess(sq; kind = :basic))
end

# The largest rank-normalised R̂ over P coordinates of iid N(0, 1) draws in k chains of n:
# the noise floor of max R̂ with no autocorrelation at all (median and 95th percentile).
function iid_rhat_floor(n, k, P; reps = 200, seed = 229)
    rng = Xoshiro(seed)
    mx = [maximum(MDT.rhat(randn(rng, n, k, P))) for _ in 1:reps]
    return (; median = median(mx), q95 = quantile(mx, 0.95))
end

draws(ch, P; skip = 0) = Array(ch[(skip + 1):end, [Symbol("x[$i]") for i in 1:P], 1])
pooled(X) = reshape(permutedims(X, (1, 3, 2)), :, size(X, 2))

function read_reference()
    lines = readlines(joinpath(KIM92, "pilot_draws.tsv"))
    names = split(lines[1], '\t')
    X = reduce(vcat, permutedims.([parse.(Float64, split(l, '\t')) for l in lines[2:end]]))
    size(X) == (1600, 21) || error("pilot_draws.tsv is $(size(X)), not 1600 × 21")
    return String.(names), X
end

# Arm A's step size as the warm-up would have left it, had it stopped at iteration m:
# exp(x̄_m), replaying AdvancedHMC 0.8.3's `adapt_stepsize!` (Nesterov dual averaging,
# γ = 0.05, t0 = 10, κ = 0.75, μ = log 10ε₀) on the logged acceptance rates. The logged
# step size is the noisy iterate exp(x_m), not x̄_m, so it cannot show this itself. The
# replay's last value must equal the adapted step size (checked in `run_merge`).
function replay_dual_averaging(eps0, alpha; δ = TARGET_ACCEPT, γ = 0.05, t0 = 10.0, κ = 0.75)
    μ, Hbar, xbar = log(10 * eps0), 0.0, 0.0
    out = similar(alpha, Float64)
    for (m, a) in enumerate(alpha)
        η = 1 / (m + t0)
        Hbar = (1 - η) * Hbar + η * (δ - min(1, a))
        x = μ - Hbar * sqrt(m) / γ
        ηx = m^(-κ)
        xbar = (1 - ηx) * xbar + ηx * x
        out[m] = exp(xbar)
    end
    return out
end

# The first iteration from which the replayed x̄ stays within 10% of its final value.
function settle_iter(epsbar)
    ok = abs.(log.(epsbar ./ epsbar[end])) .<= log(1.1)
    i = findlast(!, ok)
    return i === nothing ? 1 : i + 1
end

# Truncation table for K chains of draws X (n × P × K) with per-iteration leapfrog steps
# S (n × K): for each chain count k in KS (≤ K) and each n in `ns`, the smallest bulk
# ESS and the largest R̂ over draws skip + 1 to skip + n of chains 1 to k, and the serial
# and total leapfrog steps after `warm` (serial) and `warm_cpu` (total) warm-up steps.
# The steps count each of the k chains from its first draw, the `skip` discarded ones
# included, and the serial count is the slowest of those k chains.
function truncation(X, S, ns; skip = 0, warm = 0, warm_cpu = warm, ks = filter(<=(size(X, 3)), collect(KS)))
    rows = NamedTuple[]
    for k in ks, n in ns
        skip + n <= size(X, 1) || continue
        rh, es = diagnostics(X[(skip + 1):(skip + n), :, 1:k])
        cs = vec(sum(S[1:(skip + n), 1:k]; dims = 1))
        push!(rows, (; k, n, min_ess = minimum(es), argmin_ess = argmin(es), max_rhat = maximum(rh),
                     serial = warm + maximum(cs), cpu = warm_cpu + sum(cs)))
    end
    return rows
end

first_reaching(rows, k; rhat = false) =
    something(findfirst(r -> r.k == k && r.min_ess >= ESS_MIN && (!rhat || r.max_rhat <= RHAT_MAX), rows),
              0)

# MCMCDiagnosticTools caps a bulk ESS at N·log10 N, where N counts the draws after it
# splits each of the k chains in two (an odd chain's middle draw is dropped): N = 2k·⌊n/2⌋.
# An ESS crossing whose min ESS sits at the cap was set by the estimator's ceiling, not
# by how well the chains mix, so each ESS crossing is reported with its min ESS and its
# max R̂.
ess_cap(r) = (N = 2 * r.k * (r.n ÷ 2); N * log10(N))
at_cap(r) = r.min_ess >= ess_cap(r) * (1 - 1e-9)
at_crossing(r) = @sprintf("min ESS %.1f%s, max R̂ %.3f", r.min_ess,
                          at_cap(r) ? @sprintf(" = the cap %.1f", ess_cap(r)) : "", r.max_rhat)

# ---------------------------------------------------------------- arm 0

# The gradients KIM-92's initial step-size search spent, which no iteration's `n_steps`
# records, deduced from where it ended. AdvancedHMC 0.8.3's `find_good_stepsize` doubles ϵ
# from 0.1 and stops at the first ϵ = 0.1·2ʲ whose acceptance ratio is below ½ (its
# evaluations lag the doubling by one, so that ϵ is the last one evaluated), then bisects
# [ϵ, 2ϵ]. A midpoint whose ratio is below ¼ replaces the upper end; any other moves ϵ or
# ends the search. A returned ϵ of exactly 0.1·2ʲ therefore means every midpoint above ϵ
# had a ratio below ¼ (a midpoint that rounds to ϵ itself can end the search), and the
# search cost 1 gradient for its phase point, 1 for the direction, j + 1 crossing steps
# and a bisection of 100 steps, or fewer if the midpoint rounded to ϵ first (`nmin`).
# Arm A's own search is counted directly (`dense_state`).
function search_bounds(eps0)
    j = round(Int, log2(eps0 / 0.1))
    eps0 == 0.1 * 2.0^j || return (; lo = missing, hi = missing)
    lo, hi, nmin = eps0, 2eps0, 100
    for n in 1:100
        m = middle(lo, hi)
        m == lo && (nmin = n; break)
        hi = m
    end
    return (; lo = 3 + j + nmin, hi = 3 + j + 100)
end

function run_baseline(out)
    has(out, "baseline") && return
    names, Xref = read_reference()
    P = length(names)
    steps, eps, depth, nerr, X = Matrix{Int}(undef, 600, 4), Matrix{Float64}(undef, 600, 4),
                                 Matrix{Int}(undef, 600, 4), Matrix{Bool}(undef, 600, 4),
                                 Array{Float64}(undef, 400, P, 4)
    jobs = String[]
    eps0 = Float64[]
    for c in 1:KIM92_NCHAIN
        r, e = raw(KIM92, "chain_$c"), raw(KIM92, "extend_$c")
        r.result.nadapt == KIM92_NADAPT || error("chain $c's nadapt is $(r.result.nadapt)")
        push!(eps0, r.result.eps0)
        push!(jobs, "$(r.job)+$(e.job)")
        # The extension's iterations restart at 1, so the stats are joined, not the Chains.
        both(sym) = vcat(vec(r.result.chain[sym]), vec(e.result.chain[sym]))
        steps[:, c] = both(:n_steps)
        eps[:, c] = both(:step_size)
        depth[:, c] = both(:tree_depth)
        nerr[:, c] = both(:numerical_error) .> 0
        X[:, :, c] = vcat(draws(r.result.chain, P; skip = KIM92_NADAPT), draws(e.result.chain, P))
    end
    pooled(X) ≈ Xref || @warn "the chains' kept draws are not pilot_draws.tsv's in order"
    warm = vec(sum(steps[1:KIM92_NADAPT, :]; dims = 1))
    kept = steps[(KIM92_NADAPT + 1):end, :]
    # Each chain is its own job, so the serial cost to n kept draws is the slowest
    # chain's warm-up plus kept steps; `truncation` takes the maximum of the kept part
    # only, so the warm-up's own serial maximum is added chain by chain here.
    ns = vcat(5:5:100, 120:20:400)
    rows = NamedTuple[]
    for n in ns
        rh, es = diagnostics(X[1:n, :, :])
        cs = warm .+ vec(sum(kept[1:n, :]; dims = 1))
        push!(rows, (; k = 4, n, min_ess = minimum(es), argmin_ess = argmin(es), max_rhat = maximum(rh),
                     serial = maximum(cs), cpu = sum(cs)))
    end
    rh, es = diagnostics(X)
    search = search_bounds.(eps0)
    save(out, "baseline", (; names, steps, eps, depth, nerr, warm, eps0, search, rows, rhat = rh, ess = es,
                           ref_mean = vec(mean(Xref; dims = 1)), ref_sd = vec(std(Xref; dims = 1)), jobs);
         stage = "baseline")
    io = IOBuffer()
    p(xs...) = println(io, xs...)
    p("# KIM-229 arm 0: KIM-92's diagonal warm metric, as it ran\n")
    p("Commit `", COMMIT, "`, job ", JOB, ". Read from `", KIM92, "` (chains and extensions, jobs ",
      join(jobs, ", "), "); no model is evaluated.\n")
    p("Stan's windowed schedule fixes the warm-up at 200 iterations: the metric is re-estimated at ",
      "the window ends and the step size's dual averaging restarts there, so the step size alone ",
      "has no earlier settling point.\n")
    p("| chain | warm-up steps (iterations 1–200) | numerical errors in warm-up | max depth in warm-up | adapted step size | kept steps per draw (201–600) |")
    p("|---|---|---|---|---|---|")
    for c in 1:4
        p(@sprintf("| %d | %d | %d | %d | %.4g | %.2f |", c, warm[c], count(nerr[1:KIM92_NADAPT, c]),
                   maximum(depth[1:KIM92_NADAPT, c]), eps[end, c], mean(kept[:, c])))
    end
    p("\nThe initial step-size search spent gradients no iteration records. Each chain started at ",
      join((@sprintf("%.4g", e) for e in eps0), ", "), ", exactly 0.1·2ʲ, which means AdvancedHMC 0.8.3's ",
      "bisection never moved (see `search_bounds`): ", join(("$(x.lo)–$(x.hi)" for x in search), ", "),
      " gradients per chain, deduced, not counted below.")
    i0 = first_reaching(rows, 4)
    i1 = first_reaching(rows, 4; rhat = true)
    p("\nBy truncation of the kept draws (4 chains): serial steps = max over chains of (warm-up + kept to n).\n")
    p("| n per chain | min bulk ESS | max R̂ | serial steps | total steps |")
    p("|---|---|---|---|---|")
    for (i, r) in enumerate(rows)
        (r.n <= 100 || r.n % 100 == 0) || continue
        p(@sprintf("| %d%s | %.1f | %.4f | %d | %d |", r.n, i == i0 ? " (ESS ≥ 100)" : i == i1 ? " (and R̂ ≤ 1.02)" : "",
                   r.min_ess, r.max_rhat, r.serial, r.cpu))
    end
    p("\nFirst n with min bulk ESS ≥ 100: ", i0 == 0 ? "none" : string(rows[i0].n, " (serial steps ", rows[i0].serial, ")"),
      ". With R̂ ≤ 1.02 as well: ", i1 == 0 ? "none" : string(rows[i1].n, " (serial steps ", rows[i1].serial, ")"), ".")
    write(joinpath(out, "baseline.md"), String(take!(io)))
    print(read(joinpath(out, "baseline.md"), String))
end

# ---------------------------------------------------------------- merge

function arm_chains(out, arm, P)
    rs = [load(out, "chain_$(arm)_$k") for k in 1:K]
    X = cat((draws(r.chain, P) for r in rs)...; dims = 3)
    S = reduce(hcat, (vec(r.chain[:n_steps]) for r in rs))
    D = reduce(hcat, (vec(r.chain[:tree_depth]) for r in rs))
    E = reduce(hcat, (vec(r.chain[:numerical_error]) .> 0 for r in rs))
    A = reduce(hcat, (vec(r.chain[:acceptance_rate]) for r in rs))
    return (; X, S, D, E, A, eps = rs[1].eps, seconds = [r.seconds for r in rs])
end

# SD ratio and mean shift against the reference, and each ratio's Monte Carlo SE from
# the two sides' ESS: SE(log ŝd) ≈ 1/√(2 ESS) on each side (bulk ESS stands in for the
# variance's ESS; an approximation, stated as such in the summary).
function versus_reference(m, s, ess, b)
    ratio = s ./ b.ref_sd
    shift = (m .- b.ref_mean) ./ b.ref_sd
    se_log = sqrt.(1 ./ (2 .* ess) .+ 1 ./ (2 .* b.ess))
    return (; ratio, shift, se_log, within2 = count(abs.(log.(ratio)) .<= 2 .* se_log))
end

function run_merge(out)
    b = load(out, "baseline")
    ck = load(out, "check")
    st = load(out, "starts")
    w = load(out, "warmup")
    P = length(b.names)
    g = ck.t_grad
    io = IOBuffer()
    p(xs...) = println(io, xs...)
    tsv = IOBuffer()
    println(tsv, "scheme\tk\tn\tmin_ess\tess_cap\tmax_rhat\tserial_steps\ttotal_steps")
    for r in b.rows
        println(tsv, "arm0\t", r.k, '\t', r.n, '\t', r.min_ess, '\t', ess_cap(r), '\t', r.max_rhat, '\t', r.serial, '\t', r.cpu)
    end
    p("# KIM-229: serial gradients per posterior, by scheme\n")
    p("Commit `", COMMIT, "`, merge job ", JOB, ". Seconds per gradient for the wall-clock column: ",
      @sprintf("%.2f s", g), " (check job ", raw(out, "check").job, ", ForwardDiff median of 3). ",
      "KIM-92's own chains ran at 42.8–48.4 s per leapfrog step. Thresholds: bulk ESS ≥ ", ESS_MIN,
      " on all ", P, " parameters, R̂ ≤ ", RHAT_MAX, " (gate 5's draft, reported).\n")
    wsteps = sum(w.chain[:n_steps])
    wbar = replay_dual_averaging(w.eps0, vec(w.chain[:acceptance_rate]))
    replay_err = abs(wbar[end] / w.eps - 1)
    replay_err <= 1e-10 || error("the dual-averaging replay ends at $(wbar[end]), not the adapted $(w.eps)")
    wsettle = settle_iter(wbar)
    wsettle_steps = sum(w.chain[:n_steps][1:wsettle])
    arms = Dict{String, Any}()
    for arm in ("A", "B")
        c = arm_chains(out, arm, P)
        # One convention for every arm: the tables count the leapfrog steps of the warm-up
        # each arm's chains actually ran after. Arm A's is its own; arm B's is KIM-92
        # chain 1's, which it reused; arm 0's are its four (in `baseline`). The initial
        # step-size search is in no table: it is stated beside them, counted for arm A
        # and deduced for arms 0 and B (`search_bounds`).
        warm = arm == "A" ? wsteps : b.warm[1]
        warm_cpu = warm
        ns = vcat(5:5:NDRAW)
        rows = truncation(c.X, c.S, ns; warm, warm_cpu)
        rows_d = truncation(c.X, c.S, 5:5:(NDRAW - 10); skip = 10, warm, warm_cpu)
        rh, es = diagnostics(c.X)
        m, s = vec(mean(pooled(c.X); dims = 1)), vec(std(pooled(c.X); dims = 1))
        arms[arm] = (; c, warm, rows, rows_d, rh, es, parts = rhat_parts(c.X), v = versus_reference(m, s, es, b))
        for r in rows
            println(tsv, "arm", arm, '\t', r.k, '\t', r.n, '\t', r.min_ess, '\t', ess_cap(r), '\t', r.max_rhat, '\t', r.serial, '\t', r.cpu)
        end
    end
    # Arm C.
    lp = fill(NaN, NIS)
    secs = Float64[]
    task_secs = Float64[]
    nerr = 0
    is_jobs = String[]
    for t in 1:NTASK
        r0 = raw(out, "is_$t")
        r = r0.result
        lp[r.idx] .= r.lp
        append!(secs, r.sec)
        push!(task_secs, sum(r.sec))
        nerr += length(r.errors)
        push!(is_jobs, r0.job)
    end
    any(isnan, lp) && error("an importance draw has no log density")
    lw = lp .- st.lq
    ps = psis(lw)
    Xis = permutedims(st.X_is)
    wt = exp.(ps.lw)
    m_is, s_is = weighted_moments(Xis, wt)
    raw_w = exp.(lw .- maximum(lw)); raw_w ./= sum(raw_w)
    ess_raw = 1 / sum(abs2, raw_w)
    v_is = versus_reference(m_is, s_is, fill(ps.ess, P), b)
    # The Laplace approximation itself, unweighted, for comparison.
    lap_sd = sqrt.(diag(st.Σ))
    v_lap = versus_reference(st.x_map, lap_sd, fill(Inf, P), b)

    p("## Setup, before any chain or draw\n")
    p("| step | cost | job | serial gradients |")
    p("|---|---|---|---|")
    p("| θ_ref MAP and the 800-cell ensemble for δ, S (every scheme) | 9,721 s + 16,332 s | KIM-92 prep 20545098 | common to all; not counted |")
    p("| arm 0: diagonal −H at θ_ref | 42 gradients, 0.70 CPU-h | KIM-92 metric 20651329 | 42 (1–2 if the columns run in parallel) |")
    p(@sprintf("| arms A, B, C: the fitted MAP | %.0f s | KIM-178 21727400 | ≈ %.0f (argued: seconds ÷ %.1f s; the optimiser's gradient count was not recorded) |",
               5187.0, 5187.0 / g, g))
    p("| arms A, B, C: −H at the fitted MAP | 42 gradients, 1,872 s | KIM-178 21727400 | 42 (1–2 if the columns run in parallel) |\n")

    p("## Arm 0: KIM-92's diagonal warm metric (as it ran)\n")
    i0, i1 = first_reaching(b.rows, 4), first_reaching(b.rows, 4; rhat = true)
    p(@sprintf("Warm-up: %s leapfrog steps per chain over Stan's 200-iteration schedule (max %d). ",
               join(b.warm, ", "), maximum(b.warm)),
      "Kept: ", @sprintf("%.2f", mean(b.steps[201:end, :])), " steps per draw. ",
      "Not counted in these steps: the initial step-size search, ", join(("$(x.lo)–$(x.hi)" for x in b.search), ", "),
      " gradients per chain (deduced from its start step sizes ", join((@sprintf("%.4g", e) for e in b.eps0), ", "),
      "; baseline.md).")
    reach(rows, i) = i == 0 ? "not reached" :
                     @sprintf("n = %d per chain, %d serial steps (%.1f h at %.1f s), %d total; %s", rows[i].n,
                              rows[i].serial, rows[i].serial * g / 3600, g, rows[i].cpu, at_crossing(rows[i]))
    p("- ESS ≥ 100: ", reach(b.rows, i0), ".")
    p("- and R̂ ≤ 1.02: ", reach(b.rows, i1), ".\n")

    for arm in ("A", "B")
        a = arms[arm]
        p("## Arm ", arm, arm == "A" ? ": dense Laplace metric, step size adapted alone, K short chains" :
                                       ": KIM-92's adapted state (chain 1), K short chains", "\n")
        if arm == "A"
            p(@sprintf("Warm-up (job %s): a step-size search of %d gradients (%.0f s, counted; in no table, as for arms 0 and B), then %d iterations, %d leapfrog steps, %d numerical errors, max depth %d; the tables count the leapfrog steps. ",
                       raw(out, "warmup").job, w.search.grads, w.search.seconds, NADAPT_A, wsteps,
                       count(vec(w.chain[:numerical_error]) .> 0), maximum(w.chain[:tree_depth])),
              @sprintf("step size %.4g → %.4g. Replayed x̄ (its end matches the adapted step size to %.1g) stays within 10%% of its final value from iteration %d, after %d leapfrog steps (the search not included): what a warm-up stopped there would have cost (post hoc; no chain ran on that step size).",
                       w.eps0, w.eps, replay_err, wsettle, wsettle_steps))
            ws, wd, we = vec(w.chain[:n_steps]), vec(w.chain[:tree_depth]), vec(w.chain[:step_size])
            deep = findall(>=(5), wd)
            p(@sprintf("\nBy tree depth: %d of the %d iterations reached depth 5 or more and took %d of the %d steps (",
                       length(deep), length(ws), sum(ws[deep]), wsteps),
              join((@sprintf("iteration %d: depth %d, %d steps at step size %.3f", i, wd[i], ws[i], we[i]) for i in deep), "; "),
              @sprintf("); the other %d took %d, %.1f per iteration.", length(ws) - length(deep),
                       wsteps - sum(ws[deep]), (wsteps - sum(ws[deep])) / max(1, length(ws) - length(deep))))
        else
            p(@sprintf("Warm-up: KIM-92 chain 1's 200 iterations (job 20660933), %d leapfrog steps, the warm-up the K chains reused and the one the tables count; its step-size search (%s gradients, deduced) is in no table, as for arm 0. KIM-92's four warm-ups, on four seeds and starts, took %s steps. Step size %.4g.",
                       b.warm[1], "$(b.search[1].lo)–$(b.search[1].hi)", join(b.warm, ", "), a.c.eps))
        end
        p(@sprintf("\nChains: %d × %d draws; %.2f steps per draw (mean), max depth %d, %d numerical errors, mean acceptance %.3f. Hours per chain: %.1f–%.1f.\n",
                   K, NDRAW, mean(a.c.S), maximum(a.c.D), count(a.c.E), mean(a.c.A),
                   minimum(a.c.seconds) / 3600, maximum(a.c.seconds) / 3600))
        p("| chains | first n with ESS ≥ 100 | there | serial steps | wall-clock at ", @sprintf("%.1f", g), " s | total steps | first n with R̂ ≤ 1.02 too | serial steps |")
        p("|---|---|---|---|---|---|---|---|")
        for k in filter(<=(K), collect(KS))
            j0, j1 = first_reaching(a.rows, k), first_reaching(a.rows, k; rhat = true)
            p(@sprintf("| %d | %s | %s | %s | %s | %s | %s | %s |", k,
                       j0 == 0 ? "—" : string(a.rows[j0].n), j0 == 0 ? "—" : at_crossing(a.rows[j0]),
                       j0 == 0 ? "—" : string(a.rows[j0].serial),
                       j0 == 0 ? "—" : @sprintf("%.1f h", a.rows[j0].serial * g / 3600),
                       j0 == 0 ? "—" : string(a.rows[j0].cpu),
                       j1 == 0 ? "—" : string(a.rows[j1].n), j1 == 0 ? "—" : string(a.rows[j1].serial)))
        end
        if !isempty(a.rows_d)
            p("\nWith the first 10 draws of each chain discarded (their steps counted as warm-up):\n")
            p("| chains | first n kept with ESS ≥ 100 | there | serial steps | first n with R̂ ≤ 1.02 too | serial steps |")
            p("|---|---|---|---|---|---|")
            for k in filter(<=(K), collect(KS))
                j0, j1 = first_reaching(a.rows_d, k), first_reaching(a.rows_d, k; rhat = true)
                p(@sprintf("| %d | %s | %s | %s | %s | %s |", k, j0 == 0 ? "—" : string(a.rows_d[j0].n),
                           j0 == 0 ? "—" : at_crossing(a.rows_d[j0]),
                           j0 == 0 ? "—" : string(a.rows_d[j0].serial), j1 == 0 ? "—" : string(a.rows_d[j1].n),
                           j1 == 0 ? "—" : string(a.rows_d[j1].serial)))
            end
        end
        p(@sprintf("\nAll %d × %d draws: min bulk ESS %.1f, max R̂ %.4f. SD ratio to KIM-92 %.3f–%.3f; mean shift %.2f to %.2f reference SD; %d of %d log ratios within 2 MC SE.\n",
                   K, NDRAW, minimum(a.es), maximum(a.rh), extrema(a.v.ratio)..., extrema(a.v.shift)..., a.v.within2, P))
        q = a.parts
        p(@sprintf("R̂ split: max bulk R̂ %.4f, max tail (folded) R̂ %.4f (%s); min tail ESS %.0f; ESS of the squared centred draws %.0f–%.0f of %d.\n",
                   maximum(q.bulk), maximum(q.tail), b.names[argmax(q.tail)], minimum(q.ess_tail),
                   extrema(q.ess_sq)..., K * NDRAW))
    end
    fl = iid_rhat_floor(NDRAW, K, P)
    fl0 = iid_rhat_floor(220, 4, P)
    p(@sprintf("Noise floor of max R̂ over %d iid N(0, 1) coordinates (200 replicates, seed 229): %d chains × %d draws, median %.4f, 95th percentile %.4f; 4 chains × 220 draws, median %.4f, 95th percentile %.4f.\n",
               P, K, NDRAW, fl.median, fl.q95, fl0.median, fl0.q95))

    p("## Arm C: Laplace importance sampling (PSIS)\n")
    p(@sprintf("%d draws from N(MAP, (−H)⁻¹), %d tasks (jobs %s). k̂ = %.3f (threshold %.2f): %s. PSIS ESS %.0f; raw ESS %.0f. %d draw(s) failed to evaluate.\n",
               NIS, NTASK, join(unique(is_jobs), ", "), ps.k, ps.threshold, ps.k <= ps.threshold ? "usable" : "NOT reliable",
               ps.ess, ess_raw, nerr))
    p(@sprintf("Density time: %.2f s median, %.2f s max per draw; %.2f h serial; %.2f h on %d tasks (slowest task); ≈ %.2f s with one core per draw.",
               median(secs), maximum(secs), sum(secs) / 3600, maximum(task_secs) / 3600, NTASK, maximum(secs)))
    p(@sprintf("\nPSIS: SD ratio to KIM-92 %.3f–%.3f; mean shift %.2f to %.2f reference SD; %d of %d log ratios within 2 MC SE (PSIS ESS on every coordinate).",
               extrema(v_is.ratio)..., extrema(v_is.shift)..., v_is.within2, P))
    p(@sprintf("Unweighted Laplace: SD ratio %.3f–%.3f; MAP − reference mean %.2f to %.2f reference SD.\n",
               extrema(v_lap.ratio)..., extrema(v_lap.shift)...))

    p("## Per parameter\n")
    p("| parameter | ref SD | A ratio | A shift | B ratio | B shift | C ratio | C shift | Laplace ratio |")
    p("|---|---|---|---|---|---|---|---|---|")
    for i in 1:P
        p(@sprintf("| %s | %.4f | %.3f | %+.2f | %.3f | %+.2f | %.3f | %+.2f | %.3f |", b.names[i], b.ref_sd[i],
                   arms["A"].v.ratio[i], arms["A"].v.shift[i], arms["B"].v.ratio[i], arms["B"].v.shift[i],
                   v_is.ratio[i], v_is.shift[i], v_lap.ratio[i]))
    end
    p("\nMC SE of a log SD ratio is taken as √(1/(2 ESS) + 1/(2 ESS_ref)), with bulk ESS standing in for the SD's own ESS. ",
      "At ESS ≈ 100 a ratio's own noise is about 7%, so the 21 ratios would spread over roughly 0.85–1.15 with no bias.")
    save(out, "summary", (; arms = Dict(k => (; v.rows, v.rows_d, v.rh, v.es, v.parts, v.v, v.warm) for (k, v) in arms),
                          rhat_floor = (; fl, fl0),
                          psis = (; ps.k, ps.ess, ps.threshold, ps.M, ess_raw), v_is, v_lap, lp, lw, secs,
                          task_secs, nerr, g); stage = "merge")
    write(joinpath(out, "summary.md"), String(take!(io)))
    write(joinpath(out, "summary.tsv"), String(take!(tsv)))
    print(read(joinpath(out, "summary.md"), String))
end

# ---------------------------------------------------------------- main

function main(args)
    stage, out = args[1], args[2]
    mkpath(out)
    if stage == "check"
        run_check(out)
    elseif stage == "baseline"
        run_baseline(out)
    elseif stage == "starts"
        run_starts(out)
    elseif stage == "warmup"
        run_warmup(out)
    elseif stage == "chain"
        run_chain(out, args[3], parse(Int, args[4]))
    elseif stage == "is"
        run_is(out, parse(Int, args[3]))
    elseif stage == "merge"
        run_merge(out)
    else
        error("unknown stage $stage")
    end
end

main(ARGS)

# KIM-226: the M0 pilot of the emulated synthetic likelihood (R4).
#
# R4 keeps the mixed route's likelihood (src/mixed_likelihood.jl), but the bulk
# factor's offset δ and covariance S, which the mixed route fixes at each dataset's
# θ_ref, become functions δ(θ) and S(θ) learned from a design of simulations. This
# driver builds the design, fits the emulator, checks it at held-out points, runs
# the emulated posterior on M0's 51 datasets (V7's 50 and m0_v6) with AV6's sampler,
# and scores it against the exact sampler beside AV6's fixed-δ posteriors. The
# design, the emulator, the sampler and the reading rules are frozen in prereg.md
# (tag prereg/kim-226) before any emulated posterior runs.
#
# Stages (julia --project dev/scripts/m0_emulated_sl/esl.jl <stage> <out> [...]):
#   preflight <out>        the checks before the freeze: the emulated density's
#                          ForwardDiff gradient through a θ-dependent δ and S, that
#                          m_MF(θ) does not depend on the dataset, that the design's
#                          cell seeds meet no recorded seed, and the sizing read
#                          (bootstrap SE of δ at the 51 archived ensembles, and δ's
#                          spread across them). No emulator is fitted to them.
#   design <out> <j>       design point j: θ_j, its 800-cell ensemble, m_MF, δ, S
#                          and their bootstrap SEs, to <out>/design/point_<j>.jls;
#   fit <out>              the emulator: candidates by 5-fold CV on the design only,
#                          the chosen form refitted on all of it, to <out>/emulator.jls;
#   heldout <out>          the emulator at the 51 archived θ_ref ensembles, against
#                          each one's own bootstrap SE, to <out>/heldout.md;
#   check <out>            item 3's check: with the emulator held constant at m0_v6's
#                          archived (δ, S), the density and its gradient equal the
#                          fixed-δ route's to 1e-10 relative, at five points;
#   chain <out> <fit> <c>  one NUTS chain of the emulated posterior (fit r1…r50, v6),
#                          of the fixed-δ control rerun on m0_v6 (fit control_v6), or
#                          of the emulator frozen at m0_v6's θ_ref (fit frozen_v6);
#   merge <out>            the frozen reading: SBC, m0_v6 against V6, against V7
#                          paired with AV6, convergence and CPU-h, to <out>/summary.md.
#
# Submit through launch_design.sh (preflight is its own job; design, fit, heldout,
# check) and launch_chains.sh (chains, merge; it refuses to run without the
# prereg/kim-226 tag on origin). SMOKE=1 runs every stage small.

using InferCell
using Random
using Serialization
using Statistics
using LinearAlgebra
using Printf
using Dates
using Distributions: Binomial, Normal, MvNormal, cdf, quantile
using ForwardDiff
using Turing
using Turing: sample, NUTS
using MCMCChains
using MCMCChains: MCMCDiagnosticTools
const MDT = MCMCDiagnosticTools

const SMOKE = get(ENV, "SMOKE", "0") == "1"
# The merge's comparisons with V7 and V6 are off in a smoke; ESL_COMPARE=1 runs them
# anyway, on the smoke's replicates, to test the code (as AV6's AV6_COMPARE).
const COMPARE = !SMOKE || get(ENV, "ESL_COMPARE", "0") == "1"
const COMMIT = strip(read(`git rev-parse --short HEAD`, String))
slurm_job() = get(ENV, "SLURM_ARRAY_JOB_ID", get(ENV, "SLURM_JOB_ID", "none"))

# ------------------------------------------------------------------ frozen settings
# (prereg.md §2–§4)
const NDESIGN = SMOKE ? 30 : 250          # design points
const NCELLS_DESIGN = SMOKE ? 8 : 800     # cells per design point
const DESIGN_SEED_OFFSET = 92_000_000_000 # design point j's cells: offset + 1000 j + i
const DESIGN_SEED = 92_000_000_000        # the Latin hypercube's generator
const DESIGN_ZMAX = 3.0                   # strata over the central Φ(±3) of each prior
const NBOOT = SMOKE ? 20 : 200            # bootstrap resamples per ensemble
const BOOT_SEED = 92_100_000_000
const CV_FOLDS = 5
const CV_SEED = 92_200_000_000
const GP_ELLS = [0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0]       # isotropic, prior SDs
const GP_RATIOS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0]
const NCELLS = 50                         # every M0 dataset's cells; delta_and_S's C
const NCHAIN = 2
const NADAPT = SMOKE ? 10 : 200
const NDRAW = SMOKE ? 10 : 200
const TARGET_ACCEPT = 0.8
const JITTER_SD = 0.25
const L = 100                             # SBC draws per replicate after thinning
const RHAT_MAX = 1.02
const ESS_MIN = 100
const HELDOUT_STOP_RMSZ = 2.0             # stop-and-ask line for item 2, not a pass line
const RTOL_CHECK = 1e-10

# ------------------------------------------------------------------ inputs
const B7_RUN = "/fred/oz022/tkimpson/infercell-89-b7-archive-2026-10-27/run"
const V7_DIR = "/fred/oz022/tkimpson/infercell-16a9b-archive-2026-10-17/v7/sbc_v7_16a9b"
const V7_BURN, V7_SWEEPS = 100, 656
const F10_DRAWS = joinpath(@__DIR__, "..", "f10_16a10_draws.tsv")
const REPS = let v = strip(get(ENV, "ESL_REPS", ""))
    isempty(v) ? (SMOKE ? (1:2) : (1:50)) : eval(Meta.parse(v))
end
# KIM-90's floors for "a shift moved", in V6 SDs (gap_diag_kim90_result.md §3–4):
# √2 × the mixed MCSE, and |n1600 − control|. The larger of the two is the floor.
const KIM90_FLOOR = Dict(:log_S_JCVISYN3A_0779 => max(0.065, 0.164),
                         :log_krnadeg => max(0.057, 0.041),
                         :log_kcatF_R_ENO => max(0.076, 0.105))
const KIM90_GAP = Dict(:log_S_JCVISYN3A_0779 => -0.468, :log_krnadeg => 0.564,
                       :log_kcatF_R_ENO => 0.419)

base_fits() = vcat([Symbol(:r, r) for r in REPS], :v6)
b7prep(fit) = deserialize(joinpath(B7_RUN, String(fit), "prep.jls"))
b7chain(fit, c) = deserialize(joinpath(B7_RUN, String(fit), "chain_$c.jls"))
pointfile(out, j) = joinpath(out, "design", "point_$j.jls")
fitdir(out, fit) = joinpath(out, String(fit))
chain_file(out, fit, c) = joinpath(fitdir(out, fit), "chain_$c.jls")

# ------------------------------------------------------------------ the emulators

abstract type Emulator end

# δ and S exactly as given, whatever θ: item 3's check, and the fixed-δ control.
struct ConstantEmulator <: Emulator
    delta::Vector{Float64}
    S::Matrix{Float64}
end
em_delta(e::ConstantEmulator, x) = e.delta
em_S(e::ConstantEmulator, x) = e.S

# One output block (δ, or v = log diag S), every output on one shared design.
# :linear and :quadratic are OLS on the standardised inputs z; :gp is a GP on the
# OLS-linear residuals with an isotropic squared-exponential kernel of length ℓ
# (shared) and, per output, a signal-to-noise variance ratio r and a nugget fixed
# at that output's Monte Carlo variance. The mean is r k(z)ᵀ (r K + I)⁻¹ (y − Hβ).
struct BlockEmulator
    form::Symbol
    Z::Matrix{Float64}             # design × 5, standardised inputs
    B::Matrix{Float64}             # basis terms × outputs
    ell::Float64
    ratio::Vector{Float64}         # per output (:gp)
    A::Matrix{Float64}             # design × outputs: (r K + I)⁻¹ (y − Hβ) (:gp)
    noise_sd::Vector{Float64}      # per output: median bootstrap SE over the design
end

struct FittedEmulator <: Emulator
    mu::Vector{Float64}            # prior means of the 5 kinetic log coordinates
    sd::Vector{Float64}            # their prior SDs
    delta::BlockEmulator
    logvar::BlockEmulator
    R::Matrix{Float64}             # pooled correlation of S over the design
end

zscore(e::FittedEmulator, x) = (x[1:length(e.mu)] .- e.mu) ./ e.sd

basis(form::Symbol, z::AbstractVector) = form === :quadratic ?
    vcat(one(eltype(z)), z, [z[i] * z[j] for i in eachindex(z) for j in i:length(z)]) :
    vcat(one(eltype(z)), z)                              # :linear, and :gp's mean
basis_matrix(form, Z) = reduce(vcat, (basis(form, Z[i, :])' for i in axes(Z, 1)))

sqexp(z, zj, ell) = exp(-sum(abs2, z .- zj) / (2 * ell^2))

function predict_block(b::BlockEmulator, z::AbstractVector)
    m = vec(basis(b.form === :quadratic ? :quadratic : :linear, z)' * b.B)
    b.form === :gp || return m
    k = [sqexp(z, view(b.Z, j, :), b.ell) for j in axes(b.Z, 1)]
    return m .+ b.ratio .* vec(k' * b.A)
end

# The GP's latent predictive SD per output, in the output's own units; the OLS
# forms' prediction SE. Reported beside the Monte Carlo SE (prereg §3).
function predictive_sd(b::BlockEmulator, z::AbstractVector)
    if b.form === :gp
        K0 = [sqexp(view(b.Z, i, :), view(b.Z, j, :), b.ell) for i in axes(b.Z, 1), j in axes(b.Z, 1)]
        k = [sqexp(z, view(b.Z, j, :), b.ell) for j in axes(b.Z, 1)]
        return map(eachindex(b.ratio)) do o
            r = b.ratio[o]
            v = r * (1 - r * dot(k, (r .* K0 + I) \ k))
            b.noise_sd[o] * sqrt(max(v, 0.0))
        end
    end
    H = basis_matrix(b.form, b.Z)
    h = basis(b.form, z)
    lev = dot(h, (H' * H) \ h)
    return b.noise_sd .* sqrt(lev)                       # noise-SD-scaled OLS SE
end

em_delta(e::FittedEmulator, x) = predict_block(e.delta, zscore(e, x))
function em_S(e::FittedEmulator, x)
    d = exp.(predict_block(e.logvar, zscore(e, x)) ./ 2)
    return (d * d') .* e.R
end

# ------------------------------------------------------------------ the density

# mixed_loglik (src/mixed_likelihood.jl) with the bulk factor's δ and S taken from
# the emulator at x. Every other line is the mixed route's own: the box, route (ii),
# the transcript factor. With a ConstantEmulator it is the fixed-δ route.
function esl_loglik(s, em::Emulator, x::AbstractVector)
    n = length(s.names)
    lo, hi = mixed_box(s)
    all(i -> lo[i] <= InferCell._primal(x[i]) <= hi[i], eachindex(lo)) ||
        return oftype(exp(x[n + 1]), -Inf)
    θ = exp.(x[1:n])
    σ = exp(x[n + 1])
    r = InferCell._mixed_solve(s, θ)
    r === nothing && return oftype(σ, -Inf)
    tx = :tx in s.streams ?
         InferCell._tx_factor(s, InferCell.route_transcription_rates(s, r.sol, r.p), θ, σ) :
         zero(σ)
    isfinite(tx) || return tx
    :bulk in s.streams || return tx
    m = InferCell.mean_field_log_bulk(s, r.sol)
    res = s.logz .- m .- em_delta(em, x)
    Σ = em_S(em, x) + σ^2 * I
    C = cholesky(Symmetric(Σ))
    return tx - (dot(res, C \ res) + logdet(C) + length(res) * log(2π)) / 2
end

function esl_logdensity(s, em, x)
    ll = esl_loglik(s, em, x)
    isfinite(ll) || return ll
    return mixed_log_prior(s, x) + ll
end

@model function esl_model(s, em)
    x ~ MvNormal(mixed_prior_median(s), Diagonal(mixed_prior_sd(s) .^ 2))
    Turing.@addlogprob! esl_loglik(s, em, x)
end

# ------------------------------------------------------------------ ensembles

# δ, S, v = log diag S, and bootstrap SEs of δ and v over the cells (prereg §2).
function ensemble_summary(cells, m; rng)
    d = delta_and_S(cells, m; C = NCELLS)
    v = log.(diag(d.S))
    nc = size(cells, 1)
    bd = zeros(NBOOT, length(d.delta)); bv = zeros(NBOOT, length(d.delta))
    for b in 1:NBOOT
        idx = rand(rng, 1:nc, nc)
        db = delta_and_S(cells[idx, :, :], m; C = NCELLS)
        bd[b, :] = db.delta
        bv[b, :] = log.(diag(db.S))
    end
    return (; delta = d.delta, S = d.S, v, se_delta = vec(std(bd; dims = 1)),
            se_v = vec(std(bv; dims = 1)))
end

# The design: a Latin hypercube in each kinetic coordinate's prior quantile, over
# the central Φ(±DESIGN_ZMAX), so the points follow the prior that M0's truths are
# drawn from (prereg §2). z is in prior SDs.
function design_z()
    rng = Xoshiro(DESIGN_SEED)
    lo, hi = cdf(Normal(), -DESIGN_ZMAX), cdf(Normal(), DESIGN_ZMAX)
    Z = zeros(NDESIGN, 5)
    for k in 1:5
        u = (randperm(rng, NDESIGN) .- rand(rng, NDESIGN)) ./ NDESIGN
        Z[:, k] = quantile.(Normal(), lo .+ (hi - lo) .* u)
    end
    return Z
end

# Design point j's cell seeds, DESIGN_SEED_OFFSET + 1000 j + i for cell i: above every
# UInt32, so disjoint by construction from every dataset's cell seeds and AV6's
# reference seeds (both UInt32), and unique (i ≤ 800 < 1000). The first form, 800
# UInt32 draws per point, repeated within the design (the preflight at 87de10b).
design_seeds(j) = [DESIGN_SEED_OFFSET + 1000 * j + i for i in 1:NCELLS_DESIGN]

# m0_v6's dataset and setup, at δ = S = 0, whose prior and route every point shares.
v6_setup() = mixed_setup(b7prep(:v6).ds)

function run_design(out, j)
    1 <= j <= NDESIGN || error("design point $j outside 1:$NDESIGN")
    mkpath(joinpath(out, "design"))
    s = v6_setup()
    z = design_z()[j, :]
    x = vcat(s.prior_mu .+ s.prior_sd .* z, s.sigma_prior.μ)
    seeds = design_seeds(j)
    t = @elapsed res = try
        values = mixed_theta_values(s, x)
        sol = InferCell._mixed_solve(s, exp.(x[1:5]))
        sol === nothing && error("route (ii) does not solve at this θ")
        m = mean_field_log_bulk(s, sol.sol)
        cells = reference_ensemble(values, seeds)
        (; ok = true, m, cells, summ = ensemble_summary(cells, m; rng = Xoshiro(BOOT_SEED + j)))
    catch e
        e isa InterruptException && rethrow()
        (; ok = false, err = sprint(showerror, e))
    end
    serialize(pointfile(out, j), (; j, z, x, seeds, res, seconds = t, commit = COMMIT,
                                   job = slurm_job(), smoke = SMOKE))
    @printf("%s design %d: %s in %.0f s\n", now(), j, res.ok ? "ok" : "FAILED: $(res.err)", t)
end

# ------------------------------------------------------------------ fitting

function fit_ols(form, Z, Y)
    H = basis_matrix(form, Z)
    return H \ Y
end

# The GP for one block at a fixed ℓ: per output, the ratio by marginal likelihood
# over GP_RATIOS (y in noise-SD units, so the nugget is 1). Returns ratios, A and the
# summed log marginal likelihood.
function fit_gp_at(Z, Yres, nsd, ell)
    K0 = [sqexp(view(Z, i, :), view(Z, j, :), ell) for i in axes(Z, 1), j in axes(Z, 1)]
    F = eigen(Symmetric(K0))
    λ, U = max.(F.values, 0.0), F.vectors
    no = size(Yres, 2)
    ratio = zeros(no); A = zeros(size(Z, 1), no); total = 0.0
    for o in 1:no
        y = Yres[:, o] ./ nsd[o]
        yt = U' * y
        lml(r) = -0.5 * sum(yt .^ 2 ./ (r .* λ .+ 1) .+ log.(r .* λ .+ 1))
        vals = lml.(GP_RATIOS)
        k = argmax(vals)
        ratio[o] = GP_RATIOS[k]; total += vals[k]
        A[:, o] = nsd[o] .* (U * (yt ./ (ratio[o] .* λ .+ 1)))
    end
    return (; ratio, A, total)
end

function fit_block(form, Z, Y, nsd)
    if form === :gp
        β = fit_ols(:linear, Z, Y)
        Yres = Y .- basis_matrix(:linear, Z) * β
        fits = [fit_gp_at(Z, Yres, nsd, ell) for ell in GP_ELLS]
        k = argmax([f.total for f in fits])
        return BlockEmulator(:gp, Z, β, GP_ELLS[k], fits[k].ratio, fits[k].A, nsd)
    end
    return BlockEmulator(form, Z, fit_ols(form, Z, Y), NaN, Float64[], zeros(0, 0), nsd)
end

# 5-fold CV on the design: mean over held-out points and outputs of
# (prediction − y)² / that point's own bootstrap variance. 1 is the noise level.
function cv_score(form, Z, Y, SE, nsd)
    rng = Xoshiro(CV_SEED)
    fold = mod1.(randperm(rng, size(Z, 1)), CV_FOLDS)
    num = 0.0; cnt = 0
    for f in 1:CV_FOLDS
        tr, te = findall(!=(f), fold), findall(==(f), fold)
        b = fit_block(form, Z[tr, :], Y[tr, :], nsd)
        for i in te
            p = predict_block(b, Z[i, :])
            num += sum(((p .- Y[i, :]) ./ SE[i, :]) .^ 2); cnt += length(p)
        end
    end
    return num / cnt
end

# A point counts as succeeded only if it ran and every δ, v and SE is finite and
# every SE positive (prereg §2): a floored pool or a constant entry would otherwise
# pass silently into the CV score as Inf or NaN.
usable(p) = p.res.ok && all(isfinite, p.res.summ.delta) && all(isfinite, p.res.summ.v) &&
            all(x -> isfinite(x) && x > 0, p.res.summ.se_delta) &&
            all(x -> isfinite(x) && x > 0, p.res.summ.se_v)

function load_design(out)
    pts = [deserialize(pointfile(out, j)) for j in 1:NDESIGN if isfile(pointfile(out, j))]
    ok = [p for p in pts if usable(p)]
    return pts, ok
end

function run_fit(out)
    pts, ok = load_design(out)
    length(pts) == NDESIGN || error("the design has $(length(pts)) of $NDESIGN points")
    length(ok) >= 0.9 * NDESIGN || error("only $(length(ok)) of $NDESIGN design points " *
                                         "succeeded; the freeze needs 90% (prereg §2)")
    s = v6_setup()
    Z = reduce(vcat, (p.z' for p in ok))
    Yd = reduce(vcat, (p.res.summ.delta' for p in ok)); SEd = reduce(vcat, (p.res.summ.se_delta' for p in ok))
    Yv = reduce(vcat, (p.res.summ.v' for p in ok)); SEv = reduce(vcat, (p.res.summ.se_v' for p in ok))
    nsd_d = vec(median(SEd; dims = 1)); nsd_v = vec(median(SEv; dims = 1))
    io = IOBuffer()
    say(xs...) = (println(io, xs...); println(xs...))
    say("# KIM-226 emulator fit\n")
    say("Commit `$COMMIT` (job $(slurm_job())). SMOKE = $SMOKE. $(length(ok)) of $NDESIGN design ",
        "points succeeded", length(ok) < NDESIGN ?
            " (failed or not finite: " * join([p.j for p in pts if !usable(p)], ", ") * ")" : "", ".\n")
    say("5-fold CV on the design: mean squared error over the point's own bootstrap variance ",
        "(1 = Monte Carlo noise).\n")
    say("| block | linear | quadratic | gp | chosen |")
    say("|---|---|---|---|---|")
    chosen = Dict{Symbol, Symbol}()
    for (blk, Y, SE, nsd) in ((:delta, Yd, SEd, nsd_d), (:logvar, Yv, SEv, nsd_v))
        sc = Dict(f => cv_score(f, Z, Y, SE, nsd) for f in (:linear, :quadratic, :gp))
        all(isfinite, values(sc)) || error("a CV score is not finite for $blk: $sc")
        chosen[blk] = argmin(f -> sc[f], [:linear, :quadratic, :gp])
        say(@sprintf("| %s | %.4f | %.4f | %.4f | %s |", blk, sc[:linear], sc[:quadratic], sc[:gp],
                     chosen[blk]))
    end
    bd = fit_block(chosen[:delta], Z, Yd, nsd_d)
    bv = fit_block(chosen[:logvar], Z, Yv, nsd_v)
    corrs = map(ok) do p
        S = p.res.summ.S
        d = sqrt.(diag(S))
        S ./ (d * d')
    end
    R = Matrix(Symmetric(mean(corrs)))
    R[diagind(R)] .= 1.0
    em = FittedEmulator(s.prior_mu, s.prior_sd, bd, bv, R)
    say("\nδ: $(bd.form)", bd.form === :gp ? @sprintf(", ℓ = %.2f prior SD, ratios %s", bd.ell,
        join(string.(extrema(bd.ratio)), "–")) : "",
        ". log diag S: $(bv.form)", bv.form === :gp ? @sprintf(", ℓ = %.2f prior SD", bv.ell) : "",
        @sprintf(". Pooled correlation R: smallest eigenvalue %.3g.", eigmin(Symmetric(R))))
    serialize(joinpath(out, "emulator.jls"), (; em, chosen, commit = COMMIT, job = slurm_job(),
                                              points = [p.j for p in ok]))
    write(joinpath(out, "fit.md"), String(take!(io)))
end

load_emulator(out) = deserialize(joinpath(out, "emulator.jls")).em

# ------------------------------------------------------------------ held-out check

function run_heldout(out)
    em = load_emulator(out)
    io = IOBuffer()
    say(xs...) = (println(io, xs...); println(xs...))
    say("# KIM-226 item 2: the emulator at the 51 held-out θ_ref ensembles\n")
    say("Commit `$COMMIT` (job $(slurm_job())). Each held-out point is an AV6 prep: ",
        "800 cells at that dataset's θ_ref (B7 archive). z = (emulator − ensemble) / the ",
        "ensemble's bootstrap SE ($NBOOT resamples). RMS z ≈ 1 means the emulator's error is ",
        "below the ensemble's own Monte Carlo error.\n")
    say("KL is KL(N(δ_emu, σ²I + S_emu) ‖ N(δ_arch, σ²I + S_arch)) at σ_b's prior median, the bulk ",
        "factor's own distance, which sees R and weights each entry by the likelihood. Beside it, the same ",
        "KL for one bootstrap replicate of the archived ensemble: the Monte Carlo yardstick (report only).\n")
    say("| fit | RMS z(δ) | max |z(δ)| | RMS z(log diag S) | median emulator SD / MC SE (δ) | ‖δ_emu − δ_arch‖ | ‖δ_arch(θ_ref) − δ_arch(v6)‖ | KL emulator | KL bootstrap |")
    say("|---|---|---|---|---|---|---|---|---|")
    v6 = b7prep(:v6)
    σ2 = exp(2 * mixed_prior_median(mixed_setup(v6.ds))[end])
    nexcl = 0; kls = Float64[]; klb = Float64[]
    zall = Float64[]; zvall = Float64[]
    rows = String[]
    for (k, f) in enumerate(base_fits())
        p = b7prep(f)
        summ = ensemble_summary(p.cells, p.m_ref; rng = Xoshiro(BOOT_SEED + 10_000 + k))
        x = p.ref.x
        gd = summ.se_delta .> 0; gv = summ.se_v .> 0
        nexcl += count(!, gd) + count(!, gv)
        zd = ((em_delta(em, x) .- summ.delta) ./ summ.se_delta)[gd]
        dv = log.(diag(em_S(em, x)))
        zv = ((dv .- summ.v) ./ summ.se_v)[gv]
        esd = predictive_sd(em.delta, zscore(em, x))
        append!(zall, zd); append!(zvall, zv)
        kl = kl_gauss(em_delta(em, x), em_S(em, x) + σ2 * I, summ.delta, summ.S + σ2 * I)
        bi = rand(Xoshiro(BOOT_SEED + 30_000 + k), 1:size(p.cells, 1), size(p.cells, 1))
        db = delta_and_S(p.cells[bi, :, :], p.m_ref; C = NCELLS)
        kb = kl_gauss(db.delta, db.S + σ2 * I, summ.delta, summ.S + σ2 * I)
        push!(kls, kl); push!(klb, kb)
        row = @sprintf("| %s | %.3f | %.2f | %.3f | %.3f | %.4f | %.4f | %.4f | %.4f |", f, sqrt(mean(zd .^ 2)),
                       maximum(abs.(zd)), sqrt(mean(zv .^ 2)), median((esd ./ summ.se_delta)[gd]),
                       norm(em_delta(em, x) .- summ.delta), norm(summ.delta .- v6.delta), kl, kb)
        push!(rows, row); say(row)
    end
    rz = sqrt(mean(zall .^ 2))
    say(@sprintf("\nKL, median over the 51: emulator %.4f, bootstrap %.4f. Entries with a zero bootstrap SE, excluded from z: %d.",
                 median(kls), median(klb), nexcl))
    say(@sprintf("\nOver all %d held-out δ entries: RMS z = %.3f; over log diag S: %.3f. ",
                 length(zall), rz, sqrt(mean(zvall .^ 2))),
        rz > HELDOUT_STOP_RMSZ ?
        "**Above the stop line $(HELDOUT_STOP_RMSZ): stop and report before any posterior (prereg §3).**" :
        "Within the stop line $(HELDOUT_STOP_RMSZ) (prereg §3).")
    serialize(joinpath(out, "heldout.jls"), (; zall, zvall, rz, commit = COMMIT, job = slurm_job()))
    (rz <= HELDOUT_STOP_RMSZ || SMOKE) && write(joinpath(out, "heldout.ok"), "$(rz)\n")   # a smoke's emulator is not judged
    write(joinpath(out, "heldout.md"), String(take!(io)))
end

# KL(N(m1, S1) ‖ N(m2, S2)).
function kl_gauss(m1, S1, m2, S2)
    C2 = cholesky(Symmetric(S2)); C1 = cholesky(Symmetric(S1))
    d = m2 .- m1
    return (tr(C2 \ S1) + dot(d, C2 \ d) - length(d) + logdet(C2) - logdet(C1)) / 2
end

# ------------------------------------------------------------------ item 3's check

# The density and its gradient with the emulator held constant at m0_v6's archived
# (δ, S), against the fixed-δ route's mixed_logdensity at the same (δ, S), at five
# points: θ_ref, the prior median, and AV6 chain 1's draws 1, 100 and 200.
function run_check(out)
    p = b7prep(:v6)
    s = with_reference(mixed_setup(p.ds), p.delta, p.S)
    s0 = mixed_setup(p.ds)
    em = ConstantEmulator(p.delta, p.S)
    ch = b7chain(:v6, 1).chain
    draw(i) = [ch[i, Symbol("x[$q]"), 1] for q in 1:6]
    pts = [("θ_ref", p.ref.x), ("prior median", mixed_prior_median(s)),
           ("chain 1 draw 1", draw(1)), ("chain 1 draw 100", draw(100)),
           ("chain 1 draw 200", draw(min(200, size(ch, 1))))]
    io = IOBuffer()
    say(xs...) = (println(io, xs...); println(xs...))
    say("# KIM-226 item 3: the emulated density at a constant emulator\n")
    say("Commit `$COMMIT` (job $(slurm_job())). m0_v6, the archived δ and S (B7 job 19177809). ",
        "Relative difference = |a − b| / max(|b|, 1e-300), the gradient's by its max over coordinates.\n")
    say("| point | log density (fixed δ) | rel. diff, density | rel. diff, gradient |")
    say("|---|---|---|---|")
    worst = 0.0
    for (name, x) in pts
        a = esl_logdensity(s0, em, x); b = mixed_logdensity(s, x)
        ga = ForwardDiff.gradient(y -> esl_logdensity(s0, em, y), x)
        gb = ForwardDiff.gradient(y -> mixed_logdensity(s, y), x)
        rd = abs(a - b) / max(abs(b), 1e-300)
        rg = maximum(abs.(ga .- gb) ./ max.(abs.(gb), 1e-300))
        worst = max(worst, rd, rg)
        say(@sprintf("| %s | %.10g | %.3g | %.3g |", name, b, rd, rg))
    end
    pass = worst <= RTOL_CHECK
    say("\nLargest relative difference $(worst): ", pass ? "**within**" : "**OUTSIDE**",
        " $(RTOL_CHECK).")
    write(joinpath(out, "check.md"), String(take!(io)))
    pass && write(joinpath(out, "check.ok"), "$(worst)\n")
    pass || error("item 3's check fails: $worst > $RTOL_CHECK")
end

# ------------------------------------------------------------------ preflight

function run_preflight(out)
    mkpath(out)
    io = IOBuffer()
    say(xs...) = (println(io, xs...); println(xs...))
    say("# KIM-226 preflight (before the freeze)\n")
    say("Commit `$COMMIT` (job $(slurm_job())). SMOKE = $SMOKE.\n")
    p = b7prep(:v6)
    s0 = mixed_setup(p.ds)
    # 1. ForwardDiff through a θ-dependent δ and S: a toy emulator, δ linear in z
    #    and S scaled by exp of a linear form, against central differences.
    rng = Xoshiro(7)
    A = 0.01 .* randn(rng, length(p.delta), 5); a = 0.05 .* randn(rng, 5)
    toy = ToyEmulator(x -> p.delta .+ A * ((x[1:5] .- s0.prior_mu) ./ s0.prior_sd),
                      x -> exp(dot(a, (x[1:5] .- s0.prior_mu) ./ s0.prior_sd)) .* p.S)
    x = p.ref.x
    h = 1e-5
    fdiff(f) = [(f(x .+ h .* (1:6 .== q)) - f(x .- h .* (1:6 .== q))) / 2h for q in 1:6]
    reld(a, b) = maximum(abs.(a .- b) ./ max.(abs.(b), 1e-12))
    # (a) The bulk factor alone, with m_MF frozen at x, so no ODE solve enters and
    #     central differences are accurate: the emulator's own derivative.
    m_x = mean_field_log_bulk(s0, InferCell._mixed_solve(s0, exp.(x[1:5])).sol)
    bulk(y) = (res = s0.logz .- m_x .- em_delta(toy, y); C = cholesky(Symmetric(em_S(toy, y) + exp(y[6])^2 * I));
               -(dot(res, C \ res) + logdet(C)) / 2)
    ra = reld(ForwardDiff.gradient(bulk, x), fdiff(bulk))
    # (b) The whole density, toy and fixed: central differences there carry the ODE
    #     solve's error (reltol 1e-8 on a density of order 500), so the fixed route's
    #     own discrepancy is the yardstick.
    rt = reld(ForwardDiff.gradient(y -> esl_logdensity(s0, toy, y), x), fdiff(y -> esl_logdensity(s0, toy, y)))
    cem = ConstantEmulator(p.delta, p.S)
    rc = reld(ForwardDiff.gradient(y -> esl_logdensity(s0, cem, y), x), fdiff(y -> esl_logdensity(s0, cem, y)))
    say("## 1. ForwardDiff through δ(θ) and S(θ)\n")
    say("A toy emulator (δ linear in z, S scaled by exp of a linear form) at m0_v6's θ_ref; central ",
        "differences at h = 1e-5. Max relative difference, AD against FD:\n")
    say(@sprintf("- the bulk factor alone, m_MF frozen (the emulator's derivative): %.3g;", ra))
    say(@sprintf("- the whole density, toy emulator: %.3g;", rt))
    say(@sprintf("- the whole density, the fixed-δ route (FD's own noise through the ODE solve): %.3g.\n", rc))
    # 2. m_MF(θ) is the same under two datasets' setups.
    say("## 2. m_MF does not depend on the dataset\n")
    q = b7prep(first(base_fits()))
    s1 = mixed_setup(q.ds)
    m0 = mean_field_log_bulk(s0, InferCell._mixed_solve(s0, exp.(x[1:5])).sol)
    m1 = mean_field_log_bulk(s1, InferCell._mixed_solve(s1, exp.(x[1:5])).sol)
    say(@sprintf("m_MF at m0_v6's θ_ref, under m0_v6's setup and %s's: max |difference| %.3g ",
                 first(base_fits()), maximum(abs.(m0 .- m1))),
        "(so δ and S, which are m_MF and the ensemble, depend on θ only).\n")
    # 3. The design's cell seeds meet no recorded seed.
    say("## 3. Seeds\n")
    recorded = Set{Int}()
    for f in base_fits()
        pf = b7prep(f)
        union!(recorded, pf.ds.seeds); union!(recorded, pf.seeds)
    end
    ds = reduce(vcat, (design_seeds(j) for j in 1:NDESIGN))
    say("Design cell seeds: $(length(ds)), $(allunique(ds) ? "all distinct" : "REPEATS"); ",
        "meeting the 51 datasets' cell seeds or AV6's reference seeds: ",
        "$(count(in(recorded), ds)) of $(length(recorded)) recorded.\n")
    # 4. Sizing: bootstrap SE of δ at the 51 archived ensembles, and δ's spread
    #    across them. No emulator is fitted to these points.
    say("## 4. Sizing read (disclosed in prereg.md §5)\n")
    D = reduce(vcat, (b7prep(f).delta' for f in base_fits()))
    SE = map(enumerate(base_fits())) do (k, f)
        pf = b7prep(f)
        ensemble_summary(pf.cells, pf.m_ref; rng = Xoshiro(BOOT_SEED + 20_000 + k)).se_delta
    end
    SE = reduce(vcat, (v' for v in SE))
    spread = vec(std(D; dims = 1)); mcse = vec(median(SE; dims = 1))
    ratio = spread ./ mcse
    say(@sprintf("Per δ entry over the %d archived θ_ref: SD across points / median bootstrap SE: ", size(D, 1)),
        @sprintf("median %.2f, 10%% %.2f, 90%% %.2f, max %.2f. ", median(ratio), quantile(ratio, 0.1),
                 quantile(ratio, 0.9), maximum(ratio)),
        @sprintf("Median bootstrap SE of an entry %.4f; median SD across points %.4f.", median(mcse),
                 median(spread)))
    say("\n(A ratio near 1 would mean δ barely varies with θ beyond its Monte Carlo noise.)")
    # 5. Does today's fixed-δ density reproduce AV6's archived chain? Its lp at three
    #    draws of m0_v6's chain 1 against mixed_logdensity at those draws.
    say("\n## 5. The fixed-δ density against AV6's archive\n")
    sv = with_reference(mixed_setup(p.ds), p.delta, p.S)
    ch = b7chain(:v6, 1).chain
    for i in (1, 100, size(ch, 1))
        xi = [ch[i, Symbol("x[$q]"), 1] for q in 1:6]
        lp = ch[i, :lp, 1]; now_ = mixed_logdensity(sv, xi)
        say(@sprintf("- draw %d: archived lp %.12g, today %.12g, relative difference %.3g", i, lp, now_,
                     abs(now_ - lp) / abs(lp)))
    end
    write(joinpath(out, "preflight.md"), String(take!(io)))
end

struct ToyEmulator{F, G} <: Emulator
    d::F
    S::G
end
em_delta(e::ToyEmulator, x) = e.d(x)
em_S(e::ToyEmulator, x) = e.S(x)

# ------------------------------------------------------------------ chains

function run_chain(out, fit, c)
    base = fit in (:control_v6, :frozen_v6) ? :v6 : fit
    p = b7prep(base)
    s = mixed_setup(p.ds)
    em = fit === :control_v6 ? ConstantEmulator(p.delta, p.S) :
         fit === :frozen_v6 ? (e = load_emulator(out); ConstantEmulator(em_delta(e, p.ref.x), em_S(e, p.ref.x))) :
         load_emulator(out)
    # AV6's seeds and start (av6_89_b7.jl run_chain, arm 0): the start's draws are
    # the same as AV6's, since a start's density is finite under the fixed and the
    # emulated bulk factor alike.
    seed = mixed_chain_seeds(p.ds, NCHAIN; arm = 0)[c]
    rng = Xoshiro(seed)
    st = mixed_jittered_start(rng, with_reference(s, p.delta, p.S), p.ref.x; scale = JITTER_SD)
    t = @elapsed chain = sample(rng, esl_model(s, em), NUTS(NADAPT, TARGET_ACCEPT), NDRAW;
                                initial_params = st.x, progress = false)
    mkpath(fitdir(out, fit))
    serialize(chain_file(out, fit, c),
              (; fit, c, seed, start = st.x, start_tries = st.tries, chain, seconds = t,
               nadapt = NADAPT, ndraw = NDRAW, commit = COMMIT, job = slurm_job()))
    @printf("%s chain %s/%d: seed %d, %d + %d steps in %.0f s\n", now(), fit, c, seed, NADAPT, NDRAW, t)
end

# ------------------------------------------------------------------ merge helpers
# Copied from dev/scripts/av6_89_b7.jl (which runs main(ARGS) on include), unchanged.

draws_of(runs) = (P = count(nm -> startswith(String(nm), "x["), names(runs[1].chain));
                  cat((Array(r.chain[:, [Symbol("x[$i]") for i in 1:P], 1]) for r in runs)...; dims = 3))
esl_draws(out, fit) = draws_of([deserialize(chain_file(out, fit, c)) for c in 1:NCHAIN])
av6_draws(fit) = draws_of([b7chain(fit, c) for c in 1:NCHAIN])
pooled(X) = reshape(permutedims(X, (1, 3, 2)), :, size(X, 2))

function diagnostics(X)
    rh = MDT.rhat(permutedims(X, (1, 3, 2)))
    es = MDT.ess(permutedims(X, (1, 3, 2)); kind = :bulk)
    return rh, es
end

function w1(a::AbstractVector, b::AbstractVector)
    xs = sort(vcat(a, b))
    sa, sb = sort(a), sort(b)
    s = 0.0
    for i in 1:(length(xs) - 1)
        Fa = searchsortedlast(sa, xs[i]) / length(sa)
        Fb = searchsortedlast(sb, xs[i]) / length(sb)
        s += abs(Fa - Fb) * (xs[i + 1] - xs[i])
    end
    return s
end

function ecdf_counts(ranks, L)
    h = zeros(Int, L + 1)
    for r in ranks
        h[r + 1] += 1
    end
    return cumsum(h)[1:L]
end

function ecdf_bands(R, L; α = 0.05, nsim = 50_000, rng = Xoshiro(16_299_999))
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

function truth_x(ds, s)
    tv = Dict(ds.truth.values)
    return vcat([log(tv[n]) for n in s.names], log(ds.sigma))
end

function v7_draws(r, pnames)
    x = deserialize(joinpath(V7_DIR, "replicate$(r).jls"))
    kept = x.state.trace[(V7_BURN + 1):V7_SWEEPS]
    X = reduce(hcat, [vcat(log.(t.cme), t.u, log(t.σ)) for t in kept])'
    vnames = [n === :sigma_b ? :log_sigma_b : Symbol(:log_, n) for n in x.meta.names]
    return X[:, [findfirst(==(n), vnames) for n in pnames]]
end

function v6_reference(pnames)
    lines = readlines(F10_DRAWS)
    head = Symbol.(split(lines[1], '\t'))
    rows = reduce(hcat, [parse.(Float64, split(l, '\t')) for l in lines[2:end]])'
    col(n) = findfirst(==(n === :log_sigma_b ? :sigma_b : Symbol(String(n)[5:end])), head)
    cols = [col(n) for n in pnames]
    pick(chs, lo, hi) = rows[[r for r in axes(rows, 1)
                              if rows[r, 1] in chs && lo <= rows[r, 2] <= hi], cols]
    last_ = Int(maximum(rows[rows[:, 1] .== 1, 2]))
    ref = pick(1:4, 101, last_)
    sd = vec(std(ref; dims = 1))
    null = [[w1(pick([k], 101, 656)[:, p], pick(setdiff(1:4, k), 101, last_)[:, p]) / sd[p]
             for p in eachindex(pnames)] for k in 1:4]
    return (; ref, sd, null = reduce(hcat, null)')
end

function sacct_cpuh(ids)
    total = 0.0
    for id in ids
        txt = try
            read(`sacct -j $id -n -P --format=CPUTimeRAW -X`, String)
        catch
            return nothing
        end
        total += sum(parse(Float64, strip(l)) for l in split(strip(txt), '\n') if !isempty(strip(l)); init = 0.0)
    end
    return total / 3600
end

jobs_of(out, name) = (f = joinpath(out, "jobs.tsv"); isfile(f) ?
    [split(l, '\t')[2] for l in readlines(f) if split(l, '\t')[1] == name] : String[])

# ------------------------------------------------------------------ merge

function run_merge(out)
    io = IOBuffer()
    say(xs...) = (println(io, xs...); println(xs...))
    fits = base_fits()
    missing_ = [f for f in vcat(fits, :control_v6, :frozen_v6) if !all(c -> isfile(chain_file(out, f, c)), 1:NCHAIN)]
    isempty(missing_) || error("the merge needs every chain (prereg §4); missing: $(join(missing_, ", "))")
    s_any = mixed_setup(b7prep(:v6).ds)
    pnames = mixed_parameter_names(s_any)
    P = length(pnames)
    say("# KIM-226: the emulated synthetic likelihood (R4) on M0, against the exact sampler\n")
    say("Merge at `$COMMIT` (job $(slurm_job())). SMOKE = $SMOKE. Rules: prereg.md (tag prereg/kim-226). ",
        "R4 = this run's emulated posterior; AV6 = the fixed-δ mixed route's archived posterior ",
        "(B7 archive), same datasets, chain seeds and starts.\n")

    reps = [Symbol(:r, r) for r in REPS]
    R = length(reps)
    Lr = min(L, NCHAIN * NDRAW)          # both methods' draws thinned to the same L
    ranks = Dict(k => zeros(Int, R, P) for k in (:esl, :av6))
    d = Dict(k => fill(NaN, R, P) for k in (:esl, :av6))
    sdr = Dict(k => fill(NaN, R, P) for k in (:esl, :av6))
    mcse = fill(NaN, R, P)
    rh = zeros(R, P); es = zeros(R, P)
    tsv = String[]
    for (j, f) in enumerate(reps)
        p = b7prep(f)
        r = parse(Int, String(f)[2:end])
        tx = truth_x(p.ds, s_any)
        V = COMPARE ? v7_draws(r, pnames) : nothing
        for (k, X) in ((:esl, esl_draws(out, f)), (:av6, av6_draws(f)))
            k === :esl && ((rh[j, :], es[j, :]) = diagnostics(X))
            flat = pooled(X)
            idx = round.(Int, range(1, size(flat, 1); length = Lr))
            ranks[k][j, :] = [count(<(tx[q]), flat[idx, q]) for q in 1:P]
            if V !== nothing
                sdv = vec(std(V; dims = 1))
                d[k][j, :] = (vec(mean(flat; dims = 1)) .- vec(mean(V; dims = 1))) ./ sdv
                sdr[k][j, :] = vec(std(flat; dims = 1)) ./ sdv
                k === :esl && (mcse[j, :] = 1 ./ sqrt.(MDT.ess(reshape(V, size(V, 1), 1, P); kind = :bulk)))
            end
        end
        push!(tsv, join(vcat(String(f), string.(ranks[:esl][j, :]), string.(ranks[:av6][j, :]),
                             [@sprintf("%.6g", v) for v in d[:esl][j, :]],
                             [@sprintf("%.6g", v) for v in d[:av6][j, :]],
                             [@sprintf("%.4f", v) for v in rh[j, :]],
                             [@sprintf("%.1f", v) for v in es[j, :]]), '\t'))
    end
    open(joinpath(out, "replicates.tsv"), "w") do o
        println(o, join(vcat("fit", ["rank_esl_$n" for n in pnames], ["rank_av6_$n" for n in pnames],
                             ["d_esl_$n" for n in pnames], ["d_av6_$n" for n in pnames],
                             ["rhat_esl_$n" for n in pnames], ["ess_esl_$n" for n in pnames]), '\t'))
        foreach(l -> println(o, l), tsv)
    end

    # Convergence: reported, not used to drop (prereg §4, AV6 rule 2).
    bad = [reps[j] for j in 1:R if !(all(rh[j, :] .<= RHAT_MAX) && all(es[j, :] .>= ESS_MIN))]
    say("## Convergence (reported, not used to drop)\n")
    say(@sprintf("R4: worst R̂ %.4f; smallest bulk ESS %.0f; median smallest ESS %.0f. ", maximum(rh),
                 minimum(es), median(vec(minimum(es; dims = 2)))),
        "Below R̂ ≤ $RHAT_MAX and ESS ≥ $ESS_MIN: ", isempty(bad) ? "none" : join(bad, ", "),
        " ($(length(bad)) of $R).\n")

    # SBC: the pass line (prereg §4.1, AV6 rule 3).
    α = 0.05 / P
    z, lo, hi, γ = ecdf_bands(R, Lr; α)
    say("## SBC (the pass line; AV6 rule 3)\n")
    say("Rank-ECDF of $R replicates, L = $Lr, simultaneous bands at 1 − 0.05/$P ",
        "(pointwise γ = $(round(γ; sigdigits = 3))).\n")
    say("| Parameter (log) | R4: outside the band at | R4: largest |ECDF − z| | R4 | AV6 (recomputed) |")
    say("|---|---|---|---|---|")
    within = falses(P)
    for q in 1:P
        ce = ecdf_counts(ranks[:esl][:, q], Lr); ca = ecdf_counts(ranks[:av6][:, q], Lr)
        out_e = [i for i in 1:Lr if !(lo[i] <= ce[i] <= hi[i])]
        within[q] = isempty(out_e)
        wa = all(lo .<= ca .<= hi)
        say(@sprintf("| %s | %s | %.3f | %s | %s |", pnames[q],
                     isempty(out_e) ? "nowhere" : join(round.(z[out_e]; digits = 2), ", "),
                     maximum(abs.(ce ./ R .- z)), within[q] ? "within" : "OUTSIDE",
                     wa ? "within" : "OUTSIDE"))
    end
    say("\n**R4's SBC ", all(within) ? "passes" : "FAILS", "**: ", count(within), " of $P within.")
    if !isempty(bad) && length(bad) < R
        keep = [j for j in 1:R if !(reps[j] in bad)]
        _, lo2, hi2, _ = ecdf_bands(length(keep), Lr; α)
        n2 = count(q -> all(lo2 .<= ecdf_counts(ranks[:esl][keep, q], Lr) .<= hi2), 1:P)
        say("Without the $(length(bad)) below the convergence target (sensitivity): $n2 of $P within, on $(length(keep)).")
    end

    # m0_v6 against V6 (prereg §4.2, AV6 rule 4), and KIM-90's shift.
    if COMPARE
        v6 = v6_reference(pnames)
        say("\n## m0_v6 against V6 (AV6 rule 4; KIM-90's shift)\n")
        say("W1 / SD_V6 per marginal, read against F10's four matched nulls: resolved if above all four. ",
            "A gap counts as closed if R4's marginal is not resolved. Shift = (mean − mean_V6) / SD_V6.\n")
        say("| Parameter (log) | W1: AV6 | W1: control rerun | W1: R4 | W1: R4 frozen at θ_ref | matched nulls | R4 reading | shift: AV6 | shift: R4 | shift: frozen | R4 − AV6 | KIM-90 floor |")
        say("|---|---|---|---|---|---|---|---|---|---|---|---|")
        X = Dict(:av6 => pooled(av6_draws(:v6)), :ctl => pooled(esl_draws(out, :control_v6)),
                 :esl => pooled(esl_draws(out, :v6)), :frz => pooled(esl_draws(out, :frozen_v6)))
        mv = vec(mean(v6.ref; dims = 1))
        for q in 1:P
            wv = Dict(k => w1(X[k][:, q], v6.ref[:, q]) / v6.sd[q] for k in keys(X))
            sh = Dict(k => (mean(X[k][:, q]) - mv[q]) / v6.sd[q] for k in keys(X))
            mx = maximum(v6.null[:, q])
            fl = get(KIM90_FLOOR, pnames[q], NaN)
            say(@sprintf("| %s | %.3f | %.3f | %.3f | %.3f | %s | %s | %+.3f | %+.3f | %+.3f | %+.3f | %s |", pnames[q],
                         wv[:av6], wv[:ctl], wv[:esl], wv[:frz], join((@sprintf("%.3f", v) for v in v6.null[:, q]), ", "),
                         wv[:esl] > mx ? @sprintf("resolved, by %.3f", wv[:esl] - mx) : "not resolved",
                         sh[:av6], sh[:esl], sh[:frz], sh[:esl] - sh[:av6],
                         isnan(fl) ? "—" : @sprintf("%.3f%s", fl, abs(sh[:esl] - sh[:av6]) > fl ? " (moved)" : " (within)")))
        end
        say("\nThe control rerun is the fixed-δ route on this branch's code with AV6's seeds and starts; ",
            "it checks the AV6 archive reproduces. The frozen arm holds the emulator's δ and S at m0_v6's ",
            "θ_ref: R4 − frozen is the part of R4's move due to θ-dependence, frozen − AV6 the part due to ",
            "the design's pooling of Monte Carlo noise (information, prereg §4.2).")
        if size(X[:ctl]) == size(X[:av6])
            dctl = maximum(abs.(X[:ctl] .- X[:av6]))
            say(@sprintf("Control against AV6's archive, max |draw difference| over every draw and parameter: %.3g", dctl),
                dctl == 0 ? " (reproduces bitwise)." : " (does not reproduce bitwise: prereg §4.4 applies).")
        else
            say("Control against AV6's archive: not compared, the draw counts differ ",
                "($(size(X[:ctl], 1)) against $(size(X[:av6], 1)); a smoke).")
        end

        # Against V7 over the 50, paired with AV6 (prereg §4.3, information).
        say("\n## Against V7 over the $R (information), paired with AV6\n")
        say("d_r = (mean − mean_V7) / sd_V7 per replicate. V7's MCSE is 1/√ESS_r.\n")
        say("| Parameter (log) | R4: mean d ± SE | AV6: mean d ± SE | paired R4 − AV6 ± SE | R4: |d| > 3 MCSE | AV6: |d| > 3 MCSE | R4: median SD ratio | AV6: median SD ratio |")
        say("|---|---|---|---|---|---|---|---|")
        for q in 1:P
            de, da = d[:esl][:, q], d[:av6][:, q]
            pr = de .- da
            say(@sprintf("| %s | %+.3f ± %.3f | %+.3f ± %.3f | %+.3f ± %.3f | %d | %d | %.2f | %.2f |", pnames[q],
                         mean(de), std(de) / sqrt(R), mean(da), std(da) / sqrt(R), mean(pr), std(pr) / sqrt(R),
                         count(abs.(de) .> 3 .* mcse[:, q]), count(abs.(da) .> 3 .* mcse[:, q]),
                         median(sdr[:esl][:, q]), median(sdr[:av6][:, q])))
        end
    end

    # Cost (sacct over jobs.tsv).
    say("\n## Cost\n")
    dj = jobs_of(out, "design"); cj = vcat((jobs_of(out, String(f)) for f in fits)...)
    dc = isempty(dj) ? nothing : sacct_cpuh(dj)
    perfit = [(f, isempty(jobs_of(out, String(f))) ? nothing : sacct_cpuh(jobs_of(out, String(f)))) for f in fits]
    secs = [sum(deserialize(chain_file(out, f, c)).seconds for c in 1:NCHAIN) / 3600 for f in fits]
    have = all(x -> x[2] !== nothing, perfit)
    cc = have ? [x[2] for x in perfit] : secs
    say("Design (jobs ", isempty(dj) ? "—" : join(dj, ", "), "): ",
        dc === nothing ? "sacct unavailable" : @sprintf("%.1f CPU-h", dc), ". ",
        @sprintf("Chains per posterior (%s): median %.2f, min %.2f, max %.2f CPU-h; total %.1f. ",
                 have ? "sacct" : "the chains' own seconds", median(cc), minimum(cc), maximum(cc), sum(cc)),
        "θ_ref and the chain starts are AV6's (not rerun). AV6's median per posterior was 6.57 CPU-h ",
        "(MAP, ensemble and chains).")
    write(joinpath(out, "summary.md"), String(take!(io)))
end

# ------------------------------------------------------------------ main

function main(args)
    stage, out = args[1], args[2]
    stage == "preflight" ? run_preflight(out) :
    stage == "design" ? run_design(out, parse(Int, args[3])) :
    stage == "fit" ? run_fit(out) :
    stage == "heldout" ? run_heldout(out) :
    stage == "check" ? run_check(out) :
    stage == "chain" ? run_chain(out, Symbol(args[3]), parse(Int, args[4])) :
    stage == "merge" ? run_merge(out) : error("unknown stage $stage")
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)

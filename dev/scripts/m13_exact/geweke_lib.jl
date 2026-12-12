# KIM-242 item 4: a Geweke joint-distribution test of the exact sampler on a
# scaled-down M13. Included by `geweke.jl` (the heavy run, on Slurm) and by
# test/test_m13_exact.jl (the light run and the frozen rule).
#
# **The test (Geweke 2004).** The joint p(θ, X, y) of the parameters, every cell's
# path and the data has θ's prior as its θ-marginal. Two simulators of it are
# compared on the first two moments of each parameter on the log scale:
# - **marginal-conditional:** M independent draws of θ from the prior the sampler
#   uses (`gibbs_setup`'s block 2 priors, block 1's priors on ln θF, σ_b's prior);
# - **successive-conditional:** R independent chains of L steps. A chain starts at
#   a prior draw of θ. Each step redraws (X, y) from p(X, y | θ), by forward
#   simulation of every cell with its path recorded, then runs one Gibbs sweep
#   (`gibbs_sweep!`: block 3 by conditional SMC from the true path, then blocks 1
#   and 2), whose θ the next step starts from. Redrawing the path with the data,
#   rather than the data given the path, is what lets θ leave its start: the
#   transcripts are observed exactly, so data given the path would pin them. Each
#   step leaves the joint invariant if, and only if as far as this test can see,
#   the sweep does, so every θ along every chain is a prior draw.
#
# **The statistic, frozen with the rule (KIM-242, Decision log 2026-12-02).** For
# parameter j and moment k ∈ {1, 2}, g = (ln θ_j)^k. Each chain's mean of g over its
# L steps is one number; the chains are independent, so the successive-conditional
# estimate is the mean of the R chain means and its standard error their SD over √R.
# The marginal-conditional estimate is the mean of g over the M prior draws, with
# SE their SD over √M. z = (SC − MC) / √(SE_SC² + SE_MC²).
#
# **The rule (frozen):** every one of the 16 (8 parameters × 2 moments) has
# |z| ≤ 3, which is a familywise level of about 5% by Bonferroni over 16
# (16 × 0.0027 = 0.043). A fail after one diagnosis pass stops the issue.
#
# **The scaling** (why this is not the production M13, and what is kept):
# - 2 cells, 2 windows (120 s), N = 8 particles, so a step costs seconds;
# - a fast walk (`GEWEKE_WALK`: 3 sites, 20 DnaA), so most cells initiate and copy
#   both genes inside 120 s and the piecewise bridges are exercised; the walk's
#   form, its k_b · DnaA · oriC_i bindings and initiation, is M13's;
# - charging at 1e-3 of the D14 constant (`GEWEKE_CHG_SCALE`), with its prior
#   centred there, so a cell fires tens of charging events rather than 13,000 in
#   120 s and k_chg's posterior is wide enough to move. The charged-tRNA pool then
#   drains through translation and its debit clamps, as M13's clamp semantics
#   allow; the exact sampler replays the clamp, so the joint is still the model's.
# Everything else is M13's: the ODE modules, decay, translation, the 1 s
# handshake, the 60 s rebuild and the bulk observation model.

using InferCell
using Random
using Statistics
using Distributions

"The fast walk of the scaled-down M13 (keywords to `DnaAOriginWalk`)."
const GEWEKE_WALK = (sites = 3, D0 = 20, k_D = 0.05, k_b = 0.01, k_u = 0.2,
                     k_f1 = 0.05, k_f2 = 0.05)
"Charging's constant, and its prior's centre, as a fraction of the D14 constant."
const GEWEKE_CHG_SCALE = 1e-3
"The frozen rule: every |z| at most this, over this many tests."
const GEWEKE_ZMAX = 3.0
const GEWEKE_NTESTS = 16

"The scaled-down M13 composition."
geweke_models() = AbstractSubModel[
    m isa TrnaChargingJump ?
        TrnaChargingJump(; k_chg = GEWEKE_CHG_SCALE * derive_k_chg_count()) : m
    for m in m13_models(; walk = GEWEKE_WALK)]

"""
    geweke_setup(; ncells = 2, windows = 2, N = 8, seed = 1, control = false) -> GibbsSetup

The chain's fixed ingredients: each cell's pristine driver under its seed, and
placeholder data of the right shape, which every step replaces. `control = true`
builds M0 instead, at the same scale: M0's sampler passed SBC (V7), so a Geweke
fail on M0 points at this harness rather than at the M13 sampler. The control is
not under the rule.
"""
function geweke_setup(; ncells::Integer = 2, windows::Integer = 2, N::Integer = 8,
                      seed::Integer = 1, control::Bool = false)
    models = control ? m0_models() : geweke_models()
    build = (; tspan) -> InferCell.build_problem(models; tspan, complete = true)
    rng = Xoshiro(seed)
    seeds = Int.(rand(rng, UInt32, ncells))
    ds = (; seeds, genes = M0_GENES, transcripts = zeros(Int, ncells, length(M0_GENES), windows),
          bulk = ones(length(M0_PANEL), windows))
    return gibbs_setup(ds; models, build, targets = control ? M0_TARGETS : M13_TARGETS, N,
                       horizon = 60.0 * windows)
end

# The setup with this step's data in place of the placeholder.
function _with_data(g::GibbsSetup, transcripts, bulk)
    vals = map(fieldnames(GibbsSetup)) do f
        f === :transcripts ? transcripts : f === :bulk ? bulk :
        f === :cap_floor ? bridge_cap(maximum(maximum, transcripts)) : getfield(g, f)
    end
    return GibbsSetup(vals...)
end

"The parameter names in the order `geweke_draw` and `geweke_theta` give them."
geweke_names(g::GibbsSetup) = vcat(g.cme, g.forwards, :sigma_b)

"""
    geweke_prior(rng, g) -> (cme, u, σ)

One draw of θ from exactly the priors the sampler's blocks use.
"""
function geweke_prior(rng::AbstractRNG, g::GibbsSetup)
    cme = [rand(rng, p) for p in g.cme_priors]
    u = [rand(rng, Normal(params(InferCell._parameter_by_name(g.models, f).prior)...))
         for f in g.forwards]
    return cme, u, rand(rng, g.sigma_prior)
end

"θ on the log scale, in `geweke_names` order."
geweke_theta(cme, u, σ) = vcat(log.(cme), u, log(σ))

"""
    geweke_data(rng, g, cme, u, σ) -> (g′, paths, latents, bases)

(X, y) from p(X, y | θ): every cell forward from its driver at θ with its path
recorded, its transcripts at each window's end, and the bulk panel observed at
the cells' mean with lognormal noise at σ, as the sampler's likelihood has it.
"""
function geweke_data(rng::AbstractRNG, g::GibbsSetup, cme, u, σ)
    bases = InferCell._gibbs_bases(g, cme, u; threads = false)
    C = length(bases)
    T = size(g.bulk, 2)
    paths = Vector{Vector{WindowEvents}}(undef, C)
    latents = Vector{Matrix{Float64}}(undef, C)
    transcripts = Vector{Matrix{Int}}(undef, C)
    for c in 1:C
        d = restore(bases[c])
        record_path!(d)
        Random.seed!(rand(rng, UInt64))        # the SSA draws from the global stream
        lat = zeros(length(g.rows), T)
        y = zeros(Int, length(g.tmap.states), T)
        for m in 1:T
            for _ in 1:g.window
                handshake_step!(d)
            end
            y[:, m] = [d.jump.u[s] for s in g.tmap.states]
            lat[:, m] = [d.ode.u[i] * d.factor + d.rounding.remainders[i] for i in g.rows]
        end
        paths[c] = window_events(recorded_path(d), T; window = g.window * d.interval)
        latents[c] = lat
        transcripts[c] = y
    end
    xbar = sum(latents) ./ C
    bulk = [exp(log(max(xbar[j, m], g.floor)) + σ * randn(rng)) for j in axes(xbar, 1),
            m in axes(xbar, 2)]
    return _with_data(g, transcripts, bulk), paths, latents, bases
end

"""
    geweke_chain(rng, g, L; joint = false) -> (draws, diagnostics)

One successive-conditional chain of `L` steps from a prior draw. `draws` is
(L + 1) × parameters on the log scale, row 1 the start. `diagnostics` counts the
windows whose transcripts' birth rate steps (a fork copies a gene inside it).
`joint` turns on KIM-265's joint move for k_b and k_chg; it is off by default, so
this is the sampler KIM-242 tested. The move's own Geweke run is
`dev/scripts/m13_exact_mix/geweke_joint.jl`.
"""
function geweke_chain(rng::AbstractRNG, g::GibbsSetup, L::Integer; joint::Bool = false)
    cme, u, σ = geweke_prior(rng, g)
    draws = zeros(L + 1, length(geweke_names(g)))
    draws[1, :] = geweke_theta(cme, u, σ)
    forked, windows = 0, 0
    for l in 1:L
        gl, paths, latents, bases = geweke_data(rng, g, cme, u, σ)
        forks = isempty(g.tmap.walk) ? Int[] : g.tmap.walk[(end - 1):end]   # the two fork steps
        for p in paths, w in p
            windows += 1
            forked += any(in(forks), w.reactions)
        end
        s = GibbsState(copy(cme), copy(u), σ, paths, latents, bases, 0,
                       Xoshiro(rand(rng, UInt64)), NamedTuple[])
        gibbs_sweep!(s, gl; threads = false, joint)
        cme, u, σ = s.cme, s.u, s.σ
        draws[l + 1, :] = geweke_theta(cme, u, σ)
    end
    return draws, (; forked, windows)
end

"""
    geweke_z(chains, prior) -> Matrix

z for each parameter (rows) and moment (columns 1 and 2), from `chains`, a vector
of the successive-conditional chains' draws (each steps × parameters, the start
row dropped), and `prior`, the marginal-conditional draws (draws × parameters).
"""
function geweke_z(chains::AbstractVector{<:AbstractMatrix}, prior::AbstractMatrix)
    P = size(prior, 2)
    z = zeros(P, 2)
    R, M = length(chains), size(prior, 1)
    for j in 1:P, k in 1:2
        means = [mean(c[:, j] .^ k) for c in chains]
        gmc = prior[:, j] .^ k
        se = sqrt(var(means) / R + var(gmc) / M)
        z[j, k] = (mean(means) - mean(gmc)) / se
    end
    return z
end

"The frozen rule on a z matrix: every |z| ≤ 3 over the 16."
function geweke_pass(z::AbstractMatrix)
    length(z) == GEWEKE_NTESTS || throw(ArgumentError(
        "the rule is frozen over $GEWEKE_NTESTS tests, got $(length(z))"))
    return all(abs.(z) .<= GEWEKE_ZMAX)
end

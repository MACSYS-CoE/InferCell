# M16 (KIM-192): posterior/prior draw loaders, probabilistic scoring rules, and
# doubling-time variance decomposition for full-cell (Syn3AModel) forward prediction.
#
# None of the functions here are exported (`docs/make.jl` enforces `checkdocs = :exports`);
# call them via `InferCell.<fn>`.

"""
    syn3a_m15_posterior_draws(chain_paths::AbstractVector{<:AbstractString}; truth = nothing) -> PosteriorDraws

Load M15 NUTS chain `.jls` files (`chain_1..4.jls`) into a [`PosteriorDraws`](@ref).

M15 stores `x = (log θ_block, log σ_b)` where the 6 block columns are named after
`SYN3A_M15_BLOCK` without a `log_` prefix. This loader verifies exact parameter column
ordering against `vcat(Symbol.(SYN3A_M15_BLOCK), :log_sigma_b)`, exponentiates to the
natural scale, and returns a `PosteriorDraws` over `Symbol.(SYN3A_M15_BLOCK)` carrying
`sigma_b = exp.(log_sigma_b)`.
"""
function syn3a_m15_posterior_draws(chain_paths::AbstractVector{<:AbstractString}; truth = nothing)
    isempty(chain_paths) && throw(ArgumentError("chain_paths must not be empty"))
    pnames = Symbol.(SYN3A_M15_BLOCK)
    expected = vcat(pnames, :log_sigma_b)

    values_parts = Matrix{Float64}[]
    sigma_b_parts = Vector{Float64}[]
    chain_parts = Vector{Int}[]
    iter_parts = Vector{Int}[]

    for (idx, path) in enumerate(chain_paths)
        obj = deserialize(path)
        (hasproperty(obj, :chain) && obj.chain isa Chains) || throw(ArgumentError(
            "$path does not hold a `.chain` MCMCChains.Chains field"))
        actual = Symbol.(Base.names(obj.chain, :parameters))
        actual == expected || throw(ArgumentError(
            "$path parameter names mismatch: expected $expected, got $actual"))

        arr = Float64.(Array(obj.chain[expected]))
        nd = size(arr, 1)
        push!(values_parts, exp.(arr[:, 1:6]))
        push!(sigma_b_parts, exp.(arr[:, 7]))
        k_id = hasproperty(obj, :k) ? Int(obj.k) : idx
        push!(chain_parts, fill(k_id, nd))
        push!(iter_parts, collect(1:nd))
    end

    truth_dict = truth === nothing ? nothing :
                 Dict{Symbol, Float64}(Symbol(k) => Float64(v) for (k, v) in pairs(truth))
    source = (; kind = :m15_nuts, paths = collect(String, chain_paths))
    return PosteriorDraws(pnames,
                          reduce(vcat, values_parts),
                          reduce(vcat, sigma_b_parts),
                          reduce(vcat, chain_parts),
                          reduce(vcat, iter_parts),
                          nothing,
                          truth_dict,
                          source)
end

"""
    syn3a_prior_draws(rng::AbstractRNG, n::Integer; scope::Symbol = :block,
                      block_names = SYN3A_M15_BLOCK,
                      prior_sd::Real = log(SYN3A_DEFAULT_PRIOR_GSD),
                      sigma_b_prior = SIGMA_MET_PRIOR) -> PosteriorDraws

Draw `n` independent prior parameter vectors on the full `Syn3AModel` multiplier scale,
either over the 6-parameter M15 block (`scope = :block`) or over all 838 named constants
(`scope = :full838`), together with `sigma_b` draws from `sigma_b_prior`.
"""
function syn3a_prior_draws(rng::AbstractRNG, n::Integer;
                           scope::Symbol = :block,
                           block_names = SYN3A_M15_BLOCK,
                           prior_sd::Real = log(SYN3A_DEFAULT_PRIOR_GSD),
                           sigma_b_prior = SIGMA_MET_PRIOR)
    n >= 1 || throw(ArgumentError("n must be at least 1, got $n"))
    scope in (:block, :full838) || throw(ArgumentError(
        "scope must be :block or :full838, got :$scope"))
    isfinite(prior_sd) && prior_sd >= 0 || throw(ArgumentError(
        "prior_sd must be finite and non-negative, got $prior_sd"))

    n_int = Int(n)
    pnames = scope === :block ? Symbol.(block_names) : Symbol.(syn3a_param_names(syn3a_model()))
    sd = Float64(prior_sd)
    values = exp.(sd .* randn(rng, n_int, length(pnames)))
    sigma_b = Float64.(rand(rng, sigma_b_prior, n_int))
    return PosteriorDraws(pnames, values, sigma_b,
                          ones(Int, n_int), collect(1:n_int),
                          nothing, nothing,
                          (; kind = :prior, scope, prior_sd = sd))
end

"""
    crps_fair(x::AbstractVector{<:Real}, y::Real) -> Float64

Finite-ensemble fair CRPS estimator (Ferro et al. 2008):

    mean(|x_i - y|) - (1 / (M(M - 1))) * sum_{i=1}^M (2i - M - 1) x_{(i)}

Filters non-finite entries from `x`; returns `NaN` if no finite draws remain or if `y` is
non-finite, and `|x[1] - y|` when `M == 1`.
"""
function crps_fair(x::AbstractVector{<:Real}, y::Real)
    isfinite(y) || return NaN
    x_fin = Float64[Float64(v) for v in x if isfinite(v)]
    M = length(x_fin)
    M == 0 && return NaN
    yf = Float64(y)
    M == 1 && return abs(x_fin[1] - yf)

    xs = sort(x_fin)
    x0 = xs[1]
    term1 = mean(abs(xi - yf) for xi in xs)
    term2 = sum((2 * i - M - 1) * (xs[i] - x0) for i in 1:M) / (M * (M - 1))
    return term1 - term2
end

"""
    crps_skill(crps_model::Real, crps_prior::Real, crps_oracle::Real = 0.0) -> Float64

CRPS skill score `(crps_prior - crps_model) / (crps_prior - crps_oracle)`. Returns `NaN`
if any input is non-finite or `crps_prior <= crps_oracle`.
"""
function crps_skill(crps_model::Real, crps_prior::Real, crps_oracle::Real = 0.0)
    (isfinite(crps_model) && isfinite(crps_prior) && isfinite(crps_oracle) &&
     crps_prior > crps_oracle) || return NaN
    return (Float64(crps_prior) - Float64(crps_model)) /
           (Float64(crps_prior) - Float64(crps_oracle))
end

"""
    interval_coverage(x::AbstractVector{<:Real}, y::Real; levels = (0.50, 0.90, 0.95))

Central equal-tailed predictive interval coverage, standardised error `z`, empirical PIT,
and finite draw count for ensemble `x` evaluated against observation `y`.
"""
function interval_coverage(x::AbstractVector{<:Real}, y::Real; levels = (0.50, 0.90, 0.95))
    lvls = collect(Float64, levels)
    x_fin = Float64[Float64(v) for v in x if isfinite(v)]
    if isempty(x_fin) || !isfinite(y)
        n_lvl = length(lvls)
        return (; levels = lvls, hits = falses(n_lvl),
                lowers = fill(NaN, n_lvl), uppers = fill(NaN, n_lvl),
                widths = fill(NaN, n_lvl), z = NaN, pit = NaN, n_finite = 0)
    end
    yf = Float64(y)
    lowers = Float64[quantile(x_fin, (1.0 - α) / 2.0) for α in lvls]
    uppers = Float64[quantile(x_fin, (1.0 + α) / 2.0) for α in lvls]
    hits = BitVector([lowers[i] <= yf <= uppers[i] for i in eachindex(lvls)])
    widths = uppers .- lowers
    s = length(x_fin) >= 2 ? std(x_fin) : NaN
    z = (isfinite(s) && s > 0.0) ? (mean(x_fin) - yf) / s : NaN
    pit = mean(<=(yf), x_fin)
    return (; levels = lvls, hits, lowers, uppers, widths, z, pit,
            n_finite = length(x_fin))
end

function _doubling_decomp_stats(mu_d::AbstractVector{Float64},
                                s2_d::AbstractVector{Float64},
                                mc_d::AbstractVector{Float64})
    sigma2_int = mean(s2_d)
    mc = mean(mc_d)
    var_mu = var(mu_d)
    v_theta_raw = var_mu - mc
    v_theta = max(0.0, v_theta_raw)
    v_total = v_theta + sigma2_int
    return (; sigma2_int, mc, var_mu, v_theta_raw, v_theta, v_total)
end

"""
    doubling_variance_decomposition(cells_by_draw::AbstractVector{<:AbstractVector{<:Real}})
    doubling_variance_decomposition(p::Prediction)

Law-of-total-variance decomposition of single-cell doubling times across parameter draws,
separating intrinsic single-cell variance `sigma2_int` from parameter variance
`v_theta = max(0, var(μ_d) - mc)` with leave-one-draw jackknife standard errors.
Draws with fewer than 2 finite cells are excluded and counted in `n_dropped`.
"""
function doubling_variance_decomposition(cells_by_draw::AbstractVector{<:AbstractVector{<:Real}})
    n_total = length(cells_by_draw)
    mu_d = Float64[]
    s2_d = Float64[]
    mc_d = Float64[]

    for draw_cells in cells_by_draw
        q_d = Float64[Float64(v) for v in draw_cells if isfinite(v)]
        n_d = length(q_d)
        n_d >= 2 || continue
        s2 = var(q_d)
        push!(mu_d, mean(q_d))
        push!(s2_d, s2)
        push!(mc_d, s2 / n_d)
    end

    n_kept = length(mu_d)
    n_dropped = n_total - n_kept
    n_kept >= 2 || throw(ArgumentError(
        "doubling_variance_decomposition requires at least 2 draws with ≥ 2 finite cells, got $n_kept"))

    st = _doubling_decomp_stats(mu_d, s2_d, mc_d)
    mc_share = st.var_mu > 0.0 ? st.mc / st.var_mu : NaN
    flagged = st.v_theta_raw < 0.0

    se_v_theta, se_sigma2_int, se_v_total = if n_kept >= 3
        jk_v_theta = Vector{Float64}(undef, n_kept)
        jk_sigma2 = Vector{Float64}(undef, n_kept)
        jk_v_total = Vector{Float64}(undef, n_kept)
        mask = trues(n_kept)
        for k in 1:n_kept
            mask[k] = false
            jk = _doubling_decomp_stats(view(mu_d, mask), view(s2_d, mask), view(mc_d, mask))
            jk_v_theta[k] = jk.v_theta
            jk_sigma2[k] = jk.sigma2_int
            jk_v_total[k] = jk.v_total
            mask[k] = true
        end
        scale = (n_kept - 1) / n_kept
        m_vt = mean(jk_v_theta)
        m_si = mean(jk_sigma2)
        m_vtot = mean(jk_v_total)
        (sqrt(scale * sum((v - m_vt)^2 for v in jk_v_theta)),
         sqrt(scale * sum((v - m_si)^2 for v in jk_sigma2)),
         sqrt(scale * sum((v - m_vtot)^2 for v in jk_v_total)))
    else
        (NaN, NaN, NaN)
    end

    return (; n_total, n_kept, n_dropped,
            st.sigma2_int, st.mc, st.var_mu, st.v_theta_raw, st.v_theta, st.v_total,
            mc_share, flagged, se_v_theta, se_sigma2_int, se_v_total)
end

function doubling_variance_decomposition(p::Prediction)
    cells_by_draw = [Float64[c.q for cs in p.cells[d, :] for c in cs if isfinite(c.q)]
                     for d in 1:size(p.cells, 1)]
    return doubling_variance_decomposition(cells_by_draw)
end

"""
    variance_reduction_factor(prior_decomp, post_decomp) -> NamedTuple

Compute parameter variance reduction factor `vrf_theta`, total variance reduction factor
`vrf_total`, and prior-to-posterior parameter variance ratio `ratio_v` from two outputs of
[`doubling_variance_decomposition`](@ref).
"""
function variance_reduction_factor(prior_decomp, post_decomp)
    vrf_theta = prior_decomp.v_theta > 0 ? 1.0 - post_decomp.v_theta / prior_decomp.v_theta : NaN
    vrf_total = prior_decomp.v_total > 0 ? 1.0 - post_decomp.v_total / prior_decomp.v_total : NaN
    ratio_v = post_decomp.v_theta > 0 ? prior_decomp.v_theta / post_decomp.v_theta :
              (prior_decomp.v_theta == 0 ? NaN : Inf)
    return (; vrf_theta, vrf_total, ratio_v)
end

# Targeted mixed-route inference on the full JCVI-syn3A cell (M15, KIM-307):
# route R1 (product-of-means whole-cell mean field + exact 60 s birth-death transcript
# factor + bulk lognormal/delta-method factor with optional KIM-225 Jensen rate-ratio
# correction), differentiated by KIM-234's segment adjoint and sampled by NUTS.
#
# Parameterisation:
#   x = (log θ_1, ..., log θ_B, log σ_b)
# where θ_b is the multiplier on the b-th named constant in `block_names` (relative to its
# published value, so x_b = 0 is the published value), and every constant outside the block
# stays at multiplier 1.
#
# Why a closed-form constant-rate birth-death factor for the full cell:
#   In the native full-cell engine (`engine/cell.jl`, `_syn3a_run_cell!`), CME rate
#   constants are rebuilt once at the start of each 60 s minute and held constant for the
#   entire 60 s minute (unlike Core A', which rebuilt at 60m - 1 s). Under constant birth
#   rate b and per-transcript death rate μ over τ = 60 s, the transition from `a` to `y`
#   transcripts is the exact Binomial(a, exp(-μτ)) * Poisson((b/μ)(1 - exp(-μτ)))
#   convolution. Evaluating it in log-space over collapsed (a, y, count) sufficient
#   statistics is exact (no truncation cap, no uniformisation) and takes milliseconds across
#   all 455 genes × 50 cells × 52 minutes.
#
# Chain rule through `syn3a_mean_field_vjp`:
#   For minute s (t ∈ [60(s-1), 60s]) and gene g:
#     k_tx = seg.mn.k[tx_rx[g]],  μ = seg.mn.k[deg_rx[g]]
#     G_bar = 0.5 * (G(t_{s-1}) + G(t_s))
#     b = R[g, s] * k_tx * G_bar
#   Passing ∂ℓ/∂k_tx = (∂ℓ/∂b) * R * G_bar and ∂ℓ/∂μ into `extra[s]`, plus the G_bar
#   cotangents 0.5 * (∂ℓ/∂b) * R * k_tx into `jumps[s]` (and `jumps[s-1]` for s ≥ 2),
#   pulls the entire transcript factor gradient (pools, volume, RNAP, rnaPolKcat, mRNA_deg,
#   gene dosage, and indirect metabolic couplings) through one segment-adjoint pass.

"KIM-186's 6-parameter doubling-time block (3 modules, 75.5% of parameter variance)."
const SYN3A_M15_BLOCK = [
    "translation_rate_restart.py:riboKcat",
    "MinCell_restart.py:kcat",
    "MinCell_restart.py:rnaPolKcat",
    "CHOLt.Const1",
    "FAt.Const1",
    "FBA.kcatF",
]

"M15 bulk panel (17 pools): `SYN3A_PANEL` plus `M_chsterol_c` and `M_fa_c` (PR #248)."
const SYN3A_M15_PANEL = vcat(SYN3A_PANEL, [:M_chsterol_c, :M_fa_c])

"M12's default full-cell prior geometric SD (KIM-58 / KIM-186)."
const SYN3A_DEFAULT_PRIOR_GSD = 1.3

# ---------------------------------------------------------------------------------------
# Exact closed-form constant-rate birth-death transition probability & gradient

struct _Syn3ABDTag end

function _syn3a_logfact_table(nmax::Int)
    tbl = zeros(Float64, max(nmax, 1) + 1)
    for k in 1:max(nmax, 1)
        tbl[k + 1] = tbl[k] + log(Float64(k))
    end
    return tbl
end

# Smooth φ(z) = (1 - exp(-z)) / z for z ≥ 0, avoiding 0/0 cancellation near z = 0.
@inline function _syn3a_phi1(z)
    zp = _primal(z)
    if zp < 1e-5
        return 1 - z * (0.5 - z * (1 / 6 - z / 24))
    end
    return -expm1(-z) / z
end

"""
    _syn3a_bd_logp(a, y, b, μ, τ, logfact) -> Real

Exact log transition probability `log P(Y(τ) = y | Y(0) = a)` for a linear birth-death
chain with constant birth rate `b ≥ 0` and per-transcript death rate `μ > 0` over `[0, τ]`.
Works for Float64 and `ForwardDiff.Dual` arguments.
"""
function _syn3a_bd_logp(a::Int, y::Int, b, μ, τ::Float64, logfact::Vector{Float64})
    T = float(promote_type(typeof(b), typeof(μ)))
    bp, μp = _primal(b), _primal(μ)
    (isfinite(bp) && isfinite(μp) && bp >= 0 && μp > 0) || return T(-Inf)
    z = μ * τ
    λ = b * τ * _syn3a_phi1(z)
    if a == 0
        if bp == 0
            return y == 0 ? zero(T) : T(-Inf)
        end
        return y * log(λ) - λ - logfact[y + 1]
    end
    logq = -z
    logp = log(-expm1(-z))
    if bp == 0
        y > a && return T(-Inf)
        return (logfact[a + 1] - logfact[y + 1] - logfact[a - y + 1]) +
               y * logq + (a - y) * logp
    end
    logλ = log(λ)
    smax = min(a, y)
    # First pass: find primal maximum term for stable log-sum-exp.
    mmax = -Inf
    @inbounds for s in 0:smax
        lt = (logfact[a + 1] - logfact[s + 1] - logfact[a - s + 1]) +
             s * _primal(logq) + (a - s) * _primal(logp) +
             (y - s) * _primal(logλ) - _primal(λ) - logfact[y - s + 1]
        lt > mmax && (mmax = lt)
    end
    isfinite(mmax) || return T(-Inf)
    acc = zero(T)
    @inbounds for s in 0:smax
        lt = (logfact[a + 1] - logfact[s + 1] - logfact[a - s + 1]) +
             s * logq + (a - s) * logp +
             (y - s) * logλ - λ - logfact[y - s + 1]
        acc += exp(lt - mmax)
    end
    return mmax + log(acc)
end

# Sum over collapsed (a, y, count) pairs for one (gene, minute): value and exact (db, dμ).
function _syn3a_bd_pairs_val_grad(pairs::Vector{Tuple{Int, Int, Int}}, b::Float64, μ::Float64,
                                  τ::Float64, logfact::Vector{Float64})
    isempty(pairs) && return (0.0, 0.0, 0.0)
    D = ForwardDiff.Dual{_Syn3ABDTag, Float64, 2}
    bd = D(b, ForwardDiff.Partials((1.0, 0.0)))
    μd = D(μ, ForwardDiff.Partials((0.0, 1.0)))
    val = 0.0
    db = 0.0
    dμ = 0.0
    @inbounds for (a, y, cnt) in pairs
        lp = _syn3a_bd_logp(a, y, bd, μd, τ, logfact)
        vp = ForwardDiff.value(lp)
        isfinite(vp) || return (-Inf, 0.0, 0.0)
        p = ForwardDiff.partials(lp)
        c = Float64(cnt)
        val += c * vp
        db += c * p[1]
        dμ += c * p[2]
    end
    return (val, db, dμ)
end

function _syn3a_bd_pairs_val(pairs::Vector{Tuple{Int, Int, Int}}, b::Float64, μ::Float64,
                             τ::Float64, logfact::Vector{Float64})
    isempty(pairs) && return 0.0
    val = 0.0
    @inbounds for (a, y, cnt) in pairs
        lp = _syn3a_bd_logp(a, y, b, μ, τ, logfact)
        isfinite(lp) || return -Inf
        val += cnt * lp
    end
    return val
end

# ---------------------------------------------------------------------------------------
# Gene-to-reaction mapping on Syn3AModel

function _syn3a_tx_deg_mapping(m::Syn3AModel, genes::Vector{Symbol})
    blocks = syn3a_blocks(m)
    tx_blk = only(b for b in blocks if b.name === :transcription)
    deg_blk = only(b for b in blocks if b.name === :mrna_degradation)
    tx_map = Dict{Symbol, Int}()
    for j in tx_blk.cme_reactions
        for e in m.ptr[j]:(m.ptr[j + 1] - 1)
            mt = match(r"^M_RNA_(.*)_c$", m.names[m.row[e]])
            if mt !== nothing && m.coef[e] > 0
                tx_map[Symbol(mt.captures[1])] = j
            end
        end
    end
    deg_map = Dict{Symbol, Int}()
    for j in deg_blk.cme_reactions
        mt = match(r"^M_RNA_(.*)_c$", m.names[m.ra[j]])
        if mt !== nothing
            deg_map[Symbol(mt.captures[1])] = j
        end
    end
    tx_rx = Int[]
    tx_gene_state = Int[]
    deg_rx = Int[]
    for g in genes
        haskey(tx_map, g) || error("no transcription reaction found for gene $g")
        haskey(deg_map, g) || error("no mRNA degradation reaction found for gene $g")
        jtx = tx_map[g]
        jdeg = deg_map[g]
        m.rb[jtx] == 0 || error("transcription reaction $jtx for $g is not first-order in gene state")
        m.rb[jdeg] == 0 || error("degradation reaction $jdeg for $g is not first-order in mRNA")
        push!(tx_rx, jtx)
        push!(tx_gene_state, m.ra[jtx])
        push!(deg_rx, jdeg)
    end
    return (tx_rx = tx_rx, tx_gene_state = tx_gene_state, deg_rx = deg_rx)
end

# Collapse (ncells × ngenes × M) transcript counts into unique (a, y, count) pairs per (g, m).
function _syn3a_collapse_transcripts(transcripts::Array{Int, 3}, y0::Union{Nothing, AbstractMatrix{<:Integer}})
    ncells, G, M = size(transcripts)
    tx_start = y0 === nothing ? 2 : 1
    if y0 !== nothing
        size(y0) == (ncells, G) || throw(DimensionMismatch("y0 is $(size(y0)), expected ($ncells, $G)"))
    end
    pairs = Matrix{Vector{Tuple{Int, Int, Int}}}(undef, G, M)
    max_cnt = 0
    for g in 1:G
        for m in 1:M
            if m < tx_start
                pairs[g, m] = Tuple{Int, Int, Int}[]
                continue
            end
            counts = Dict{Tuple{Int, Int}, Int}()
            for c in 1:ncells
                a = m == 1 ? Int(y0[c, g]) : transcripts[c, g, m - 1]
                y = transcripts[c, g, m]
                a > max_cnt && (max_cnt = a)
                y > max_cnt && (max_cnt = y)
                counts[(a, y)] = get(counts, (a, y), 0) + 1
            end
            vec_p = [(a, y, cnt) for ((a, y), cnt) in counts]
            sort!(vec_p)
            pairs[g, m] = vec_p
        end
    end
    return pairs, tx_start, max_cnt
end

# ---------------------------------------------------------------------------------------
# Syn3AMixedSetup

"""
    Syn3AMixedSetup

Fixed ingredients for targeted mixed-route inference (route R1) on the full JCVI-syn3A
model: the `Syn3AModel` and `Syn3AMeanField`, the inferred parameter block and its
segment-adjoint setup, the collapsed single-cell transcript sufficient statistics, the
bulk log-record with `(δ, S)` and optional KIM-225 Jensen rate-ratio `R(θ_ref)`, priors,
and solver tolerances. Build with [`syn3a_mixed_setup`](@ref).
"""
struct Syn3AMixedSetup{MF <: AbstractSyn3AMeanField, A}
    model::Syn3AModel
    mf::MF
    block_names::Vector{String}
    block::Vector{Int}
    adj_setup::A
    M::Int
    horizon::Float64
    panel::Vector{Symbol}
    panel_rows::Vector{Int}
    genes::Vector{Symbol}
    tx_rx::Vector{Int}
    tx_gene_state::Vector{Int}
    deg_rx::Vector{Int}
    tx_pairs::Matrix{Vector{Tuple{Int, Int, Int}}}
    tx_start::Int
    logfact::Vector{Float64}
    logz::Vector{Float64}
    delta::Vector{Float64}
    S::Matrix{Float64}
    S_vecs::Matrix{Float64}
    S_vals::Vector{Float64}
    rate_ratio::Matrix{Float64}
    floor::Float64
    prior_mu::Vector{Float64}
    prior_sd::Vector{Float64}
    sigma_prior::Normal{Float64}
    abstol::Float64
    reltol::Float64
    jac::Symbol
    maxiters::Int
    box_sd::Float64
    streams::Vector{Symbol}
    tx_mode::Symbol
    p_cap::Float64
    tx_obs_minutes::Vector{Int}
    bulk_obs_minutes::Vector{Int}
    tx_marg_counts::Matrix{Vector{Tuple{Int, Int}}}
    y0_weights::Vector{Vector{Tuple{Int, Float64}}}
end

function _syn3a_resolve_obs_minutes(obs, M::Int, default_mins::Vector{Int}, what::AbstractString)
    obs === nothing && return default_mins
    mins = Int[Int(m) for m in obs]
    (!isempty(mins) && allunique(mins) && issorted(mins) && all(m -> 1 <= m <= M, mins)) ||
        throw(ArgumentError("$what must be a non-empty sorted unique subset of 1:$M, got $mins"))
    return mins
end

function _syn3a_resolve_y0_weights(model::Syn3AModel, genes::Vector{Symbol}, ncells::Int,
                                    y0, y0_weights)
    G = length(genes)
    if y0_weights !== nothing
        length(y0_weights) == G ||
            throw(DimensionMismatch("y0_weights has length $(length(y0_weights)), expected $G"))
        out = Vector{Vector{Tuple{Int, Float64}}}(undef, G)
        for g in 1:G
            wg = y0_weights[g]
            !isempty(wg) || throw(ArgumentError("y0_weights[$g] must not be empty"))
            parsed = Tuple{Int, Float64}[]
            wsum = 0.0
            for (a, w) in wg
                ai = Int(a)
                wf = Float64(w)
                ai >= 0 || throw(ArgumentError("y0_weights[$g] count must be >= 0, got $ai"))
                (isfinite(wf) && wf > 0.0) ||
                    throw(ArgumentError("y0_weights[$g] weight must be finite and > 0, got $wf"))
                push!(parsed, (ai, wf))
                wsum += wf
            end
            isapprox(wsum, 1.0; atol = 1e-8) ||
                throw(ArgumentError("y0_weights[$g] weights must sum to 1, got $wsum"))
            sort!(parsed; by = first)
            out[g] = parsed
        end
        return out
    elseif y0 !== nothing
        if y0 isa AbstractVector{<:Integer}
            length(y0) == G || throw(DimensionMismatch("y0 is $(length(y0)), expected $G"))
            all(>=(0), y0) || throw(ArgumentError("y0 counts must be non-negative"))
            return [Tuple{Int, Float64}[(Int(y0[g]), 1.0)] for g in 1:G]
        elseif y0 isa AbstractMatrix{<:Integer}
            size(y0) == (ncells, G) ||
                throw(DimensionMismatch("y0 is $(size(y0)), expected ($ncells, $G)"))
            all(>=(0), y0) || throw(ArgumentError("y0 counts must be non-negative"))
            out = Vector{Vector{Tuple{Int, Float64}}}(undef, G)
            inv_n = 1.0 / Float64(ncells)
            for g in 1:G
                counts = Dict{Int, Int}()
                for c in 1:ncells
                    a = Int(y0[c, g])
                    counts[a] = get(counts, a, 0) + 1
                end
                if length(counts) == 1
                    a0 = first(keys(counts))
                    out[g] = Tuple{Int, Float64}[(a0, 1.0)]
                else
                    vec_w = Tuple{Int, Float64}[(a, cnt * inv_n) for (a, cnt) in counts]
                    sort!(vec_w; by = first)
                    out[g] = vec_w
                end
            end
            return out
        else
            throw(ArgumentError("y0 must be an Integer Vector or Matrix, got $(typeof(y0))"))
        end
    else
        return syn3a_procid_y0_weights(model, genes)
    end
end

"""
    syn3a_mixed_setup(ds; model = syn3a_model(),
                      mf = build_syn3a_mean_field(model; dntp_throttle_K = SYN3A_DNTP_THROTTLE_K),
                      block_names = SYN3A_M15_BLOCK,
                      prior_mu = zeros(length(block_names)),
                      prior_sd = fill(log(SYN3A_DEFAULT_PRIOR_GSD), length(block_names)),
                      sigma_prior = SIGMA_MET_PRIOR,
                      delta = nothing, S = nothing, rate_ratio = nothing,
                      y0 = nothing, floor = 1.0,
                      abstol = 1e-6, reltol = 1e-8, jac = :colour,
                      maxiters = 10^5, box_sd = 6.0, streams = (:tx, :bulk),
                      panel = collect(Symbol, ds.panel),
                      tx_mode = :transition, p_cap = 1.0,
                      obs_minutes = nothing, tx_obs_minutes = obs_minutes,
                      bulk_obs_minutes = obs_minutes, y0_weights = nothing) -> Syn3AMixedSetup

Build a [`Syn3AMixedSetup`](@ref) from a full-cell dataset `ds` returned by
`simulate(syn3a_model(), θ; design, seed)`.

By default `tx_mode = :transition` and `y0 = nothing`, so the transcript factor conditions
on each cell's observed minute-1 counts (`t = 60 s`) and scores transitions `m = 2 … M`
without peeking at unobserved `t = 0` initial counts. Passing `y0` (`ncells × ngenes`)
includes the `0 → 60 s` transition as well. Setting `tx_mode = :marginal` scores
destructive snapshot scRNA-seq using the exact multi-minute Binomial–Poisson marginal
distribution with capture thinning `p_cap ∈ (0, 1]` and initial-count distribution
`y0_weights` (defaulting to the 1,000-procid empirical distribution).
"""
function syn3a_mixed_setup(ds; model::Syn3AModel = syn3a_model(),
                           mf::AbstractSyn3AMeanField = build_syn3a_mean_field(model; dntp_throttle_K = SYN3A_DNTP_THROTTLE_K),
                           block_names::AbstractVector{<:AbstractString} = SYN3A_M15_BLOCK,
                           prior_mu::AbstractVector{<:Real} = zeros(length(block_names)),
                           prior_sd::AbstractVector{<:Real} = fill(log(SYN3A_DEFAULT_PRIOR_GSD), length(block_names)),
                           sigma_prior::LogNormal = SIGMA_MET_PRIOR,
                           delta = nothing, S = nothing, rate_ratio = nothing,
                           y0 = nothing, floor::Real = 1.0,
                           abstol::Real = 1e-6, reltol::Real = 1e-8, jac::Symbol = :colour,
                           maxiters::Integer = 10^5, box_sd::Real = 6.0,
                           streams = MIXED_STREAMS,
                           panel = collect(Symbol, ds.panel),
                           tx_mode::Symbol = :transition,
                           p_cap::Real = 1.0,
                           obs_minutes = nothing,
                           tx_obs_minutes = obs_minutes,
                           bulk_obs_minutes = obs_minutes,
                           y0_weights = nothing)
    st = collect(Symbol, streams)
    !isempty(st) && allunique(st) && all(in(MIXED_STREAMS), st) ||
        throw(ArgumentError("streams must be distinct entries of $MIXED_STREAMS, got $(Tuple(st))"))
    tx_mode in (:transition, :marginal) ||
        throw(ArgumentError("tx_mode must be :transition or :marginal, got :$tx_mode"))
    p_cap_f = Float64(p_cap)
    (isfinite(p_cap_f) && 0.0 < p_cap_f <= 1.0) ||
        throw(ArgumentError("p_cap must lie in (0, 1], got $p_cap"))
    if tx_mode === :transition && p_cap_f != 1.0
        throw(ArgumentError("capture thinning p_cap != 1.0 is only supported with tx_mode = :marginal"))
    end

    bnames = String[String(s) for s in block_names]
    B = length(bnames)
    length(prior_mu) == B && length(prior_sd) == B ||
        throw(DimensionMismatch("prior_mu and prior_sd must have length $B"))
    all(>(0), prior_sd) || throw(ArgumentError("prior_sd entries must be positive"))
    blk = syn3a_block(bnames; m = model)

    times = Float64.(ds.times)
    M = length(times)
    times == SYN3A_MINUTE_S .* (1:M) ||
        throw(ArgumentError("ds.times must be whole minutes 60, 120, ..., $(60M)"))
    horizon = times[end]

    ds_panel = collect(Symbol, ds.panel)
    size(ds.bulk) == (length(ds_panel), M) ||
        throw(DimensionMismatch("ds.bulk is $(size(ds.bulk)), expected ($(length(ds_panel)), $M)"))
    panel_syms = collect(Symbol, panel)
    !isempty(panel_syms) && allunique(panel_syms) ||
        throw(ArgumentError("panel must be non-empty with unique species, got $(panel_syms)"))
    ds_panel_idx = Dict(p => i for (i, p) in enumerate(ds_panel))
    panel_ds_rows = map(panel_syms) do p
        get(ds_panel_idx, p, 0)
    end
    all(>(0), panel_ds_rows) ||
        throw(ArgumentError("panel species $(setdiff(panel_syms, ds_panel)) not found in ds.panel"))

    name_to_idx = Dict(s => i for (i, s) in enumerate(model.names))
    panel_rows = map(panel_syms) do p
        get(name_to_idx, String(p), 0)
    end
    all(>(0), panel_rows) || throw(ArgumentError("unknown panel species in $(panel_syms)"))

    tx_start = (tx_mode === :marginal || y0 !== nothing) ? 1 : 2
    bulk_obs_vec = _syn3a_resolve_obs_minutes(bulk_obs_minutes, M, collect(1:M), "bulk_obs_minutes")
    tx_obs_vec = _syn3a_resolve_obs_minutes(tx_obs_minutes, M, collect(tx_start:M), "tx_obs_minutes")
    if tx_mode === :transition && tx_obs_vec != collect(tx_start:M)
        throw(ArgumentError("tx_mode = :transition requires tx_obs_minutes == $(tx_start):$(M), got $tx_obs_vec"))
    end

    genes = collect(Symbol, ds.genes)
    adj_setup = _syn3a_setup_mf(mf, blk, bnames, panel_syms, genes, M, horizon, Float64(floor))
    tx_map = _syn3a_tx_deg_mapping(model, genes)
    tr_arr = Array{Int, 3}(ds.transcripts)
    ncells = size(tr_arr, 1)
    if tx_mode === :marginal
        tx_pairs = Matrix{Vector{Tuple{Int, Int, Int}}}(undef, 0, 0)
        tx_marg_counts, max_y = _syn3a_collapse_marginal_transcripts(tr_arr, tx_obs_vec)
        y0_w = _syn3a_resolve_y0_weights(model, genes, ncells, y0, y0_weights)
        max_a = maximum((maximum(first, w; init = 0) for w in y0_w); init = 0)
        logfact = _syn3a_logfact_table(max(max_y, max_a, 64) + 16)
    else
        tx_pairs, _, max_cnt = _syn3a_collapse_transcripts(tr_arr, y0)
        tx_marg_counts = Matrix{Vector{Tuple{Int, Int}}}(undef, 0, 0)
        y0_w = Vector{Tuple{Int, Float64}}[]
        logfact = _syn3a_logfact_table(max(max_cnt, 64) + 16)
    end

    bulk_sub = Float64.(ds.bulk[panel_ds_rows, bulk_obs_vec])
    n_bulk = length(panel_syms) * length(bulk_obs_vec)
    δ = delta === nothing ? zeros(Float64, n_bulk) : Float64.(vec(delta))
    Σ = S === nothing ? zeros(Float64, n_bulk, n_bulk) : Matrix{Float64}(S)
    length(δ) == n_bulk && size(Σ) == (n_bulk, n_bulk) ||
        throw(DimensionMismatch("delta/S must have size $n_bulk, got $(length(δ)) / $(size(Σ))"))
    S_eig = iszero(Σ) ? (vectors = Matrix{Float64}(I, 0, 0), values = Float64[]) :
                        eigen(Symmetric(Σ))

    G = length(genes)
    R = rate_ratio === nothing ? ones(Float64, G, M) : Matrix{Float64}(rate_ratio)
    size(R) == (G, M) || throw(DimensionMismatch("rate_ratio must be ($G, $M), got $(size(R))"))
    all(r -> isfinite(r) && r > 0, R) ||
        throw(ArgumentError("rate_ratio entries must be finite and positive"))

    return Syn3AMixedSetup(model, mf, bnames, blk, adj_setup, M, horizon, panel_syms, panel_rows,
                           genes, tx_map.tx_rx, tx_map.tx_gene_state, tx_map.deg_rx,
                           tx_pairs, tx_start, logfact, vec(log.(bulk_sub)),
                           δ, Σ, S_eig.vectors, S_eig.values, R, Float64(floor),
                           Float64.(collect(prior_mu)), Float64.(collect(prior_sd)),
                           Normal(Float64.(params(sigma_prior))...),
                           Float64(abstol), Float64(reltol), jac, Int(maxiters),
                           Float64(box_sd), st, tx_mode, p_cap_f,
                           tx_obs_vec, bulk_obs_vec, tx_marg_counts, y0_w)
end

"""
    syn3a_with_reference(s, delta, S; rate_ratio = nothing) -> Syn3AMixedSetup

Return a copy of `s` with bulk reference offset `delta` and covariance `S`, and optionally
the KIM-225 Jensen transcript rate-ratio matrix `rate_ratio` (`G × M`).
"""
function syn3a_with_reference(s::Syn3AMixedSetup, delta, S; rate_ratio = nothing)
    δ = Float64.(vec(delta))
    Σ = Matrix{Float64}(S)
    length(δ) == length(s.delta) && size(Σ) == size(s.S) ||
        throw(DimensionMismatch("delta/S size mismatch with setup"))
    S_eig = iszero(Σ) ? (vectors = Matrix{Float64}(I, 0, 0), values = Float64[]) :
                        eigen(Symmetric(Σ))
    R = rate_ratio === nothing ? s.rate_ratio : Matrix{Float64}(rate_ratio)
    size(R) == size(s.rate_ratio) ||
        throw(DimensionMismatch("rate_ratio size mismatch: got $(size(R)), expected $(size(s.rate_ratio))"))
    all(r -> isfinite(r) && r > 0, R) ||
        throw(ArgumentError("rate_ratio entries must be finite and positive"))
    return Syn3AMixedSetup(s.model, s.mf, s.block_names, s.block, s.adj_setup, s.M, s.horizon,
                           s.panel, s.panel_rows, s.genes, s.tx_rx, s.tx_gene_state, s.deg_rx,
                           s.tx_pairs, s.tx_start, s.logfact, s.logz, δ, Σ,
                           S_eig.vectors, S_eig.values, R, s.floor,
                           s.prior_mu, s.prior_sd, s.sigma_prior, s.abstol, s.reltol, s.jac,
                           s.maxiters, s.box_sd, s.streams, s.tx_mode, s.p_cap,
                           s.tx_obs_minutes, s.bulk_obs_minutes, s.tx_marg_counts, s.y0_weights)
end

"""
    syn3a_with_streams(s, streams) -> Syn3AMixedSetup

Return a copy of `s` scoring only `streams` (a subset of `(:tx, :bulk)`).
"""
function syn3a_with_streams(s::Syn3AMixedSetup, streams)
    st = collect(Symbol, streams)
    !isempty(st) && allunique(st) && all(in(MIXED_STREAMS), st) ||
        throw(ArgumentError("streams must be distinct entries of $MIXED_STREAMS"))
    return Syn3AMixedSetup(s.model, s.mf, s.block_names, s.block, s.adj_setup, s.M, s.horizon,
                           s.panel, s.panel_rows, s.genes, s.tx_rx, s.tx_gene_state, s.deg_rx,
                           s.tx_pairs, s.tx_start, s.logfact, s.logz, s.delta, s.S,
                           s.S_vecs, s.S_vals, s.rate_ratio,
                           s.floor, s.prior_mu, s.prior_sd, s.sigma_prior, s.abstol, s.reltol,
                           s.jac, s.maxiters, s.box_sd, st, s.tx_mode, s.p_cap,
                           s.tx_obs_minutes, s.bulk_obs_minutes, s.tx_marg_counts, s.y0_weights)
end

syn3a_mixed_parameter_names(s::Syn3AMixedSetup) = vcat(Symbol.(s.block_names), :log_sigma_b)
syn3a_mixed_prior_median(s::Syn3AMixedSetup) = vcat(s.prior_mu, s.sigma_prior.μ)
syn3a_mixed_prior_sd(s::Syn3AMixedSetup) = vcat(s.prior_sd, s.sigma_prior.σ)

function syn3a_mixed_box(s::Syn3AMixedSetup)
    mu = syn3a_mixed_prior_median(s)
    sd = syn3a_mixed_prior_sd(s)
    return (mu .- s.box_sd .* sd, mu .+ s.box_sd .* sd)
end

function syn3a_mixed_theta(s::Syn3AMixedSetup, x::AbstractVector)
    B = length(s.block)
    length(x) == B + 1 || throw(DimensionMismatch("x has length $(length(x)), expected $(B + 1)"))
    T = float(eltype(x))
    θ = ones(T, _syn3a_nparams(s.model))
    @inbounds for b in 1:B
        θ[s.block[b]] = exp(x[b])
    end
    return θ
end

syn3a_mixed_theta_pairs(s::Syn3AMixedSetup, x::AbstractVector) =
    Pair{String, Float64}[s.block_names[b] => exp(Float64(x[b])) for b in eachindex(s.block_names)]

# ---------------------------------------------------------------------------------------
# Log-prior, log-likelihood, and exact segment-adjoint gradient

function syn3a_mixed_log_prior(s::Syn3AMixedSetup, x::AbstractVector)
    B = length(s.block)
    lp = zero(float(eltype(x)))
    @inbounds for b in 1:B
        lp += logpdf(Normal(s.prior_mu[b], s.prior_sd[b]), x[b])
    end
    lp += logpdf(s.sigma_prior, x[B + 1])
    return lp
end

function _syn3a_log_prior_and_grad(s::Syn3AMixedSetup, x::AbstractVector{Float64})
    B = length(s.block)
    g = zeros(Float64, B + 1)
    lp = 0.0
    @inbounds for b in 1:B
        μ, sd = s.prior_mu[b], s.prior_sd[b]
        lp += logpdf(Normal(μ, sd), x[b])
        g[b] = -(x[b] - μ) / (sd * sd)
    end
    μs, sds = s.sigma_prior.μ, s.sigma_prior.σ
    lp += logpdf(s.sigma_prior, x[B + 1])
    g[B + 1] = -(x[B + 1] - μs) / (sds * sds)
    return lp, g
end

function _syn3a_in_box(s::Syn3AMixedSetup, x::AbstractVector)
    lo, hi = syn3a_mixed_box(s)
    @inbounds for i in eachindex(lo)
        xi = _primal(x[i])
        (isfinite(xi) && lo[i] <= xi <= hi[i]) || return false
    end
    return true
end

# Mean-field bulk vector m(θ) = log max(x_panel, floor), pools fastest.
function _syn3a_mean_field_log_bulk(s::Syn3AMixedSetup, saves::AbstractVector)
    P = length(s.panel_rows)
    K = length(s.bulk_obs_minutes)
    T = eltype(first(saves))
    out = Vector{T}(undef, P * K)
    fl = T(s.floor)
    @inbounds for (k, m_idx) in enumerate(s.bulk_obs_minutes)
        u = saves[m_idx]
        base = (k - 1) * P
        for q in 1:P
            out[base + q] = log(max(u[s.panel_rows[q]], fl))
        end
    end
    return out
end

function _syn3a_bulk_loglik(s::Syn3AMixedSetup, m_vec::AbstractVector, σ::Real)
    r = s.logz .- m_vec .- s.delta
    n = length(r)
    σ2 = σ * σ
    if isempty(s.S_vals)
        σ2 > 0 || return oftype(float(σ), -Inf)
        return -(dot(r, r) / σ2 + n * log(σ2) + n * log(2π)) / 2
    end
    q = transpose(s.S_vecs) * r
    quad = zero(float(σ))
    ldet = zero(float(σ))
    @inbounds for i in 1:n
        di = s.S_vals[i] + σ2
        di > 0 || return oftype(float(σ), -Inf)
        quad += (q[i] * q[i]) / di
        ldet += log(di)
    end
    return -(quad + ldet + n * log(2π)) / 2
end

function _syn3a_bulk_loglik_and_grad(s::Syn3AMixedSetup, m_vec::Vector{Float64}, σ::Float64)
    r = s.logz .- m_vec .- s.delta
    n = length(r)
    σ2 = σ * σ
    if isempty(s.S_vals)
        σ2 > 0 || return (-Inf, Float64[], 0.0)
        inv_σ2 = 1.0 / σ2
        v = r .* inv_σ2
        ll = -(dot(r, v) + n * log(σ2) + n * log(2π)) / 2
        g_logσ = σ2 * (dot(v, v) - n * inv_σ2)
        return (ll, v, g_logσ)
    end
    q = transpose(s.S_vecs) * r
    w = Vector{Float64}(undef, n)
    quad = 0.0
    ldet = 0.0
    tr_inv = 0.0
    w2 = 0.0
    @inbounds for i in 1:n
        di = s.S_vals[i] + σ2
        di > 0 || return (-Inf, Float64[], 0.0)
        inv_di = 1.0 / di
        qi = q[i]
        wi = qi * inv_di
        w[i] = wi
        quad += qi * wi
        ldet += log(di)
        tr_inv += inv_di
        w2 += wi * wi
    end
    v = s.S_vecs * w
    ll = -(quad + ldet + n * log(2π)) / 2
    g_logσ = σ2 * (w2 - tr_inv)
    return (ll, v, g_logσ)
end

# Transcript log-likelihood (and optional exact ∂/∂b, ∂/∂μ) over collapsed pairs.
# Summed in deterministic gene order.
function _syn3a_tx_eval(s::Syn3AMixedSetup, fwd::Syn3AForward; grad::Bool)
    G = length(s.genes)
    M = s.M
    τ = SYN3A_MINUTE_S
    vals = zeros(Float64, G)
    db = grad ? zeros(Float64, G, M) : Matrix{Float64}(undef, 0, 0)
    dμ = grad ? zeros(Float64, G, M) : Matrix{Float64}(undef, 0, 0)
    segs = fwd.segs
    saves = fwd.saves
    for g in 1:G
        jtx = s.tx_rx[g]
        jdeg = s.deg_rx[g]
        ig = s.tx_gene_state[g]
        vg = 0.0
        for i in s.tx_start:M
            mn = segs[i].mn
            k_tx = mn.k[jtx]
            μ = mn.k[jdeg]
            G_bar = 0.5 * (segs[i].xm[ig] + saves[i][ig])
            b = s.rate_ratio[g, i] * k_tx * G_bar
            if grad
                v, gb, gμ = _syn3a_bd_pairs_val_grad(s.tx_pairs[g, i], b, μ, τ, s.logfact)
                if !isfinite(v)
                    vg = -Inf
                    break
                end
                vg += v
                db[g, i] = gb
                dμ[g, i] = gμ
            else
                v = _syn3a_bd_pairs_val(s.tx_pairs[g, i], b, μ, τ, s.logfact)
                if !isfinite(v)
                    vg = -Inf
                    break
                end
                vg += v
            end
        end
        vals[g] = vg
    end
    total = foldl(+, vals)
    return (value = total, db = db, dμ = dμ)
end

_syn3a_setup_mf(mf::Syn3AMeanField, blk, bnames, panel, genes, M, horizon, floor) =
    syn3a_adjoint_setup(mf, blk)

route_declarations(s::Syn3AMixedSetup) = route_declarations(s.mf)

"""
    syn3a_mixed_loglik(s, x) -> Float64

Full-cell mixed log-likelihood at `x = (log θ_block, log σ_b)` (forward solve only, no
backward VJP). Returns `-Inf` outside the support box or when the forward solve fails.
"""
function syn3a_mixed_loglik(s::Syn3AMixedSetup, x::AbstractVector{<:Real})
    _syn3a_in_box(s, x) || return -Inf
    return _syn3a_eval_loglik(s, s.mf, Float64.(x))
end

function _syn3a_eval_loglik(s::Syn3AMixedSetup, mf::Syn3AMeanField, xf::Vector{Float64})
    θ = syn3a_mixed_theta(s, xf)
    σ = exp(xf[end])
    fwd = try
        syn3a_forward_store(mf, θ; tend = s.horizon, abstol = s.abstol, reltol = s.reltol,
                            jac = s.jac, maxiters = s.maxiters)
    catch e
        e isa Union{InterruptException, OutOfMemoryError} && rethrow()
        return -Inf
    end
    ll = 0.0
    if :bulk in s.streams
        m_vec = _syn3a_mean_field_log_bulk(s, fwd.saves)
        ll_b = _syn3a_bulk_loglik(s, m_vec, σ)
        isfinite(ll_b) || return -Inf
        ll += ll_b
    end
    if :tx in s.streams
        tx = s.tx_mode === :marginal ? _syn3a_tx_eval_marginal(s, fwd; grad = false) :
                                       _syn3a_tx_eval(s, fwd; grad = false)
        isfinite(tx.value) || return -Inf
        ll += tx.value
    end
    return ll
end

"""
    syn3a_mixed_logdensity(s, x) -> Float64

Full-cell mixed log-posterior density `log p(x) + log L(x)` at `x = (log θ_block, log σ_b)`.
"""
function syn3a_mixed_logdensity(s::Syn3AMixedSetup, x::AbstractVector{<:Real})
    ll = syn3a_mixed_loglik(s, x)
    isfinite(ll) || return -Inf
    return syn3a_mixed_log_prior(s, Float64.(x)) + ll
end

"""
    syn3a_mixed_logdensity_and_gradient(s, x) -> (lp::Float64, grad::Vector{Float64})

Full-cell mixed log-posterior density and exact gradient w.r.t. `x = (log θ_block, log σ_b)`,
using `syn3a_forward_store` and KIM-234's segment adjoint `syn3a_mean_field_vjp` (or the
exact analytic gradient of a [`Syn3AMeanFieldSurrogate`](@ref) when swapped in).
Returns `(-Inf, zeros(length(x)))` outside the support box or on a failed solve.
"""
function syn3a_mixed_logdensity_and_gradient(s::Syn3AMixedSetup, x::AbstractVector{<:Real})
    D = length(s.block) + 1
    length(x) == D || throw(DimensionMismatch("x has length $(length(x)), expected $D"))
    _syn3a_in_box(s, x) || return (-Inf, zeros(Float64, D))
    return _syn3a_eval_logdensity_and_grad(s, s.mf, Float64.(x))
end

function _syn3a_eval_logdensity_and_grad(s::Syn3AMixedSetup, mf::Syn3AMeanField, xf::Vector{Float64})
    D = length(s.block) + 1
    θ = syn3a_mixed_theta(s, xf)
    σ = exp(xf[end])
    fwd = try
        syn3a_forward_store(mf, θ; tend = s.horizon, abstol = s.abstol, reltol = s.reltol,
                            jac = s.jac, maxiters = s.maxiters)
    catch e
        e isa Union{InterruptException, OutOfMemoryError} && rethrow()
        return (-Inf, zeros(Float64, D))
    end
    m = s.model
    M = s.M
    jumps = [zeros(Float64, m.n) for _ in 1:M]
    extra = (:tx in s.streams) ? [zeros(Float64, m.nr) for _ in 1:M] : nothing

    ll_bulk = 0.0
    g_logσ = 0.0
    if :bulk in s.streams
        m_vec = _syn3a_mean_field_log_bulk(s, fwd.saves)
        ll_bulk, v, g_logσ = _syn3a_bulk_loglik_and_grad(s, m_vec, σ)
        isfinite(ll_bulk) || return (-Inf, zeros(Float64, D))
        P = length(s.panel_rows)
        @inbounds for (k, m_idx) in enumerate(s.bulk_obs_minutes)
            u = fwd.saves[m_idx]
            base = (k - 1) * P
            for q in 1:P
                row = s.panel_rows[q]
                val = u[row]
                if val > s.floor
                    jumps[m_idx][row] += v[base + q] / val
                end
            end
        end
    end

    ll_tx = 0.0
    if :tx in s.streams
        if s.tx_mode === :marginal
            tx = _syn3a_tx_eval_marginal(s, fwd; grad = true)
            isfinite(tx.value) || return (-Inf, zeros(Float64, D))
            ll_tx = tx.value
            segs = fwd.segs
            saves = fwd.saves
            G = length(s.genes)
            max_tx_m = isempty(s.tx_obs_minutes) ? 0 : maximum(s.tx_obs_minutes)
            @inbounds for g in 1:G
                jtx = s.tx_rx[g]
                jdeg = s.deg_rx[g]
                ig = s.tx_gene_state[g]
                for i in 1:max_tx_m
                    db = tx.db[g, i]
                    dμ = tx.dμ[g, i]
                    R = s.rate_ratio[g, i]
                    k_tx = segs[i].mn.k[jtx]
                    G_bar = 0.5 * (segs[i].xm[ig] + saves[i][ig])
                    extra[i][jtx] += db * R * G_bar
                    extra[i][jdeg] += dμ
                    dg = 0.5 * db * R * k_tx
                    jumps[i][ig] += dg
                    if i >= 2
                        jumps[i - 1][ig] += dg
                    end
                end
            end
        else
            tx = _syn3a_tx_eval(s, fwd; grad = true)
            isfinite(tx.value) || return (-Inf, zeros(Float64, D))
            ll_tx = tx.value
            segs = fwd.segs
            saves = fwd.saves
            G = length(s.genes)
            @inbounds for g in 1:G
                jtx = s.tx_rx[g]
                jdeg = s.deg_rx[g]
                ig = s.tx_gene_state[g]
                for i in s.tx_start:M
                    db = tx.db[g, i]
                    dμ = tx.dμ[g, i]
                    R = s.rate_ratio[g, i]
                    k_tx = segs[i].mn.k[jtx]
                    G_bar = 0.5 * (segs[i].xm[ig] + saves[i][ig])
                    extra[i][jtx] += db * R * G_bar
                    extra[i][jdeg] += dμ
                    dg = 0.5 * db * R * k_tx
                    jumps[i][ig] += dg
                    if i >= 2
                        jumps[i - 1][ig] += dg
                    end
                end
            end
        end
    end

    Λ = maximum((maximum(abs, j; init = 0.0) for j in jumps); init = 0.0)
    vjp = try
        syn3a_mean_field_vjp(fwd, s.block, jumps; extra = extra, log = true,
                             reltol = s.reltol, abstol = Λ > 0 ? nothing : s.abstol,
                             setup = s.adj_setup)
    catch e
        e isa Union{InterruptException, OutOfMemoryError} && rethrow()
        return (-Inf, zeros(Float64, D))
    end
    all(isfinite, vjp.grad) || return (-Inf, zeros(Float64, D))

    lp_prior, g_prior = _syn3a_log_prior_and_grad(s, xf)
    lp = lp_prior + (ll_bulk + ll_tx)
    grad = Vector{Float64}(undef, D)
    @inbounds for b in 1:(D - 1)
        grad[b] = vjp.grad[b] + g_prior[b]
    end
    grad[D] = g_logσ + g_prior[D]
    return (lp, grad)
end

# ---------------------------------------------------------------------------------------
# Reference ensemble, (δ, S, R), MAP, Laplace Hessian, and NUTS sampler

"""
    syn3a_reference_ensemble(s, x_ref, seeds; threaded = true) -> Vector{Syn3ARun}

Run `length(seeds)` native-engine full-cell trajectories at `x_ref` for `s.M` minutes
(recording minutes `0 … M`). `seeds` are cell seeds in `0:(1000 * 2^32 - 1)` (see
[`syn3a_cell`](@ref)).
"""
function syn3a_reference_ensemble(s::Syn3AMixedSetup, x_ref::AbstractVector{<:Real},
                                  seeds::AbstractVector{<:Integer}; threaded::Bool = true)
    θ = syn3a_mixed_theta(s, Float64.(x_ref))
    jobs = [(c.procid, c.seed) for c in syn3a_cell.(seeds)]
    return simulate_cells(s.model, θ, jobs; minutes = s.M + 1, threaded = threaded)
end

"""
    syn3a_delta_S_R(s, x_ref, runs; C) -> NamedTuple

Compute the bulk reference offset `delta` and delta-method covariance `S` (for a `C`-cell
bulk mean), together with KIM-225's Jensen transcript rate-ratio `rate_ratio` (`G × M`)
and degradation ratio `R_deg` (`G × M`), from a native-engine reference ensemble `runs`
simulated at `x_ref`.

Cells with an ODE failure are excluded from the average and counted in `n_failed`.
"""
function _syn3a_ref_mf_outputs(s::Syn3AMixedSetup, mf::Syn3AMeanField, xf::Vector{Float64})
    θ = syn3a_mixed_theta(s, xf)
    fwd = syn3a_forward_store(mf, θ; tend = s.horizon, abstol = s.abstol, reltol = s.reltol,
                              jac = s.jac, maxiters = s.maxiters)
    m_ref = _syn3a_mean_field_log_bulk(s, fwd.saves)
    G = length(s.genes)
    M = s.M
    b_mf = Matrix{Float64}(undef, G, M)
    μ_mf = Matrix{Float64}(undef, G, M)
    @inbounds for g in 1:G
        jtx = s.tx_rx[g]
        jdeg = s.deg_rx[g]
        ig = s.tx_gene_state[g]
        for i in 1:M
            mn = fwd.segs[i].mn
            G_bar_mf = 0.5 * (fwd.segs[i].xm[ig] + fwd.saves[i][ig])
            b_mf[g, i] = mn.k[jtx] * G_bar_mf
            μ_mf[g, i] = mn.k[jdeg]
        end
    end
    return (m_ref = m_ref, b_mf = b_mf, μ_mf = μ_mf)
end

function syn3a_delta_S_R(s::Syn3AMixedSetup, x_ref::AbstractVector{<:Real},
                         runs::AbstractVector{Syn3ARun}; C::Integer)
    ok_runs = [r for r in runs if r.failure === nothing && size(r.record, 2) >= s.M + 1]
    n_ok = length(ok_runs)
    n_ok >= 2 || error("syn3a_delta_S_R needs at least 2 completed reference cells, got $n_ok")
    n_failed = length(runs) - n_ok

    xf = Float64.(x_ref)
    θ = syn3a_mixed_theta(s, xf)
    ref_mf = _syn3a_ref_mf_outputs(s, s.mf, xf)
    m_ref = ref_mf.m_ref

    P = length(s.panel_rows)
    M = s.M
    K = length(s.bulk_obs_minutes)
    X = Matrix{Float64}(undef, n_ok, P * K)
    @inbounds for (c, r) in enumerate(ok_runs)
        for (k, m_idx) in enumerate(s.bulk_obs_minutes)
            base = (k - 1) * P
            for q in 1:P
                X[c, base + q] = Float64(r.record[s.panel_rows[q], m_idx + 1])
            end
        end
    end
    xbar = vec(mean(X; dims = 1))
    xbar_fl = max.(xbar, s.floor)
    δ = log.(xbar_fl) .- m_ref
    Σ = cov(X) ./ (xbar_fl * xbar_fl') ./ Float64(C)
    # Zero out covariance rows/cols for completely empty pools if any.
    for j in eachindex(xbar)
        if xbar[j] == 0.0
            Σ[j, :] .= 0.0
            Σ[:, j] .= 0.0
        end
    end
    S = Matrix(Symmetric(Σ))

    # Compute Jensen rate ratio R[g, i] = mean_c(k_tx_cell[g, i] * G_bar_cell[g, i]) / b_mf[g, i]
    # using the native engine's exact rate program on each cell's minute-start state.
    e = syn3a_engine(s.model)
    cme_vals = syn3a_cme_constants(s.model, θ)
    G = length(s.genes)
    b_cell_sum = zeros(Float64, G, M)
    μ_cell_sum = zeros(Float64, G, M)
    prog = _syn3a_own(e.rates)
    _syn3a_set_params!(prog, cme_vals)
    for r in ok_runs
        for i in 1:M
            _syn3a_run!(prog, view(r.record, :, i))
            @inbounds for g in 1:G
                k_tx_c = _syn3a_root(prog, s.tx_rx[g])
                k_deg_c = _syn3a_root(prog, s.deg_rx[g])
                ig = s.tx_gene_state[g]
                G_bar_c = 0.5 * (Float64(r.record[ig, i]) + Float64(r.record[ig, i + 1]))
                b_cell_sum[g, i] += k_tx_c * G_bar_c
                μ_cell_sum[g, i] += k_deg_c
            end
        end
    end
    b_cell_mean = b_cell_sum ./ n_ok
    μ_cell_mean = μ_cell_sum ./ n_ok

    R = ones(Float64, G, M)
    R_deg = ones(Float64, G, M)
    @inbounds for g in 1:G
        for i in 1:M
            b_mf = ref_mf.b_mf[g, i]
            μ_mf = ref_mf.μ_mf[g, i]
            if b_mf > 0 && b_cell_mean[g, i] > 0
                R[g, i] = b_cell_mean[g, i] / b_mf
            end
            if μ_mf > 0 && μ_cell_mean[g, i] > 0
                R_deg[g, i] = μ_cell_mean[g, i] / μ_mf
            end
        end
    end

    return (delta = δ, S = S, rate_ratio = R, R_deg = R_deg, m_ref = m_ref,
            xbar = xbar, n_ok = n_ok, n_failed = n_failed)
end

"""
    syn3a_map_optimize(s; x0 = syn3a_mixed_prior_median(s), maxiters = 60, m_hist = 10,
                       g_tol = 1e-2, f_reltol = 1e-11, x_tol = 1e-6,
                       max_step_init = 0.2, max_step_cap = 0.4,
                       threaded_ls = Threads.nthreads() > 1, verbose = false)
        -> NamedTuple

Box-constrained L-BFGS maximisation of `syn3a_mixed_logdensity(s, x)` using exact adjoint
gradients and backtracking Armijo line search (safely halving the step whenever a trial
point leaves the ODE's solvable domain). Returns `(x, lp, grad, iters, nevals, converged,
history)`.
"""
function syn3a_map_optimize(s::Syn3AMixedSetup;
                            x0::AbstractVector{<:Real} = syn3a_mixed_prior_median(s),
                            maxiters::Integer = 60, m_hist::Integer = 10,
                            g_tol::Real = 1e-2, f_reltol::Real = 1e-11, x_tol::Real = 1e-6,
                            max_step_init::Real = 0.2, max_step_cap::Real = 0.4,
                            threaded_ls::Bool = Threads.nthreads() > 1,
                            verbose::Bool = false)
    lo, hi = syn3a_mixed_box(s)
    x = clamp.(Float64.(x0), lo, hi)
    D = length(x)
    lp, g = syn3a_mixed_logdensity_and_gradient(s, x)
    isfinite(lp) || error("syn3a_map_optimize: initial point x0 has non-finite log density")
    nevals = 1

    # Projected gradient on box [lo, hi].
    proj_grad(xx, gg) = [
        (xx[i] <= lo[i] && gg[i] < 0) || (xx[i] >= hi[i] && gg[i] > 0) ? 0.0 : gg[i]
        for i in eachindex(xx)
    ]

    # Parallel forward-only line search along ascent direction `d` (6 s wall-clock instead of
    # serial 18 s gradient evaluations). Picks the candidate with highest log-density (or
    # first Armijo-satisfying largest step), then computes ONE gradient at the winner.
    function search_dir(x_cur, lp_cur, g_cur, d, step0, mults)
        cands = [clamp.(x_cur .+ (step0 * m) .* d, lo, hi) for m in mults]
        lps = fill(-Inf, length(cands))
        if threaded_ls && length(cands) > 1
            Threads.@threads :dynamic for idx in eachindex(cands)
                lps[idx] = syn3a_mixed_logdensity(s, cands[idx])
            end
            nevals += length(cands)
        else
            for idx in eachindex(cands)
                lps[idx] = syn3a_mixed_logdensity(s, cands[idx])
                nevals += 1
                if isfinite(lps[idx]) && lps[idx] >= lp_cur + 1e-4 * dot(g_cur, cands[idx] .- x_cur)
                    break
                end
            end
        end
        # Prefer the highest log-density strictly above lp_cur (robust to steep ridges).
        best_val, best_idx = findmax(lps)
        if isfinite(best_val) && best_val > lp_cur
            return (true, cands[best_idx], step0 * mults[best_idx])
        end
        return (false, x_cur, 0.0)
    end

    const_mults_main = (1.0, 0.5, 0.25, 0.1, 0.03, 0.01, 0.002, 0.0005)
    const_mults_fine = (1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 3e-7, 1e-7)

    s_hist = Vector{Float64}[]
    y_hist = Vector{Float64}[]
    ρ_hist = Float64[]
    history = NamedTuple[]
    converged = false
    iters = 0

    for k in 1:maxiters
        iters = k
        pg = proj_grad(x, g)
        gnorm = maximum(abs, pg)
        push!(history, (iter = k - 1, lp = lp, gnorm = gnorm, x = copy(x)))
        if verbose
            xs = join([string(round(xi; digits = 3)) for xi in x], ", ")
            println("  L-BFGS iter $(k - 1): lp = $(round(lp; digits = 4)), ||pg||_∞ = $(round(gnorm; sigdigits = 3)), x = [$xs]")
            flush(stdout)
        end
        if gnorm <= g_tol
            converged = true
            break
        end

        nh = length(s_hist)
        d = if nh == 0
            Float64[pg[i] == 0.0 ? 0.0 : sign(pg[i]) * log1p(abs(pg[i])) for i in 1:D]
        else
            q = -copy(g)
            αs = zeros(Float64, nh)
            for i in nh:-1:1
                αs[i] = ρ_hist[i] * dot(s_hist[i], q)
                q .-= αs[i] .* y_hist[i]
            end
            γ = dot(s_hist[end], y_hist[end]) / max(dot(y_hist[end], y_hist[end]), 1e-12)
            r = γ .* q
            for i in 1:nh
                β = ρ_hist[i] * dot(y_hist[i], r)
                r .+= s_hist[i] .* (αs[i] - β)
            end
            -r
        end

        for i in 1:D
            if (x[i] <= lo[i] && d[i] < 0) || (x[i] >= hi[i] && d[i] > 0)
                d[i] = 0.0
            end
        end
        if dot(g, d) <= 0
            d = Float64[pg[i] == 0.0 ? 0.0 : sign(pg[i]) * log1p(abs(pg[i])) for i in 1:D]
            empty!(s_hist); empty!(y_hist); empty!(ρ_hist)
        end

        step_cap = nh < 2 ? Float64(max_step_init) : Float64(max_step_cap)
        max_d = maximum(abs, d)
        step0 = max_d > step_cap ? step_cap / max_d : 1.0

        ok, x_new, _ = search_dir(x, lp, g, d, step0, const_mults_main)

        if !ok && nh > 0
            # Reset L-BFGS history and search along sign-damped ascent direction.
            empty!(s_hist); empty!(y_hist); empty!(ρ_hist)
            d_fb = Float64[pg[i] == 0.0 ? 0.0 : sign(pg[i]) * log1p(abs(pg[i])) for i in 1:D]
            md_fb = maximum(abs, d_fb)
            if md_fb > 0
                ok, x_new, _ = search_dir(x, lp, g, d_fb, 0.15 / md_fb, const_mults_main)
            end
        end

        if !ok
            # Try fine steps along normalised steepest ascent before stopping.
            d_sa = pg ./ max(norm(pg), 1e-12)
            ok, x_new, _ = search_dir(x, lp, g, d_sa, 1.0, const_mults_fine)
        end

        if !ok
            converged = gnorm <= 1.0
            break
        end

        lp_new, g_new = syn3a_mixed_logdensity_and_gradient(s, x_new)
        nevals += 1
        if !isfinite(lp_new) || lp_new <= lp
            converged = gnorm <= 1.0
            break
        end

        sk = x_new .- x
        yk = -(g_new .- g)
        sy = dot(sk, yk)
        gnorm_new = maximum(abs, proj_grad(x_new, g_new))
        if sy > 1e-12 * norm(sk) * norm(yk) && gnorm_new < 50.0 * max(gnorm, 1e3)
            if length(s_hist) == m_hist
                popfirst!(s_hist); popfirst!(y_hist); popfirst!(ρ_hist)
            end
            push!(s_hist, sk)
            push!(y_hist, yk)
            push!(ρ_hist, 1.0 / sy)
        elseif gnorm_new >= 50.0 * max(gnorm, 1e3)
            empty!(s_hist); empty!(y_hist); empty!(ρ_hist)
        end

        rel_f = abs(lp_new - lp) / max(abs(lp), 1.0)
        max_dx = maximum(abs, sk)
        x, lp, g = x_new, lp_new, g_new
        if gnorm_new <= g_tol || (gnorm_new <= 5.0 && (rel_f <= f_reltol || max_dx <= x_tol))
            converged = true
            push!(history, (iter = k, lp = lp, gnorm = gnorm_new, x = copy(x)))
            if verbose
                xs = join([string(round(xi; digits = 3)) for xi in x], ", ")
                println("  L-BFGS iter $k (converged): lp = $(round(lp; digits = 4)), ||pg||_∞ = $(round(gnorm_new; sigdigits = 3)), x = [$xs]")
                flush(stdout)
            end
            break
        end
    end

    return (x = x, lp = lp, grad = g, iters = iters, nevals = nevals,
            converged = converged, history = history)
end

"""
    syn3a_laplace_hessian(s, x_map; h = 1e-4, threaded = false) -> NamedTuple

Compute the Hessian `H = ∇² log p(x_map | D)` by central differences of the exact adjoint
gradient `syn3a_mixed_logdensity_and_gradient`, and the Laplace covariance `Σ = (-H)⁻¹`
(with any non-positive eigenvalues of `-H` floored at the smallest prior precision).
"""
function syn3a_laplace_hessian(s::Syn3AMixedSetup, x_map::AbstractVector{<:Real};
                               h::Real = 1e-4, threaded::Bool = false)
    x0 = Float64.(x_map)
    D = length(x0)
    jobs = [(j, sg) for j in 1:D for sg in (1, -1)]
    grads = Vector{Vector{Float64}}(undef, length(jobs))
    run_job(q) = begin
        j, sg = jobs[q]
        xp = copy(x0)
        xp[j] += sg * Float64(h)
        lp, g = syn3a_mixed_logdensity_and_gradient(s, xp)
        isfinite(lp) || error("syn3a_laplace_hessian: non-finite log density at coordinate $j ($sg)")
        grads[q] = g
    end
    if threaded
        Threads.@threads :dynamic for q in eachindex(jobs)
            run_job(q)
        end
    else
        foreach(run_job, eachindex(jobs))
    end
    H = Matrix{Float64}(undef, D, D)
    for j in 1:D
        gp = grads[2j - 1]
        gm = grads[2j]
        H[:, j] .= (gp .- gm) ./ (2 * Float64(h))
    end
    H = 0.5 .* (H .+ H')
    F = eigen(Symmetric(-H))
    sd = syn3a_mixed_prior_sd(s)
    floor_prec = minimum(1.0 ./ (sd .^ 2))
    nfloor = count(<(floor_prec), F.values)
    Σ = Matrix(Symmetric(F.vectors * Diagonal(1.0 ./ max.(F.values, floor_prec)) * F.vectors'))
    return (H = H, Σ = Σ, eigenvalues = F.values, nfloor = nfloor, floor = floor_prec)
end

"""
    syn3a_sample_nuts(s; rng, x0, n_samples, n_adapts = div(n_samples, 2),
                      metric = nothing, adapt_metric = (metric === nothing),
                      step_size = nothing, max_initial_step = 0.5,
                      target_accept = 0.8, max_depth = 10,
                      drop_warmup = true, callback = nothing) -> NamedTuple

Run one NUTS chain on `s` using `AdvancedHMC` with exact segment-adjoint gradients.

- `metric`: an `AbstractMatrix` (dense mass matrix inverse `M⁻¹ = Σ`, e.g. from
  [`syn3a_laplace_hessian`](@ref)), a `Vector` (diagonal variances), or `nothing`
  (diagonal metric initialised to prior variances).
- `adapt_metric`: whether to adapt the metric during `n_adapts` (defaults to `false` when
  a dense Laplace metric is supplied, `true` otherwise).
- `max_initial_step`: caps `find_good_stepsize` (default `0.5`, staying below KIM-229's
  `0.7654` Gaussian resonance step size for dense metrics).
- `callback(i, θ, stat, h, κ, adaptor)`: optional hook called after each iteration for
  logging or checkpointing.

Returns `(chain, samples, stats, final_metric, final_step_size, adaptor, seconds)`.
"""
function syn3a_sample_nuts(s::Syn3AMixedSetup; rng::AbstractRNG = Xoshiro(1),
                           x0::AbstractVector{<:Real} = syn3a_mixed_prior_median(s),
                           n_samples::Integer = 200, n_adapts::Integer = div(n_samples, 2),
                           metric = nothing, adapt_metric::Bool = (metric === nothing),
                           step_size::Union{Nothing, Real} = nothing,
                           max_initial_step::Real = 0.5,
                           target_accept::Real = 0.8, max_depth::Integer = 10,
                           drop_warmup::Bool = true, callback = nothing)
    AHMC = Turing.Inference.AHMC
    D = length(s.block) + 1
    θ0 = Float64.(x0)
    length(θ0) == D || throw(DimensionMismatch("x0 has length $(length(θ0)), expected $D"))

    ahmc_metric = if metric === nothing
        AHMC.DiagEuclideanMetric(syn3a_mixed_prior_sd(s) .^ 2)
    elseif metric isa AbstractMatrix
        AHMC.DenseEuclideanMetric(Matrix{Float64}(Symmetric(metric)))
    elseif metric isa AbstractVector
        AHMC.DiagEuclideanMetric(Float64.(collect(metric)))
    else
        metric
    end

    lp_fn(x) = syn3a_mixed_logdensity(s, x)
    lp_grad_fn(x) = syn3a_mixed_logdensity_and_gradient(s, x)
    h = AHMC.Hamiltonian(ahmc_metric, lp_fn, lp_grad_fn)

    ϵ0 = if step_size === nothing
        if metric isa AbstractMatrix
            # Dense Laplace metric already whitens the local geometry; skip
            # AdvancedHMC.find_good_stepsize, whose bisection can stall for 100 evals
            # against a discontinuous support-box wall when ΔH(ϵ) stays > log(3/4).
            Float64(max_initial_step)
        else
            min(AHMC.find_good_stepsize(rng, h, θ0; max_n_iters = 12), Float64(max_initial_step))
        end
    else
        Float64(step_size)
    end
    integrator = AHMC.Leapfrog(ϵ0)
    κ = AHMC.HMCKernel(AHMC.Trajectory{AHMC.MultinomialTS}(
        integrator, AHMC.GeneralisedNoUTurn(max_depth = Int(max_depth))))

    adaptor = if n_adapts == 0
        AHMC.NoAdaptation()
    elseif adapt_metric
        pc = AHMC.MassMatrixAdaptor(ahmc_metric)
        ssa = AHMC.StepSizeAdaptor(Float64(target_accept), integrator)
        if 0 < n_adapts < 150
            init_buf = min(75, div(Int(n_adapts), 5))
            term_buf = min(50, div(Int(n_adapts), 5))
            win_sz = max(1, min(25, Int(n_adapts) - init_buf - term_buf))
            AHMC.StanHMCAdaptor(pc, ssa; init_buffer = init_buf, term_buffer = term_buf,
                                window_size = win_sz)
        else
            AHMC.StanHMCAdaptor(pc, ssa)
        end
    else
        AHMC.StepSizeAdaptor(Float64(target_accept), integrator)
    end

    h, t = AHMC.sample_init(rng, h, θ0)
    θs = Vector{Vector{Float64}}(undef, n_samples)
    stats = Vector{NamedTuple}(undef, n_samples)
    seconds = @elapsed for i in 1:n_samples
        t = AHMC.transition(rng, h, κ, t.z)
        st = AHMC.stat(t)
        h, κ, isadapted = AHMC.adapt!(h, κ, adaptor, i, Int(n_adapts), t.z, st.acceptance_rate)
        st_full = merge(st, (is_adapt = isadapted,))
        θs[i] = copy(t.z.θ)
        stats[i] = st_full
        callback === nothing || callback(i, θs[i], st_full, h, κ, adaptor)
    end

    keep = (drop_warmup && n_adapts > 0) ? ((n_adapts + 1):n_samples) : (1:n_samples)
    pnames = syn3a_mixed_parameter_names(s)
    intern = [:lp, :n_steps, :tree_depth, :step_size, :acceptance_rate, :numerical_error]
    mat = Matrix{Float64}(undef, length(keep), D + length(intern))
    for (row, idx) in enumerate(keep)
        @inbounds for d in 1:D
            mat[row, d] = θs[idx][d]
        end
        st = stats[idx]
        mat[row, D + 1] = Float64(st.log_density)
        mat[row, D + 2] = Float64(st.n_steps)
        mat[row, D + 3] = Float64(st.tree_depth)
        mat[row, D + 4] = Float64(st.step_size)
        mat[row, D + 5] = Float64(st.acceptance_rate)
        mat[row, D + 6] = Float64(st.numerical_error)
    end
    chain = Chains(mat, vcat(pnames, intern), Dict(:internals => intern))
    final_eps = κ.τ.integrator.ϵ
    return (chain = chain, samples = θs, stats = stats,
            final_metric = h.metric.M⁻¹, final_step_size = final_eps,
            adaptor = adaptor, seconds = seconds)
end

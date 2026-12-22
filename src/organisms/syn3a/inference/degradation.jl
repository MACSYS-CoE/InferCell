# M10 (KIM-97): Five-rung degradation ladder, exact multi-minute marginal snapshot
# transcript factor with Binomial capture thinning, Laplace draw sampling, and
# posterior comparison metrics (`W₁`, `D_KL`, excess kurtosis, Mahalanobis `D²`).
#
# None of the functions or constants here are exported (`docs/make.jl` enforces
# `checkdocs = :exports`); call them via `InferCell.<fn>`.

struct _Syn3AMargTag end

# Smooth derivative φ₁'(z) = d/dz [(1 - exp(-z)) / z] = (z exp(-z) + expm1(-z)) / z².
@inline function _syn3a_phi1_deriv(z)
    zp = _primal(z)
    if zp < 1e-4
        return -0.5 + z * (1 / 3 - z * (1 / 8 - z / 30))
    end
    return (z * exp(-z) + expm1(-z)) / (z * z)
end

@inline function _syn3a_bp_result(::Type{Float64}, q, λ, v0::Float64,
                                   dv_dq::Float64, dv_dλ::Float64)
    return v0
end

@inline function _syn3a_bp_result(::Type{T}, q, λ, v0::Float64,
                                   dv_dq::Float64, dv_dλ::Float64) where {T <: AbstractFloat}
    return T(v0)
end

@inline function _syn3a_bp_result(::Type{T}, q, λ, v0::Float64,
                                   dv_dq::Float64, dv_dλ::Float64) where {T <: ForwardDiff.Dual}
    qt = T(q)
    λt = T(λ)
    pq = ForwardDiff.partials(qt)
    pλ = ForwardDiff.partials(λt)
    N = length(pq)
    ps = ForwardDiff.Partials(ntuple(k -> begin
        qk = pq[k]
        λk = pλ[k]
        t1 = iszero(qk) ? 0.0 : dv_dq * Float64(qk)
        t2 = iszero(λk) ? 0.0 : dv_dλ * Float64(λk)
        t1 + t2
    end, Val(N)))
    return T(v0, ps)
end

"""
    _syn3a_bp_logp(a::Int, y::Int, q, λ, logfact) -> Real

Exact log probability `log P(Binomial(a, q) + Poisson(λ) = y)` for `a ≥ 0`, `y ≥ 0`,
`q ∈ [0, 1]`, and `λ ≥ 0`. Dual-safe across all boundary and subnormal cases (`a = 0`,
`q = 0`, `q = 1`, `λ = 0`, subnormal `q` or `λ`) without `Float64` or `ForwardDiff.Dual`
`NaN`s.
"""
function _syn3a_bp_logp(a::Int, y::Int, q, λ, logfact::Vector{Float64})
    T = float(promote_type(typeof(q), typeof(λ)))
    (a >= 0 && y >= 0) || return T(-Inf)
    qp, λp = Float64(_primal(q)), Float64(_primal(λ))
    (isfinite(qp) && isfinite(λp) && 0.0 <= qp <= 1.0 && λp >= 0.0) || return T(-Inf)

    if a == 0
        if λp == 0.0
            return y == 0 ? -λ : T(-Inf)
        end
        v0 = (y == 0 ? 0.0 : Float64(y) * log(λp)) - λp - logfact[y + 1]
        dv_dλ = y == 0 ? -1.0 : Float64(y) / λp - 1.0
        return _syn3a_bp_result(T, q, λ, v0, 0.0, dv_dλ)
    end

    if λp == 0.0
        y > a && return T(-Inf)
        if qp == 0.0
            return y == 0 ? _syn3a_bp_result(T, q, λ, 0.0, -Float64(a), -1.0) : T(-Inf)
        elseif qp == 1.0
            return y == a ? _syn3a_bp_result(T, q, λ, 0.0, Float64(a), -1.0) : T(-Inf)
        else
            logq = log(qp)
            log1mq = log1p(-qp)
            v0 = (logfact[a + 1] - logfact[y + 1] - logfact[a - y + 1]) +
                 (y == 0 ? 0.0 : Float64(y) * logq) +
                 (y == a ? 0.0 : Float64(a - y) * log1mq)
            dv_dq = (y == 0 ? 0.0 : Float64(y) / qp) -
                    (y == a ? 0.0 : Float64(a - y) / (1.0 - qp))
            dv_dλ = y >= 1 ? ((Float64(y) / Float64(a - y + 1)) * ((1.0 - qp) / qp) - 1.0) : -1.0
            return _syn3a_bp_result(T, q, λ, v0, dv_dq, dv_dλ)
        end
    end

    if qp == 0.0
        v0 = (y == 0 ? 0.0 : Float64(y) * log(λp)) - λp - logfact[y + 1]
        dv_dλ = y == 0 ? -1.0 : Float64(y) / λp - 1.0
        dv_dq = y == 0 ? -Float64(a) : Float64(a) * (Float64(y) / λp - 1.0)
        return _syn3a_bp_result(T, q, λ, v0, dv_dq, dv_dλ)
    end

    if qp == 1.0
        y < a && return T(-Inf)
        dy = y - a
        v0 = (dy == 0 ? 0.0 : Float64(dy) * log(λp)) - λp - logfact[dy + 1]
        dv_dλ = dy == 0 ? -1.0 : Float64(dy) / λp - 1.0
        dv_dq = Float64(a) * (1.0 - λp / Float64(dy + 1))
        return _syn3a_bp_result(T, q, λ, v0, dv_dq, dv_dλ)
    end

    logq = log(qp)
    log1mq = log1p(-qp)
    logλ = log(λp)
    smax = min(a, y)
    mmax = -Inf
    @inbounds for s in 0:smax
        lt = (logfact[a + 1] - logfact[s + 1] - logfact[a - s + 1]) +
             (s == 0 ? 0.0 : Float64(s) * logq) +
             (s == a ? 0.0 : Float64(a - s) * log1mq) +
             (s == y ? 0.0 : Float64(y - s) * logλ) - λp - logfact[y - s + 1]
        lt > mmax && (mmax = lt)
    end
    isfinite(mmax) || return T(-Inf)

    Z = 0.0
    pos_q = 0.0
    neg_q = 0.0
    pos_λ = 0.0
    @inbounds for s in 0:smax
        cbinom = logfact[a + 1] - logfact[s + 1] - logfact[a - s + 1]
        t_q = s == 0 ? 0.0 : Float64(s) * logq
        t_1mq = s == a ? 0.0 : Float64(a - s) * log1mq
        t_λ = s == y ? 0.0 : Float64(y - s) * logλ
        base_common = cbinom - λp - logfact[y - s + 1]

        lt = base_common + t_q + t_1mq + t_λ
        diff = lt - mmax
        if diff >= -744.0
            Z += exp(diff)
        end

        if s >= 1
            lt_pq = base_common + (s == 1 ? 0.0 : Float64(s - 1) * logq) + t_1mq + t_λ
            diff_pq = lt_pq - mmax
            if diff_pq >= -744.0
                pos_q += Float64(s) * exp(diff_pq)
            end
        end
        if s < a
            lt_nq = base_common + t_q + (s == a - 1 ? 0.0 : Float64(a - s - 1) * log1mq) + t_λ
            diff_nq = lt_nq - mmax
            if diff_nq >= -744.0
                neg_q += Float64(a - s) * exp(diff_nq)
            end
        end
        if s < y
            lt_pλ = base_common + t_q + t_1mq + (s == y - 1 ? 0.0 : Float64(y - s - 1) * logλ)
            diff_pλ = lt_pλ - mmax
            if diff_pλ >= -744.0
                pos_λ += Float64(y - s) * exp(diff_pλ)
            end
        end
    end

    v0 = mmax + log(Z)
    dv_dq = (pos_q - neg_q) / Z
    dv_dλ = pos_λ / Z - 1.0
    return _syn3a_bp_result(T, q, λ, v0, dv_dq, dv_dλ)
end

function _syn3a_collapse_marginal_transcripts(transcripts::Array{Int, 3},
                                             tx_obs_minutes::Vector{Int})
    ncells, G, M = size(transcripts)
    obs_set = falses(M)
    for m in tx_obs_minutes
        obs_set[m] = true
    end
    counts_mat = Matrix{Vector{Tuple{Int, Int}}}(undef, G, M)
    max_cnt = 0
    for m in 1:M
        if !obs_set[m]
            for g in 1:G
                counts_mat[g, m] = Tuple{Int, Int}[]
            end
            continue
        end
        for g in 1:G
            counts = Dict{Int, Int}()
            @inbounds for c in 1:ncells
                y = transcripts[c, g, m]
                y >= 0 || throw(ArgumentError("transcript counts must be non-negative, got $y"))
                y > max_cnt && (max_cnt = y)
                counts[y] = get(counts, y, 0) + 1
            end
            vec_p = Tuple{Int, Int}[(y, cnt) for (y, cnt) in counts]
            sort!(vec_p; by = first)
            counts_mat[g, m] = vec_p
        end
    end
    return counts_mat, max_cnt
end

function _syn3a_marg_pairs_val_grad(y_counts::Vector{Tuple{Int, Int}},
                                    y0_w::Vector{Tuple{Int, Float64}},
                                    Q::Float64, Λ::Float64, p_cap::Float64,
                                    logfact::Vector{Float64},
                                    buf::Vector{ForwardDiff.Dual{_Syn3AMargTag, Float64, 2}})
    isempty(y_counts) && return (0.0, 0.0, 0.0)
    D = ForwardDiff.Dual{_Syn3AMargTag, Float64, 2}
    length(buf) < length(y0_w) && resize!(buf, length(y0_w))
    Qd = D(Q, ForwardDiff.Partials((1.0, 0.0)))
    Λd = D(Λ, ForwardDiff.Partials((0.0, 1.0)))
    qd = p_cap == 1.0 ? Qd : p_cap * Qd
    λd = p_cap == 1.0 ? Λd : p_cap * Λd

    val = 0.0
    dQ = 0.0
    dΛ = 0.0
    nw = length(y0_w)
    @inbounds for (y, cnt) in y_counts
        if nw == 1
            a, w = y0_w[1]
            lp_mix = _syn3a_bp_logp(a, y, qd, λd, logfact)
            vp = ForwardDiff.value(lp_mix)
            isfinite(vp) || return (-Inf, 0.0, 0.0)
            if w != 1.0
                lp_mix = log(w) + lp_mix
                vp = ForwardDiff.value(lp_mix)
            end
            p = ForwardDiff.partials(lp_mix)
            c = Float64(cnt)
            val += c * vp
            dQ += c * p[1]
            dΛ += c * p[2]
        else
            mmax = -Inf
            for k in 1:nw
                a, w = y0_w[k]
                lp_k = _syn3a_bp_logp(a, y, qd, λd, logfact)
                buf[k] = lp_k
                vp_k = ForwardDiff.value(lp_k)
                if isfinite(vp_k)
                    t = log(w) + vp_k
                    t > mmax && (mmax = t)
                end
            end
            isfinite(mmax) || return (-Inf, 0.0, 0.0)
            acc = zero(D)
            for k in 1:nw
                lp_k = buf[k]
                vp_k = ForwardDiff.value(lp_k)
                if isfinite(vp_k)
                    _, w = y0_w[k]
                    if (log(w) + vp_k) - mmax >= -744.0
                        acc += exp((log(w) + lp_k) - mmax)
                    end
                end
            end
            lp_mix = mmax + log(acc)
            p = ForwardDiff.partials(lp_mix)
            c = Float64(cnt)
            val += c * ForwardDiff.value(lp_mix)
            dQ += c * p[1]
            dΛ += c * p[2]
        end
    end
    return (val, dQ, dΛ)
end

function _syn3a_marg_pairs_val_grad(y_counts::Vector{Tuple{Int, Int}},
                                    y0_w::Vector{Tuple{Int, Float64}},
                                    Q::Float64, Λ::Float64, p_cap::Float64,
                                    logfact::Vector{Float64})
    buf = Vector{ForwardDiff.Dual{_Syn3AMargTag, Float64, 2}}(undef, length(y0_w))
    return _syn3a_marg_pairs_val_grad(y_counts, y0_w, Q, Λ, p_cap, logfact, buf)
end

function _syn3a_marg_pairs_val(y_counts::Vector{Tuple{Int, Int}},
                               y0_w::Vector{Tuple{Int, Float64}},
                               Q::Float64, Λ::Float64, p_cap::Float64,
                               logfact::Vector{Float64},
                               buf::Vector{Float64})
    isempty(y_counts) && return 0.0
    length(buf) < length(y0_w) && resize!(buf, length(y0_w))
    q = p_cap == 1.0 ? Q : p_cap * Q
    λ = p_cap == 1.0 ? Λ : p_cap * Λ
    val = 0.0
    nw = length(y0_w)
    @inbounds for (y, cnt) in y_counts
        if nw == 1
            a, w = y0_w[1]
            lp = _syn3a_bp_logp(a, y, q, λ, logfact)
            isfinite(lp) || return -Inf
            val += Float64(cnt) * (w == 1.0 ? lp : log(w) + lp)
        else
            mmax = -Inf
            for k in 1:nw
                a, w = y0_w[k]
                lp_k = _syn3a_bp_logp(a, y, q, λ, logfact)
                if isfinite(lp_k)
                    t = log(w) + lp_k
                    buf[k] = t
                    t > mmax && (mmax = t)
                else
                    buf[k] = -Inf
                end
            end
            isfinite(mmax) || return -Inf
            acc = 0.0
            for k in 1:nw
                tk = buf[k]
                if isfinite(tk)
                    acc += exp(tk - mmax)
                end
            end
            val += Float64(cnt) * (mmax + log(acc))
        end
    end
    return val
end

function _syn3a_marg_pairs_val(y_counts::Vector{Tuple{Int, Int}},
                               y0_w::Vector{Tuple{Int, Float64}},
                               Q::Float64, Λ::Float64, p_cap::Float64,
                               logfact::Vector{Float64})
    return _syn3a_marg_pairs_val(y_counts, y0_w, Q, Λ, p_cap, logfact,
                                 Vector{Float64}(undef, length(y0_w)))
end

function _syn3a_tx_eval_marginal(s::Syn3AMixedSetup, fwd::Syn3AForward; grad::Bool)
    G = length(s.genes)
    M = s.M
    τ = SYN3A_MINUTE_S
    max_tx_m = isempty(s.tx_obs_minutes) ? 0 : maximum(s.tx_obs_minutes)
    db = grad ? zeros(Float64, G, M) : Matrix{Float64}(undef, 0, 0)
    dμ = grad ? zeros(Float64, G, M) : Matrix{Float64}(undef, 0, 0)
    max_tx_m == 0 && return (value = 0.0, db = db, dμ = dμ)

    obs_flag = falses(max_tx_m)
    for m in s.tx_obs_minutes
        obs_flag[m] = true
    end

    segs = fwd.segs
    saves = fwd.saves
    vals = zeros(Float64, G)

    dual_buf = Vector{ForwardDiff.Dual{_Syn3AMargTag, Float64, 2}}(undef, 16)
    val_buf = Vector{Float64}(undef, 16)
    bs_g = grad ? Vector{Float64}(undef, max_tx_m) : Float64[]
    zs_g = grad ? Vector{Float64}(undef, max_tx_m) : Float64[]
    qs_g = grad ? Vector{Float64}(undef, max_tx_m) : Float64[]
    φ1s_g = grad ? Vector{Float64}(undef, max_tx_m) : Float64[]
    Qprev_g = grad ? Vector{Float64}(undef, max_tx_m) : Float64[]
    Λprev_g = grad ? Vector{Float64}(undef, max_tx_m) : Float64[]
    dQs_g = grad ? Vector{Float64}(undef, max_tx_m) : Float64[]
    dΛs_g = grad ? Vector{Float64}(undef, max_tx_m) : Float64[]

    for g in 1:G
        jtx = s.tx_rx[g]
        jdeg = s.deg_rx[g]
        ig = s.tx_gene_state[g]
        y0_w = s.y0_weights[g]

        Q_prev = 1.0
        Λ_prev = 0.0
        vg = 0.0
        ok = true
        @inbounds for i in 1:max_tx_m
            mn = segs[i].mn
            k_tx = mn.k[jtx]
            μ = mn.k[jdeg]
            G_bar = 0.5 * (segs[i].xm[ig] + saves[i][ig])
            b = s.rate_ratio[g, i] * k_tx * G_bar
            if !(isfinite(b) && isfinite(μ) && b >= 0 && μ > 0)
                vg = -Inf
                ok = false
                break
            end
            z = μ * τ
            q = exp(-z)
            φ1 = _syn3a_phi1(z)
            λ = b * τ * φ1
            Q = q * Q_prev
            Λ = q * Λ_prev + λ

            if grad
                bs_g[i] = b
                zs_g[i] = z
                qs_g[i] = q
                φ1s_g[i] = φ1
                Qprev_g[i] = Q_prev
                Λprev_g[i] = Λ_prev
            end

            if obs_flag[i]
                if grad
                    v, gQ, gΛ = _syn3a_marg_pairs_val_grad(
                        s.tx_marg_counts[g, i], y0_w, Q, Λ, s.p_cap, s.logfact, dual_buf)
                    if !isfinite(v)
                        vg = -Inf
                        ok = false
                        break
                    end
                    vg += v
                    dQs_g[i] = gQ
                    dΛs_g[i] = gΛ
                else
                    v = _syn3a_marg_pairs_val(
                        s.tx_marg_counts[g, i], y0_w, Q, Λ, s.p_cap, s.logfact, val_buf)
                    if !isfinite(v)
                        vg = -Inf
                        ok = false
                        break
                    end
                    vg += v
                end
            elseif grad
                dQs_g[i] = 0.0
                dΛs_g[i] = 0.0
            end

            Q_prev = Q
            Λ_prev = Λ
        end

        vals[g] = vg
        if grad && ok
            Q_bar = 0.0
            Λ_bar = 0.0
            @inbounds for i in max_tx_m:-1:1
                if obs_flag[i]
                    Q_bar += dQs_g[i]
                    Λ_bar += dΛs_g[i]
                end
                q = qs_g[i]
                q_bar = Q_bar * Qprev_g[i] + Λ_bar * Λprev_g[i]
                λ_bar = Λ_bar
                db[g, i] = λ_bar * τ * φ1s_g[i]
                dμ[g, i] = q_bar * (-τ * q) + λ_bar * (bs_g[i] * τ * τ * _syn3a_phi1_deriv(zs_g[i]))
                Q_bar *= q
                Λ_bar *= q
            end
        end
    end

    total = foldl(+, vals)
    return (value = total, db = db, dμ = dμ)
end

# ---------------------------------------------------------------------------------------
# Initial-count distribution & capture thinning

"""
    syn3a_procid_y0_weights(model = syn3a_model(), genes = syn3a_genes(model))
        -> Vector{Vector{Tuple{Int, Float64}}}

Exact empirical initial mRNA count distribution across all 1,000 procids (`1:_SYN3A_N_PROCIDS`)
from `syn3a_initial_counts`, returning sorted `(a, weight)` pairs per gene in `genes`.
"""
function syn3a_procid_y0_weights(model::Syn3AModel = syn3a_model(),
                                  genes::AbstractVector{Symbol} = syn3a_genes(model))
    e = syn3a_engine(model)
    name_to_idx = Dict(s => i for (i, s) in enumerate(model.names))
    mrna_rows = Int[]
    for g in genes
        idx = get(name_to_idx, "M_RNA_$(g)_c", 0)
        idx > 0 || throw(ArgumentError("gene :$g has no M_RNA_$(g)_c species in model"))
        push!(mrna_rows, idx)
    end
    G = length(mrna_rows)
    counts = [Dict{Int, Int}() for _ in 1:G]
    for p in 1:_SYN3A_N_PROCIDS
        ic = syn3a_initial_counts(e, p)
        @inbounds for g in 1:G
            a = Int(ic[mrna_rows[g]])
            counts[g][a] = get(counts[g], a, 0) + 1
        end
    end
    inv_n = 1.0 / Float64(_SYN3A_N_PROCIDS)
    out = Vector{Vector{Tuple{Int, Float64}}}(undef, G)
    for g in 1:G
        vec_w = Tuple{Int, Float64}[(a, cnt * inv_n) for (a, cnt) in counts[g]]
        sort!(vec_w; by = first)
        out[g] = vec_w
    end
    return out
end

"""
    syn3a_thin_transcripts(rng, transcripts, p_cap) -> Array{Int, 3}

Apply independent Binomial(`y`, `p_cap`) capture thinning to an integer `(cells × genes × times)`
transcript array for `p_cap ∈ (0, 1]`. Returns `copy(transcripts)` when `p_cap == 1.0`.
"""
function syn3a_thin_transcripts(rng::AbstractRNG, transcripts::Array{Int, 3}, p_cap::Real)
    p = Float64(p_cap)
    (isfinite(p) && 0.0 < p <= 1.0) ||
        throw(ArgumentError("p_cap must lie in (0, 1], got $p_cap"))
    p == 1.0 && return copy(transcripts)
    out = similar(transcripts)
    @inbounds for idx in eachindex(transcripts)
        y = transcripts[idx]
        y >= 0 || throw(ArgumentError("transcript count must be non-negative, got $y"))
        out[idx] = y == 0 ? 0 : rand(rng, Binomial(y, p))
    end
    return out
end

# ---------------------------------------------------------------------------------------
# Five-rung degradation ladder configuration

"Sparse 10-minute observation grid across the 52-minute M15 window (Rungs 4–5)."
const SYN3A_M10_SPARSE_MINUTES = [10, 20, 30, 40, 50]

"Realistic scRNA-seq capture efficiency (15%) used on Rungs 3–4."
const SYN3A_M10_PCAP = 0.15

"Subsetted 11-pool abundant central-carbon/energy/nucleotide LC-MS panel (Rung 5)."
const SYN3A_M10_SUBSET_PANEL = [
    :M_g6p_c, :M_f6p_c, :M_fdp_c, :M_3pg_c, :M_lac__L_c,
    :M_atp_c, :M_adp_c, :M_amp_c, :M_gtp_c, :M_gdp_c, :M_pi_c,
]

"""
    syn3a_ladder_rung_config(rung::Integer) -> NamedTuple

Return the M10 degradation ladder specification for `rung ∈ 1:5`:
- Rung 1 (`:rung1_live`): live single-cell trajectories (`:transition`, `p_cap = 1.0`)
- Rung 2 (`:rung2_snapshot`): destructive snapshot scRNA-seq (`:marginal`, `p_cap = 1.0`)
- Rung 3 (`:rung3_dropout`): capture dropout (`:marginal`, `p_cap = 0.15`)
- Rung 4 (`:rung4_sparse`): sparser timepoints every 10 min (`[10, 20, 30, 40, 50]`)
- Rung 5 (`:rung5_bulk_panel`): bulk-only (`streams = (:bulk,)`), 11-pool LC-MS panel
"""
function syn3a_ladder_rung_config(rung::Integer)
    r = Int(rung)
    if r == 1
        return (rung = 1, name = :rung1_live, tx_mode = :transition, p_cap = 1.0,
                tx_obs_minutes = nothing, bulk_obs_minutes = collect(1:52),
                panel = copy(SYN3A_M15_PANEL), streams = (:tx, :bulk),
                label = "Live single-cell (baseline)")
    elseif r == 2
        return (rung = 2, name = :rung2_snapshot, tx_mode = :marginal, p_cap = 1.0,
                tx_obs_minutes = collect(1:52), bulk_obs_minutes = collect(1:52),
                panel = copy(SYN3A_M15_PANEL), streams = (:tx, :bulk),
                label = "Destructive snapshot scRNA-seq")
    elseif r == 3
        return (rung = 3, name = :rung3_dropout, tx_mode = :marginal, p_cap = SYN3A_M10_PCAP,
                tx_obs_minutes = collect(1:52), bulk_obs_minutes = collect(1:52),
                panel = copy(SYN3A_M15_PANEL), streams = (:tx, :bulk),
                label = "Capture dropout (p_cap = 0.15)")
    elseif r == 4
        return (rung = 4, name = :rung4_sparse, tx_mode = :marginal, p_cap = SYN3A_M10_PCAP,
                tx_obs_minutes = copy(SYN3A_M10_SPARSE_MINUTES),
                bulk_obs_minutes = copy(SYN3A_M10_SPARSE_MINUTES),
                panel = copy(SYN3A_M15_PANEL), streams = (:tx, :bulk),
                label = "Sparser timepoints (every 10 min)")
    elseif r == 5
        return (rung = 5, name = :rung5_bulk_panel, tx_mode = :marginal, p_cap = SYN3A_M10_PCAP,
                tx_obs_minutes = copy(SYN3A_M10_SPARSE_MINUTES),
                bulk_obs_minutes = copy(SYN3A_M10_SPARSE_MINUTES),
                panel = copy(SYN3A_M10_SUBSET_PANEL), streams = (:bulk,),
                label = "Bulk-only, 11-pool LC-MS panel")
    else
        throw(ArgumentError("rung must be in 1:5, got $rung"))
    end
end

"""
    syn3a_degradation_setup(ds, rung::Integer; model = syn3a_model(),
                            mf = build_syn3a_mean_field(model; dntp_throttle_K = SYN3A_DNTP_THROTTLE_K),
                            rng = Xoshiro(10_20261222),
                            thinned_transcripts = nothing, kwargs...) -> Syn3AMixedSetup

Build the [`Syn3AMixedSetup`](@ref) corresponding to M10 ladder `rung ∈ 1:5` on dataset `ds`.
If `thinned_transcripts` is supplied, it replaces `ds.transcripts` when `p_cap < 1.0` so
multiple rungs (e.g. Rungs 3 and 4) share the exact same thinned realization.
"""
function syn3a_degradation_setup(ds, rung::Integer;
                                 model::Syn3AModel = syn3a_model(),
                                 mf::Syn3AMeanField = build_syn3a_mean_field(
                                     model; dntp_throttle_K = SYN3A_DNTP_THROTTLE_K),
                                 rng::AbstractRNG = Xoshiro(10_20261222),
                                 thinned_transcripts = nothing,
                                 kwargs...)
    cfg = syn3a_ladder_rung_config(rung)
    M = length(ds.times)
    default_tx_obs = cfg.rung == 1 ? nothing :
                     (cfg.rung <= 3 ? collect(1:M) : cfg.tx_obs_minutes)
    default_bulk_obs = cfg.rung <= 3 ? collect(1:M) : cfg.bulk_obs_minutes

    kw = Dict{Symbol, Any}(
        :model => model,
        :mf => mf,
        :panel => cfg.panel,
        :tx_mode => cfg.tx_mode,
        :p_cap => cfg.p_cap,
        :tx_obs_minutes => default_tx_obs,
        :bulk_obs_minutes => default_bulk_obs,
        :streams => cfg.streams,
    )
    for (k, v) in kwargs
        if k === :obs_minutes
            kw[:tx_obs_minutes] = v
            kw[:bulk_obs_minutes] = v
        else
            kw[k] = v
        end
    end

    p_cap_eff = Float64(kw[:p_cap])
    ds_eff = if p_cap_eff < 1.0
        tr = if thinned_transcripts !== nothing
            size(thinned_transcripts) == size(ds.transcripts) ||
                throw(DimensionMismatch("thinned_transcripts is $(size(thinned_transcripts)), expected $(size(ds.transcripts))"))
            Array{Int, 3}(thinned_transcripts)
        else
            syn3a_thin_transcripts(rng, Array{Int, 3}(ds.transcripts), p_cap_eff)
        end
        (; times = ds.times, panel = ds.panel, bulk = ds.bulk, genes = ds.genes, transcripts = tr)
    else
        ds
    end

    return syn3a_mixed_setup(ds_eff; kw...)
end

# ---------------------------------------------------------------------------------------
# Laplace draws & posterior comparison metrics

"""
    syn3a_laplace_draws(rng, x_map, Σ, n; s = nothing) -> NamedTuple

Draw `n` samples from `MvNormal(x_map, Symmetric(Σ))`, clamping coordinates to
`syn3a_mixed_box(s)` if `s !== nothing` (recording `n_clamped`). Returns
`(samples, pd, n_clamped)` where `pd` is a [`PosteriorDraws`](@ref) with
`pd.values = exp.(samples[:, 1:end-1])` and `pd.sigma_b = exp.(samples[:, end])`.
"""
function syn3a_laplace_draws(rng::AbstractRNG, x_map::AbstractVector{<:Real},
                             Σ::AbstractMatrix{<:Real}, n::Integer;
                             s::Union{Nothing, Syn3AMixedSetup} = nothing)
    n_int = Int(n)
    n_int >= 1 || throw(ArgumentError("n must be at least 1, got $n"))
    D = length(x_map)
    D >= 2 || throw(ArgumentError("x_map must have length >= 2 (block + log_sigma_b), got $D"))
    size(Σ) == (D, D) || throw(DimensionMismatch("Σ is $(size(Σ)), expected ($D, $D)"))
    s === nothing || D == length(s.block) + 1 ||
        throw(DimensionMismatch("x_map has length $D, expected $(length(s.block) + 1)"))

    dist = MvNormal(Float64.(collect(x_map)), Matrix{Float64}(Symmetric(Float64.(Σ))))
    samples = Matrix{Float64}(permutedims(rand(rng, dist, n_int)))

    n_clamped = 0
    if s !== nothing
        lo, hi = syn3a_mixed_box(s)
        @inbounds for i in 1:n_int
            clamped = false
            for d in 1:D
                xi = samples[i, d]
                if xi < lo[d]
                    samples[i, d] = lo[d]
                    clamped = true
                elseif xi > hi[d]
                    samples[i, d] = hi[d]
                    clamped = true
                end
            end
            clamped && (n_clamped += 1)
        end
    end

    pnames = s === nothing ? Symbol[Symbol("x_$d") for d in 1:(D - 1)] : Symbol.(s.block_names)
    pd = PosteriorDraws(pnames,
                        exp.(samples[:, 1:(D - 1)]),
                        exp.(samples[:, D]),
                        ones(Int, n_int),
                        collect(1:n_int),
                        nothing,
                        nothing,
                        (; kind = :laplace))
    return (samples = samples, pd = pd, n_clamped = n_clamped)
end

"""
    wasserstein_1d(u, v) -> Float64

Exact empirical 1D Wasserstein-1 distance `∫ |F_n(x) - G_m(x)| dx` between two
one-dimensional empirical samples `u` and `v` (supports arbitrary unequal sample sizes).
"""
function wasserstein_1d(u::AbstractVector{<:Real}, v::AbstractVector{<:Real})
    !isempty(u) && !isempty(v) || throw(ArgumentError("u and v must be non-empty"))
    us = sort(Float64.(collect(u)))
    vs = sort(Float64.(collect(v)))
    all(isfinite, us) && all(isfinite, vs) || throw(ArgumentError("u and v must be finite"))
    n = length(us)
    m = length(vs)
    inv_n = 1.0 / Float64(n)
    inv_m = 1.0 / Float64(m)

    i = 1
    j = 1
    fn = 0.0
    gm = 0.0
    x_prev = min(us[1], vs[1])
    w1 = 0.0
    @inbounds while i <= n || j <= m
        if i <= n && (j > m || us[i] <= vs[j])
            x_next = us[i]
            w1 += abs(fn - gm) * (x_next - x_prev)
            fn = Float64(i) * inv_n
            i += 1
        else
            x_next = vs[j]
            w1 += abs(fn - gm) * (x_next - x_prev)
            gm = Float64(j) * inv_m
            j += 1
        end
        x_prev = x_next
    end
    return w1
end

"""
    gaussian_kl(μ1, Σ1, μ2, Σ2) -> Float64

Exact multivariate Gaussian KL divergence `D_KL(N(μ1, Σ1) || N(μ2, Σ2))`.
"""
function gaussian_kl(μ1::AbstractVector{<:Real}, Σ1::AbstractMatrix{<:Real},
                     μ2::AbstractVector{<:Real}, Σ2::AbstractMatrix{<:Real})
    D = length(μ1)
    length(μ2) == D || throw(DimensionMismatch("μ2 has length $(length(μ2)), expected $D"))
    size(Σ1) == (D, D) && size(Σ2) == (D, D) ||
        throw(DimensionMismatch("Σ1 and Σ2 must be ($D, $D)"))
    C1 = cholesky(Symmetric(Float64.(Σ1)))
    C2 = cholesky(Symmetric(Float64.(Σ2)))
    diff = Float64.(collect(μ2)) .- Float64.(collect(μ1))
    quad = dot(diff, C2 \ diff)
    Linv1 = C2.L \ C1.L
    tr_term = sum(abs2, Linv1)
    logdet_term = logdet(C2) - logdet(C1)
    return max(0.0, 0.5 * (tr_term + quad - Float64(D) + logdet_term))
end

"""
    syn3a_compare_posteriors(X_lap, X_nuts, x_true; prior_sd) -> NamedTuple

Compare Laplace (`X_lap`, `N_lap × D`) and NUTS (`X_nuts`, `N_nuts × D`) log-scale
posterior draw matrices against truth `x_true` (`D`) and prior standard deviations
`prior_sd` (`D`). Returns per-coordinate recovery & shape diagnostics (with `kurt_nuts`
as excess kurtosis `mean((x - μ)^4)/σ^4 - 3`) and multivariate `kl_lap_nuts`,
`kl_nuts_lap`, `d2_lap`, `d2_nuts`.
"""
function syn3a_compare_posteriors(X_lap::AbstractMatrix{<:Real},
                                  X_nuts::AbstractMatrix{<:Real},
                                  x_true::AbstractVector{<:Real};
                                  prior_sd::AbstractVector{<:Real})
    D = length(x_true)
    size(X_lap, 2) == D && size(X_nuts, 2) == D && length(prior_sd) == D ||
        throw(DimensionMismatch("column counts and x_true/prior_sd lengths must all equal $D"))
    size(X_lap, 1) >= 2 && size(X_nuts, 1) >= 2 ||
        throw(ArgumentError("X_lap and X_nuts must each have at least 2 rows"))
    all(>(0), prior_sd) || throw(ArgumentError("prior_sd entries must be positive"))

    Xl = Float64.(X_lap)
    Xn = Float64.(X_nuts)
    xt = Float64.(collect(x_true))
    psd = Float64.(collect(prior_sd))

    mean_lap = Vector{Float64}(undef, D)
    sd_lap = Vector{Float64}(undef, D)
    mean_nuts = Vector{Float64}(undef, D)
    sd_nuts = Vector{Float64}(undef, D)
    shift_sd = Vector{Float64}(undef, D)
    sd_ratio = Vector{Float64}(undef, D)
    w1 = Vector{Float64}(undef, D)
    z_lap = Vector{Float64}(undef, D)
    z_nuts = Vector{Float64}(undef, D)
    cov50 = Vector{Bool}(undef, D)
    cov90 = Vector{Bool}(undef, D)
    cov95 = Vector{Bool}(undef, D)
    contraction_lap = Vector{Float64}(undef, D)
    contraction_nuts = Vector{Float64}(undef, D)
    skew_nuts = Vector{Float64}(undef, D)
    kurt_nuts = Vector{Float64}(undef, D)

    for j in 1:D
        ul = view(Xl, :, j)
        un = view(Xn, :, j)
        μl = mean(ul)
        sl = std(ul)
        μn = mean(un)
        sn = std(un)
        mean_lap[j] = μl
        sd_lap[j] = sl
        mean_nuts[j] = μn
        sd_nuts[j] = sn
        shift_sd[j] = sn > 0 ? (μl - μn) / sn : NaN
        sd_ratio[j] = sn > 0 ? sl / sn : NaN
        w1[j] = wasserstein_1d(ul, un)
        z_lap[j] = sl > 0 ? (μl - xt[j]) / sl : NaN
        z_nuts[j] = sn > 0 ? (μn - xt[j]) / sn : NaN
        cov50[j] = quantile(un, 0.25) <= xt[j] <= quantile(un, 0.75)
        cov90[j] = quantile(un, 0.05) <= xt[j] <= quantile(un, 0.95)
        cov95[j] = quantile(un, 0.025) <= xt[j] <= quantile(un, 0.975)
        contraction_lap[j] = 1.0 - (sl * sl) / (psd[j] * psd[j])
        contraction_nuts[j] = 1.0 - (sn * sn) / (psd[j] * psd[j])

        m2 = mean((x - μn)^2 for x in un)
        if m2 > 0
            σp = sqrt(m2)
            skew_nuts[j] = mean(((x - μn) / σp)^3 for x in un)
            kurt_nuts[j] = mean(((x - μn) / σp)^4 for x in un) - 3.0
        else
            skew_nuts[j] = NaN
            kurt_nuts[j] = NaN
        end
    end

    Σ_lap = cov(Xl)
    Σ_nuts = cov(Xn)
    Cl = cholesky(Symmetric(Σ_lap); check = false)
    Cn = cholesky(Symmetric(Σ_nuts); check = false)
    kl_lap_nuts = (issuccess(Cl) && issuccess(Cn)) ? gaussian_kl(mean_lap, Σ_lap, mean_nuts, Σ_nuts) : NaN
    kl_nuts_lap = (issuccess(Cl) && issuccess(Cn)) ? gaussian_kl(mean_nuts, Σ_nuts, mean_lap, Σ_lap) : NaN
    d2_lap = issuccess(Cl) ? dot(xt .- mean_lap, Cl \ (xt .- mean_lap)) : NaN
    d2_nuts = issuccess(Cn) ? dot(xt .- mean_nuts, Cn \ (xt .- mean_nuts)) : NaN

    return (
        mean_lap = mean_lap,
        sd_lap = sd_lap,
        mean_nuts = mean_nuts,
        sd_nuts = sd_nuts,
        shift_sd = shift_sd,
        sd_ratio = sd_ratio,
        w1 = w1,
        z_lap = z_lap,
        z_nuts = z_nuts,
        cov50 = cov50,
        cov90 = cov90,
        cov95 = cov95,
        contraction_lap = contraction_lap,
        contraction_nuts = contraction_nuts,
        skew_nuts = skew_nuts,
        kurt_nuts = kurt_nuts,
        kl_lap_nuts = kl_lap_nuts,
        kl_nuts_lap = kl_nuts_lap,
        d2_lap = d2_lap,
        d2_nuts = d2_nuts,
    )
end

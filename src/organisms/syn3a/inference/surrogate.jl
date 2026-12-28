# M17 (KIM-190): Differentiable learned surrogate swapping `Syn3AMeanField` under the
# exact same `Syn3AMixedSetup` interface contract and declared-reduction manifest.
#
# Architecture:
#   Replaces the stiff 2,661-species `Syn3AMeanField` ODE + segment-adjoint solve with a
#   differentiable surrogate mapping log-multiplier block parameters `u = x[1:B]` directly
#   to the three mechanistic boundary quantities consumed by `Syn3AMixedSetup`:
#     1. `log_bulk(u)`      ∈ ℝ^(P × M)   — log(max(x_panel, floor)) for the bulk factor
#     2. `log_tx_birth(u)`  ∈ ℝ^(G × M)   — log(k_tx * G_bar) for the birth-death factor
#     3. `log_deg(u)`       ∈ ℝ^(G × M)   — log(μ_deg) for the birth-death factor
#
#   Each output stream uses exact OLS linear detrending in `u` (capturing exact linear
#   scaling in `rnaPolKcat`, `mRNA_deg`, and first-order sensitivities with zero truncation),
#   optional per-row residual standardization (preventing high-variance glycolytic pools
#   from drowning out low-variance diagnostic pools such as `M_chsterol_c`), orthonormal
#   SVD compression of the nonlinear residual, and a dedicated smooth differentiable
#   regressor per stream (`KernelRegressor`: anisotropic C² Matérn-5/2 GP with GLS
#   quadratic mean, or `MLPRegressor`: 2-hidden-layer tanh MLP).
#
#   The mechanistic closed-form 60 s birth-death transcript likelihood, the mechanistic
#   bulk lognormal/delta-method likelihood with (δ, S, R), and the native full-cell engine
#   for PPC / forward prediction remain completely unchanged.

# ---------------------------------------------------------------------------------------
# Boundary extraction from mechanistic Syn3AMeanField

"""
    syn3a_surrogate_extract(s::Syn3AMixedSetup, u::AbstractVector{<:Real}) -> NamedTuple

Evaluate the mechanistic `Syn3AMeanField` at log-multiplier block `u` (`length(u) == B`)
and extract the exact boundary vectors consumed by the bulk and transcript likelihoods:
`(ok, log_bulk, log_tx_birth, log_deg, elapsed_s)`.
"""
function syn3a_surrogate_extract(s::Syn3AMixedSetup{<:Syn3AMeanField}, u::AbstractVector{<:Real})
    B = length(s.block)
    length(u) == B || throw(DimensionMismatch("u has length $(length(u)), expected $B"))
    xf = vcat(Float64.(u), s.sigma_prior.μ)
    θ = syn3a_mixed_theta(s, xf)
    t0 = time_ns()
    fwd = try
        syn3a_forward_store(s.mf, θ; tend = s.horizon, abstol = s.abstol, reltol = s.reltol,
                            jac = s.jac, maxiters = s.maxiters)
    catch e
        e isa Union{InterruptException, OutOfMemoryError} && rethrow()
        return (ok = false, log_bulk = Float64[], log_tx_birth = Float64[],
                log_deg = Float64[], elapsed_s = (time_ns() - t0) * 1e-9)
    end
    elapsed_s = (time_ns() - t0) * 1e-9
    log_bulk = _syn3a_mean_field_log_bulk(s, fwd.saves)
    G = length(s.genes)
    M = s.M
    log_tx = Vector{Float64}(undef, G * M)
    log_deg = Vector{Float64}(undef, G * M)
    @inbounds for i in 1:M
        mn = fwd.segs[i].mn
        xm = fwd.segs[i].xm
        sv = fwd.saves[i]
        base = (i - 1) * G
        for g in 1:G
            ig = s.tx_gene_state[g]
            b = mn.k[s.tx_rx[g]] * 0.5 * (xm[ig] + sv[ig])
            μ = mn.k[s.deg_rx[g]]
            if !(isfinite(b) && b > 0.0 && isfinite(μ) && μ > 0.0)
                return (ok = false, log_bulk = Float64[], log_tx_birth = Float64[],
                        log_deg = Float64[], elapsed_s = elapsed_s)
            end
            log_tx[base + g] = log(b)
            log_deg[base + g] = log(μ)
        end
    end
    ok = all(isfinite, log_bulk) && all(isfinite, log_tx) && all(isfinite, log_deg)
    return (ok = ok, log_bulk = log_bulk, log_tx_birth = log_tx, log_deg = log_deg,
            elapsed_s = elapsed_s)
end

"""
    syn3a_surrogate_viable_mask(Y_bulk::AbstractMatrix{<:Real}; min_log_pool = 0.5) -> BitVector

Return a boolean mask identifying training trajectories that remain on the viable
metabolic manifold (`minimum(Y_bulk[:, n]) > min_log_pool`), excluding crashed cells whose
metabolite pools hit the `floor = 1.0` (`log = 0`) depletion cliff.
"""
function syn3a_surrogate_viable_mask(Y_bulk::AbstractMatrix{<:Real}; min_log_pool::Real = 0.5)
    N = size(Y_bulk, 2)
    mask = falses(N)
    thr = Float64(min_log_pool)
    for n in 1:N
        v = view(Y_bulk, :, n)
        mask[n] = all(isfinite, v) && minimum(v) > thr
    end
    return mask
end

# ---------------------------------------------------------------------------------------
# Stream compression: exact linear skip + optional row standardization + residual SVD

struct _SurrogateStreamBlock
    b0::Vector{Float64}         # D_out
    B1::Matrix{Float64}         # D_out × B (in standardized input z)
    row_scale::Vector{Float64}  # D_out (1.0 when unstandardized)
    V::Matrix{Float64}          # D_out × k (orthonormal basis of R ./ row_scale)
    k::Int
    trunc_rmse::Float64         # training residual RMSE in original units after rank-k SVD
end

function _fit_stream_block(Y::Matrix{Float64}, Z::Matrix{Float64};
                           max_rank::Int = 32, energy_tol::Float64 = 1.0 - 1e-8,
                           rmse_tol::Float64 = 1e-6, standardize_rows::Bool = false)
    D_out, N = size(Y)
    B = size(Z, 1)
    size(Z, 2) == N || throw(DimensionMismatch("Z columns ($(size(Z, 2))) != Y columns ($N)"))
    Φ1 = vcat(ones(1, N), Z)
    G1 = Φ1 * Φ1'
    @inbounds for i in 1:(B + 1)
        G1[i, i] += 1e-12
    end
    W_lin = (Y * Φ1') / G1
    b0 = Vector{Float64}(W_lin[:, 1])
    B1 = Matrix{Float64}(W_lin[:, 2:(B + 1)])
    R = Y .- b0 .- B1 * Z
    total_ss = sum(abs2, R)
    row_scale = ones(Float64, D_out)
    if total_ss <= (rmse_tol^2) * length(R) || max_rank == 0 || N <= 2
        V = zeros(Float64, D_out, 0)
        C = zeros(Float64, 0, N)
        return _SurrogateStreamBlock(b0, B1, row_scale, V, 0, sqrt(total_ss / length(R))), C
    end
    if standardize_rows
        @inbounds for i in 1:D_out
            row_scale[i] = max(std(view(R, i, :)), 1e-3)
        end
    end
    Rn = standardize_rows ? (R ./ row_scale) : R
    total_ss_n = sum(abs2, Rn)
    F = svd(Rn)
    s2 = F.S .^ 2
    lim = min(max_rank, length(F.S), N - 1)
    cum = 0.0
    k = lim
    for j in 1:lim
        cum += s2[j]
        rem = max(0.0, total_ss_n - cum)
        if cum / max(total_ss_n, 1e-30) >= energy_tol || sqrt(rem / length(Rn)) <= rmse_tol
            k = j
            break
        end
    end
    V = Matrix{Float64}(F.U[:, 1:k])
    C = V' * Rn
    R_rec = standardize_rows ? (row_scale .* (V * C)) : (V * C)
    trunc_rmse = sqrt(mean(abs2, R .- R_rec))
    return _SurrogateStreamBlock(b0, B1, row_scale, V, k, trunc_rmse), C
end

# ---------------------------------------------------------------------------------------
# Differentiable Regressor Head 1: Anisotropic C² Matérn-5/2 GP with GLS quadratic mean

const _SQRT5 = sqrt(5.0)
const _FIVE_THIRDS = 5.0 / 3.0

_poly2_dim(B::Int) = 1 + B + div(B * (B + 1), 2)

function _poly2_eval(z::AbstractVector{Float64})
    B = length(z)
    ϕ = Vector{Float64}(undef, _poly2_dim(B))
    ϕ[1] = 1.0
    @inbounds for j in 1:B
        ϕ[1 + j] = z[j]
    end
    idx = 1 + B
    @inbounds for i in 1:B
        zi = z[i]
        for j in i:B
            idx += 1
            ϕ[idx] = zi * z[j]
        end
    end
    return ϕ
end

function _poly2_eval_and_jac(z::AbstractVector{Float64})
    B = length(z)
    P = _poly2_dim(B)
    ϕ = Vector{Float64}(undef, P)
    J = zeros(Float64, P, B)
    ϕ[1] = 1.0
    @inbounds for j in 1:B
        ϕ[1 + j] = z[j]
        J[1 + j, j] = 1.0
    end
    idx = 1 + B
    @inbounds for i in 1:B
        zi = z[i]
        for j in i:B
            idx += 1
            ϕ[idx] = zi * z[j]
            if i == j
                J[idx, i] = 2.0 * zi
            else
                J[idx, i] = z[j]
                J[idx, j] = zi
            end
        end
    end
    return ϕ, J
end

"""
    KernelRegressor

Anisotropic C² Matérn-5/2 Gaussian Process / kernel ridge regressor with a degree-2
polynomial mean in standardized coordinates `z`. Both `y(z)` and its exact analytic
Jacobian `∂y/∂z` are smooth everywhere (including at training points, where the `1/r`
factor in the Matérn-5/2 derivative cancels identically).
"""
struct KernelRegressor
    Z_tr::Matrix{Float64}      # B × N
    ell::Vector{Float64}       # B positive lengthscales
    nugget::Float64            # jitter λ
    use_poly2::Bool
    W_poly::Matrix{Float64}    # K × P_poly (or K × 0)
    A::Matrix{Float64}         # K × N kernel weights
    K_chol::Cholesky{Float64, Matrix{Float64}}
    loo_rmse::Float64          # LOO-CV RMSE across latent coordinates
end

function _matern52_matrix(Z::Matrix{Float64}, ell::Vector{Float64}, nugget::Float64)
    B, N = size(Z)
    inv_ell2 = 1.0 ./ (ell .^ 2)
    K = Matrix{Float64}(undef, N, N)
    @inbounds for j in 1:N
        K[j, j] = 1.0 + nugget
        for i in (j + 1):N
            r2 = 0.0
            for d in 1:B
                diff = Z[d, i] - Z[d, j]
                r2 += diff * diff * inv_ell2[d]
            end
            r = sqrt(r2)
            a = _SQRT5 * r
            v = (1.0 + a + _FIVE_THIRDS * r2) * exp(-a)
            K[i, j] = v
            K[j, i] = v
        end
    end
    return K
end

function _solve_kernel_system(Z::Matrix{Float64}, C::Matrix{Float64}, ell::Vector{Float64},
                              nugget::Float64, use_poly2::Bool, weights::Vector{Float64})
    B, N = size(Z)
    K_out = size(C, 1)
    Kmat = _matern52_matrix(Z, ell, nugget)
    chol = cholesky(Symmetric(Kmat); check = false)
    issuccess(chol) || return nothing
    min_u = minimum(diag(chol.U))
    min_u * min_u >= 1e-10 || return nothing

    K_inv = chol \ Matrix{Float64}(I, N, N)
    if use_poly2
        P = _poly2_dim(B)
        Φ = Matrix{Float64}(undef, P, N)
        for n in 1:N
            Φ[:, n] = _poly2_eval(view(Z, :, n))
        end
        Kinv_ΦT = K_inv * Φ'
        H = Symmetric(Φ * Kinv_ΦT + 1e-8 * I)
        H_chol = cholesky(H; check = false)
        issuccess(H_chol) || return nothing
        W_poly = (C * Kinv_ΦT) / H_chol
        R = C .- W_poly * Φ
        A = R * K_inv
        M_proj = H_chol \ Kinv_ΦT'
        p_diag = Vector{Float64}(undef, N)
        @inbounds for n in 1:N
            v = K_inv[n, n]
            for p in 1:P
                v -= Kinv_ΦT[n, p] * M_proj[p, n]
            end
            p_diag[n] = v
        end
    else
        W_poly = zeros(Float64, K_out, 0)
        A = C * K_inv
        p_diag = diag(K_inv)
    end

    if any(d -> !isfinite(d) || d <= 1e-12, p_diag)
        return nothing
    end
    c_scale_max = max(maximum(abs, C), 1.0)
    maximum(abs, A) <= 1e4 * c_scale_max || return nothing

    w_sse = 0.0
    @inbounds for n in 1:N
        inv_d = 1.0 / p_diag[n]
        for k in 1:K_out
            e = A[k, n] * inv_d
            w_sse += weights[k] * e * e
        end
    end
    loo_score = sqrt(w_sse / max(N * sum(weights), 1e-30))
    return (W_poly = W_poly, A = A, chol = chol, loo_score = loo_score)
end

function _fit_kernel_regressor(Z::Matrix{Float64}, C::Matrix{Float64};
                               weights::Vector{Float64} = ones(size(C, 1)),
                               use_poly2::Bool = (size(Z, 2) >= _poly2_dim(size(Z, 1)) + 12),
                               tune_ard::Bool = true)
    B, N = size(Z)
    K_out = size(C, 1)
    if K_out == 0
        chol = cholesky(Symmetric(Matrix{Float64}(I, N, N)))
        return KernelRegressor(copy(Z), ones(B), 1e-8, false, zeros(0, 0), zeros(0, N), chol, 0.0)
    end

    best_ell = fill(2.5, B)
    best_nug = 1e-7
    best_sol = nothing
    best_score = Inf

    for ell0 in (0.8, 1.5, 2.5, 4.0, 6.0)
        for nug in (1e-8, 1e-6, 1e-4)
            sol = _solve_kernel_system(Z, C, fill(ell0, B), nug, use_poly2, weights)
            if sol !== nothing && sol.loo_score < best_score
                best_score = sol.loo_score
                best_ell = fill(ell0, B)
                best_nug = nug
                best_sol = sol
            end
        end
    end
    best_sol === nothing && error("KernelRegressor fit failed for all initial hyperparameters")

    if tune_ard
        log_ell = log.(best_ell)
        log_nug = log(best_nug)
        for step in (0.45, 0.20, 0.08)
            improved = true
            rounds = 0
            while improved && rounds < 4
                improved = false
                rounds += 1
                for d in 1:B
                    for sgn in (-1.0, 1.0)
                        cand = copy(log_ell)
                        cand[d] = clamp(cand[d] + sgn * step, log(0.25), log(25.0))
                        sol = _solve_kernel_system(Z, C, exp.(cand), exp(log_nug), use_poly2, weights)
                        if sol !== nothing && sol.loo_score < best_score * (1.0 - 1e-5)
                            best_score = sol.loo_score
                            log_ell = cand
                            best_sol = sol
                            improved = true
                            break
                        end
                    end
                end
                for sgn in (-1.0, 1.0)
                    cand_nug = clamp(log_nug + sgn * (2.0 * step), log(1e-9), log(1e-2))
                    sol = _solve_kernel_system(Z, C, exp.(log_ell), exp(cand_nug), use_poly2, weights)
                    if sol !== nothing && sol.loo_score < best_score * (1.0 - 1e-5)
                        best_score = sol.loo_score
                        log_nug = cand_nug
                        best_sol = sol
                        improved = true
                        break
                    end
                end
            end
        end
        best_ell = exp.(log_ell)
        best_nug = exp(log_nug)
    end

    return KernelRegressor(copy(Z), best_ell, best_nug, use_poly2,
                           best_sol.W_poly, best_sol.A, best_sol.chol, best_score)
end

function _regressor_eval(reg::KernelRegressor, z::Vector{Float64})
    K_out = size(reg.A, 1)
    K_out == 0 && return Float64[]
    B, N = size(reg.Z_tr)
    inv_ell2 = 1.0 ./ (reg.ell .^ 2)
    kv = Vector{Float64}(undef, N)
    @inbounds for n in 1:N
        r2 = 0.0
        for d in 1:B
            diff = z[d] - reg.Z_tr[d, n]
            r2 += diff * diff * inv_ell2[d]
        end
        r = sqrt(r2)
        a = _SQRT5 * r
        kv[n] = (1.0 + a + _FIVE_THIRDS * r2) * exp(-a)
    end
    y = reg.A * kv
    if reg.use_poly2
        ϕ = _poly2_eval(z)
        mul!(y, reg.W_poly, ϕ, 1.0, 1.0)
    end
    return y
end

function _regressor_eval_and_jac(reg::KernelRegressor, z::Vector{Float64})
    K_out = size(reg.A, 1)
    B = length(z)
    K_out == 0 && return (Float64[], zeros(Float64, 0, B))
    N = size(reg.Z_tr, 2)
    inv_ell2 = 1.0 ./ (reg.ell .^ 2)
    kv = Vector{Float64}(undef, N)
    Jk = Matrix{Float64}(undef, N, B)
    @inbounds for n in 1:N
        r2 = 0.0
        for d in 1:B
            diff = z[d] - reg.Z_tr[d, n]
            r2 += diff * diff * inv_ell2[d]
        end
        r = sqrt(r2)
        a = _SQRT5 * r
        ea = exp(-a)
        kv[n] = (1.0 + a + _FIVE_THIRDS * r2) * ea
        c_grad = -_FIVE_THIRDS * (1.0 + a) * ea
        for d in 1:B
            Jk[n, d] = c_grad * (z[d] - reg.Z_tr[d, n]) * inv_ell2[d]
        end
    end
    y = reg.A * kv
    Jy = reg.A * Jk
    if reg.use_poly2
        ϕ, Jϕ = _poly2_eval_and_jac(z)
        mul!(y, reg.W_poly, ϕ, 1.0, 1.0)
        mul!(Jy, reg.W_poly, Jϕ, 1.0, 1.0)
    end
    return (y, Jy)
end

function _regressor_epistemic_var(reg::KernelRegressor, z::Vector{Float64})
    size(reg.A, 1) == 0 && return 0.0
    B, N = size(reg.Z_tr)
    inv_ell2 = 1.0 ./ (reg.ell .^ 2)
    kv = Vector{Float64}(undef, N)
    @inbounds for n in 1:N
        r2 = 0.0
        for d in 1:B
            diff = z[d] - reg.Z_tr[d, n]
            r2 += diff * diff * inv_ell2[d]
        end
        r = sqrt(r2)
        a = _SQRT5 * r
        kv[n] = (1.0 + a + _FIVE_THIRDS * r2) * exp(-a)
    end
    w = reg.K_chol \ kv
    return max(0.0, 1.0 - dot(kv, w))
end

# ---------------------------------------------------------------------------------------
# Differentiable Regressor Head 2: Pure-Julia Smooth 2-Hidden-Layer tanh MLP

"""
    MLPRegressor

Pure-Julia 2-hidden-layer `tanh` MLP (`B → H1 → H2 → K`) with exact analytical Jacobian
and L-BFGS training (zero external ML dependencies).
"""
struct MLPRegressor
    W1::Matrix{Float64}
    b1::Vector{Float64}
    W2::Matrix{Float64}
    b2::Vector{Float64}
    W3::Matrix{Float64}
    b3::Vector{Float64}
    c_scale::Vector{Float64}
    train_rmse::Float64
end

function _mlp_unpack(θ::AbstractVector{Float64}, B::Int, H1::Int, H2::Int, K::Int)
    i = 0
    W1 = reshape(@view(θ[(i + 1):(i + H1 * B)]), H1, B); i += H1 * B
    b1 = @view(θ[(i + 1):(i + H1)]); i += H1
    W2 = reshape(@view(θ[(i + 1):(i + H2 * H1)]), H2, H1); i += H2 * H1
    b2 = @view(θ[(i + 1):(i + H2)]); i += H2
    W3 = reshape(@view(θ[(i + 1):(i + K * H2)]), K, H2); i += K * H2
    b3 = @view(θ[(i + 1):(i + K)])
    return W1, b1, W2, b2, W3, b3
end

function _mlp_loss_and_grad!(g::Vector{Float64}, θ::Vector{Float64}, Z::Matrix{Float64},
                             Cn::Matrix{Float64}, w_k::Vector{Float64},
                             B::Int, H1::Int, H2::Int, K::Int, l2::Float64)
    N = size(Z, 2)
    W1, b1, W2, b2, W3, b3 = _mlp_unpack(θ, B, H1, H2, K)
    H1_mat = tanh.(W1 * Z .+ b1)
    H2_mat = tanh.(W2 * H1_mat .+ b2)
    Y_hat = W3 * H2_mat .+ b3
    E = Y_hat .- Cn
    inv_N = 1.0 / N
    loss = 0.5 * inv_N * sum(w_k .* vec(sum(abs2, E; dims = 2)))
    loss += 0.5 * l2 * (sum(abs2, W1) + sum(abs2, W2) + sum(abs2, W3))

    dY = (inv_N .* w_k) .* E
    dW3 = dY * H2_mat' .+ l2 .* W3
    db3 = vec(sum(dY; dims = 2))
    dH2 = (W3' * dY) .* (1.0 .- H2_mat .^ 2)
    dW2 = dH2 * H1_mat' .+ l2 .* W2
    db2 = vec(sum(dH2; dims = 2))
    dH1 = (W2' * dH2) .* (1.0 .- H1_mat .^ 2)
    dW1 = dH1 * Z' .+ l2 .* W1
    db1 = vec(sum(dH1; dims = 2))

    i = 0
    g[(i + 1):(i + H1 * B)] .= vec(dW1); i += H1 * B
    g[(i + 1):(i + H1)] .= db1; i += H1
    g[(i + 1):(i + H2 * H1)] .= vec(dW2); i += H2 * H1
    g[(i + 1):(i + H2)] .= db2; i += H2
    g[(i + 1):(i + K * H2)] .= vec(dW3); i += K * H2
    g[(i + 1):(i + K)] .= db3
    return loss
end

function _fit_mlp_regressor(Z::Matrix{Float64}, C::Matrix{Float64};
                            weights::Vector{Float64} = ones(size(C, 1)),
                            hidden::Tuple{Int, Int} = (48, 48),
                            l2::Float64 = 1e-6, maxiters::Int = 400,
                            rng::AbstractRNG = Xoshiro(17_001))
    B, N = size(Z)
    K = size(C, 1)
    H1, H2 = hidden
    if K == 0
        return MLPRegressor(zeros(H1, B), zeros(H1), zeros(H2, H1), zeros(H2),
                            zeros(0, H2), zeros(0), Float64[], 0.0)
    end
    c_scale = [max(std(view(C, k, :)), 1e-6) for k in 1:K]
    Cn = C ./ c_scale
    w_k = weights .* (c_scale .^ 2)
    w_k ./= max(mean(w_k), 1e-30)

    npar = H1 * B + H1 + H2 * H1 + H2 + K * H2 + K
    θ = zeros(Float64, npar)
    i = 0
    θ[(i + 1):(i + H1 * B)] .= randn(rng, H1 * B) .* sqrt(2.0 / (B + H1)); i += H1 * B + H1
    θ[(i + 1):(i + H2 * H1)] .= randn(rng, H2 * H1) .* sqrt(2.0 / (H1 + H2)); i += H2 * H1 + H2
    θ[(i + 1):(i + K * H2)] .= randn(rng, K * H2) .* sqrt(2.0 / (H2 + K))

    g = zeros(Float64, npar)
    f = _mlp_loss_and_grad!(g, θ, Z, Cn, w_k, B, H1, H2, K, l2)
    m_hist = 15
    s_hist = Vector{Float64}[]
    y_hist = Vector{Float64}[]
    ρ_hist = Float64[]
    θ_try = similar(θ)
    g_try = similar(g)

    for _ in 1:maxiters
        maximum(abs, g) <= 1e-7 && break
        nh = length(s_hist)
        d = if nh == 0
            -g ./ max(norm(g), 1.0)
        else
            q = copy(g)
            αs = zeros(Float64, nh)
            for j in nh:-1:1
                αs[j] = ρ_hist[j] * dot(s_hist[j], q)
                q .-= αs[j] .* y_hist[j]
            end
            γ = dot(s_hist[end], y_hist[end]) / max(dot(y_hist[end], y_hist[end]), 1e-18)
            r = γ .* q
            for j in 1:nh
                β = ρ_hist[j] * dot(y_hist[j], r)
                r .+= s_hist[j] .* (αs[j] - β)
            end
            -r
        end
        dg = dot(g, d)
        if dg >= 0
            empty!(s_hist); empty!(y_hist); empty!(ρ_hist)
            d = -g ./ max(norm(g), 1.0)
            dg = dot(g, d)
        end
        step = 1.0
        accepted = false
        f_new = f
        for _ in 1:24
            @. θ_try = θ + step * d
            f_new = _mlp_loss_and_grad!(g_try, θ_try, Z, Cn, w_k, B, H1, H2, K, l2)
            if isfinite(f_new) && f_new <= f + 1e-4 * step * dg
                accepted = true
                break
            end
            step *= 0.5
        end
        accepted || break
        sk = θ_try .- θ
        yk = g_try .- g
        sy = dot(sk, yk)
        if sy > 1e-14 * norm(sk) * norm(yk)
            if length(s_hist) == m_hist
                popfirst!(s_hist); popfirst!(y_hist); popfirst!(ρ_hist)
            end
            push!(s_hist, sk); push!(y_hist, yk); push!(ρ_hist, 1.0 / sy)
        end
        θ .= θ_try
        g .= g_try
        rel = abs(f - f_new) / max(abs(f), 1.0)
        f = f_new
        rel < 1e-12 && break
    end

    W1, b1, W2, b2, W3, b3 = _mlp_unpack(θ, B, H1, H2, K)
    H1_mat = tanh.(W1 * Z .+ b1)
    H2_mat = tanh.(W2 * H1_mat .+ b2)
    Y_hat = (W3 * H2_mat .+ b3) .* c_scale
    train_rmse = sqrt(mean(abs2, Y_hat .- C))
    return MLPRegressor(Matrix(W1), Vector(b1), Matrix(W2), Vector(b2),
                        Matrix(W3), Vector(b3), c_scale, train_rmse)
end

function _regressor_eval(reg::MLPRegressor, z::Vector{Float64})
    K = length(reg.c_scale)
    K == 0 && return Float64[]
    h1 = tanh.(reg.W1 * z .+ reg.b1)
    h2 = tanh.(reg.W2 * h1 .+ reg.b2)
    return (reg.W3 * h2 .+ reg.b3) .* reg.c_scale
end

function _regressor_eval_and_jac(reg::MLPRegressor, z::Vector{Float64})
    K = length(reg.c_scale)
    B = length(z)
    K == 0 && return (Float64[], zeros(Float64, 0, B))
    h1 = tanh.(reg.W1 * z .+ reg.b1)
    h2 = tanh.(reg.W2 * h1 .+ reg.b2)
    y = (reg.W3 * h2 .+ reg.b3) .* reg.c_scale
    dh1 = 1.0 .- h1 .^ 2
    dh2 = 1.0 .- h2 .^ 2
    J1 = dh1 .* reg.W1
    J2 = dh2 .* (reg.W2 * J1)
    Jy = reg.c_scale .* (reg.W3 * J2)
    return (y, Jy)
end

_regressor_epistemic_var(::MLPRegressor, z::Vector{Float64}) = NaN

# ---------------------------------------------------------------------------------------
# Syn3AMeanFieldSurrogate <: AbstractSyn3AMeanField

"""
    Syn3AMeanFieldSurrogate{R} <: AbstractSyn3AMeanField

Differentiable learned surrogate replacing [`Syn3AMeanField`](@ref) inside
[`Syn3AMixedSetup`](@ref) under the exact same parameter-block, panel, gene, and horizon
interface contract, carrying an explicit `:surrogate` reduction label alongside all
inherited mechanistic mean-field reductions.
"""
struct Syn3AMeanFieldSurrogate{R} <: AbstractSyn3AMeanField
    kind::Symbol
    label::String
    block_names::Vector{String}
    panel::Vector{Symbol}
    genes::Vector{Symbol}
    M::Int
    horizon::Float64
    floor::Float64
    u_mean::Vector{Float64}
    u_scale::Vector{Float64}
    u_min::Vector{Float64}
    u_max::Vector{Float64}
    n_train::Int
    bulk_block::_SurrogateStreamBlock
    tx_block::_SurrogateStreamBlock
    deg_block::_SurrogateStreamBlock
    reg_bulk::R
    reg_tx::R
    reg_deg::R
    val_metrics::NamedTuple
    base_declarations::Vector{ReductionLabel}
end

"""
    validate_surrogate_contract(surr, block_names, panel, genes, M, horizon, floor)

Verify that `surr::Syn3AMeanFieldSurrogate` satisfies the exact interface contract of a
[`Syn3AMixedSetup`](@ref). Throws `ArgumentError` naming the mismatch on any violation.
"""
function validate_surrogate_contract(surr::Syn3AMeanFieldSurrogate,
                                     block_names::Vector{String},
                                     panel::Vector{Symbol},
                                     genes::Vector{Symbol},
                                     M::Int, horizon::Float64, floor::Float64)
    surr.block_names == block_names || throw(ArgumentError(
        "Surrogate contract mismatch on block_names: surrogate expects $(surr.block_names), setup passed $block_names"))
    surr.panel == panel || throw(ArgumentError(
        "Surrogate contract mismatch on bulk panel: surrogate has $(length(surr.panel)) pools $(surr.panel), setup has $(length(panel)) pools $panel"))
    surr.genes == genes || throw(ArgumentError(
        "Surrogate contract mismatch on transcript genes: surrogate has $(length(surr.genes)) genes, setup has $(length(genes)) genes"))
    (surr.M == M && surr.horizon == horizon) || throw(ArgumentError(
        "Surrogate contract mismatch on time grid: surrogate has M=$(surr.M) (horizon=$(surr.horizon) s), setup has M=$M (horizon=$horizon s)"))
    surr.floor == floor || throw(ArgumentError(
        "Surrogate contract mismatch on log floor: surrogate has floor=$(surr.floor), setup has floor=$floor"))
    return nothing
end

function _syn3a_setup_mf(surr::Syn3AMeanFieldSurrogate, blk, bnames, panel, genes, M, horizon, floor)
    validate_surrogate_contract(surr, bnames, panel, genes, M, horizon, floor)
    return nothing
end

function route_declarations(surr::Syn3AMeanFieldSurrogate)
    ranks = (surr.bulk_block.k, surr.tx_block.k, surr.deg_block.k)
    vm = surr.val_metrics
    rmse_str = hasproperty(vm, :bulk_rmse) ?
        "val RMSE bulk=$(round(vm.bulk_rmse; sigdigits = 3)), tx=$(round(vm.tx_rmse; sigdigits = 3)), deg=$(round(vm.deg_rmse; sigdigits = 3))" :
        "val metrics unavailable"
    surr_label = ReductionLabel(
        :surrogate,
        :syn3a_mean_field_surrogate,
        "Syn3AMeanFieldSurrogate ($(surr.label), kind=:$(surr.kind)): replaces the " *
        "2,661-species mechanistic ODE + segment adjoint on $(length(surr.block_names)) block " *
        "parameters with a differentiable learned surrogate (n_train=$(surr.n_train), " *
        "residual PCA ranks $(ranks), $(rmse_str)); mechanistic birth-death transcript and " *
        "bulk likelihoods unchanged",
    )
    return vcat([surr_label], surr.base_declarations)
end

function _eval_stream(blk::_SurrogateStreamBlock, reg, z::Vector{Float64})
    y = blk.b0 .+ blk.B1 * z
    if blk.k > 0
        c = _regressor_eval(reg, z)
        vc = blk.V * c
        @inbounds for i in eachindex(y)
            y[i] += blk.row_scale[i] * vc[i]
        end
    end
    return y
end

function _eval_stream_and_jac(blk::_SurrogateStreamBlock, reg, z::Vector{Float64})
    y = blk.b0 .+ blk.B1 * z
    if blk.k > 0
        c, Jc = _regressor_eval_and_jac(reg, z)
        vc = blk.V * c
        @inbounds for i in eachindex(y)
            y[i] += blk.row_scale[i] * vc[i]
        end
        return y, Jc
    end
    return y, zeros(Float64, 0, length(z))
end

function _pullback_stream!(g_z::Vector{Float64}, blk::_SurrogateStreamBlock,
                           Jc::Matrix{Float64}, g_y::Vector{Float64})
    mul!(g_z, transpose(blk.B1), g_y, 1.0, 1.0)
    if blk.k > 0
        gs = blk.row_scale .* g_y
        g_c = transpose(blk.V) * gs
        mul!(g_z, transpose(Jc), g_c, 1.0, 1.0)
    end
    return g_z
end

"""
    syn3a_surrogate_eval(surr::Syn3AMeanFieldSurrogate, u::AbstractVector{<:Real}) -> NamedTuple

Evaluate `(log_bulk, log_tx_birth, log_deg)` at log-multiplier block `u`.
"""
function syn3a_surrogate_eval(surr::Syn3AMeanFieldSurrogate, u::AbstractVector{<:Real})
    B = length(surr.block_names)
    length(u) == B || throw(DimensionMismatch("u has length $(length(u)), expected $B"))
    z = (Float64.(u) .- surr.u_mean) ./ surr.u_scale
    return (
        log_bulk = _eval_stream(surr.bulk_block, surr.reg_bulk, z),
        log_tx_birth = _eval_stream(surr.tx_block, surr.reg_tx, z),
        log_deg = _eval_stream(surr.deg_block, surr.reg_deg, z),
    )
end

"""
    syn3a_surrogate_eval_and_jac(surr, u) -> NamedTuple

Evaluate `(log_bulk, log_tx_birth, log_deg, J_bulk, J_tx, J_deg)` at `u`.
"""
function syn3a_surrogate_eval_and_jac(surr::Syn3AMeanFieldSurrogate, u::AbstractVector{<:Real})
    B = length(surr.block_names)
    length(u) == B || throw(DimensionMismatch("u has length $(length(u)), expected $B"))
    z = (Float64.(u) .- surr.u_mean) ./ surr.u_scale
    yb, Jb = _eval_stream_and_jac(surr.bulk_block, surr.reg_bulk, z)
    yt, Jt = _eval_stream_and_jac(surr.tx_block, surr.reg_tx, z)
    yd, Jd = _eval_stream_and_jac(surr.deg_block, surr.reg_deg, z)
    return (log_bulk = yb, log_tx_birth = yt, log_deg = yd,
            J_bulk = Jb, J_tx = Jt, J_deg = Jd)
end

function _syn3a_surrogate_pullback(surr::Syn3AMeanFieldSurrogate, pred,
                                   g_bulk::Union{Nothing, Vector{Float64}},
                                   g_tx::Union{Nothing, Vector{Float64}},
                                   g_deg::Union{Nothing, Vector{Float64}})
    B = length(surr.block_names)
    g_z = zeros(Float64, B)
    g_bulk !== nothing && _pullback_stream!(g_z, surr.bulk_block, pred.J_bulk, g_bulk)
    g_tx !== nothing && _pullback_stream!(g_z, surr.tx_block, pred.J_tx, g_tx)
    g_deg !== nothing && _pullback_stream!(g_z, surr.deg_block, pred.J_deg, g_deg)
    return g_z ./ surr.u_scale
end

"""
    syn3a_surrogate_diagnostics(surr, u) -> NamedTuple

Return out-of-distribution diagnostics for `u` relative to `surr`'s training design:
whether `u` lies inside the training bounding box, normalized distance to the box, and
(for `KernelRegressor`) the maximum normalized GP epistemic variance factor across streams.
"""
function syn3a_surrogate_diagnostics(surr::Syn3AMeanFieldSurrogate, u::AbstractVector{<:Real})
    uf = Float64.(u)
    z = (uf .- surr.u_mean) ./ surr.u_scale
    in_train_box = all(i -> surr.u_min[i] <= uf[i] <= surr.u_max[i], eachindex(uf))
    box_overshoot = maximum(i -> max(0.0, surr.u_min[i] - uf[i], uf[i] - surr.u_max[i]) / surr.u_scale[i],
                            eachindex(uf))
    ep_b = _regressor_epistemic_var(surr.reg_bulk, z)
    ep_t = _regressor_epistemic_var(surr.reg_tx, z)
    epistemic_var = (isnan(ep_b) && isnan(ep_t)) ? NaN :
                    isnan(ep_b) ? ep_t : isnan(ep_t) ? ep_b : max(ep_b, ep_t)
    return (; in_train_box, box_overshoot, epistemic_var,
            epistemic_var_bulk = ep_b, epistemic_var_tx = ep_t)
end

# ---------------------------------------------------------------------------------------
# Fitting a Syn3AMeanFieldSurrogate from mechanistic training trajectories

"""
    fit_syn3a_surrogate(s, U_train, Y_bulk, Y_tx, Y_deg;
                        kind = :kernel, label = "primary",
                        max_ranks = (32, 32, 8), energy_tol = 1.0 - 1e-8,
                        rmse_tol = 1e-6, standardize_bulk = true,
                        val_data = nothing, tune_ard = true,
                        mlp_hidden = (64, 64), mlp_l2 = 1e-7,
                        mlp_maxiters = 500, rng = Xoshiro(17_001)) -> Syn3AMeanFieldSurrogate

Fit a differentiable [`Syn3AMeanFieldSurrogate`](@ref) matching the exact contract of
mechanistic `s::Syn3AMixedSetup{<:Syn3AMeanField}` from `N` training trajectories.
Each output stream (`bulk`, `tx`, `deg`) receives its own linear skip, residual SVD, and
differentiable regressor (`KernelRegressor` or `MLPRegressor`).
"""
function fit_syn3a_surrogate(s::Syn3AMixedSetup{<:Syn3AMeanField},
                             U_train::Matrix{Float64},
                             Y_bulk::Matrix{Float64},
                             Y_tx::Matrix{Float64},
                             Y_deg::Matrix{Float64};
                             kind::Symbol = :kernel,
                             label::AbstractString = "primary",
                             max_ranks::NTuple{3, Int} = (32, 32, 8),
                             energy_tol::Float64 = 1.0 - 1e-8,
                             rmse_tol::Float64 = 1e-6,
                             standardize_bulk::Bool = true,
                             val_data = nothing,
                             tune_ard::Bool = true,
                             mlp_hidden::Tuple{Int, Int} = (64, 64),
                             mlp_l2::Float64 = 1e-7,
                             mlp_maxiters::Int = 500,
                             rng::AbstractRNG = Xoshiro(17_001))
    kind in (:kernel, :mlp) || throw(ArgumentError("kind must be :kernel or :mlp, got :$kind"))
    B, N = size(U_train)
    B == length(s.block_names) || throw(DimensionMismatch("U_train has $B rows, expected $(length(s.block_names))"))
    size(Y_bulk) == (length(s.panel_rows) * s.M, N) || throw(DimensionMismatch("Y_bulk shape mismatch"))
    size(Y_tx) == (length(s.genes) * s.M, N) || throw(DimensionMismatch("Y_tx shape mismatch"))
    size(Y_deg) == (length(s.genes) * s.M, N) || throw(DimensionMismatch("Y_deg shape mismatch"))
    N >= 3 || throw(ArgumentError("need at least 3 training points, got $N"))

    u_mean = vec(mean(U_train; dims = 2))
    u_scale = [max(std(view(U_train, b, :)), 1e-6) for b in 1:B]
    u_min = vec(minimum(U_train; dims = 2))
    u_max = vec(maximum(U_train; dims = 2))
    Z = (U_train .- u_mean) ./ u_scale

    blk_bulk, C_bulk = _fit_stream_block(Y_bulk, Z; max_rank = max_ranks[1], energy_tol, rmse_tol,
                                         standardize_rows = standardize_bulk)
    blk_tx, C_tx = _fit_stream_block(Y_tx, Z; max_rank = max_ranks[2], energy_tol, rmse_tol,
                                     standardize_rows = false)
    blk_deg, C_deg = _fit_stream_block(Y_deg, Z; max_rank = max_ranks[3], energy_tol, rmse_tol,
                                       standardize_rows = false)

    fit_one(C, seed_shift) = if kind === :kernel
        _fit_kernel_regressor(Z, C; tune_ard = tune_ard)
    else
        _fit_mlp_regressor(Z, C; hidden = mlp_hidden, l2 = mlp_l2, maxiters = mlp_maxiters,
                           rng = Xoshiro(Int(rand(rng, UInt32)) + seed_shift))
    end

    reg_bulk = fit_one(C_bulk, 1)
    reg_tx   = fit_one(C_tx,   2)
    reg_deg  = fit_one(C_deg,  3)

    surr_tmp = Syn3AMeanFieldSurrogate(
        kind, String(label), copy(s.block_names), copy(s.panel), copy(s.genes),
        s.M, s.horizon, s.floor, u_mean, u_scale, u_min, u_max, N,
        blk_bulk, blk_tx, blk_deg, reg_bulk, reg_tx, reg_deg, (;), route_declarations(s.mf),
    )

    eval_set = val_data === nothing ? (U = U_train, Y_bulk = Y_bulk, Y_tx = Y_tx, Y_deg = Y_deg, is_val = false) :
                                      (U = val_data.U, Y_bulk = val_data.Y_bulk, Y_tx = val_data.Y_tx, Y_deg = val_data.Y_deg, is_val = true)
    n_ev = size(eval_set.U, 2)
    err_b = 0.0; max_b = 0.0
    err_t = 0.0; max_t = 0.0
    err_d = 0.0; max_d = 0.0
    for n in 1:n_ev
        pred = syn3a_surrogate_eval(surr_tmp, view(eval_set.U, :, n))
        db = pred.log_bulk .- view(eval_set.Y_bulk, :, n)
        dt = pred.log_tx_birth .- view(eval_set.Y_tx, :, n)
        dd = pred.log_deg .- view(eval_set.Y_deg, :, n)
        err_b += sum(abs2, db); max_b = max(max_b, maximum(abs, db))
        err_t += sum(abs2, dt); max_t = max(max_t, maximum(abs, dt))
        err_d += sum(abs2, dd); max_d = max(max_d, maximum(abs, dd))
    end
    vm = (
        is_heldout = eval_set.is_val,
        n_eval = n_ev,
        bulk_rmse = sqrt(err_b / length(eval_set.Y_bulk)),
        bulk_max = max_b,
        tx_rmse = sqrt(err_t / length(eval_set.Y_tx)),
        tx_max = max_t,
        deg_rmse = sqrt(err_d / length(eval_set.Y_deg)),
        deg_max = max_d,
        trunc_rmse = (bulk = blk_bulk.trunc_rmse, tx = blk_tx.trunc_rmse, deg = blk_deg.trunc_rmse),
    )

    return Syn3AMeanFieldSurrogate(
        kind, String(label), copy(s.block_names), copy(s.panel), copy(s.genes),
        s.M, s.horizon, s.floor, u_mean, u_scale, u_min, u_max, N,
        blk_bulk, blk_tx, blk_deg, reg_bulk, reg_tx, reg_deg, vm, route_declarations(s.mf),
    )
end

# ---------------------------------------------------------------------------------------
# Plug-in dispatch for Syn3AMixedSetup with Syn3AMeanFieldSurrogate

function _syn3a_tx_eval_from_logs(s::Syn3AMixedSetup, log_tx::Vector{Float64},
                                  log_deg::Vector{Float64}; grad::Bool)
    G = length(s.genes)
    M = s.M
    τ = SYN3A_MINUTE_S
    vals = zeros(Float64, G)
    g_tx = grad ? zeros(Float64, G * M) : Float64[]
    g_deg = grad ? zeros(Float64, G * M) : Float64[]
    for g in 1:G
        vg = 0.0
        for i in s.tx_start:M
            idx = (i - 1) * G + g
            lt = log_tx[idx]
            ld = log_deg[idx]
            if !(isfinite(lt) && isfinite(ld) && abs(lt) < 50.0 && abs(ld) < 50.0)
                vg = -Inf
                break
            end
            b0 = exp(lt)
            b = s.rate_ratio[g, i] * b0
            μ = exp(ld)
            if grad
                v, gb, gμ = _syn3a_bd_pairs_val_grad(s.tx_pairs[g, i], b, μ, τ, s.logfact)
                if !isfinite(v)
                    vg = -Inf
                    break
                end
                vg += v
                g_tx[idx] = gb * b
                g_deg[idx] = gμ * μ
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
    return (value = total, g_tx = g_tx, g_deg = g_deg)
end

function _syn3a_eval_loglik(s::Syn3AMixedSetup, surr::Syn3AMeanFieldSurrogate, xf::Vector{Float64})
    B = length(s.block)
    u = @view(xf[1:B])
    σ = exp(xf[end])
    pred = syn3a_surrogate_eval(surr, u)
    ll = 0.0
    if :bulk in s.streams
        all(isfinite, pred.log_bulk) || return -Inf
        ll_b = _syn3a_bulk_loglik(s, pred.log_bulk, σ)
        isfinite(ll_b) || return -Inf
        ll += ll_b
    end
    if :tx in s.streams
        tx = _syn3a_tx_eval_from_logs(s, pred.log_tx_birth, pred.log_deg; grad = false)
        isfinite(tx.value) || return -Inf
        ll += tx.value
    end
    return ll
end

function _syn3a_eval_logdensity_and_grad(s::Syn3AMixedSetup, surr::Syn3AMeanFieldSurrogate,
                                         xf::Vector{Float64})
    B = length(s.block)
    D = B + 1
    u = @view(xf[1:B])
    σ = exp(xf[end])
    pred = syn3a_surrogate_eval_and_jac(surr, u)

    ll_bulk = 0.0
    g_logσ = 0.0
    g_bulk = nothing
    if :bulk in s.streams
        all(isfinite, pred.log_bulk) || return (-Inf, zeros(Float64, D))
        ll_bulk, v_bulk, g_logσ = _syn3a_bulk_loglik_and_grad(s, pred.log_bulk, σ)
        isfinite(ll_bulk) || return (-Inf, zeros(Float64, D))
        g_bulk = v_bulk
    end

    ll_tx = 0.0
    g_tx = nothing
    g_deg = nothing
    if :tx in s.streams
        tx = _syn3a_tx_eval_from_logs(s, pred.log_tx_birth, pred.log_deg; grad = true)
        isfinite(tx.value) || return (-Inf, zeros(Float64, D))
        ll_tx = tx.value
        g_tx = tx.g_tx
        g_deg = tx.g_deg
    end

    g_u = _syn3a_surrogate_pullback(surr, pred, g_bulk, g_tx, g_deg)
    all(isfinite, g_u) || return (-Inf, zeros(Float64, D))

    lp_prior, g_prior = _syn3a_log_prior_and_grad(s, xf)
    lp = lp_prior + (ll_bulk + ll_tx)
    grad = Vector{Float64}(undef, D)
    @inbounds for b in 1:B
        grad[b] = g_u[b] + g_prior[b]
    end
    grad[D] = g_logσ + g_prior[D]
    return (lp, grad)
end

function _syn3a_ref_mf_outputs(s::Syn3AMixedSetup, surr::Syn3AMeanFieldSurrogate, xf::Vector{Float64})
    B = length(s.block)
    pred = syn3a_surrogate_eval(surr, @view(xf[1:B]))
    G = length(s.genes)
    M = s.M
    b_mf = reshape(exp.(pred.log_tx_birth), G, M)
    μ_mf = reshape(exp.(pred.log_deg), G, M)
    return (m_ref = pred.log_bulk, b_mf = b_mf, μ_mf = μ_mf)
end

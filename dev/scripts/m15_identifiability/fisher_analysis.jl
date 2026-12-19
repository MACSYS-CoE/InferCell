#!/usr/bin/env julia
# M15 6-parameter local sensitivity & Fisher information check.
#
# Computes exact local Fisher Information Matrices (FIM) for KIM-186's 6 parameters:
#   1. translation_rate_restart.py:riboKcat   (cme_gene_expression)
#   2. MinCell_restart.py:kcat                (cme_gene_expression, mRNA deg kcat)
#   3. MinCell_restart.py:rnaPolKcat          (cme_gene_expression)
#   4. CHOLt.Const1                           (ode_transport_other)
#   5. FAt.Const1                             (ode_transport_other)
#   6. FBA.kcatF                              (ode_central_aa)
#
# under Syn3ADesign's default panel (15 central-carbon/nucleotide pools + 455 exact mRNAs)
# versus adding CellSA/CellV, membrane lipids (and M_fa_c), or bulk proteomics.
#
# Parameterisation: u_j = log(θ_j) (log-multiplier relative to published value θ = 1).
# Bulk stream: log-normal observations at σ_b = 0.2 on log max(y(t_m), 1.0), 60 s grid.
# Transcript stream: exact birth-death transition FIM across all 455 mRNAs (59s/1s switch,
# exact Binomial * Poisson transition probabilities, verified to 1e-14 against
# InferCell.transcript_loglik).

using InferCell
using ForwardDiff
using LinearAlgebra
using Statistics
using Printf
using Serialization
using Random
using Dates

const TARGET_PARAMS = [
    "translation_rate_restart.py:riboKcat",
    "MinCell_restart.py:kcat",
    "MinCell_restart.py:rnaPolKcat",
    "CHOLt.Const1",
    "FAt.Const1",
    "FBA.kcatF",
]
const SHORT_NAMES = ["riboKcat", "mRNA_deg", "rnaPolKcat", "CHOLt", "FAt", "FBA"]
const NPAR = length(TARGET_PARAMS)
const SIGMA_B = 0.2
const DEFAULT_NCELLS = 50
const PRIOR_SD_13 = log(1.3)   # KIM-58 / KIM-186 default width
const PRIOR_SD_20 = log(2.0)   # KIM-57 prior_table.tsv nominal width

# ---------------------------------------------------------------------------------------
# Gene, reaction, and observable mappings on Syn3AModel

struct Syn3AMappings
    tidx::Vector{Int}
    genes::Vector{Symbol}
    tx_rx::Vector{Int}
    tx_gene_state::Vector{Int}
    deg_rx::Vector{Int}
    mrna_state::Vector{Int}
    prot_states::Vector{Vector{Int}}
    prot_names::Vector{Symbol}
    lipid_states::Vector{Int}
    lipid_names::Vector{Symbol}
    fa_state::Int
    chol_state::Int
    panel15_states::Vector{Int}
    memprot_states::Vector{Int}
    init_mrna_counts::Matrix{Int}     # n_procids × 455
end

function build_mappings(m::InferCell.Syn3AModel)
    pnames = InferCell.syn3a_param_names(m)
    tidx = [findfirst(==(t), pnames) for t in TARGET_PARAMS]
    any(isnothing, tidx) && error("Missing target parameter in syn3a_param_names")
    tidx = Int.(tidx)

    blocks = InferCell.syn3a_blocks(m)
    tx_blk = only(b for b in blocks if b.name === :transcription)
    deg_blk = only(b for b in blocks if b.name === :mrna_degradation)
    tl_blk = only(b for b in blocks if b.name === :translation)
    tr_blk = only(b for b in blocks if b.name === :translocation)

    genes = InferCell.syn3a_genes(m)
    name_to_idx = Dict(s => i for (i, s) in enumerate(m.names))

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

    transloc_map = Dict{Int, Int}()
    for j in tr_blk.cme_reactions
        src = m.ra[j]
        dst = 0
        for e in m.ptr[j]:(m.ptr[j + 1] - 1)
            if m.coef[e] > 0 && !startswith(m.names[m.row[e]], "ATP_")
                dst = m.row[e]
            end
        end
        transloc_map[src] = dst
    end

    prot_map = Dict{Symbol, Vector{Int}}()
    for j in tl_blk.cme_reactions
        mt = match(r"^M_RNA_(.*)_c$", m.names[m.ra[j]])
        mt === nothing && continue
        loc = Symbol(mt.captures[1])
        prods = [m.row[e] for e in m.ptr[j]:(m.ptr[j + 1] - 1)
                 if m.coef[e] > 0 && !occursin("cost", m.names[m.row[e]]) && !occursin("ATP_", m.names[m.row[e]])]
        length(prods) == 1 || error("Unexpected translation products for $loc")
        p1 = prods[1]
        v = haskey(transloc_map, p1) ? [p1, transloc_map[p1]] : [p1]
        # JCVISYN3A_0779 (ptsg) also has phosphorylated ptsg_P in the membrane
        if loc === :JCVISYN3A_0779 && haskey(name_to_idx, "ptsg_P")
            push!(v, name_to_idx["ptsg_P"])
        end
        prot_map[loc] = unique(v)
    end

    tx_rx = [tx_map[g] for g in genes]
    tx_gene_state = [m.ra[j] for j in tx_rx]
    deg_rx = [deg_map[g] for g in genes]
    mrna_state = [name_to_idx["M_RNA_$(g)_c"] for g in genes]
    prot_states = [prot_map[g] for g in genes]

    lipid_names = [Symbol(s) for (s, _) in InferCell.SYN3A_SA_DICT]
    lipid_states = [name_to_idx[String(s)] for s in lipid_names]
    fa_state = name_to_idx["M_fa_c"]
    chol_state = name_to_idx["M_chsterol_c"]
    panel15_states = [name_to_idx[String(s)] for s in InferCell.SYN3A_PANEL]
    memprot_states = copy(m.memprot)

    # Load empirical initial mRNA counts across all 1000 procids
    init_path = joinpath(InferCell.SYN3A_MODEL_DIR, "cme", "initial_counts.csv")
    lines = readlines(init_path)
    init_mrna_counts = parse_initial_mrna(lines, genes, m)

    return Syn3AMappings(tidx, genes, tx_rx, tx_gene_state, deg_rx, mrna_state,
                         prot_states, genes, lipid_states, lipid_names,
                         fa_state, chol_state, panel15_states, memprot_states,
                         init_mrna_counts)
end

function parse_initial_mrna(lines::Vector{String}, genes::Vector{Symbol}, m::InferCell.Syn3AModel)
    hdr = split(lines[1], ',')
    G = length(genes)
    if length(hdr) == 3 && lowercase(strip(hdr[1])) == "procid"
        mrna_idx = Dict(findfirst(==("M_RNA_$(g)_c"), m.names) => gi for (gi, g) in enumerate(genes))
        mrna_name = Dict("M_RNA_$(g)_c" => gi for (gi, g) in enumerate(genes))
        mat = zeros(Int, 1000, G)
        for l in @view lines[2:end]
            isempty(l) && continue
            parts = split(l, ',')
            pid = parse(Int, parts[1])
            s = strip(parts[2])
            gi = haskey(mrna_name, s) ? mrna_name[s] : get(mrna_idx, tryparse(Int, s), 0)
            gi > 0 && (mat[pid, gi] = parse(Int, parts[3]))
        end
        return mat
    else
        col_map = Dict(strip(c) => ci for (ci, c) in enumerate(hdr))
        if haskey(col_map, "M_RNA_$(genes[1])_c")
            n_proc = length(lines) - 1
            cols = [col_map["M_RNA_$(g)_c"] for g in genes]
            mat = zeros(Int, n_proc, G)
            for r in 1:n_proc
                parts = split(lines[r + 1], ',')
                for (gi, ci) in enumerate(cols)
                    mat[r, gi] = parse(Int, parts[ci])
                end
            end
            return mat
        else
            @warn "Unrecognised initial_counts.csv layout (header: $(first(hdr, 5))); falling back to procid 1 m.x0"
            mat = zeros(Int, 1, G)
            for (gi, g) in enumerate(genes)
                idx = findfirst(==("M_RNA_$(g)_c"), m.names)
                mat[1, gi] = round(Int, m.x0[idx])
            end
            return mat
        end
    end
end

# ---------------------------------------------------------------------------------------
# Mean-field solve recording minute saves (with up-to-date CellSA/CellV) and mRNA rates

struct MFTrace
    states::Matrix{Float64}     # n_species × M (minutes 1..M, geometry updated at each save)
    b_rates::Matrix{Float64}    # 455 × (M + 1): effective mRNA birth rate k_tx * G_gene at t = 0, 60, ..., 60M
    μ_rates::Vector{Float64}    # 455: mRNA degradation rate per transcript (constant across minutes)
    wall_s::Float64
end

function run_mf_trace(m::InferCell.Syn3AModel, mf::InferCell.Syn3AMeanField, map::Syn3AMappings,
                      u::AbstractVector{Float64}; tend::Float64 = 3120.0,
                      abstol::Float64 = 1e-10, reltol::Float64 = 1e-8)
    θ = ones(length(InferCell.syn3a_param_names(m)))
    for (k, idx) in enumerate(map.tidx)
        θ[idx] = exp(u[k])
    end
    M = round(Int, tend / 60.0)
    G = length(map.genes)
    b_rates = zeros(Float64, G, M + 1)
    μ_rates = zeros(Float64, G)
    prev_gene = Float64[m.x0[i] for i in map.tx_gene_state]
    seg_idx = Ref(0)

    function onseg(sol, mn)
        s = (seg_idx[] += 1)
        x_end = sol.u[end]
        @inbounds for g in 1:G
            b_rates[g, s] = mn.k[map.tx_rx[g]] * prev_gene[g]
        end
        if s == 1
            @inbounds for g in 1:G
                μ_rates[g] = mn.k[map.deg_rx[g]]
            end
        end
        @inbounds for g in 1:G
            prev_gene[g] = x_end[map.tx_gene_state[g]]
        end
        return nothing
    end

    wall = @elapsed sol = InferCell.solve_syn3a_mean_field(mf; θ = θ, tend = tend,
                                                           abstol = abstol, reltol = reltol,
                                                           smooth = true, onsegment = onseg)
    length(sol.saves) == M || error("Expected $M saves, got $(length(sol.saves))")

    # Update CellSA, CellSA_Lip, CellSA_Prot, CellV on every saved state to reflect
    # minute-end lipids & membrane proteins (matching native engine's 1 s hook).
    states = zeros(Float64, m.n, M)
    for s in 1:M
        y = copy(sol.saves[s])
        InferCell.syn3a_surface!(y, m)
        _, cellv = InferCell.syn3a_cell_volume(y[m.i_cellsa])
        y[m.i_cellv] = cellv
        states[:, s] .= y
    end

    # Also evaluate rebuilt rates at final save t_M for column M + 1 (last 1 s of window M)
    y_end = copy(sol.saves[end])
    mn_end = InferCell.syn3a_rebuild!(y_end, m, θ; first = false, smooth = true)
    @inbounds for g in 1:G
        b_rates[g, M + 1] = mn_end.k[map.tx_rx[g]] * y_end[map.tx_gene_state[g]]
    end

    return MFTrace(states, b_rates, μ_rates, wall)
end

# ---------------------------------------------------------------------------------------
# Parallel central finite-difference Jacobian computation at operating point u0

struct OperatingPointSens
    label::String
    u0::Vector{Float64}
    h::Float64
    tend::Float64
    base::MFTrace
    d_states::Array{Float64, 3}   # n_species × M × 6: ∂x / ∂u_k
    d_logb::Array{Float64, 3}     # 455 × (M + 1) × 6: ∂(log b) / ∂u_k
    d_logμ::Matrix{Float64}       # 455 × 6: ∂(log μ) / ∂u_k
end

function compute_sensitivities(m::InferCell.Syn3AModel, map::Syn3AMappings,
                               label::String, u0::Vector{Float64};
                               tend::Float64 = 3120.0, h::Float64 = 1e-4,
                               abstol::Float64 = 1e-10, reltol::Float64 = 1e-8)
    us = Vector{Vector{Float64}}(undef, 1 + 2 * NPAR)
    us[1] = copy(u0)
    for k in 1:NPAR
        up = copy(u0); up[k] += h
        um = copy(u0); um[k] -= h
        us[1 + k] = up
        us[1 + NPAR + k] = um
    end

    traces = Vector{MFTrace}(undef, length(us))
    t_wall = @elapsed begin
        Threads.@threads for idx in eachindex(us)
            mf_local = InferCell.build_syn3a_mean_field(m)
            traces[idx] = run_mf_trace(m, mf_local, map, us[idx]; tend = tend, abstol = abstol, reltol = reltol)
        end
    end
    @printf("  [%s] 13 solves to %.0f s (h=%.1e) finished in %.1f s (mean solve %.1f s)\n",
            label, tend, h, t_wall, mean(tr.wall_s for tr in traces))
    flush(stdout)

    base = traces[1]
    M = size(base.states, 2)
    G = length(map.genes)
    d_states = zeros(Float64, m.n, M, NPAR)
    d_logb = zeros(Float64, G, M + 1, NPAR)
    d_logμ = zeros(Float64, G, NPAR)

    for k in 1:NPAR
        tp = traces[1 + k]
        tm = traces[1 + NPAR + k]
        d_states[:, :, k] .= (tp.states .- tm.states) ./ (2h)
        d_logb[:, :, k] .= (log.(tp.b_rates) .- log.(tm.b_rates)) ./ (2h)
        d_logμ[:, k] .= (log.(tp.μ_rates) .- log.(tm.μ_rates)) ./ (2h)
    end

    return OperatingPointSens(label, copy(u0), h, tend, base, d_states, d_logb, d_logμ)
end

# ---------------------------------------------------------------------------------------
# Exact birth-death 455-mRNA transcript Fisher Information Matrix

function bd_trans_probs(n::Int, b0, b1, μ, τ::Float64, sw::Float64, cap::Int)
    T = promote_type(Float64, typeof(b0), typeof(b1), typeof(μ))
    q = exp(-μ * τ)
    p = one(T) - q
    t1 = τ - sw
    lam = (b0 / μ) * (one(T) - exp(-μ * t1)) * exp(-μ * sw) + (b1 / μ) * (one(T) - exp(-μ * sw))

    bin = zeros(T, n + 1)
    if n == 0
        bin[1] = one(T)
    else
        c = 1.0
        for s in 0:n
            if s > 0
                c = c * (n - s + 1) / s
            end
            bin[s + 1] = c * q^s * p^(n - s)
        end
    end

    pois = zeros(T, cap + 1)
    pois[1] = exp(-lam)
    for k in 1:cap
        pois[k + 1] = pois[k] * lam / k
    end

    out = zeros(T, cap + 1)
    @inbounds for y in 0:cap
        acc = zero(T)
        smax = min(n, y)
        for s in 0:smax
            acc += bin[s + 1] * pois[y - s + 1]
        end
        out[y + 1] = acc
    end
    return out
end

function bd_window_fisher_3x3(π_prev::Vector{Float64}, b0::Float64, b1::Float64, μ::Float64;
                              τ::Float64 = 60.0, sw::Float64 = 1.0, cap::Int = 50)
    I3 = zeros(Float64, 3, 3)
    η0 = [log(b0), log(b1), log(μ)]
    π_next = zeros(Float64, cap + 1)
    max_tail = 0.0

    for n in 0:(length(π_prev) - 1)
        wn = π_prev[n + 1]
        wn < 1e-14 && continue
        J_P = ForwardDiff.jacobian(η -> bd_trans_probs(n, exp(η[1]), exp(η[2]), exp(η[3]), τ, sw, cap), η0)
        P = bd_trans_probs(n, b0, b1, μ, τ, sw, cap)
        tail = 1.0 - sum(P)
        tail > max_tail && (max_tail = tail)
        @inbounds for y in 0:cap
            py = P[y + 1]
            π_next[y + 1] += wn * py
            if py > 1e-30
                invp = wn / py
                g1 = J_P[y + 1, 1]
                g2 = J_P[y + 1, 2]
                g3 = J_P[y + 1, 3]
                I3[1, 1] += invp * g1 * g1
                I3[1, 2] += invp * g1 * g2
                I3[1, 3] += invp * g1 * g3
                I3[2, 2] += invp * g2 * g2
                I3[2, 3] += invp * g2 * g3
                I3[3, 3] += invp * g3 * g3
            end
        end
    end
    I3[2, 1] = I3[1, 2]
    I3[3, 1] = I3[1, 3]
    I3[3, 2] = I3[2, 3]
    return I3, π_next, max_tail
end

function compute_tx_fisher(sens::OperatingPointSens, map::Syn3AMappings;
                           M::Int = size(sens.base.states, 2),
                           τ::Float64 = 60.0, sw::Float64 = 1.0)
    G = length(map.genes)
    F_per_gene = zeros(Float64, NPAR, NPAR, G)
    max_tails = zeros(Float64, G)
    n_proc = size(map.init_mrna_counts, 1)

    Threads.@threads for g in 1:G
        y0_col = @view map.init_mrna_counts[:, g]
        max_y0 = maximum(y0_col)
        b_col = @view sens.base.b_rates[g, 1:(M + 1)]
        μ = sens.base.μ_rates[g]
        max_ss = maximum(b_col) / μ
        cap = max(25, max_y0 + 15, ceil(Int, max_ss + 10.0 * sqrt(max_ss + 1.0) + 10.0))

        π_cur = zeros(Float64, cap + 1)
        for y0 in y0_col
            π_cur[y0 + 1] += 1.0 / n_proc
        end

        Fg = zeros(Float64, NPAR, NPAR)
        mt = 0.0
        Jη = zeros(Float64, 3, NPAR)
        for m_idx in 1:M
            I3, π_next, tail = bd_window_fisher_3x3(π_cur, b_col[m_idx], b_col[m_idx + 1], μ;
                                                    τ = τ, sw = sw, cap = cap)
            tail > mt && (mt = tail)
            @inbounds for k in 1:NPAR
                Jη[1, k] = sens.d_logb[g, m_idx, k]
                Jη[2, k] = sens.d_logb[g, m_idx + 1, k]
                Jη[3, k] = sens.d_logμ[g, k]
            end
            Fg .+= Jη' * I3 * Jη
            π_cur = π_next
        end
        F_per_gene[:, :, g] .= Fg
        max_tails[g] = mt
    end

    F_1cell = dropdims(sum(F_per_gene; dims = 3); dims = 3)
    return (F_1cell = Matrix(Symmetric(F_1cell)), max_tail = maximum(max_tails), F_per_gene = F_per_gene)
end

function verify_tx_fisher_mc(sens::OperatingPointSens, map::Syn3AMappings, F_per_gene;
                             M::Int = 52, n_mc::Int = 4000, seed::Int = 20261218)
    rng = Xoshiro(seed)
    traces = [tr(F_per_gene[:, :, g]) for g in 1:size(F_per_gene, 3)]
    test_genes = sortperm(traces; rev = true)[1:5]
    max_rel = 0.0
    for g in test_genes
        y0_col = @view map.init_mrna_counts[:, g]
        b_col = @view sens.base.b_rates[g, 1:(M + 1)]
        μ = sens.base.μ_rates[g]
        q = exp(-μ * 60.0)
        lams = [(b_col[m] / μ) * (1 - exp(-μ * 59.0)) * exp(-μ * 1.0) + (b_col[m + 1] / μ) * (1 - exp(-μ * 1.0)) for m in 1:M]
        cap = max(35, maximum(y0_col) + 15, ceil(Int, maximum(b_col) / μ + 10 * sqrt(maximum(b_col) / μ + 1) + 10))

        scores = zeros(Float64, NPAR, n_mc)
        cache = Dict{Tuple{Int, Int}, Tuple{Vector{Float64}, Matrix{Float64}}}()
        Jηs = [vcat(sens.d_logb[g, m, :]', sens.d_logb[g, m + 1, :]', sens.d_logμ[g, :]') for m in 1:M]

        for r in 1:n_mc
            y_cur = y0_col[rand(rng, 1:length(y0_col))]
            sc = zeros(Float64, NPAR)
            for m_idx in 1:M
                surv = 0
                for _ in 1:y_cur
                    rand(rng) < q && (surv += 1)
                end
                L = exp(-lams[m_idx])
                k_p = 0; prod_u = 1.0
                while true
                    prod_u *= rand(rng)
                    prod_u <= L && break
                    k_p += 1
                end
                y_next = min(surv + k_p, cap)

                key = (m_idx, y_cur)
                P, J_P = get!(cache, key) do
                    η0 = [log(b_col[m_idx]), log(b_col[m_idx + 1]), log(μ)]
                    (bd_trans_probs(y_cur, b_col[m_idx], b_col[m_idx + 1], μ, 60.0, 1.0, cap),
                     ForwardDiff.jacobian(η -> bd_trans_probs(y_cur, exp(η[1]), exp(η[2]), exp(η[3]), 60.0, 1.0, cap), η0))
                end
                py = P[y_next + 1]
                sc .+= Jηs[m_idx]' * (J_P[y_next + 1, :] ./ py)
                y_cur = y_next
            end
            scores[:, r] .= sc
        end
        F_mc = (scores * scores') ./ n_mc
        F_exact = F_per_gene[:, :, g]
        rel = norm(F_mc .- F_exact) / max(norm(F_exact), 1e-12)
        rel > max_rel && (max_rel = rel)
        @printf("  MC check gene %s: diag exact=[%.2f, %.2f, %.2f], MC=[%.2f, %.2f, %.2f], Frob rel=%.3f\n",
                string(map.genes[g]),
                F_exact[1,1], F_exact[2,2], F_exact[3,3],
                F_mc[1,1], F_mc[2,2], F_mc[3,3], rel)
    end
    return max_rel
end

# ---------------------------------------------------------------------------------------
# Bulk observable Jacobian & Fisher Information for arbitrary scalar/vector observables

function obs_from_species_groups(states::AbstractMatrix, d_states::AbstractArray{Float64, 3},
                                 groups::Vector{Vector{Int}}, M::Int)
    n_obs = length(groups)
    vals = zeros(Float64, n_obs, M)
    d_log = zeros(Float64, n_obs, M, NPAR)
    for (o, grp) in enumerate(groups)
        for m_idx in 1:M
            v = 0.0
            for idx in grp
                v += states[idx, m_idx]
            end
            vals[o, m_idx] = v
            if v > 1.0
                for k in 1:NPAR
                    dv = 0.0
                    for idx in grp
                        dv += d_states[idx, m_idx, k]
                    end
                    d_log[o, m_idx, k] = dv / v
                end
            end
        end
    end
    return vals, d_log
end

function bulk_fisher(d_log::Array{Float64, 3}; σ_b::Float64 = SIGMA_B)
    n_obs, M, K = size(d_log)
    J = reshape(d_log, n_obs * M, K)
    F = (J' * J) ./ (σ_b^2)
    return Matrix(Symmetric(F))
end

# ---------------------------------------------------------------------------------------
# Identifiability diagnostics for a 6×6 Fisher matrix F

struct PanelSummary
    name::String
    n_bulk::Int
    F::Matrix{Float64}
    cond_F::Float64
    eigs_F::Vector{Float64}
    crlb_sd::Vector{Float64}
    cond_sd::Vector{Float64}
    vif::Vector{Float64}
    post_sd_13::Vector{Float64}
    post_gsd_13::Vector{Float64}
    shrink_13::Vector{Float64}
    eigs_w13::Vector{Float64}
    n_above2_13::Int
    post_sd_20::Vector{Float64}
    post_gsd_20::Vector{Float64}
    shrink_20::Vector{Float64}
    eigs_w20::Vector{Float64}
    n_above2_20::Int
    corr_post_13::Matrix{Float64}
    weakest_vec::Vector{Float64}
end

function summarize_fisher(name::String, n_bulk::Int, F::Matrix{Float64})
    Fs = Symmetric(F)
    ev = eigen(Fs)
    eigs_F = max.(ev.values, 0.0)
    weakest_vec = ev.vectors[:, 1]
    cond_F = eigs_F[1] > 1e-12 ? eigs_F[end] / eigs_F[1] : Inf

    cond_sd = [F[i, i] > 0 ? 1.0 / sqrt(F[i, i]) : Inf for i in 1:NPAR]
    crlb_sd = if eigs_F[1] > 1e-12
        Finv = inv(Fs)
        [sqrt(max(Finv[i, i], 0.0)) for i in 1:NPAR]
    else
        fill(Inf, NPAR)
    end
    vif = crlb_sd ./ cond_sd

    function post_stats(σ0)
        P0 = (1.0 / σ0^2) * I(NPAR)
        Σ = inv(Symmetric(F + P0))
        sd = [sqrt(max(Σ[i, i], 0.0)) for i in 1:NPAR]
        gsd = exp.(sd)
        shrink = [1.0 - Σ[i, i] / σ0^2 for i in 1:NPAR]
        ew = sort(eigvals(Symmetric(I(NPAR) + (σ0^2) .* F)); rev = true)
        n2 = count(>(2.0), ew)
        corr = Σ ./ (sd * sd')
        return sd, gsd, shrink, ew, n2, corr
    end

    sd13, gsd13, sh13, ew13, n2_13, corr13 = post_stats(PRIOR_SD_13)
    sd20, gsd20, sh20, ew20, n2_20, _ = post_stats(PRIOR_SD_20)

    return PanelSummary(name, n_bulk, copy(F), cond_F, sort(eigs_F; rev = true),
                        crlb_sd, cond_sd, vif,
                        sd13, gsd13, sh13, ew13, n2_13,
                        sd20, gsd20, sh20, ew20, n2_20,
                        corr13, weakest_vec)
end

# ---------------------------------------------------------------------------------------
# Build all candidate observable panels and evaluate summaries

function build_panel_groups(m::InferCell.Syn3AModel, map::Syn3AMappings, base_states::Matrix{Float64}, M::Int)
    prot_means = [mean(sum(base_states[idx, m_idx] for idx in grp) for m_idx in 1:M) for grp in map.prot_states]
    prot_order = sortperm(prot_means; rev = true)
    top10_prots = [map.prot_states[i] for i in prot_order[1:10]]
    top50_prots = [map.prot_states[i] for i in prot_order[1:50]]
    all455_prots = map.prot_states
    total_prot = [unique(reduce(vcat, map.prot_states))]
    total_memprot = [copy(map.memprot_states)]

    p15 = [[i] for i in map.panel15_states]
    cellv = [[m.i_cellv]]
    cellsa = [[m.i_cellsa]]
    cellsa_split = [[m.i_cellsa_lip], [m.i_cellsa_prot]]
    chol = [[map.chol_state]]
    fa = [[map.fa_state]]
    lip9 = [[i] for i in map.lipid_states]

    return [
        ("Bulk-15 only (no mRNA)", p15, false),
        ("mRNA-455 only (N=50)", Vector{Int}[], true),
        ("Default (15 pools + 455 mRNAs)", p15, true),
        ("Default + CellV", vcat(p15, cellv), true),
        ("Default + CellSA", vcat(p15, cellsa), true),
        ("Default + CellSA + CellV", vcat(p15, cellsa, cellv), true),
        ("Default + CellSA_Lip + CellSA_Prot", vcat(p15, cellsa_split), true),
        ("Default + M_chsterol_c", vcat(p15, chol), true),
        ("Default + M_chsterol_c + M_fa_c", vcat(p15, chol, fa), true),
        ("Default + 9 membrane lipids", vcat(p15, lip9), true),
        ("Default + 9 membrane lipids + M_fa_c", vcat(p15, lip9, fa), true),
        ("Default + Total protein", vcat(p15, total_prot), true),
        ("Default + Total membrane protein", vcat(p15, total_memprot), true),
        ("Default + Top-10 proteins", vcat(p15, top10_prots), true),
        ("Default + Top-50 proteins", vcat(p15, top50_prots), true),
        ("Default + All 455 proteins", vcat(p15, all455_prots), true),
        ("Default + CellV + M_chsterol_c + M_fa_c", vcat(p15, cellv, chol, fa), true),
        ("Default + CellSA + M_chsterol_c + M_fa_c", vcat(p15, cellsa, chol, fa), true),
        ("Default + CellV + Total protein", vcat(p15, cellv, total_prot), true),
        ("Default + M_chsterol_c + M_fa_c + Total protein", vcat(p15, chol, fa, total_prot), true),
        ("Default + CellV + 9 membrane lipids", vcat(p15, cellv, lip9), true),
        ("Default + CellV + 9 lipids + M_fa_c + Total prot", vcat(p15, cellv, lip9, fa, total_prot), true),
        ("Default + CellV + 9 lipids + M_fa_c + Top-10 prot", vcat(p15, cellv, lip9, fa, top10_prots), true),
        ("Default + CellSA/V + 9 lipids + M_fa_c + 455 prot", vcat(p15, cellsa, cellv, lip9, fa, all455_prots), true),
    ], prot_order
end

function evaluate_all_panels(m::InferCell.Syn3AModel, map::Syn3AMappings, sens::OperatingPointSens,
                             F_tx_1cell::Matrix{Float64}; M::Int = size(sens.base.states, 2),
                             ncells::Int = DEFAULT_NCELLS, σ_b::Float64 = SIGMA_B)
    specs, prot_order = build_panel_groups(m, map, sens.base.states, M)
    F_tx = ncells .* F_tx_1cell
    summaries = PanelSummary[]
    for (name, groups, inc_tx) in specs
        F = inc_tx ? copy(F_tx) : zeros(Float64, NPAR, NPAR)
        if !isempty(groups)
            _, d_log = obs_from_species_groups(sens.base.states, sens.d_states, groups, M)
            F .+= bulk_fisher(d_log; σ_b = σ_b)
        end
        push!(summaries, summarize_fisher(name, length(groups), F))
    end
    return summaries, prot_order
end

function species_sensitivity_audit(m::InferCell.Syn3AModel, sens::OperatingPointSens; M::Int = 52)
    rms = zeros(Float64, m.n, NPAR)
    for s in 1:m.n
        for k in 1:NPAR
            acc = 0.0
            for m_idx in 1:M
                v = sens.base.states[s, m_idx]
                if v > 1.0
                    dl = sens.d_states[s, m_idx, k] / v
                    acc += dl * dl
                end
            end
            rms[s, k] = sqrt(acc / M)
        end
    end
    return rms
end

function print_summary_table(io::IO, title::String, summaries::Vector{PanelSummary})
    println(io, "\n### ", title)
    println(io, "| Panel | #bulk | CRLB SD: riboKcat | mRNA_deg | rnaPolKcat | CHOLt | FAt | FBA | κ(F) | >2 (gSD 1.3 / 2.0) |")
    println(io, "|---|---:|---:|---:|---:|---:|---:|---:|---:|---|")
    for s in summaries
        fmt(x) = isinf(x) ? "∞" : x >= 100 ? @sprintf("%.0f", x) : x >= 10 ? @sprintf("%.1f", x) : @sprintf("%.4f", x)
        @printf(io, "| %s | %d | %s | %s | %s | %s | %s | %s | %.2e | %d/6 · %d/6 |\n",
                s.name, s.n_bulk,
                fmt(s.crlb_sd[1]), fmt(s.crlb_sd[2]), fmt(s.crlb_sd[3]),
                fmt(s.crlb_sd[4]), fmt(s.crlb_sd[5]), fmt(s.crlb_sd[6]),
                s.cond_F, s.n_above2_13, s.n_above2_20)
    end
end

function print_shrinkage_table(io::IO, title::String, summaries::Vector{PanelSummary})
    println(io, "\n### ", title)
    println(io, "| Panel | Post SD / Shrink (gSD 1.3, σ₀=0.2624): riboKcat | mRNA_deg | rnaPolKcat | CHOLt | FAt | FBA | Post gSD (max) |")
    println(io, "|---|---|---|---|---|---|---|---|")
    for s in summaries
        cell(i) = @sprintf("%.4f (%.0f%%)", s.post_sd_13[i], 100 * s.shrink_13[i])
        @printf(io, "| %s | %s | %s | %s | %s | %s | %s | %.3f |\n",
                s.name, cell(1), cell(2), cell(3), cell(4), cell(5), cell(6), maximum(s.post_gsd_13))
    end
end

function main()
    outdir = length(ARGS) >= 1 ? ARGS[1] : "/fred/oz022/tkimpson/m15-identifiability-2026-12-18"
    mkpath(outdir)
    println("M15 6-parameter identifiability check starting at ", Dates.now())
    println("Threads: ", Threads.nthreads(), ", outdir: ", outdir)
    flush(stdout)

    m = InferCell.syn3a_model()
    map = build_mappings(m)
    println("Loaded Syn3AModel: n=", m.n, ", genes=", length(map.genes),
            ", init_mrna_counts=", size(map.init_mrna_counts))
    flush(stdout)

    println("\n--- Step 1: Baseline sensitivities (u = 0, tend = 6300 s, h = 1e-4) ---")
    sens_base = compute_sensitivities(m, map, "baseline_105m", zeros(NPAR); tend = 6300.0, h = 1e-4)

    println("\n--- Step 2: FD step-size convergence check (h = 2e-5 vs 1e-4, tend = 3120 s) ---")
    sens_check = compute_sensitivities(m, map, "baseline_h2e-5", zeros(NPAR); tend = 3120.0, h = 2e-5)
    fd_rel_diffs = zeros(Float64, NPAR)
    for k in 1:NPAR
        idx_chk = vcat(map.panel15_states, m.i_cellsa, m.i_cellv, map.lipid_states, map.fa_state)
        a = sens_base.d_states[idx_chk, 1:52, k]
        b = sens_check.d_states[idx_chk, 1:52, k]
        fd_rel_diffs[k] = norm(a .- b) / max(norm(b), 1e-12)
        @printf("  FD check %-10s: rel_diff(h=1e-4 vs 2e-5) = %.3e\n", SHORT_NAMES[k], fd_rel_diffs[k])
    end

    println("\n--- Step 3: Exact 455-mRNA transcript Fisher matrices (M = 10, 52, 105 min) ---")
    t_tx = @elapsed begin
        tx_10  = compute_tx_fisher(sens_base, map; M = 10)
        tx_52  = compute_tx_fisher(sens_base, map; M = 52)
        tx_105 = compute_tx_fisher(sens_base, map; M = 105)
    end
    @printf("  Computed all 3 horizons in %.1f s (max tail mass: 10m=%.2e, 52m=%.2e, 105m=%.2e)\n",
            t_tx, tx_10.max_tail, tx_52.max_tail, tx_105.max_tail)
    flush(stdout)

    println("\n--- Step 4: Monte Carlo verification of exact transcript FIM (4,000 paths × 5 genes) ---")
    mc_max_rel = verify_tx_fisher_mc(sens_base, map, tx_52.F_per_gene; M = 52, n_mc = 4000)
    @printf("  Max Frobenius rel diff across 5 genes: %.3f\n", mc_max_rel)

    println("\n--- Step 5: Perturbed operating points (tend = 3120 s) ---")
    u_slow = [-0.20, +0.20, -0.20, -0.20, -0.20, -0.20]
    u_fast = [+0.20, -0.20, +0.20, +0.20, +0.20, +0.20]
    sens_slow = compute_sensitivities(m, map, "slow_viable", u_slow; tend = 3120.0, h = 1e-4)
    sens_fast = compute_sensitivities(m, map, "fast_viable", u_fast; tend = 3120.0, h = 1e-4)
    tx_slow = compute_tx_fisher(sens_slow, map; M = 52)
    tx_fast = compute_tx_fisher(sens_fast, map; M = 52)

    sum_52_n50, prot_order = evaluate_all_panels(m, map, sens_base, tx_52.F_1cell; M = 52, ncells = 50)
    sum_52_n200, _         = evaluate_all_panels(m, map, sens_base, tx_52.F_1cell; M = 52, ncells = 200)
    sum_10_n50, _          = evaluate_all_panels(m, map, sens_base, tx_10.F_1cell; M = 10, ncells = 50)
    sum_105_n50, _         = evaluate_all_panels(m, map, sens_base, tx_105.F_1cell; M = 105, ncells = 50)
    sum_slow_n50, _        = evaluate_all_panels(m, map, sens_slow, tx_slow.F_1cell; M = 52, ncells = 50)
    sum_fast_n50, _        = evaluate_all_panels(m, map, sens_fast, tx_fast.F_1cell; M = 52, ncells = 50)

    rms_52 = species_sensitivity_audit(m, sens_base; M = 52)

    jls_path = joinpath(outdir, "fisher_results.jls")
    serialize(jls_path, (;
        target_params = TARGET_PARAMS,
        short_names = SHORT_NAMES,
        sens_base, sens_slow, sens_fast,
        fd_rel_diffs, mc_max_rel,
        tx_10 = tx_10.F_1cell, tx_52 = tx_52.F_1cell, tx_105 = tx_105.F_1cell,
        tx_slow = tx_slow.F_1cell, tx_fast = tx_fast.F_1cell,
        sum_52_n50, sum_52_n200, sum_10_n50, sum_105_n50, sum_slow_n50, sum_fast_n50,
        prot_order, rms_52,
    ))
    println("\nSaved full results to ", jls_path)

    md_path = joinpath(outdir, "fisher_summary.md")
    open(md_path, "w") do io
        println(io, "# M15 6-Parameter Local Fisher Information Summary")
        println(io, "\nGenerated: ", Dates.now())
        println(io, "\nParameters: ", join(SHORT_NAMES, ", "))
        println(io, "\nFD check (h=1e-4 vs 2e-5, 52 min): ",
                join([@sprintf("%s=%.2e", SHORT_NAMES[k], fd_rel_diffs[k]) for k in 1:NPAR], ", "))
        @printf(io, "MC check (4000 paths, top 5 genes): max Frob rel diff = %.3f\n", mc_max_rel)

        print_summary_table(io, "Baseline (θ=1), Horizon = 52 min (3120 s, half-cycle), N_cells = 50, σ_b = 0.2", sum_52_n50)
        print_shrinkage_table(io, "Posterior SD & Shrinkage at gSD = 1.3 (Baseline, 52 min, N=50)", sum_52_n50)
        print_summary_table(io, "Baseline (θ=1), Horizon = 52 min, N_cells = 200, σ_b = 0.2", sum_52_n200)
        print_summary_table(io, "Baseline (θ=1), Horizon = 10 min (600 s), N_cells = 50, σ_b = 0.2", sum_10_n50)
        print_summary_table(io, "Baseline (θ=1), Horizon = 105 min (6300 s, full cycle), N_cells = 50, σ_b = 0.2", sum_105_n50)
        print_summary_table(io, "Perturbed Slow Viable (u = [-0.2,+0.2,-0.2,-0.2,-0.2,-0.2]), 52 min, N=50", sum_slow_n50)
        print_summary_table(io, "Perturbed Fast Viable (u = [+0.2,-0.2,+0.2,+0.2,+0.2,+0.2]), 52 min, N=50", sum_fast_n50)

        println(io, "\n### Detailed Eigen-spectrum, VIF & Correlations on Key Panels (Baseline, 52 min, N=50)")
        key_names = Set([
            "Bulk-15 only (no mRNA)",
            "mRNA-455 only (N=50)",
            "Default (15 pools + 455 mRNAs)",
            "Default + CellV",
            "Default + CellSA",
            "Default + M_chsterol_c + M_fa_c",
            "Default + 9 membrane lipids + M_fa_c",
            "Default + Total protein",
            "Default + Top-10 proteins",
            "Default + CellV + M_chsterol_c + M_fa_c",
            "Default + M_chsterol_c + M_fa_c + Total protein",
            "Default + CellV + 9 lipids + M_fa_c + Top-10 prot",
        ])
        for s in sum_52_n50
            s.name in key_names || continue
            println(io, "\n#### ", s.name)
            println(io, "- Raw F eigenvalues: ", join([@sprintf("%.3e", x) for x in s.eigs_F], ", "))
            println(io, "- Whitened eigenvalues (gSD 1.3): ", join([@sprintf("%.3f", x) for x in s.eigs_w13], ", "))
            println(io, "- Whitened eigenvalues (gSD 2.0): ", join([@sprintf("%.3f", x) for x in s.eigs_w20], ", "))
            println(io, "- Weakest eigenvector of F: ",
                    join([@sprintf("%s=%+.3f", SHORT_NAMES[i], s.weakest_vec[i]) for i in 1:NPAR], ", "))
            println(io, "- Conditional SD (1/√F_ii): ",
                    join([@sprintf("%s=%.4f", SHORT_NAMES[i], s.cond_sd[i]) for i in 1:NPAR], ", "))
            println(io, "- Marginal CRLB SD: ",
                    join([@sprintf("%s=%.4f", SHORT_NAMES[i], s.crlb_sd[i]) for i in 1:NPAR], ", "))
            println(io, "- VIF (CRLB / Cond): ",
                    join([@sprintf("%s=%.2f", SHORT_NAMES[i], s.vif[i]) for i in 1:NPAR], ", "))
            println(io, "- Largest |posterior corr| (gSD 1.3) pairs:")
            pairs = Tuple{Float64, Int, Int}[]
            for i in 1:NPAR, j in (i+1):NPAR
                push!(pairs, (abs(s.corr_post_13[i, j]), i, j))
            end
            sort!(pairs; by = first, rev = true)
            for (_, i, j) in first(pairs, 4)
                @printf(io, "  - corr(%s, %s) = %+.3f\n", SHORT_NAMES[i], SHORT_NAMES[j], s.corr_post_13[i, j])
            end
        end

        println(io, "\n### Top-12 Most Sensitive Species per Parameter (RMS |∂ log x / ∂ u_k| over 52 min)")
        for k in 1:NPAR
            ord = sortperm(rms_52[:, k]; rev = true)
            println(io, "\n#### ", SHORT_NAMES[k], " (", TARGET_PARAMS[k], ")")
            for idx in ord[1:12]
                in_p15 = Symbol(m.names[idx]) in InferCell.SYN3A_PANEL ? " [SYN3A_PANEL]" : ""
                @printf(io, "- `%s`: RMS = %.4f (x(52m) = %.1f)%s\n",
                        m.names[idx], rms_52[idx, k], sens_base.base.states[idx, 52], in_p15)
            end
        end

        println(io, "\n### Top-10 Most Abundant Proteins (used in 'Top-10 proteins' panel)")
        for rank in 1:10
            gi = prot_order[rank]
            grp = map.prot_states[gi]
            val52 = sum(sens_base.base.states[idx, 52] for idx in grp)
            @printf(io, "- %2d. %s (%s): count(52m) = %.1f\n",
                    rank, string(map.genes[gi]), join([m.names[i] for i in grp], "+"), val52)
        end
    end
    println("Wrote markdown summary to ", md_path)
end

main()

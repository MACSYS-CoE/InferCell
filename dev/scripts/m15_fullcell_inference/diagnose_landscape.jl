using InferCell
using InferCell: syn3a_model, build_syn3a_mean_field, syn3a_forward_store,
                 syn3a_mixed_setup, syn3a_with_streams, syn3a_with_reference,
                 syn3a_mixed_prior_median, syn3a_mixed_theta,
                 syn3a_mixed_logdensity, syn3a_mixed_logdensity_and_gradient,
                 SYN3A_M15_BLOCK
using Serialization, Printf, Statistics, LinearAlgebra

const SHORT = ["riboKcat", "mRNA_deg", "rnaPolKcat", "CHOLt", "FAt", "FBA", "sigma_b"]

out = "/fred/oz022/tkimpson/infercell-m15-2026-12-20/run1"
d = deserialize(joinpath(out, "dataset.jls"))
p1 = deserialize(joinpath(out, "pass1.jls"))
m = syn3a_model()
mf = build_syn3a_mean_field(m)
s1 = syn3a_mixed_setup(d.ds; model = m, mf = mf, block_names = d.block_names,
                       prior_sd = fill(d.prior_sd, length(d.block_names)))
s_bulk = syn3a_with_streams(s1, (:bulk,))
s_tx   = syn3a_with_streams(s1, (:tx,))
s_p2   = syn3a_with_reference(s1, p1.delta, p1.S; rate_ratio = p1.rate_ratio)

x0 = syn3a_mixed_prior_median(s1)
xr = p1.x_ref
xt = d.x_true

println("=== 1. Log-density & adjoint gradient decomposition (bulk vs tx) ===")
for (lbl, x) in [("x0 (nominal)", x0), ("x_ref (MAP1)", xr), ("x_true", xt),
                 ("mid 0.5", 0.5 .* (x0 .+ xt))]
    lpb, gb = syn3a_mixed_logdensity_and_gradient(s_bulk, x)
    lpt, gt = syn3a_mixed_logdensity_and_gradient(s_tx, x)
    lp2, g2 = syn3a_mixed_logdensity_and_gradient(s_p2, x)
    @printf("\n[%s]\n", lbl)
    @printf("  lp_bulk(δ=0) = %12.2f | max|g_bulk| = %.3e\n", lpb, maximum(abs, gb))
    @printf("  lp_tx(R=1)   = %12.2f | max|g_tx|   = %.3e\n", lpt, maximum(abs, gt))
    @printf("  lp_p2(withR) = %12.2f | max|g_p2|   = %.3e\n", lp2, maximum(abs, g2))
    for i in 1:7
        @printf("    %-10s  g_bulk=%+12.3e   g_tx=%+12.3e   g_p2=%+12.3e\n",
                SHORT[i], gb[i], gt[i], g2[i])
    end
    flush(stdout)
end

println("\n=== 2. Central FD vs Adjoint at x_true and x_ref (52 min, h=1e-5) ===")
h = 1e-5
for (lbl, s_obj, x) in [("x_true (s1)", s1, xt), ("x_ref (s1)", s1, xr), ("x_true (bulk only)", s_bulk, xt)]
    lp, ga = syn3a_mixed_logdensity_and_gradient(s_obj, x)
    gfd = zeros(7)
    Threads.@threads for j in 1:7
        xp = copy(x); xp[j] += h
        xm = copy(x); xm[j] -= h
        gfd[j] = (syn3a_mixed_logdensity(s_obj, xp) - syn3a_mixed_logdensity(s_obj, xm)) / (2h)
    end
    @printf("\n[%s] lp=%.3f\n", lbl, lp)
    for j in 1:7
        rel = abs(ga[j] - gfd[j]) / max(abs(gfd[j]), 1.0)
        @printf("    %-10s  adj=%+13.5e  fd=%+13.5e  rel=%.2e\n", SHORT[j], ga[j], gfd[j], rel)
    end
    flush(stdout)
end

println("\n=== 3. Per-pool δ summary and minimum mean-field count at x_ref and x_true ===")
P = length(s1.panel)
M = s1.M
δ_mat = reshape(p1.delta, P, M)
fwd_r = syn3a_forward_store(mf, syn3a_mixed_theta(s1, xr); tend = s1.horizon)
fwd_t = syn3a_forward_store(mf, syn3a_mixed_theta(s1, xt); tend = s1.horizon)
println("| Pool | min(δ) | max(δ) | min MF@x_ref | min MF@x_true | min obs_bulk |")
for q in 1:P
    row = s1.panel_rows[q]
    mr = minimum(fwd_r.saves[i][row] for i in 1:M)
    mt = minimum(fwd_t.saves[i][row] for i in 1:M)
    mo = minimum(d.ds.bulk[q, :])
    @printf("| %-14s | %+7.3f | %+7.3f | %12.2f | %13.2f | %12.2f |\n",
            s1.panel[q], minimum(δ_mat[q, :]), maximum(δ_mat[q, :]), mr, mt, mo)
end

println("\n=== 4. Scan along t ∈ [0, 1] from x0 to x_true (lp_bulk, lp_tx) ===")
ts = collect(0.0:0.1:1.0)
lps_b = zeros(length(ts))
lps_t = zeros(length(ts))
Threads.@threads for idx in eachindex(ts)
    x = (1 - ts[idx]) .* x0 .+ ts[idx] .* xt
    lps_b[idx] = syn3a_mixed_logdensity(s_bulk, x)
    lps_t[idx] = syn3a_mixed_logdensity(s_tx, x)
end
for idx in eachindex(ts)
    @printf("  t=%.1f  lp_bulk=%12.2f  lp_tx=%12.2f  sum=%12.2f\n",
            ts[idx], lps_b[idx], lps_t[idx], lps_b[idx] + lps_t[idx])
end

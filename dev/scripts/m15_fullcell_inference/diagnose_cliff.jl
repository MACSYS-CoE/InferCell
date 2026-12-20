using InferCell
using InferCell: syn3a_model, build_syn3a_mean_field, syn3a_forward_store,
                 syn3a_mixed_setup, syn3a_with_reference, syn3a_mixed_theta,
                 syn3a_mixed_logdensity, syn3a_mixed_logdensity_and_gradient
using Serialization, Printf, LinearAlgebra

out = "/fred/oz022/tkimpson/infercell-m15-2026-12-20/run1"
d = deserialize(joinpath(out, "dataset.jls"))
p1 = deserialize(joinpath(out, "pass1.jls"))
m = syn3a_model(); mf = build_syn3a_mean_field(m)
s_work  = syn3a_mixed_setup(d.ds; model = m, mf = mf, block_names = d.block_names,
                            prior_sd = fill(d.prior_sd, length(d.block_names)),
                            abstol = 1e-6, reltol = 1e-8)
s_tight = syn3a_mixed_setup(d.ds; model = m, mf = mf, block_names = d.block_names,
                            prior_sd = fill(d.prior_sd, length(d.block_names)),
                            abstol = 1e-10, reltol = 1e-10)
s_p2_work  = syn3a_with_reference(s_work,  p1.delta, p1.S; rate_ratio = p1.rate_ratio)
s_p2_tight = syn3a_with_reference(s_tight, p1.delta, p1.S; rate_ratio = p1.rate_ratio)

xr = p1.x_ref
xt = d.x_true

println("=== 1. Fine 1D scan along FBA around x_ref (work 1e-6/1e-8 vs tight 1e-10/1e-10) ===")
ds_grid = [-1e-3, -3e-4, -1e-4, -3e-5, -1e-5, 0.0, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3]
lp_w = zeros(length(ds_grid))
lp_t = zeros(length(ds_grid))
Threads.@threads for i in eachindex(ds_grid)
    x = copy(xr); x[6] += ds_grid[i]
    lp_w[i] = syn3a_mixed_logdensity(s_p2_work, x)
    lp_t[i] = syn3a_mixed_logdensity(s_p2_tight, x)
end
for i in eachindex(ds_grid)
    @printf("  dFBA=%+9.1e  lp_work=%14.6f  lp_tight=%14.6f  diff=%+.4f\n",
            ds_grid[i], lp_w[i], lp_t[i], lp_w[i] - lp_t[i])
end
flush(stdout)

println("\n=== 2. Adjoint grad at x_ref (work vs tight) and at x_true (work vs tight) ===")
for (lbl, x) in [("x_ref", xr), ("x_true", xt)]
    lw, gw = syn3a_mixed_logdensity_and_gradient(s_p2_work, x)
    lt, gt = syn3a_mixed_logdensity_and_gradient(s_p2_tight, x)
    @printf("[%s] lp_work=%.4f lp_tight=%.4f (diff=%.4f)\n", lbl, lw, lt, lw - lt)
    for j in 1:7
        @printf("  j=%d  g_work=%+13.4e  g_tight=%+13.4e\n", j, gw[j], gt[j])
    end
    flush(stdout)
end

println("\n=== 3. Minute-by-minute trajectory of key pools at x_ref (FBA=-0.258) ===")
fwd = syn3a_forward_store(mf, syn3a_mixed_theta(s_work, xr); tend = s_work.horizon, abstol = 1e-6, reltol = 1e-8)
pools = ["M_g3p_c", "M_dhap_c", "M_atp_c", "M_gtp_c", "M_fdp_c", "M_adp_c", "M_gdp_c", "M_pi_c"]
idx = [findfirst(==(p), m.names) for p in pools]
println("min | " * join([@sprintf("%9s", p[3:end-2]) for p in pools], " | "))
for t in (1, 5, 10, 15, 20, 25, 30, 35, 40, 42, 44, 46, 48, 50, 52)
    u = fwd.saves[t]
    vals = join([@sprintf("%9.1f", u[i]) for i in idx], " | ")
    @printf("%3d | %s\n", t, vals)
end
# Also check which of ALL 2,661 species have largest |dx/dFBA| at minute 52!
x_p = copy(xr); x_p[6] += 1e-5
x_m = copy(xr); x_m[6] -= 1e-5
fp = syn3a_forward_store(mf, syn3a_mixed_theta(s_work, x_p); tend = s_work.horizon)
fm = syn3a_forward_store(mf, syn3a_mixed_theta(s_work, x_m); tend = s_work.horizon)
println("\n=== 4. Per-minute max relative state sensitivity |x(FBA+1e-5)-x(FBA-1e-5)|/(2e-5*max(x,1)) ===")
for t in 1:52
    rel = abs.(fp.saves[t] .- fm.saves[t]) ./ (2e-5 .* max.(abs.(fwd.saves[t]), 1.0))
    mx, imx = findmax(rel)
    if mx > 10.0 || t in (1, 10, 20, 30, 40, 52)
        @printf("  min %2d: max_rel_sens = %10.2e at %-22s (val=%.2f, p=%.2f, m=%.2f)\n",
                t, mx, m.names[imx], fwd.saves[t][imx], fp.saves[t][imx], fm.saves[t][imx])
    end
end

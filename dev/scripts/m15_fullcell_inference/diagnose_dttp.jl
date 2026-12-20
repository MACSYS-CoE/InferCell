using InferCell
using InferCell: syn3a_model, build_syn3a_mean_field, syn3a_forward_store,
                 syn3a_mixed_setup, syn3a_with_reference, syn3a_mixed_theta,
                 syn3a_mixed_logdensity, syn3a_mixed_logdensity_and_gradient,
                 syn3a_rebuild!, Syn3ASegRHS, Syn3ASegJacColour, _syn3a_tgrad!,
                 syn3a_mean_field_solver, _syn3a_dvdy_index
using OrdinaryDiffEq: solve, ODEProblem
using SciMLBase: ODEFunction, FullSpecialize, successful_retcode
using Serialization, Printf, LinearAlgebra

out = "/fred/oz022/tkimpson/infercell-m15-2026-12-20/run1"
d = deserialize(joinpath(out, "dataset.jls"))
p1 = deserialize(joinpath(out, "pass1.jls"))
m = syn3a_model(); mf = build_syn3a_mean_field(m)
s1 = syn3a_mixed_setup(d.ds; model = m, mf = mf, block_names = d.block_names,
                       prior_sd = fill(d.prior_sd, length(d.block_names)))
s_p2 = syn3a_with_reference(s1, p1.delta, p1.S; rate_ratio = p1.rate_ratio)

xt = d.x_true
xr = p1.x_ref

println("=== 1. Does M_dttp_c oscillate at x_true (60 s rebuild)? ===")
fwd_t = syn3a_forward_store(mf, syn3a_mixed_theta(s1, xt); tend = s1.horizon)
i_dttp = findfirst(==("M_dttp_c"), m.names)
i_datp = findfirst(==("M_datp_c"), m.names)
i_dttprep = findfirst(==("dTTP_DNArep"), m.names)
for t in (1, 5, 10, 15, 20, 25, 28, 30, 32, 35, 38, 40, 42, 45, 48, 50, 52)
    u = fwd_t.saves[t]
    @printf("  min %2d: M_dttp_c=%8.1f  M_datp_c=%8.1f  dTTP_DNArep=%8.1f\n",
            t, u[i_dttp], u[i_datp], u[i_dttprep])
end

println("\n=== 2. Fine 1D scan along FBA around x_true (60 s rebuild) ===")
ds_grid = [-1e-2, -3e-3, -1e-3, -1e-4, 0.0, 1e-4, 1e-3, 3e-3, 1e-2]
lps = zeros(length(ds_grid))
Threads.@threads for i in eachindex(ds_grid)
    x = copy(xt); x[6] += ds_grid[i]
    lps[i] = syn3a_mixed_logdensity(s_p2, x)
end
for i in eachindex(ds_grid)
    @printf("  dFBA=%+9.1e  lp(x_true+dFBA)=%14.4f\n", ds_grid[i], lps[i])
end

println("\n=== 3. Test shorter rebuild cadence (dt = 60, 20, 10 s) at x_ref (FBA=-0.258) ===")
function solve_cadence(mf, θ, dt; tend = 3120.0)
    m = mf.model
    src = _syn3a_dvdy_index(mf)
    x = copy(m.x0)
    saves = Vector{Vector{Float64}}()
    t0 = 0.0
    s = 0
    wall = @elapsed while t0 < tend - 1e-9
        s += 1
        t1 = min(t0 + dt, tend)
        mn = syn3a_rebuild!(x, m, θ; first = s == 1, smooth = true)
        f = Syn3ASegRHS(mf, mn)
        fun = ODEFunction{true, FullSpecialize}(f; jac = Syn3ASegJacColour(f, src),
                                                jac_prototype = copy(mf.proto), tgrad = _syn3a_tgrad!)
        sol = solve(ODEProblem(fun, x, (t0, t1)), syn3a_mean_field_solver();
                    abstol = 1e-6, reltol = 1e-8, maxiters = 10^5,
                    dense = false, save_everystep = false, save_start = false)
        successful_retcode(sol) || error("failed at $t0")
        x = copy(sol.u[end])
        abs(t1 % 60.0) < 1e-6 && push!(saves, copy(x))
        t0 = t1
    end
    return saves, wall
end

for dt in (60.0, 20.0, 10.0)
    θr = syn3a_mixed_theta(s1, xr)
    θp = copy(θr); θp[s1.block[6]] *= exp(1e-4)
    θm = copy(θr); θm[s1.block[6]] *= exp(-1e-4)
    s0, w0 = solve_cadence(mf, θr, dt)
    sp, _  = solve_cadence(mf, θp, dt)
    sm, _  = solve_cadence(mf, θm, dt)
    dttps = [s0[t][i_dttp] for t in 1:52]
    max_sens = maximum(maximum(abs.(sp[t] .- sm[t]) ./ (2e-4 .* max.(abs.(s0[t]), 1.0))) for t in 1:52)
    @printf("  dt=%4.0f s: wall=%.2f s | min(M_dttp_c)=%.1f | max_rel_sens(h=1e-4)=%.2e | dTTP(30,35,40,45,50)=%.0f, %.0f, %.0f, %.0f, %.0f\n",
            dt, w0, minimum(dttps), max_sens, dttps[30], dttps[35], dttps[40], dttps[45], dttps[50])
    flush(stdout)
end

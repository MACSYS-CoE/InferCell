# KIM-227 item 4: a segment-wise continuous adjoint of KIM-195's mean-field objective,
# written by hand (SciMLSensitivity is not in KIM-195's environment, which this issue
# keeps unchanged; its documentation has nothing on KLU, a user sparse Jacobian or
# hand-chained segments with a reset between them). Included by levers.jl.
#
# Pass criterion, fixed before any number (2026-11-29): at tight tolerances (forward
# ABSTOL_TIGHT/RELTOL_TIGHT, backward ADJ_ABS_REL/RELTOL_TIGHT), over the first T_FD s,
# B = 20 at θ*, on GE, MET and BOTH, max|g_adj − g_dual| ≤ FD_RTOL · max|g_dual| against
# this loop's dual gradient at the same forward tolerances. Staged on the way: one
# segment (60 s) and two (one rebuild), reported. Before it, the rebuild's pull-back
# against a dense ForwardDiff Jacobian of one rebuild, to ADJ_PB_RTOL. At the working
# tolerances the adjoint's error against the tight reference is reported beside the
# duals' (the tolerance table), not gated: a continuous adjoint is not the derivative of
# the discrete solve, so the two agree only to solver and interpolation error.
#
# The method. ℓ(θ) = −Σ_saves Σ_s (x_s(t_i) − d_si)² w_si / 2. A segment [t0, t1] runs
# ẋ = f(x; C) with frozen quantities C = (k, p, c, kode) that rebuild! builds at t0 from
# x(t0⁻) and θ. Backward over each segment, λ̇ = −J(x(t))ᵀλ from λ(t1) (the next
# segment's pull-back plus the data term at a save), solved in τ = t1 − t by FBDF with
# KLU: the backward RHS depends on t through x(t), so Rodas5P would need its ∂/∂t, and
# KIM-195's seg_tgrad! returns zero (right for the forward system, wrong here). Along it
# μ = ∫ (∂f/∂C)ᵀλ dt, by 4-point Gauss–Legendre on each backward step. At t0:
# λ(t0⁻) = (∂x⁺/∂x⁻)ᵀλ(t0⁺) + (∂C/∂x⁻)ᵀμ, by ForwardDiff over the entries rebuild! reads.
# θ enters only as k_j = k₀_j·exp θ_s (GE) and kode_i = kode₀_i·exp θ_s (MET).

const ADJ_ABS_REL = 1e-2       # backward abstol = reltol · ADJ_ABS_REL · max|data-term λ|
const ADJ_PB_RTOL = 1e-10      # the pull-back against the dense Jacobian, scale-relative

struct AdjTag end

const GL4 = let a = sqrt(3 / 7 - 2 / 7 * sqrt(6 / 5)), b = sqrt(3 / 7 + 2 / 7 * sqrt(6 / 5))
    wa = (18 + sqrt(30)) / 36; wb = (18 - sqrt(30)) / 36
    (x = (-b, -a, a, b), w = (wb, wa, wa, wb))
end

"""Greedy largest-first colouring of columns given each column's rows."""
function greedy_colour(colrows::Vector{Vector{Int}}, nrows)
    col = zeros(Int, length(colrows))
    used = [Set{Int}() for _ in 1:nrows]
    for c in sortperm(collect(zip(-length.(colrows), eachindex(colrows))))
        k = 1
        while any(k in used[r] for r in colrows[c]); k += 1; end
        col[c] = k
        foreach(r -> push!(used[r], k), colrows[c])
    end
    return col, max(1, maximum(col; init = 0))
end

"""The fluxes' structural dependence on p and kode, probed by ForwardDiff at two positive
points from a fixed integer hash (rational rates: no cancellation to exact zero there),
and a colouring of p's columns and the block's kode columns."""
function adj_params(m, blk)
    o = m.ode; nf = size(o.S, 2); np = length(o.enzyme_nodes); nk = length(o.k_default)
    h(i, t) = 0.5 + ((i * 7919 + t * 104729) % 1000) / 1000
    prow = [Int[] for _ in 1:np]; krow = [Int[] for _ in 1:nk]
    for t in 1:2
        y = [h(i, t) for i in eachindex(o.cme)]; p = [h(i + 500, t) for i in 1:np]; k = [h(i + 900, t) for i in 1:nk]
        Jp = ForwardDiff.jacobian(pp -> (V = similar(pp, nf); o.flux!(V, y, pp, k); V), p)
        Jk = ForwardDiff.jacobian(kk -> (V = similar(kk, nf); o.flux!(V, y, p, kk); V), k)
        for a in 1:np, j in 1:nf; Jp[j, a] != 0 && push!(prow[a], j); end
        for i in 1:nk, j in 1:nf; Jk[j, i] != 0 && push!(krow[i], j); end
    end
    prow = unique.(prow); krow = unique.(krow)
    kb = [i for i in 1:nk if blk.k_slot[i] > 0]
    col, nc = greedy_colour(vcat(prow, krow[kb]), nf)
    pcol = col[1:np]; kcol = zeros(Int, nk); kcol[kb] .= col[(np + 1):end]
    ppairs = [(j, a) for a in 1:np for j in prow[a]]
    kpairs = [(j, i) for i in kb for j in krow[i]]
    return (pcol = pcol, kcol = kcol, nc = nc, ppairs = ppairs, kpairs = kpairs)
end

"""rebuild!'s reads R (not the first segment) and the entries W it overwrites."""
function rebuild_sets(m)
    d = m.dag
    R = [d.cnt[i] for i in d.ids if d.op[i] === :count]
    append!(R, first.(m.lipids)); append!(R, m.memprot); push!(R, m.i_cellsa)
    return sort(unique(R)), [m.i_cellsa_lip, m.i_cellsa_prot, m.i_cellsa, m.i_cellv]
end

"""The pull-back of rebuild! (not first): given λ⁺ = ∂ℓ/∂x(t0⁺) and μ = ∂ℓ/∂(k₀, p, c),
∂ℓ/∂x(t0⁻). The entries outside W pass λ⁺ through; the rest is the gradient over R of
s(x⁻) = Σ_{i∈W} λ⁺_i x⁺_i + μ_k₀·k₀ + μ_p·p + μ_c·c (k₀: the rates before θ)."""
function rebuild_pullback(m, xm, λp, μk0, μp, μc, R, W)
    blk0 = Block(m)
    function s(xr)
        T = eltype(xr)
        x = convert(Vector{T}, copy(xm)); x[R] .= xr
        mn = rebuild!(x, m, blk0, Float64[], Float64[]; first = false, smooth = true)
        acc = zero(T)
        for i in W; acc += λp[i] * x[i]; end
        for j in eachindex(μk0); acc += μk0[j] * mn.k[j]; end
        for a in eachindex(μp); acc += μp[a] * mn.p[a]; end
        return acc + μc * mn.c
    end
    g = ForwardDiff.gradient(s, xm[R])
    λm = copy(λp); λm[W] .= 0.0
    λm[R] .+= g
    return λm
end

"""The same pull-back from a dense ForwardDiff Jacobian of the whole map
x⁻ → (x⁺, k₀, p, c): the unit check of rebuild_pullback."""
function rebuild_pullback_dense(m, xm, λp, μk0, μp, μc)
    blk0 = Block(m)
    F(xx) = (x = copy(xx); mn = rebuild!(x, m, blk0, Float64[], Float64[]; first = false, smooth = true);
             vcat(x, mn.k, mn.p, [mn.c]))
    J = ForwardDiff.jacobian(F, xm)
    return transpose(J) * vcat(λp, μk0, μp, [μc])
end

"""The sparsity of Jᵀ and the map from its non-zeros to J's. Stored entries are filled
with 1.0 (not 0.0) so `jac_prototype` never carries all-zero entries that a sparse linear
solver's nonstructural-zero auto-reduction could drop (cf. OrdinaryDiffEq.jl #4992)."""
function transpose_perm(P)
    Q = copy(P); nonzeros(Q) .= 1:nnz(Q)
    QT = sparse(transpose(Q))
    perm = round.(Int, nonzeros(QT))
    PT = copy(QT); fill!(nonzeros(PT), 1.0)
    return PT, perm
end

"""The forward solve, storing every segment's dense solution and the state before its
rebuild. Step for step the primal of this loop (saving changes no step)."""
function forward_store(m, blk, θ, o::Opts; tend = T_END)
    x = copy(m.x0); kode = ode_constants(m, blk, θ)
    segs = Any[]; saves = Vector{Vector{Float64}}(); st = Stats(); t0 = 0.0
    nk = o.norm === nothing ? (;) : (internalnorm = o.norm,)
    for (s, t1) in enumerate(segment_ends(tend))
        xm = copy(x)
        mn = rebuild!(x, m, blk, θ, kode; first = s == 1, smooth = true)
        f = SegRHS(m, mn)
        fun = ODEFunction{true, SciMLBase.FullSpecialize}(f; jac = o.jac(f), jac_prototype = copy(m.proto),
                                                         tgrad = seg_tgrad!)
        sol = solve(ODEProblem(fun, x, (t0, t1)), solver(Float64); abstol = o.abstol, reltol = o.reltol,
                    maxiters = MAXITERS, dense = true, save_everystep = true, save_start = true, nk...)
        SciMLBase.successful_retcode(sol) || error("forward segment $(s): $(sol.retcode)")
        addstats!(st, sol.stats)
        push!(segs, (t0 = t0, t1 = t1, xm = xm, mn = mn, sol = sol, first = s == 1))
        x = copy(sol.u[end])
        issave(t1) && push!(saves, copy(x))
        t0 = t1
    end
    return segs, saves, st, kode
end

"""The segment's seeded duals for mu_node!: c (the last partial), p and kode with their
colours, and buffers. Built once a segment: none of them depends on the node."""
function mu_duals(m, mn, ap, ::Val{NC}) where {NC}
    Tg = typeof(ForwardDiff.Tag(AdjTag(), Float64))
    N = NC + 1
    sd(c) = Partials(ntuple(i -> i == c ? 1.0 : 0.0, Val(N)))
    z = zero(Partials{N, Float64})
    cd = Dual{Tg}(mn.c, sd(N))
    pd = [Dual{Tg}(mn.p[a], ap.pcol[a] > 0 ? sd(ap.pcol[a]) : z) for a in eachindex(mn.p)]
    kd = [Dual{Tg}(mn.kode[i], ap.kcol[i] > 0 ? sd(ap.kcol[i]) : z) for i in eachindex(mn.kode)]
    o = m.ode
    return (cd = cd, pd = pd, kd = kd, y = Vector{typeof(cd)}(undef, length(o.cme)),
            V = Vector{typeof(cd)}(undef, size(o.S, 2)), w = zeros(size(o.S, 2)), N = N)
end

"""μ at one quadrature node: ∂(λᵀf)/∂k for every CME reaction, ∂/∂p, ∂/∂kode on the
block, ∂/∂c, weighted by wq and added in."""
function mu_node!(acc, m, mn, x, λ, wq, ap, du)
    @inbounds for j in 1:m.nr
        q = 0.0
        for e in m.ptr[j]:(m.ptr[j + 1] - 1); q += m.coef[e] * λ[m.row[e]]; end
        a = m.rb[j] > 0 ? x[m.ra[j]] * x[m.rb[j]] : x[m.ra[j]]
        acc.k[j] += wq * q * a
    end
    o = m.ode; S = o.S
    w = du.w; fill!(w, 0.0)
    @inbounds for j in 1:size(S, 2), q in nzrange(S, j)
        w[j] += nonzeros(S)[q] * λ[o.cme[rowvals(S)[q]]]
    end
    y = du.y; V = du.V; N = du.N
    @inbounds for (r, i) in enumerate(o.cme); y[r] = x[i] / du.cd; end
    o.flux!(V, y, du.pd, du.kd)
    @inbounds for (j, a) in ap.ppairs; acc.p[a] += wq * mn.c * w[j] * partials(V[j])[ap.pcol[a]]; end
    @inbounds for (j, i) in ap.kpairs; acc.kode[i] += wq * mn.c * w[j] * partials(V[j])[ap.kcol[i]]; end
    sc = 0.0
    @inbounds for j in eachindex(V); sc += w[j] * (value(V[j]) + mn.c * partials(V[j])[N]); end
    acc.c[] += wq * sc
    return acc
end

"""λ backward over one segment from λ1 = λ(t1): returns λ(t0⁺), μ over the segment, and
the backward solve's stats."""
function backward_segment(m, seg, λ1, o::Opts, ob, ap, PT, perm, nc::Val)
    mn = seg.mn; t0, t1 = seg.t0, seg.t1
    jf = o.jac(SegRHS(m, mn))
    Jx = copy(m.proto); xb = similar(m.x0); lastt = Ref(NaN)
    function getJ(t)
        t == lastt[] && return Jx
        seg.sol(xb, t)
        jf(Jx, xb, nothing, t); lastt[] = t
        return Jx
    end
    rhs(dλ, λ, _, τ) = (mul!(dλ, transpose(getJ(t1 - τ)), λ); nothing)
    function jacb(Jb, λ, _, τ)
        nzJ = nonzeros(getJ(t1 - τ)); nz = nonzeros(Jb)
        @inbounds for q in eachindex(perm); nz[q] = nzJ[perm[q]]; end
        return nothing
    end
    fun = ODEFunction{true, SciMLBase.FullSpecialize}(rhs; jac = jacb, jac_prototype = copy(PT))
    solb = solve(ODEProblem(fun, copy(λ1), (0.0, t1 - t0)), FBDF(linsolve = KLUFactorization());
                 abstol = ob.abstol, reltol = ob.reltol, maxiters = MAXITERS, dense = true, save_everystep = true)
    SciMLBase.successful_retcode(solb) || error("backward segment $(t0)–$(t1): $(solb.retcode)")
    acc = (k = zeros(m.nr), p = zeros(length(mn.p)), kode = zeros(length(mn.kode)), c = Ref(0.0))
    λb = similar(λ1)
    du = mu_duals(m, mn, ap, nc)
    for q in 1:(length(solb.t) - 1)
        τa, τb = solb.t[q], solb.t[q + 1]
        hh = (τb - τa) / 2
        hh > 0 || continue
        for (ξ, wg) in zip(GL4.x, GL4.w)
            τ = (τa + τb) / 2 + hh * ξ
            solb(λb, τ); seg.sol(xb, t1 - τ)
            mu_node!(acc, m, mn, xb, λb, hh * wg, ap, du)
        end
    end
    return copy(solb.u[end]), acc, solb.stats
end

"""The adjoint gradient of KIM-195's objective at θ: the forward solve under `o`, then
the segments backward. Backward tolerances: reltol `o.reltol` (or `breltol`), abstol
ADJ_ABS_REL · reltol · max|data-term λ|."""
function gradient_adjoint(m, blk, data, θ, o::Opts; tend = T_END, breltol = o.reltol)
    R, W = rebuild_sets(m)
    ap = adj_params(m, blk)
    PT, perm = transpose_perm(m.proto)
    stb = Stats()
    local ℓ, g, stf
    wall = @elapsed begin
        segs, saves, stf, kode = forward_store(m, blk, θ, o; tend)
        ℓ = 0.0
        jumps = [-(saves[i] .- data.d[:, i]) .* data.w[:, i] for i in eachindex(saves)]
        for (i, u) in enumerate(saves), s in eachindex(u)
            r = u[s] - data.d[s, i]; ℓ -= r * r * data.w[s, i] / 2
        end
        Λ = maximum(maximum(abs, j) for j in jumps; init = 0.0)
        ob = (abstol = breltol * ADJ_ABS_REL * max(Λ, floatmin()), reltol = breltol)
        g = zeros(blk.B); μkode = zeros(length(kode))
        λ = zeros(m.n); si = length(saves)
        for s in reverse(eachindex(segs))
            seg = segs[s]
            if issave(seg.t1)
                λ .+= jumps[si]; si -= 1
            end
            λ0, acc, sb = backward_segment(m, seg, λ, o, ob, ap, PT, perm, Val(ap.nc))
            addstats!(stb, sb)
            μkode .+= acc.kode
            mult = ones(m.nr)
            for j in 1:m.nr
                sl = blk.cme_slot[j]
                sl > 0 || continue
                g[sl] += acc.k[j] * seg.mn.k[j]
                mult[j] = exp(θ[sl])
            end
            λ = seg.first ? λ0 : rebuild_pullback(m, seg.xm, λ0, acc.k .* mult, acc.p, acc.c[], R, W)
        end
        for i in eachindex(kode)
            sl = blk.k_slot[i]
            sl > 0 && (g[sl] += μkode[i] * kode[i])
        end
    end
    return (grad = g, wall = wall, value = ℓ, passes = [(stats = stf,), (stats = stb,)])
end

# ---------------------------------------------------------------------------------------
# Stages

"""The rebuild pull-back against the dense one, at the state before segment 3's rebuild
(a mid-run state), with λ⁺ and μ from a fixed hash."""
function pullback_check(m, r)
    blk = make_block(m, r, :BOTH, B_MAIN)
    segs, _, _, _ = forward_store(m, blk, θstar(B_MAIN), Opts(); tend = 180.0)
    xm = segs[3].xm
    R, W = rebuild_sets(m)
    h(i) = ((i * 7919) % 1000) / 500 - 1
    λp = [h(i) for i in 1:m.n]; μk0 = [h(i + 3000) for i in 1:m.nr]
    μp = [h(i + 6000) for i in eachindex(segs[3].mn.p)]; μc = 0.3
    a = rebuild_pullback(m, xm, λp, μk0, μp, μc, R, W)
    b = rebuild_pullback_dense(m, xm, λp, μk0, μp, μc)
    rel = maximum(abs.(a .- b)) / maximum(abs, b)
    say(@sprintf("rebuild pull-back vs dense ForwardDiff: max|Δ|/max|ref| %.3e (|R| = %d, |W| = %d)", rel, length(R), length(W)))
    return (rel = rel, nR = length(R), pass = rel <= ADJ_PB_RTOL)
end

function stage_check_adjoint(out)
    env = environment()
    say("check_adjoint on $(env.host), job $(env.job), $(Threads.nthreads()) threads")
    m = get_model(); r = deserialize(joinpath(K195_RUN, "ranking.jls"))
    oc = first(lever_opts(m, "colour"))
    pb = pullback_check(m, r)
    ot = Opts(ABSTOL_TIGHT, RELTOL_TIGHT, oc.jac, nothing)
    tends = (60.0, 120.0, T_FD)
    jobs = [(p, t) for p in PLACEMENTS for t in tends]
    rows = Vector{Any}(undef, length(jobs))
    Threads.@threads :dynamic for q in eachindex(jobs)
        place, te = jobs[q]
        blk = make_block(m, r, place, B_MAIN)
        data = make_data(m, blk; abstol = ABSTOL_TIGHT, reltol = RELTOL_TIGHT, tend = te)
        θ = θstar(B_MAIN)
        gd = gradient2(m, blk, data, θ, ot; tend = te)
        ga = gradient_adjoint(m, blk, data, θ, ot; tend = te)
        rel = maxrel(ga.grad, gd.grad)
        rows[q] = (place = place, tend = te, rel = rel, dlogp = abs(ga.value - gd.value), dual_wall = gd.wall,
                   adj_wall = ga.wall, dual_grad = gd.grad, adj_grad = ga.grad,
                   adj_steps = [nsteps(p.stats) for p in ga.passes], gated = te == T_FD, pass = rel <= FD_RTOL)
        say(@sprintf("%s to %.0f s: adjoint vs dual max|Δ|/max|g| %.3e; |Δlogp| %.2e; dual %.1f s, adjoint %.1f s (steps fwd/bwd %s)",
                     place, te, rel, rows[q].dlogp, gd.wall, ga.wall, rows[q].adj_steps))
    end
    pass = pb.pass && all(x.pass for x in rows if x.gated)
    serialize(joinpath(out, "check_adjoint.jls"), (env = env, pullback = pb, rows = rows, pass = pass))
    open(joinpath(out, "check_adjoint.md"), "w") do io
        header2(io, "check_adjoint", env)
        println(io, "The segment adjoint (adjoint.jl) with the coloured flux Jacobian. Criterion (fixed before any number): " *
                    "at tight tolerances over the first $(T_FD) s, B = $B_MAIN at θ*, max|g_adj − g_dual| ≤ $FD_RTOL · max|g_dual|; " *
                    "60 s and 120 s reported on the way. Seconds here are under $(Threads.nthreads()) threads sharing the node.")
        println(io)
        println(io, @sprintf("Rebuild pull-back against a dense ForwardDiff Jacobian: %.3e (tolerance %g; |R| = %d). %s", pb.rel, ADJ_PB_RTOL, pb.nR, pb.pass ? "pass" : "FAIL"))
        println(io)
        println(io, "| block | window (s) | max\\|Δg\\|/max\\|g\\| | \\|Δ log-density\\| | dual (s) | adjoint (s) | adjoint steps fwd/bwd | gated | pass |")
        println(io, "|---|---|---|---|---|---|---|---|---|")
        for x in rows
            println(io, @sprintf("| %s | %.0f | %.3e | %.2e | %.1f | %.1f | %s | %s | %s |", x.place, x.tend, x.rel, x.dlogp,
                                 x.dual_wall, x.adj_wall, x.adj_steps, x.gated, x.pass))
        end
        println(io, "\n**", pass ? "PASS" : "FAIL", "**")
    end
    say(pass ? "check_adjoint PASS" : "check_adjoint FAIL")
    pass || error("check_adjoint failed")
end

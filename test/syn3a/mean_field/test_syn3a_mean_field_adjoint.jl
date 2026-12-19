# KIM-234: the whole-cell mean field's block gradient (src/organisms/syn3a/mean_field/
# adjoint.jl), checked at a size the unit suite can afford. The full-size checks (B = 20,
# 300 s, tight tolerances, central differences, KIM-227's script) are the Slurm stages in
# dev/scripts/kim234_gradient/.
#
# The checks, fixed before any number was read:
#   (a) the rebuild's pull-back, in x (a mid-run state) and in θ (the block's CME
#       constants), against a dense ForwardDiff Jacobian of the whole rebuild map, to
#       1e-10 of the largest entry;
#   (b) the VJP against ForwardDiff through `solve_syn3a_mean_field` under dual θ, over
#       90 s (two minutes: one rebuild from a solved state) at abstol 1e-12, reltol 1e-10,
#       on 3 constants (two CME, one ODE), for ℓ = a Gaussian misfit at the 60 s save plus
#       Σ_j a_j·k_j(minute 2), the second term through `extra`: max|Δg| ≤ 1e-6·max|g|;
#   (c) the coloured Jacobian equals the dense one bit for bit at a mid-run state;
#   (d) the VJP at the working tolerances (1e-6/1e-8, coloured) is bitwise equal on a repeat.

const _SYN3A_ADJ_T0 = time()

using Test
using InferCell
using InferCell: syn3a_model, syn3a_param_names, syn3a_rebuild!, build_syn3a_mean_field,
                 solve_syn3a_mean_field, syn3a_forward_store, syn3a_mean_field_vjp, syn3a_block,
                 syn3a_adjoint_setup, Syn3ASegRHS, Syn3ASegJac, Syn3ASegJacColour
using ForwardDiff
using SparseArrays: nonzeros

const SYN3A_ADJ_PB_RTOL = 1e-10
const SYN3A_ADJ_DUAL_RTOL = 1e-6

@testset "KIM-234: the mean field's block gradient" begin
    m = syn3a_model()
    mf = build_syn3a_mean_field(m)
    nθ = length(syn3a_param_names(m))
    names = ["translation_rate_restart.py:riboKcat", "MinCell_restart.py:rnaPolKcat", "FBA.kcatF"]
    blk = syn3a_block(names; m)
    nk = length(m.k_default)
    @test count(>(nk), blk) == 2
    θ = ones(nθ)
    θ[blk] .= [1.03, 0.97, 1.02]
    tol = (abstol = 1e-12, reltol = 1e-10)
    fwd = syn3a_forward_store(mf, θ; tend = 90.0, tol...)
    @test length(fwd.segs) == 2 && length(fwd.saves) == 1
    ap = syn3a_adjoint_setup(mf, blk)

    @testset "(a) the rebuild's pull-back against a dense Jacobian" begin
        seg = fwd.segs[2]
        xm = seg.xm
        h(i) = ((i * 7919) % 1000) / 500 - 1
        λp = [h(i) for i in 1:m.n]
        μk = [h(i + 3000) for i in 1:m.nr]
        μp = [h(i + 6000) for i in eachindex(seg.mn.p)]
        μc = 0.3
        λm, gθ = InferCell._syn3a_rebuild_pullback(m, xm, θ, ap.cb, λp, μk, μp, μc, ap.R, ap.W; first = false)
        F(z) = (x = convert(Vector{eltype(z)}, z[1:m.n]); th = convert(Vector{eltype(z)}, θ);
                th[ap.cb] .= z[(m.n + 1):end];
                mn = syn3a_rebuild!(x, m, th; first = false, smooth = true); vcat(x, mn.k, mn.p, [mn.c]))
        Jd = ForwardDiff.jacobian(F, vcat(xm, θ[ap.cb]))
        ref = transpose(Jd) * vcat(λp, μk, μp, [μc])
        rx = maximum(abs.(λm .- ref[1:m.n])) / maximum(abs, ref[1:m.n])
        rθ = maximum(abs.(gθ .- ref[(m.n + 1):end])) / maximum(abs, ref[(m.n + 1):end])
        @info "KIM-234 (a): pull-back against the dense Jacobian" rx rθ nR = length(ap.R)
        @test rx <= SYN3A_ADJ_PB_RTOL
        @test rθ <= SYN3A_ADJ_PB_RTOL
        # The first minute: no x pull-back, θ's share alone.
        x1 = copy(m.x0)
        _, gθ1 = InferCell._syn3a_rebuild_pullback(m, x1, θ, ap.cb, λp, μk, μp, μc, ap.R, ap.W; first = true)
        F1(z) = (x = convert(Vector{eltype(z)}, copy(x1)); th = convert(Vector{eltype(z)}, θ); th[ap.cb] .= z;
                 mn = syn3a_rebuild!(x, m, th; first = true, smooth = true); vcat(mn.k, mn.p, [mn.c]))
        ref1 = transpose(ForwardDiff.jacobian(F1, θ[ap.cb])) * vcat(μk, μp, [μc])
        @test maximum(abs.(gθ1 .- ref1)) / maximum(abs, ref1) <= SYN3A_ADJ_PB_RTOL
    end

    @testset "(b) the VJP against dual θ, with extra" begin
        # Data and weights: a deterministic perturbation of the solved save.
        d = fwd.saves[1] .* (1 .+ 0.01 .* sin.(1:m.n))
        w = 1 ./ max.(abs.(d), 1.0) .^ 2
        a = zeros(m.nr)
        a[1:7:end] .= 1e3 .* cos.(1:length(1:7:m.nr))
        function ℓ(th)
            k2 = Ref{Any}(nothing)
            r = solve_syn3a_mean_field(mf; θ = th, tend = 90.0, tol...,
                                       onsegment = (sol, mn) -> (k2[] = mn.k))
            s = r.saves[1]
            return -sum((s .- d) .^ 2 .* w) / 2 + sum(a .* k2[])
        end
        gd = ForwardDiff.gradient(u -> (th = convert(Vector{eltype(u)}, θ); th[blk] .= u; ℓ(th)), θ[blk])
        jumps = [-(fwd.saves[1] .- d) .* w]
        r = syn3a_mean_field_vjp(fwd, blk, jumps; extra = [nothing, a], setup = ap)
        rel = maximum(abs.(r.grad .- gd)) / maximum(abs, gd)
        @info "KIM-234 (b): VJP against dual θ" rel adjoint = r.grad dual = gd steps = r.steps
        @test rel <= SYN3A_ADJ_DUAL_RTOL
        rl = syn3a_mean_field_vjp(fwd, blk, jumps; extra = [nothing, a], setup = ap, log = true)
        @test rl.grad ≈ r.grad .* θ[blk]
    end

    @testset "(c) the coloured Jacobian equals the dense one" begin
        seg = fwd.segs[2]
        x = seg.sol.u[end ÷ 2 + 1]
        f = Syn3ASegRHS(mf, seg.mn)
        Jd = copy(mf.proto)
        Jc = copy(mf.proto)
        Syn3ASegJac(f)(Jd, x, nothing, 0.0)
        Syn3ASegJacColour(f)(Jc, x, nothing, 0.0)
        @test nonzeros(Jc) == nonzeros(Jd)
    end

    @testset "(d) determinism at the working tolerances" begin
        g1 = let fw = syn3a_forward_store(mf, θ; tend = 90.0)
            syn3a_mean_field_vjp(fw, blk, [fw.saves[1] .* 1e-3]; setup = ap)
        end
        g2 = let fw = syn3a_forward_store(mf, θ; tend = 90.0)
            syn3a_mean_field_vjp(fw, blk, [fw.saves[1] .* 1e-3]; setup = ap)
        end
        @test g1.grad == g2.grad
        @test g1.steps == g2.steps
    end

    @testset "argument checks" begin
        @test_throws ArgumentError syn3a_block(["no such constant"]; m)
        @test_throws ArgumentError syn3a_block([names[1], names[1]]; m)
        @test_throws DimensionMismatch syn3a_mean_field_vjp(fwd, blk, [zeros(m.n), zeros(m.n)]; setup = ap)
        @test_throws ArgumentError syn3a_mean_field_vjp(fwd, blk, [zeros(m.n)]; setup = ap)
    end
end

@info "KIM-234: adjoint test file wall time (s)" seconds = round(time() - _SYN3A_ADJ_T0; digits = 1)

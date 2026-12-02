# KIM-243 item 1(b): the M13 origin walk with DnaA production off, by SSA, against
# the CA and PM mean fields.
#
# The walk alone (`DnaAOriginWalk` built positionally with k_D = 0), as a jump-only
# build: its own reactions, run by JumpProcesses' SSA, `ncells` cells from one seed,
# saved every 60 s to 600 s. At each save, the SSA's means of D, oriC_000 (O, the
# free origin) and fork_1 (F₁) against each mean field (`MeanField` with the
# site-binding role under :ca and :pm, solved at 1e-13/1e-12), in units of the
# Monte Carlo SE. The SE is the exact chain's (walk_chain.jl): √(Var/ncells), with
# Var the exact variance of D and p(1 − p) for the two 0/1 states, so a save where
# no cell has yet initiated still has an SE.
#
# The rule (fixed on the issue before this ran, 2026-12-02): CA within 3 SE at every
# one of the 30 (quantity, save) pairs. PM's largest |z| is reported beside it, and
# so is the exact chain's, which tests the SSA itself.
#
# ENGINE=gillespie runs the walk's own `reactions` by a direct Gillespie loop
# (dev/scripts/m13_model/ensemble.jl's `walk_arm`, recording the state at the saves)
# instead of JumpProcesses, one Xoshiro(seed + c) per cell, with progress lines.
#
#   julia --project dev/scripts/m13_route/walk_ssa.jl [ncells = 10000] [seed = 243_000_001]

using InferCell
using InferCell: AbstractSubModel, SSAStepper
using OrdinaryDiffEq: Tsit5
using Random
using Statistics
using Printf

include(joinpath(@__DIR__, "walk_chain.jl"))

const SAVES = 60.0:60.0:600.0

# The walk's own reactions by direct Gillespie, the state recorded at each save.
function gillespie!(X, w, cols, seed)
    rx = reactions(w)
    u0 = [Int(only(q.value for q in parameters(w) if q.name === Symbol(s, "0"))) for s in states(w)]
    p = [M13_WALK.k_b]
    λ = zeros(length(rx))
    for c in axes(X, 1)
        rng = Xoshiro(seed + c)
        u = copy(u0)
        t = 0.0
        k = 1
        while k <= length(SAVES)
            for (i, r) in enumerate(rx)
                λ[i] = r.rate(u, p, t, nothing)
            end
            tot = sum(λ)
            tnext = tot > 0 ? t + randexp(rng) / tot : Inf
            while k <= length(SAVES) && SAVES[k] < tnext
                X[c, k, :] = u[cols]
                k += 1
            end
            k > length(SAVES) && break
            t = tnext
            x = rand(rng) * tot
            i = something(findfirst(>=(x), cumsum(λ)), findlast(>(0), λ))
            rx[i].affect!(u, nothing)
        end
        c % 1000 == 0 && (println("cell ", c); flush(stdout))
    end
    return X
end

function main(ncells, seed)
    w0 = DnaAOriginWalk()
    w = DnaAOriginWalk(w0.sites, 0.0, w0.k_u, w0.k_f1, w0.k_f2, w0.params)
    names = states(w)
    ix(s) = findfirst(==(s), names)
    cols = [ix(M13_DNAA), ix(m13_origin_state(0)), ix(:fork_1)]
    labels = ["D", "oriC_000", "F1"]

    X = zeros(ncells, length(SAVES), length(cols))
    engine = get(ENV, "ENGINE", "jumpprocesses")
    t = @elapsed if engine == "gillespie"
        gillespie!(X, w, cols, seed)
    else
        jprob = build_problem(AbstractSubModel[w]; tspan = (0.0, last(SAVES)))
        Random.seed!(seed)
        for c in 1:ncells
            sol = InferCell.solve(jprob, SSAStepper(); saveat = SAVES)
            for (k, s) in enumerate(SAVES)
                u = sol.u[findfirst(==(s), sol.t)]
                X[c, k, :] = u[cols]
            end
        end
    end
    @printf("KIM-243 item 1(b): %d SSA cells of the walk (%s), production off, seed %d, %.1f s (job %s, HEAD %s)\n\n",
            ncells, engine, seed, t, get(ENV, "SLURM_JOB_ID", "none"),
            strip(read(`git rev-parse --short HEAD`, String)))

    ex = walk_exact(w, M13_WALK.D0, SAVES; k_b = M13_WALK.k_b)
    mf = Dict(cl => begin
                  m = MeanField(AbstractSubModel[w]; edges = :none,
                                roles = mean_field_roles(w; closure = cl))
                  prob = build_problem(AbstractSubModel[m]; tspan = (0.0, last(SAVES)))
                  InferCell.solve(prob, Tsit5(); saveat = SAVES, abstol = 1e-13, reltol = 1e-12)
              end for cl in (:ca, :pm))

    println("| t (s) | quantity | SSA mean | exact | CA | PM | SE (exact) | z exact | z CA | z PM |")
    println("|---|---|---|---|---|---|---|---|---|---|")
    worst = Dict(:exact => 0.0, :ca => 0.0, :pm => 0.0)
    nfail = 0
    for (k, s) in enumerate(SAVES)
        e = ex[k]
        truth = [e.D, e.sites[1], e.F1]
        vars = [e.varD, e.sites[1] * (1 - e.sites[1]), e.F1 * (1 - e.F1)]
        for q in eachindex(cols)
            m = mean(view(X, :, k, q))
            se = sqrt(vars[q] / ncells)
            vca = mf[:ca].u[k][cols[q]]
            vpm = mf[:pm].u[k][cols[q]]
            z(v) = se > 0 ? (m - v) / se : (m == v ? 0.0 : Inf)
            zs = (exact = z(truth[q]), ca = z(vca), pm = z(vpm))
            for (key, v) in pairs(zs)
                worst[key] = max(worst[key], abs(v))
            end
            abs(zs.ca) <= 3 || (nfail += 1)
            @printf("| %d | %s | %.6g | %.6g | %.6g | %.6g | %.3g | %+.2f | %+.2f | %+.2f |\n",
                    s, labels[q], m, truth[q], vca, vpm, se, zs.exact, zs.ca, zs.pm)
        end
    end
    @printf("\nLargest |z|: exact chain %.2f, CA %.2f, PM %.2f. CA beyond 3 SE: %d of %d pairs: %s\n",
            worst[:exact], worst[:ca], worst[:pm], nfail, length(SAVES) * length(cols),
            nfail == 0 ? "PASS" : "FAIL")
    nfail == 0 || exit(1)
end

main(length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 10_000,
     length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 243_000_001)

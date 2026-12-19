# KIM-245, exploratory and not part of the prereg: why R1's SBC fails (rule (a),
# job 23691861). This is Tom's diagnostic of 2026-12-16. Per SBC fit, for both arms:
#   1. the initiation fraction, and the prior, transcript (tx) and bulk log density
#      at θ*, θ_ref and θ̂ (the posterior mean), with the bulk factor also at δ = S = 0;
#   2. the simulator's mean dosage of the two fork genes at the saves, beside the
#      route's at θ* and θ̂;
#   3. a 1D profile in log k_b, the rest at the truth, with the promoters either at
#      the truth or optimised;
#   4. the MAP and its Laplace SDs with k_b held at the truth (M15's regime).
#
#   julia --project --threads=1 dev/scripts/m13_exact_check/diag_sbc.jl <fit> <run> <dest> [arm]
#
# <run> is the KIM-245 run dir, read only. Results go to <dest>/<fit>[_<arm>].md and .jls.
# QUICK=1 uses a 3-point grid and skips the optimisations; it is the login-node check.

include(joinpath(@__DIR__, "check.jl"))
using InferCell: _tx_factor, route_transcription_rates, bulk_loglik, mean_field_log_bulk,
                 mixed_log_prior, mixed_box, mixed_logdensity, mixed_loglik, route_dosage,
                 gene_state, mixed_prior_median, mixed_prior_sd
using SciMLBase: successful_retcode
using Turing: @model, @addlogprob!, maximum_a_posteriori, @varname
using Distributions: MvNormal, Normal, logpdf
using ForwardDiff

const QUICK = get(ENV, "QUICK", "0") == "1"
const IKB = findfirst(==(:k_b), PNAMES)
const IPROM = [findfirst(==(promoter_param(g)), PNAMES) for g in M13_FORK_GENES]  # 0779, 0607
const GENES = M13_FORK_GENES

# The factors at x, or NaN where the route cannot run or x leaves the box.
function parts(s, x)
    n = length(s.names)
    lo, hi = mixed_box(s)
    pr = mixed_log_prior(s, x)
    inbox = all(lo .<= x .<= hi)
    θ = exp.(x[1:n]); σ = exp(x[n + 1])
    r = inbox ? _mixed_solve(s, θ) : nothing
    r === nothing && return (; prior = pr, tx = NaN, bulk = NaN, total = NaN, inbox)
    tx = _tx_factor(s, route_transcription_rates(s, r.sol, r.p), θ, σ, route_dosage(s, r.sol))
    bulk = bulk_loglik(s, mean_field_log_bulk(s, r.sol), σ)
    return (; prior = pr, tx, bulk, total = pr + tx + bulk, inbox)
end

# The route's state rows, read at the saves at x.
function route_rows_at(s, x, rows)
    n = length(s.names)
    r = _mixed_solve(s, exp.(x[1:n]))
    r === nothing && return fill(NaN, length(rows), length(s.saves))
    return reduce(hcat, [[InferCell._state_at(r.sol, t)[i] for i in rows] for t in s.saves])
end

# The log density over the free coordinates `free`, the rest fixed at `x0`'s values.
function cond_logdensity(s, x0, free)
    function f(z)
        x = Vector{eltype(z)}(undef, length(x0)); x .= x0; x[free] .= z
        return mixed_logdensity(s, x)
    end
    return f
end

@model function _cond_model(s, x0, free, mu, sd)
    z ~ MvNormal(mu, Diagonal(sd .^ 2))
    x = Vector{eltype(z)}(undef, length(x0)); x .= x0; x[free] .= z
    # The free coordinates' prior is mixed_model's; the fixed ones' is a constant,
    # left out, so only the MAP is read from this model (log densities come from parts).
    @addlogprob! mixed_loglik(s, x)
end

# The MAP over `free`, the rest at x0, from `start`, bounded by the box.
function cond_map(s, x0, free, start)
    lo, hi = mixed_box(s)
    mu = mixed_prior_median(s)[free]; sd = mixed_prior_sd(s)[free]
    m = _cond_model(s, x0, free, mu, sd)
    res = try
        maximum_a_posteriori(m; initial_params = InitFromParams((; z = collect(Float64, start))),
                             lb = (; z = lo[free]), ub = (; z = hi[free]), maxiters = 100)
    catch e
        e isa InterruptException && rethrow()
        @warn "cond_map failed" exception = e
        return (z = fill(NaN, length(free)), ok = false)
    end
    z = collect(Float64, res.params[@varname(z)])
    return (z = z, ok = successful_retcode(res.optim_result))
end
# The Laplace SDs at z over `free`: sqrt of diag(−H⁻¹), H by central differences of
# ForwardDiff's gradient (nested duals cost too much), or NaN if −H is not positive definite.
function laplace_sd(s, x0, free, z; h = 1e-3)
    f = cond_logdensity(s, x0, free)
    n = length(z)
    H = try
        cols = map(1:n) do j
            e = zeros(n); e[j] = h
            (ForwardDiff.gradient(f, z .+ e) .- ForwardDiff.gradient(f, z .- e)) ./ (2h)
        end
        reduce(hcat, cols)
    catch e
        e isa InterruptException && rethrow()
        @warn "hessian failed" exception = e
        return fill(NaN, n)
    end
    all(isfinite, H) || return fill(NaN, n)
    H = (H + H') / 2
    C = try
        inv(cholesky(Symmetric(-H)))
    catch
        return fill(NaN, n)
    end
    return sqrt.(diag(C))
end

function run_diag(fit, out, dest, arms = ("ca", "pm"))
    mkpath(dest)
    d = deserialize(data_file(out, fit))
    ds = d.ds
    xs = truth_x(ds)
    tag = length(arms) == 1 ? "$(fit)_$(only(arms))" : fit
    io = open(joinpath(dest, "$tag.md"), "w")
    emit(a...) = (println(io, a...); println(a...); flush(io); flush(stdout))
    result = Dict{String, Any}("fit" => fit, "truth" => xs, "initiated" => d.initiated)

    # The simulator's dosage at the saves, per gene: the mean over cells of the gene copy
    # number, and the fraction of cells initiated at each save.
    gidx = [findfirst(==(gene_state(g)), ds.species) for g in GENES]
    oidx = findall(sp -> startswith(String(sp), "oriC_"), ds.species)
    Gsim = [mean(ds.latent[:, gi, k]) for gi in gidx, k in axes(ds.latent, 3)]
    initsim = [mean(sum(ds.latent[:, oidx, k]; dims = 2) .== 0) for k in axes(ds.latent, 3)]
    result["Gsim"] = Gsim; result["initsim"] = initsim

    emit("# $fit: exploratory diagnosis of R1's SBC (KIM-245)\n")
    emit(@sprintf("Commit %s, %s, job %s. Data `m13_dataset(%d)`: %d of %d cells initiate (%.2f).\n",
                 COMMIT, now(), slurm_job(), ds.replicate_seed, count(d.initiated),
                 length(d.initiated), mean(d.initiated)))

    for arm in arms
        t0 = time()
        p = deserialize(prep_file(out, arm, fit))
        s = r1_setup(ds, arm; delta = p.delta, S = p.S)
        s0 = r1_setup(ds, arm)
        X = r1_draws(out, arm, fit)
        pooled = reshape(permutedims(X, (1, 3, 2)), :, P)
        xh = vec(mean(pooled; dims = 1)); sh = vec(std(pooled; dims = 1))
        xr = p.ref.x
        R = Dict{String, Any}("xhat" => xh, "sdhat" => sh, "xref" => xr, "refmethod" => p.ref.method)

        emit("## $(uppercase(arm))\n")
        emit("θ_ref by $(p.ref.method). Coordinates (log scale), and z = (θ̂ − θ*) / posterior SD:\n")
        emit("| coordinate | θ* | θ_ref | θ̂ | post SD | z |")
        emit("|---|---|---|---|---|---|")
        for q in 1:P
            emit(@sprintf("| %s | %.3f | %.3f | %.3f | %.3f | %+.2f |", PNAMES[q], xs[q], xr[q],
                         xh[q], sh[q], (xh[q] - xs[q]) / sh[q]))
        end

        # 1. The factors at θ*, θ_ref and θ̂.
        emit("\n### 1. Log density by factor\n")
        emit("| at | prior | tx | bulk (δ, S) | bulk (δ = S = 0) | total |")
        emit("|---|---|---|---|---|---|")
        fac = Dict{String, Any}()
        for (lab, x) in (("θ*", xs), ("θ_ref", xr), ("θ̂", xh))
            a = parts(s, x); b = parts(s0, x)
            fac[lab] = (a, b)
            emit(@sprintf("| %s | %.2f | %.2f | %.2f | %.2f | %.2f |", lab, a.prior, a.tx, a.bulk,
                         b.bulk, a.total))
        end
        R["factors"] = fac
        emit(@sprintf("\nδ: mean %.3f, max |δ| %.3f over %d entries; tr S %.3f.\n",
                     mean(p.delta), maximum(abs, p.delta), length(p.delta), tr(p.S)))

        # 2. Dosage: the simulator against the route at θ* and θ̂.
        rows = [findfirst(==(gene_state(g)), s.route.state_names) for g in GENES]
        orows = findall(n -> startswith(String(n), "oriC_"), s.route.state_names)
        Gs = route_rows_at(s, xs, rows); Gh = route_rows_at(s, xh, rows)
        Os = vec(sum(route_rows_at(s, xs, orows); dims = 1)); Oh = vec(sum(route_rows_at(s, xh, orows); dims = 1))
        R["Groute_truth"] = Gs; R["Groute_hat"] = Gh; R["ori_truth"] = Os; R["ori_hat"] = Oh
        emit("### 2. Mean copy number at the saves (simulator's cells; route at θ*; route at θ̂)\n")
        emit("The initiated column is the fraction of cells, or 1 − the origin's occupancy in the route.\n")
        emit("| t (s) | $(GENES[1]) sim | θ* | θ̂ | $(GENES[2]) sim | θ* | θ̂ | initiated sim | θ* | θ̂ |")
        emit("|---|---|---|---|---|---|---|---|---|---|")
        for (k, t) in enumerate(s.saves)
            emit(@sprintf("| %.0f | %.3f | %.3f | %.3f | %.3f | %.3f | %.3f | %.2f | %.2f | %.2f |", t,
                         Gsim[1, k], Gs[1, k], Gh[1, k], Gsim[2, k], Gs[2, k], Gh[2, k],
                         initsim[k], 1 - Os[k], 1 - Oh[k]))
        end
        @printf("%s %s %s: sections 1-2 in %.0f s\n", now(), fit, arm, time() - t0); flush(stdout)

        # 3. The profile in log k_b.
        lo, hi = mixed_box(s)
        a, b = extrema([xs[IKB], xh[IKB], xr[IKB]])
        grid = QUICK ? [xs[IKB], xh[IKB]] : collect(range(max(lo[IKB], a - 1.5), min(hi[IKB], b + 1.5); length = 11))
        emit("\n### 3. Profile in log k_b (the rest at θ*)\n")
        emit("The left block has the promoters at θ*; the right block has them optimised (their MAP, log scale).\n")
        emit("| log k_b | total | tx | bulk | prior | total, opt | log S_0779 | log S_0607 | tx, opt | bulk, opt |")
        emit("|---|---|---|---|---|---|---|---|---|---|")
        prof = []
        zprev = xs[IPROM]
        for v in grid
            x = copy(xs); x[IKB] = v
            f = parts(s, x)
            if QUICK
                g = (z = fill(NaN, 2), ok = false); fo = f
            else
                g = cond_map(s, x, IPROM, zprev)
                all(isfinite, g.z) && (zprev = g.z)
                xo = copy(x); xo[IPROM] .= g.z
                fo = all(isfinite, g.z) ? parts(s, xo) : f
            end
            push!(prof, (v, f, g, fo))
            emit(@sprintf("| %.3f | %.2f | %.2f | %.2f | %.2f | %.2f | %.3f | %.3f | %.2f | %.2f |", v,
                         f.total, f.tx, f.bulk, f.prior, fo.total, g.z[1], g.z[2], fo.tx, fo.bulk))
        end
        R["profile"] = prof
        emit(@sprintf("\nθ*: log k_b %.3f; θ̂: %.3f; θ_ref: %.3f; box [%.2f, %.2f].\n", xs[IKB], xh[IKB],
                     xr[IKB], lo[IKB], hi[IKB]))
        @printf("%s %s %s: profile in %.0f s\n", now(), fit, arm, time() - t0); flush(stdout)

        # 4. k_b at the truth: the MAP of the other 7 and their Laplace SDs.
        if !QUICK
            free = setdiff(1:P, [IKB])
            x0 = copy(xs)
            fits = Dict{String, Any}()
            for (lab, st) in (("from θ*", xs[free]), ("from θ̂", xh[free]))
                g = cond_map(s, x0, free, st)
                sd = all(isfinite, g.z) ? laplace_sd(s, x0, free, g.z) : fill(NaN, length(free))
                fits[lab] = (g, sd)
            end
            R["kb_fixed"] = fits
            emit("### 4. k_b held at θ*: the MAP of the other 7 and its Laplace SD\n")
            emit("| coordinate | θ* | MAP from θ* | SD | z | MAP from θ̂ | SD | z |")
            emit("|---|---|---|---|---|---|---|---|")
            for (j, q) in enumerate(free)
                g1, s1 = fits["from θ*"]; g2, s2 = fits["from θ̂"]
                emit(@sprintf("| %s | %.3f | %.3f | %.3f | %+.2f | %.3f | %.3f | %+.2f |", PNAMES[q], xs[q],
                             g1.z[j], s1[j], (g1.z[j] - xs[q]) / s1[j], g2.z[j], s2[j],
                             (g2.z[j] - xs[q]) / s2[j]))
            end
            for lab in ("from θ*", "from θ̂")
                g, _ = fits[lab]
                x = copy(x0); x[free] .= g.z
                f = all(isfinite, g.z) ? parts(s, x) : (; total = NaN)
                emit(@sprintf("\n%s: converged %s, log density %.2f.", lab, g.ok, f.total))
            end
            emit("")

            # 5. All 8 free: the MAP from θ*, beside θ_ref (prep's MAP from the prior median).
            g = cond_map(s, xs, collect(1:P), xs)
            f5 = all(isfinite, g.z) ? parts(s, g.z) : (; total = NaN, tx = NaN, bulk = NaN, prior = NaN)
            fr = parts(s, xr)
            R["map_from_truth"] = (g, f5)
            emit("### 5. The MAP of all 8 from θ*, against θ_ref (the MAP from the prior median)\n")
            emit("| coordinate | θ* | MAP from θ* | θ_ref |")
            emit("|---|---|---|---|")
            for q in 1:P
                emit(@sprintf("| %s | %.3f | %.3f | %.3f |", PNAMES[q], xs[q], g.z[q], xr[q]))
            end
            emit(@sprintf("\nLog density (δ, S): MAP from θ* %.2f (converged %s; tx %.2f, bulk %.2f, prior %.2f); θ_ref %.2f (tx %.2f, bulk %.2f, prior %.2f).\n",
                         f5.total, g.ok, f5.tx, f5.bulk, f5.prior, fr.total, fr.tx, fr.bulk, fr.prior))
        end
        result[arm] = R
        @printf("%s %s %s: done in %.0f s\n", now(), fit, arm, time() - t0); flush(stdout)
    end
    close(io)
    atomic_serialize(joinpath(dest, "$tag.jls"), result)
end

abspath(PROGRAM_FILE) == (@__FILE__) &&
    run_diag(ARGS[1], ARGS[2], ARGS[3], length(ARGS) >= 4 ? (ARGS[4],) : ("ca", "pm"))

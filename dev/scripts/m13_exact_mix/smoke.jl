# KIM-265: a quick look at the joint move on the scaled-down M13 of the Geweke test
# (dev/scripts/m13_exact/geweke_lib.jl). It checks, per target and cell, that the
# re-timed replay at an unchanged θ gives back the path and its densities, prints the
# change in the move's log target at a few steps, and runs a short chain.
#
#   source test/julia_env.sh; julia --project dev/scripts/m13_exact_mix/smoke.jl

using InferCell
using Random
using Printf
include(joinpath(@__DIR__, "..", "m13_exact", "geweke_lib.jl"))

function smoke(; seed = 265, ncells = 2, windows = 2)
    g = geweke_setup(; ncells, windows, N = 8)
    rng = Xoshiro(seed)
    cme, u, σ = geweke_prior(rng, g)
    gl, paths, latents, bases = geweke_data(rng, g, cme, u, σ)
    labels = first(bases).events.labels
    T = size(gl.bulk, 2)
    for mv in joint_moves(gl)
        for c in eachindex(bases)
            full = join_path(paths[c], labels)
            cl, ft, fk, lp, lat, slp = InferCell._nc_extract(bases[c], full, mv.channels, T,
                                                             gl.window, gl.rows, Xoshiro(1))
            d = restore(bases[c])
            total = path_logdensity(replay!(d, full, T * gl.window; density = true))
            tt, rr, lp2, lat2 = InferCell._nc_retime(bases[c], ft, fk, mv.channels, cl, T,
                                                     gl.window, gl.rows)
            nS = count(in(mv.channels), full.reactions)
            same = rr == full.reactions
            @printf("%-6s cell %d: %d events (%d in S); same reactions %s; max |Δt| %.2e; centred %.6f vs %.6f; centred + S %.6f vs path_logdensity %.6f; max |Δlatent| %.2e (vs chain %.2e)\n",
                    mv.name, c, length(full), nS, same,
                    same ? maximum(abs, tt .- full.times; init = 0.0) : NaN, lp, lp2,
                    lp + slp, total, maximum(abs, lat2 .- lat), maximum(abs, lat .- latents[c]))
        end
    end
    s = GibbsState(copy(cme), copy(u), σ, paths, latents, bases, 0, Xoshiro(seed + 1),
                   NamedTuple[])
    for _ in 1:5
        gibbs_sweep!(s, gl; threads = false, joint_proposals = 5)
        t = s.trace[end]
        @printf("sweep %d: k_b %.4g, k_chg %.4g; joint accepted %s; seconds %s\n",
                t.sweep, s.cme[end - 1], s.cme[end], t.joint, t.seconds)
    end
end

smoke()

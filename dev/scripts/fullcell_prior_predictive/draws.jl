# KIM-58: write one set's prior draws at every width, once, into the archive.
#
#   SET=production|smoke OUT=<dir> julia --project=dev/scripts/fullcell_prior_predictive draws.jl
#
# For each width it writes:
#   <OUT>/<width>/u.csv      ndraws rows: draw, then the 838 log multipliers u_i in
#                            param_names() order (multiplier m_i = exp(u_i)). Shortest
#                            round-trip decimal, so the file is exact.
#   <OUT>/<width>/cells.csv  draw, j, procid, seed: the cells of each draw
#   <OUT>/meta.txt           set, widths, s, streams, the inputs' sha256 and the outputs'
# The prior table is checked first (design.jl). Two runs write the same bytes; the
# launcher runs it twice, and check.jl compares the two.
#
# It also prints the sample mean and SD of u at each width. They must lie within 4 SE
# of 0 and s_w; if not, it exits non-zero.

include(joinpath(@__DIR__, "design.jl"))
using Printf, Dates

function main()
    setname = get(ENV, "SET", "")
    haskey(SETS, setname) || error("SET must be one of $(collect(keys(SETS)))")
    out = get(ENV, "OUT", "")
    isempty(out) && error("set OUT")
    ispath(joinpath(out, "meta.txt")) && error("$out already holds draws")
    names, s = prior_from_table()
    set = SETS[setname]
    ok = true
    lines = String[]
    for (w, _) in WIDTHS
        D = make_draws(setname, w; s=s, np=length(names))
        dir = joinpath(out, w)
        mkpath(dir)
        open(joinpath(dir, "u.csv"), "w") do io
            println(io, "draw,", join(names, ','))
            for d in 1:set.ndraws
                println(io, d - 1, ',', join(string.(D.u[d, :]), ','))
            end
        end
        open(joinpath(dir, "cells.csv"), "w") do io
            println(io, "draw,j,procid,seed")
            for d in 1:set.ndraws, j in 1:set.ncells
                println(io, d - 1, ',', j, ',', D.procids[d, j], ',', D.seeds[d, j])
            end
        end
        n = length(D.u)
        mu, sd = sum(D.u) / n, sqrt(sum(abs2, D.u .- sum(D.u) / n) / (n - 1))
        se_mu, se_sd = D.sw / sqrt(n), D.sw / sqrt(2n)
        pass = abs(mu) < 4se_mu && abs(sd - D.sw) < 4se_sd
        ok &= pass
        push!(lines, @sprintf("width %s s_w %.6f n %d mean %.6f (4 SE %.6f) sd %.6f (sd/s_w - 1 = %+.5f, 4 SE %.5f) %s",
                              w, D.sw, n, mu, 4se_mu, sd, sd / D.sw - 1, 4se_sd / D.sw, pass ? "ok" : "FAIL"))
        # Every draw's procids are distinct, and the seeds are distinct over the set.
        all(d -> allunique(D.procids[d, :]), 1:set.ndraws) || error("repeated procid in a draw")
        allunique(D.seeds) || error("repeated cell seed")
    end
    open(joinpath(out, "meta.txt"), "w") do io
        println(io, "set $setname ndraws $(set.ndraws) ncells $(set.ncells) s $(s) widths $(join(first.(WIDTHS), ' '))")
        println(io, "streams Xoshiro(z $(set.z_stream) + w, procid $(set.procid_stream) + w), w = 1 half, 2 default, 3 double")
        println(io, "seeds $(set.seed_base) + $(set.seed_width)·w + 100·d + j")
        println(io, "date ", now(), "  host ", gethostname(), "  slurm_job ", get(ENV, "SLURM_JOB_ID", "none"))
        println(io, "infercell_git ", readchomp(`git -C $HERE rev-parse HEAD`))
        println(io, "julia ", VERSION)
        for p in (PRIOR_TABLE, PARAM_NAMES_CSV)
            println(io, "input sha256 ", bytes2hex(open(sha256, p)), "  ", relpath(p, REPO))
        end
        for (w, _) in WIDTHS, f in ("u.csv", "cells.csv")
            p = joinpath(out, w, f)
            println(io, "output sha256 ", bytes2hex(open(sha256, p)), "  ", w, "/", f)
        end
        foreach(l -> println(io, l), lines)
    end
    foreach(println, lines)
    println(ok ? "DRAWS PASS" : "DRAWS FAIL")
    ok || exit(1)
end

main()

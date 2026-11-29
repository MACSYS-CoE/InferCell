# KIM-58: the checks before any prior draw is run. Exits non-zero on any failure.
#
#   PART=draws|cells|all DRAWS_A=<dir> DRAWS_B=<dir> OUT=<dir> \
#   julia -t 1 --project=dev/scripts/fullcell_prior_predictive check.jl
#
# draws  Two independent runs of draws.jl (DRAWS_A, DRAWS_B) wrote the same bytes. Each
#        output's sha256 in meta.txt is the file's own.
# cells  The production path at the published values reproduces earlier runs, on procids
#        1–6, seed 1, 181 minutes, multipliers ones(838) through KIM-56's adapter:
#        - with no stop, each cell's output_digest is KIM-56's (results/check.csv,
#          job 21873324);
#        - with the t_SA2 stop (cellrun.jl), t_SA2 equals KIM-180's (job 21839731,
#          results/ensemble/ensemble_cells.csv). t_short equals KIM-180's where that
#          collapse is at or before t_SA2 or the cell never reaches t_SA2, and is -1
#          otherwise. The stopped record and hooks are a prefix of the full run's.
#          sa0_ok and stop_ok hold.
# Writes <OUT>/check.csv (cells) and <OUT>/meta.txt.

include(joinpath(@__DIR__, "design.jl"))
include(joinpath(@__DIR__, "cellrun.jl"))
using Dates, InteractiveUtils, Printf

const KIM56_CHECK = joinpath(HERE, "..", "fullcell_params_kim56", "results", "check.csv")
const KIM180_CELLS = joinpath(HERE, "..", "fullcell_doubling_kim180", "results", "ensemble", "ensemble_cells.csv")

function csv_rows(path)
    lines = collect(eachline(path))
    h = split(lines[1], ',')
    return [Dict(zip(h, split(l, ','))) for l in lines[2:end] if !isempty(l)]
end

function check_draws(a, b)
    ok = true
    sums(dir) = sort([l for l in eachline(joinpath(dir, "meta.txt")) if startswith(l, "output sha256")])
    sa, sb = sums(a), sums(b)
    same = sa == sb && length(sa) == 2 * length(WIDTHS)
    println("draws: $(length(sa)) outputs; the two runs ", same ? "agree" : "DIFFER")
    ok &= same
    for l in sa
        _, _, h, rel = split(l)
        actual = bytes2hex(open(sha256, joinpath(a, rel)))
        actual == h || (println("draws: $rel has sha256 $actual, meta.txt says $h"); ok = false)
    end
    return ok
end

function check_cells(out)
    m = CellModel()
    names = param_names()
    P = params_from_vector(m, ones(length(names)); names=names)
    one_cell(m, 1, 1, P; minutes=3)                 # warm-up, with the stop
    one_cell(m, 1, 1, P; stop=nothing, minutes=3)   # and without
    ref56 = Dict(parse(Int, r["procid"]) => r["digest_published"] for r in csv_rows(KIM56_CHECK))
    ref180 = Dict(parse(Int, r["procid"]) => r for r in csv_rows(KIM180_CELLS) if r["seed"] == "1")
    ok = true
    rows = String[]
    for p in 1:6
        t = time()
        full, _, e1 = one_cell(m, p, 1, P; stop=nothing)
        stop, _, e2 = one_cell(m, p, 1, P)
        (full === nothing || stop === nothing) && (println("procid $p threw: $e1 $e2"); ok = false; continue)
        dg = string(output_digest(full); base=16, pad=16)
        o, of = readouts(m, stop, p), readouts(m, full, p)
        r = ref180[p]
        tsa180, tsh180 = parse(Int, r["t_SA2"]), parse(Int, r["t_short"])
        tsh_want = (tsa180 < 0 || (tsh180 >= 0 && tsh180 <= tsa180)) ? tsh180 : -1
        n = size(stop.record, 2)
        prefix = stop.record == full.record[:, 1:n] &&
                 stop.hooks_per_minute == full.hooks_per_minute[1:(n - 1)]
        c = (digest=dg == ref56[p], t_SA2=o.t_SA2 == tsa180 == of.t_SA2, t_short=o.t_short == tsh_want,
             prefix=prefix, sa0=o.sa0_ok, stop=o.stop_ok)
        good = all(values(c))
        ok &= good
        @printf("procid %d: digest %s (KIM-56 %s) t_SA2 %d (KIM-180 %d) t_short %d (want %d) minutes %d of %d, prefix %s, sa0 %s, stop %s: %s (%.0f s)\n",
                p, dg, ref56[p], o.t_SA2, tsa180, o.t_short, tsh_want, o.minutes_run, of.minutes_run, prefix,
                o.sa0_ok, o.stop_ok, good ? "ok" : "FAIL", time() - t)
        push!(rows, join((p, 1, dg, ref56[p], o.t_SA2, tsa180, o.t_short, tsh_want, o.minutes_run, of.minutes_run,
                          prefix, o.sa0_ok, o.stop_ok, Int(stop.nevents), Int(full.nevents),
                          @sprintf("%.3f", stop.timings.total), @sprintf("%.3f", full.timings.total), good), ","))
        flush(stdout)
    end
    open(joinpath(out, "check.csv"), "w") do io
        println(io, "procid,seed,digest_full,digest_kim56,t_SA2,t_SA2_kim180,t_short,t_short_want,minutes_stop,",
                "minutes_full,prefix,sa0_ok,stop_ok,nevents_stop,nevents_full,wall_stop_s,wall_full_s,ok")
        foreach(l -> println(io, l), rows)
    end
    return ok
end

function main()
    part = get(ENV, "PART", "all")
    part in ("draws", "cells", "all") || error("PART must be draws, cells or all")
    out = get(ENV, "OUT", "")
    isempty(out) && error("set OUT")
    mkpath(out)
    open(joinpath(out, "meta.txt"), "w") do io
        println(io, "part $part  date ", now(), "  host ", gethostname(), "  slurm_job ", get(ENV, "SLURM_JOB_ID", "none"))
        println(io, "infercell_git ", readchomp(`git -C $HERE rev-parse HEAD`))
        versioninfo(io)
    end
    ok = true
    part in ("draws", "all") && (ok &= check_draws(ENV["DRAWS_A"], ENV["DRAWS_B"]))
    part in ("cells", "all") && (ok &= check_cells(out))
    println(ok ? "CHECK PASS" : "CHECK FAIL")
    ok || exit(1)
end

main()

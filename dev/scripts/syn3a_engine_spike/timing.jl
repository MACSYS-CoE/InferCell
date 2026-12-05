# KIM-259 item 3: the spike's cells timed to simulated minute 105 on one core, under the
# rule frozen at tag prereg/kim-259 (spec/prereg/kim-259.md).
#
# One process, one thread: the shared model is built, a warm-up cell runs (procid 1000,
# 2 simulated minutes, so the minute restart compiles before the clock), then each timed
# cell runs once, one after another. Environment:
#   PROCIDS   comma-separated (default "1,3,5": the frozen cells)
#   SEED      default 1
#   MINUTES   recorded minutes (default 106: blocks 0 … 105, so 105 simulated minutes)
#   OUT       output prefix; writes OUT_cells.csv, OUT_minutes.csv and OUT_meta.txt
#
# A cell's time to minute k is its setup (the run's total less its minutes' sum) plus its
# first k minutes, from run_cell's own timers: KIM-183's wall_to(r, k). The verdict line
# applies §5 of the prereg: the median of the frozen cells' times to minute 105 against
# 120 s, read only if every one of them reached minute 105 without an error or a failed
# ODE step.

using Dates, InteractiveUtils, LinearAlgebra, Printf, SHA, Statistics

include(joinpath(@__DIR__, "engine.jl"))
const E = Syn3AEngine

const LINE_S = 120.0
const T_MIN = 105
const FROZEN = [1, 3, 5]
const HEALTHY_HOOKS = 59
# The five summaries (prereg §7) are CellV, CellSA and these three, per minute.
const SUMMARIES = ["M_pep_c", "genes_total", "agg_ATP"]

wall_to(r, k) = k > length(r.minute_wall_s) ? NaN :
                (r.timings.total - sum(r.minute_wall_s; init=0.0)) + sum(view(r.minute_wall_s, 1:k); init=0.0)
first_minute(f, n) = (k = findfirst(f, 0:(n - 1)); k === nothing ? -1 : k - 1)

# M_pep_c, genes_total (every *_gene species) and agg_ATP (M_atp_c) of a minute's counts.
function summary_columns(species)
    ix = Dict(s => i for (i, s) in enumerate(species))
    genes = findall(endswith("_gene"), species)
    return X -> (Int(X[ix["M_pep_c"]]), sum(Int, view(X, genes)), Int(X[ix["M_atp_c"]]))
end

function provenance(io, repo)
    println(io, "date ", now())
    println(io, "host ", gethostname())
    cpu = try
        only(filter(l -> startswith(l, "Model name"), readlines(`lscpu`)))
    catch
        "Model name: " * Sys.cpu_info()[1].model
    end
    println(io, "lscpu ", cpu)
    println(io, "slurm_job ", get(ENV, "SLURM_JOB_ID", "none"), " cpus_per_task ", get(ENV, "SLURM_CPUS_PER_TASK", "?"))
    println(io, "threads ", Threads.nthreads(), " gcthreads ", Threads.ngcthreads(), " blas_threads ", BLAS.get_num_threads())
    println(io, "infercell_git ", readchomp(`git -C $repo rev-parse HEAD`),
            " clean ", isempty(readchomp(`git -C $repo status --porcelain -- dev/scripts/syn3a_engine_spike src`)))
    for (root, _, files) in walkdir(E.MODEL_DIR), f in sort(files)
        p = joinpath(root, f)
        println(io, "sha256 ", bytes2hex(open(sha256, p)), "  ", relpath(p, repo))
    end
    versioninfo(io)
end

# One cell, never throwing: (run or nothing, outer wall s, bytes allocated, GC s, error).
function one_cell(m, procid, seed, minutes)
    b0, g0, t0 = Base.gc_bytes(), Base.gc_time_ns(), time()
    try
        r = E.run_cell(m, procid; seed=seed, minutes=minutes)
        return r, time() - t0, Base.gc_bytes() - b0, (Base.gc_time_ns() - g0) / 1e9, ""
    catch e
        return nothing, time() - t0, Base.gc_bytes() - b0, (Base.gc_time_ns() - g0) / 1e9,
               first(split(sprint(showerror, e), '\n'))
    end
end

function write_cells(out, m, procids, seed, results)
    sp = m.cme.species
    sa, v = findfirst(==("CellSA"), sp), findfirst(==("CellV"), sp)
    f(x) = isnan(x) ? "" : @sprintf("%.3f", x)
    open(out * "_cells.csv", "w") do io
        println(io, "procid,seed,status,error,wall_outer_s,wall_total_s,setup_s,minutes_run,nevents,failure,",
                "t_SA2,t_Vcap,t_short,wall_to_105_s,bytes,gc_s,cme_s,ode_s,ode_setup_s,hook_other_s,rebuild_s,io_s")
        for (p, (r, w, bytes, gc, err)) in zip(procids, results)
            if r === nothing
                println(io, join((p, seed, "error", replace(err, ',' => ';'), f(w), "", "", "", "", "", "", "", "", "",
                                  bytes, f(gc), "", "", "", "", "", ""), ","))
                continue
            end
            n = size(r.record, 2)
            x0 = r.record[sa, 1]
            tsa = first_minute(k -> r.record[sa, k + 1] >= 2 * x0, n)
            tv = first_minute(k -> r.record[v, k + 1] >= E.CELLV_CAP, n)
            tsh = (k = findfirst(<(HEALTHY_HOOKS), r.hooks); k === nothing ? -1 : k)
            tm = r.timings
            println(io, join((p, seed, r.failure === nothing ? "ok" : "ode_failure", "", f(w), f(tm.total),
                              f(wall_to(r, 0)), n - 1, Int(r.nevents),
                              r.failure === nothing ? "" : "$(r.failure[1]):$(r.failure[2])", tsa, tv, tsh,
                              f(wall_to(r, T_MIN)), bytes, f(gc), f(tm.cme), f(tm.ode), f(tm.ode_setup),
                              f(tm.hook_other), f(tm.rebuild), f(tm.io)), ","))
        end
    end
end

function write_minutes(out, m, procids, seed, results)
    sp = m.cme.species
    sa, v = findfirst(==("CellSA"), sp), findfirst(==("CellV"), sp)
    summ = summary_columns(sp)
    open(out * "_minutes.csv", "w") do io
        println(io, "procid,seed,minute,CellSA,CellV,hooks,wall_s,events,", join(SUMMARIES, ","))
        for (p, (r, _...)) in zip(procids, results)
            r === nothing && continue
            for k in 0:(size(r.record, 2) - 1)
                h, w, e = k == 0 ? (0, 0.0, 0) : (r.hooks[k], r.minute_wall_s[k], Int(r.minute_events[k]))
                X = view(r.record, :, k + 1)
                println(io, p, ',', seed, ',', k, ',', X[sa], ',', X[v], ',', h, ',', @sprintf("%.4f", w), ',', e, ',',
                        join(summ(X), ","))
            end
        end
    end
end

function main()
    procids = parse.(Int, split(get(ENV, "PROCIDS", "1,3,5"), ','))
    seed = parse(Int, get(ENV, "SEED", "1"))
    minutes = parse(Int, get(ENV, "MINUTES", "106"))
    minutes >= 2 || error("MINUTES must be at least 2")
    out = get(ENV, "OUT", "")
    isempty(out) && error("set OUT")
    mkpath(dirname(out))
    repo = normpath(joinpath(@__DIR__, "..", "..", ".."))
    meta = open(out * "_meta.txt", "w")
    for io in (stdout, meta)
        println(io, "KIM-259 timing: procids $procids seed $seed minutes $minutes out $out")
        provenance(io, repo)
    end
    flush(stdout)

    t_model = @elapsed m = E.Model()
    t_warm = @elapsed wr = one_cell(m, 1000, seed, 3)
    for io in (stdout, meta)
        @printf(io, "Model() %.2f s; warm-up (procid 1000, 2 simulated minutes, includes compilation) %.2f s, %s\n",
                t_model, t_warm, wr[1] === nothing ? "error: $(wr[5])" :
                                 wr[1].failure === nothing ? "ok" : "ODE failure $(wr[1].failure)")
    end
    flush(stdout)

    results = Vector{Any}(undef, length(procids))
    for (j, p) in enumerate(procids)
        results[j] = one_cell(m, p, seed, minutes)
        r, w, bytes, gc, err = results[j]
        @printf("procid %d: %.2f s outer, %.2f GiB allocated, GC %.2f s, %s\n", p, w, bytes / 2^30, gc,
                r === nothing ? "error: $err" : r.failure === nothing ? "ok" : "ODE failure at minute $(r.failure[1])")
        flush(stdout)
    end
    write_cells(out, m, procids, seed, results)
    write_minutes(out, m, procids, seed, results)

    # The verdict (prereg §5), on the frozen cells only.
    for io in (stdout, meta)
        for (p, (r, w, bytes, gc, err)) in zip(procids, results)
            r === nothing && (println(io, "procid $p: error: $err"); continue)
            @printf(io, "procid %d: to minute %d %.2f s (total %.2f s); %.3f GiB allocated; GC %.2f s; cme %.2f ode %.2f ode_setup %.2f hook_other %.2f rebuild %.2f s; %s\n",
                    p, T_MIN, wall_to(r, T_MIN), r.timings.total, bytes / 2^30, gc, r.timings.cme, r.timings.ode,
                    r.timings.ode_setup, r.timings.hook_other, r.timings.rebuild,
                    r.failure === nothing ? "minutes run $(length(r.minute_wall_s))" : "ODE failure $(r.failure)")
        end
        if seed == 1 && sort(procids) == FROZEN && minutes >= T_MIN + 1
            readable = all(x -> x[1] !== nothing && x[1].failure === nothing && length(x[1].minute_wall_s) >= T_MIN, results)
            if readable
                med = median([wall_to(x[1], T_MIN) for x in results])
                @printf(io, "VERDICT (prereg/kim-259): median time to minute %d = %.2f s against the %.0f s line: %s\n",
                        T_MIN, med, LINE_S, med <= LINE_S ? "PASS" : "FAIL")
            else
                println(io, "VERDICT (prereg/kim-259): NOT READ: a frozen cell did not reach minute $T_MIN cleanly")
            end
        else
            println(io, "not the frozen set: no verdict")
        end
    end
    close(meta)
end

main()

# KIM-239 (gate 4): one task's cells on one engine, on one core.
#
#   ENGINE=infercell|speedycell ARM=<arm> OUT=<cells dir> [DRAWS=<KIM-58 draws/default>] \
#   [TASK=t] julia -t 1 --project=<the engine's environment> cells.jl
#
# TASK defaults to SLURM_ARRAY_TASK_ID. design.jl says which cells an arm's task holds.
# Writes into <OUT>/<engine>/<arm>/, for task t:
#   cells_t<tttt>.csv       one row per cell: the outcome, the readouts and the digest
#   minutes_t<tttt>.csv.gz  per recorded minute: hooks and design.jl's summaries
#   meta_t<tttt>.txt        provenance
# The three are written under a temporary name and moved when the task has finished, so a
# file that exists is whole. A cell depends only on (θ, procid, seed, minutes), so a lost
# task is simply run again. Progress is one log line per cell.
#
# The readouts are syn3a-ensemble's code/cell_cycle/events.py definitions, as in KIM-58's
# cellrun.jl: t_SA2 the first minute with CellSA at least twice its minute-0 value, t_Vcap
# the first with CellV ≥ 670, t_short the first with fewer than 59 hooks; −1 if never.

include(joinpath(@__DIR__, "design.jl"))
const ENGINE = get(ENV, "ENGINE", "")
ENGINE in ("infercell", "speedycell") || error("ENGINE must be infercell or speedycell")
include(joinpath(@__DIR__, "engine_$ENGINE.jl"))
using Dates, Printf

const CELL_HEADER = "engine,arm,task,j,procid,seed,status,error,minutes_run,stopped,failure_minute,failure_retcode," *
                    "t_SA2,t_Vcap,t_short,nevents,min_count,wall_s,digest,host"

first_minute(f, n) = (k = findfirst(f, 0:(n - 1)); k === nothing ? -1 : k - 1)

function readouts(r, isa, iv)
    n = size(r.record, 2)
    sa0 = Int(r.record[isa, 1])
    k = findfirst(<(59), r.hooks_per_minute)
    return (minutes_run = n - 1, t_SA2 = first_minute(q -> r.record[isa, q + 1] >= 2sa0, n),
            t_Vcap = first_minute(q -> r.record[iv, q + 1] >= 670, n), t_short = k === nothing ? -1 : k)
end

function main()
    arm, outroot = get(ENV, "ARM", ""), get(ENV, "OUT", "")
    isempty(outroot) && error("set OUT")
    task = parse(Int, get(ENV, "TASK", get(ENV, "SLURM_ARRAY_TASK_ID", "0")))
    Threads.nthreads() == 1 || error("run on one thread")
    out = joinpath(outroot, ENGINE, arm)
    mkpath(out)
    tag = @sprintf("t%04d", task)
    paths = [joinpath(out, f) for f in ("cells_$tag.csv", "minutes_$tag.csv", "meta_$tag.txt")]
    ispath(paths[1]) && (println("task $task of $arm is done"); return)
    tmp = paths .* ".part"

    g = load_engine()
    names = species_names(g)
    summaries = summary_species(names)
    isa, iv = only(findall(==("CellSA"), names)), only(findall(==("CellV"), names))
    jobs, minutes, stops = jobs_of(arm, task, get(ENV, "DRAWS", ""), g.names)
    host = gethostname()
    open(tmp[3], "w") do io
        println(io, "date ", now(), "  host ", host)
        println(io, "lscpu ", only(filter(startswith("Model name"), readlines(`lscpu`))))
        println(io, "slurm_job ", get(ENV, "SLURM_JOB_ID", "none"), " array_job ", get(ENV, "SLURM_ARRAY_JOB_ID", "none"),
                " array_task ", get(ENV, "SLURM_ARRAY_TASK_ID", "none"))
        println(io, "infercell_git ", readchomp(`git -C $HERE rev-parse HEAD`))
        println(io, engine_meta())
        println(io, "julia ", VERSION, " threads ", Threads.nthreads(), " check_bounds ", Base.JLOptions().check_bounds)
        println(io, "arm $arm task $task cells $(length(jobs)) minutes $minutes stop_at_t_SA2 $stops draws $(get(ENV, "DRAWS", "none"))")
    end

    open(tmp[1], "w") do cio
        open(tmp[2], "w") do mio
            println(cio, CELL_HEADER)
            println(mio, "j,minute,hooks,", join(first.(summaries), ','))
            lastu, P = missing, nothing                     # consecutive cells share their θ
            for c in jobs
                lastu === c.u || (P = params_of(g, c.u); lastu = c.u)
                target = 2 * Int(start_counts(g, c.procid)[isa])
                stop = stops ? (k, X, n) -> X[isa] >= target : nothing
                t0 = time()
                head = (ENGINE, arm, task, c.j, c.procid, c.seed)
                r = try
                    run_one(g, P, c.procid, c.seed, minutes, stop)
                catch e
                    e isa InterruptException && rethrow()
                    err = replace(first(split(sprint(showerror, e), '\n')), ',' => ';')
                    println(cio, join((head..., "error", err), ','), repeat(',', 11), ',', host)
                    println("cell $(c.j): threw: $err")
                    continue
                end
                wall = time() - t0
                o = readouts(r, isa, iv)
                for k in 0:o.minutes_run
                    print(mio, c.j, ',', k, ',', k == 0 ? 0 : r.hooks_per_minute[k])
                    for (_, ix) in summaries
                        print(mio, ',', sum(i -> Int(r.record[i, k + 1]), ix))
                    end
                    println(mio)
                end
                fm, fr = r.failure === nothing ? ("", "") : r.failure
                println(cio, join((head..., r.failure === nothing ? "ok" : "ode_failure", "", o.minutes_run, r.stopped, fm, fr,
                                   o.t_SA2, o.t_Vcap, o.t_short, Int(r.nevents), r.min_count, @sprintf("%.3f", wall),
                                   string(digest(r); base = 16, pad = 16), host), ','))
                @printf("cell %d of %d: %d minutes, %.1f s\n", c.j, length(jobs), o.minutes_run, wall)
                flush(stdout)
            end
        end
    end
    run(`gzip -n -f $(tmp[2])`)
    mv(tmp[2] * ".gz", paths[2] * ".gz"; force = true)
    mv(tmp[3], paths[3]; force = true)
    mv(tmp[1], paths[1])                                     # last: its presence marks the task done
    println("task $task of $arm on $ENGINE: $(length(jobs)) cells")
end

main()

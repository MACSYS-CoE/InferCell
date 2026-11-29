# KIM-58: one prior draw, run as one Slurm array task, on one core.
#
#   SET=production|smoke WIDTH=half|default|double DRAWS=<draws dir> OUT=<cells dir> \
#   [DRAW=d] julia -t 1 --project=dev/scripts/fullcell_prior_predictive run_draw.jl
#
# DRAW defaults to SLURM_ARRAY_TASK_ID (0-based). The task reads row d of
# <DRAWS>/<WIDTH>/u.csv, sets each named constant's multiplier to exp(u_i), and runs the
# draw's cells from <DRAWS>/<WIDTH>/cells.csv one after another, on one thread (threads
# roughly double the CPU time per cell; KIM-183 §5). Each cell runs through cellrun.jl.
#
# Outputs, in <OUT>/<WIDTH>/, with d zero-padded to 4 digits:
#   cells_d<d>.csv        one row per cell, appended and flushed as each cell ends
#   minutes_d<d>.csv.gz   per minute: CellSA, CellV, hooks (gzipped when the task ends)
#   meta_d<d>.txt         provenance and the task's timings
#   done_d<d>.txt         written last; a task whose done file exists does nothing
#
# Resume. A rerun of an unfinished task skips every cell that already has a row in
# cells_d<d>.csv. It first cuts both files back to their last full line, then drops from
# the minutes file any rows of a cell without a cell row. A cell depends only on (model, multipliers, procid, seed), so a resumed task writes
# what an uninterrupted one would have. README.md, "Failure rule", says when a task is
# resumed.

include(joinpath(@__DIR__, "design.jl"))
include(joinpath(@__DIR__, "cellrun.jl"))
using Dates, InteractiveUtils

const CELL_HEADER = "set,width,draw,j,procid,seed,status,error,minutes_run,stopped,failure_minute," *
                    "failure_retcode,t_SA2,t_Vcap,t_short,nevents,wall_s,digest,sa0_ok,stop_ok,host"
const MINUTE_HEADER = "draw,j,minute,CellSA,CellV,hooks"

function read_u(path, d, names)
    open(path) do io
        header = split(readline(io), ',')
        header[2:end] == names || error("$path's header is not param_names() in order")
        for l in eachline(io)
            f = split(l, ',')
            parse(Int, f[1]) == d || continue
            u = parse.(Float64, f[2:end])
            length(u) == length(names) || error("draw $d has $(length(u)) values")
            return u
        end
        error("no draw $d in $path")
    end
end

function read_cells(path, d)
    rows = Tuple{Int,Int,Int}[]
    for l in Iterators.drop(eachline(path), 1)
        f = parse.(Int, split(l, ','))
        f[1] == d && push!(rows, (f[2], f[3], f[4]))
    end
    isempty(rows) && error("no cells for draw $d in $path")
    return rows
end

# A task killed mid-write can leave a partial last line. Cut the file back to its last
# newline before resuming, so neither done_cells nor prune_minutes reads a fragment.
function trim_partial!(path)
    (isfile(path) && filesize(path) > 0) || return
    bytes = read(path)
    bytes[end] == UInt8('\n') && return
    k = findlast(==(UInt8('\n')), bytes)
    tmp = path * ".tmp"                  # write aside, then move: a kill here loses nothing
    open(io -> write(io, k === nothing ? UInt8[] : bytes[1:k]), tmp, "w")
    mv(tmp, path; force=true)
end

done_cells(path) = isfile(path) ?
    Set(parse(Int, split(l, ',')[4]) for l in Iterators.drop(eachline(path), 1) if !isempty(l)) : Set{Int}()

# Keep only the minute rows of cells that have a cell row.
function prune_minutes(path, done)
    isfile(path) || return
    keep = [l for l in Iterators.drop(eachline(path), 1) if parse(Int, split(l, ',')[2]) in done]
    tmp = path * ".tmp"
    open(tmp, "w") do io
        println(io, MINUTE_HEADER)
        foreach(l -> println(io, l), keep)
    end
    mv(tmp, path; force=true)
end

function provenance(io)
    println(io, "date ", now(), "  host ", gethostname())
    cpu = try
        only(filter(l -> startswith(l, "Model name"), readlines(`lscpu`)))
    catch
        "Model name: " * Sys.cpu_info()[1].model
    end
    println(io, "lscpu ", cpu)
    println(io, "slurm_job ", get(ENV, "SLURM_JOB_ID", "none"), " array_job ", get(ENV, "SLURM_ARRAY_JOB_ID", "none"),
            " array_task ", get(ENV, "SLURM_ARRAY_TASK_ID", "none"))
    println(io, "threads ", Threads.nthreads())
    println(io, "infercell_git ", readchomp(`git -C $HERE rev-parse HEAD`))
    println(io, "syn3a_ensemble_git ", readchomp(`git -C $SYN3A rev-parse HEAD`))
    println(io, "julia ", VERSION)
end

function main()
    setname, w = get(ENV, "SET", ""), get(ENV, "WIDTH", "")
    haskey(SETS, setname) || error("SET must be one of $(collect(keys(SETS)))")
    width_index(setname, w) === nothing && error("WIDTH must be one of $(width_names(setname))")
    drawsdir, outroot = get(ENV, "DRAWS", ""), get(ENV, "OUT", "")
    (isempty(drawsdir) || isempty(outroot)) && error("set DRAWS and OUT")
    d = parse(Int, get(ENV, "DRAW", get(ENV, "SLURM_ARRAY_TASK_ID", "")))
    0 <= d < SETS[setname].ndraws || error("draw $d outside 0 … $(SETS[setname].ndraws - 1)")
    Threads.nthreads() == 1 || error("run on one thread")
    out = joinpath(outroot, w)
    mkpath(out)
    tag = @sprintf("d%04d", d)
    cpath, mpath = joinpath(out, "cells_$tag.csv"), joinpath(out, "minutes_$tag.csv")
    donepath = joinpath(out, "done_$tag.txt")
    isfile(donepath) && (println("draw $d at width $w is done: ", readchomp(donepath)); return)
    isfile(mpath * ".gz") && run(`gunzip -f $(mpath * ".gz")`)   # stopped between gzip and done

    names = param_names()
    names == param_names_committed() || error("param_names() differs from the committed table")
    u = read_u(joinpath(drawsdir, w, "u.csv"), d, names)
    cells = read_cells(joinpath(drawsdir, w, "cells.csv"), d)
    length(cells) == SETS[setname].ncells || error("draw $d has $(length(cells)) cells")
    trim_partial!(cpath)
    trim_partial!(mpath)
    done = done_cells(cpath)
    prune_minutes(mpath, done)

    meta = open(joinpath(out, "meta_$tag.txt"), "a")
    provenance(meta)
    t_model = @elapsed m = CellModel()
    P = params_from_vector(m, exp.(u); names=names)
    # Warm-up on procid 1000, seed 0 (used by no result), 3 minutes, the timed path's
    # keywords: compilation falls here, before any cell's clock.
    t_warm = @elapsed one_cell(m, 1000, 0, P; minutes=3)
    @printf(meta, "set %s width %s draw %d cells %d already done %d; CellModel %.2f s, warm-up %.2f s\n",
            setname, w, d, length(cells), length(done), t_model, t_warm)
    flush(meta)

    host = gethostname()
    newfile = !isfile(cpath) || filesize(cpath) == 0
    cio = open(cpath, "a")
    newfile && (println(cio, CELL_HEADER); flush(cio))
    mio = open(mpath, "a")
    isfile(mpath) && filesize(mpath) == 0 && (println(mio, MINUTE_HEADER); flush(mio))
    t_cells = time()
    for (j, procid, seed) in cells
        j in done && continue
        r, wall, err = one_cell(m, procid, seed, P)
        if r === nothing
            println(cio, join((setname, w, d, j, procid, seed, "error", replace(err, ',' => ';')), ","),
                    repeat(",", 13), host)   # 12 empty fields, minutes_run … stop_ok
        else
            o = readouts(m, r, procid)
            ix = species(m)
            for k in 0:o.minutes_run
                println(mio, d, ',', j, ',', k, ',', r.record[ix.sa, k + 1], ',', r.record[ix.v, k + 1], ',',
                        k == 0 ? 0 : r.hooks_per_minute[k])
            end
            flush(mio)
            status = r.failure === nothing ? "ok" : "ode_failure"
            fm, fr = r.failure === nothing ? ("", "") : (string(r.failure[1]), r.failure[2])
            println(cio, join((setname, w, d, j, procid, seed, status, "", o.minutes_run, r.stopped, fm, fr,
                               o.t_SA2, o.t_Vcap, o.t_short, Int(r.nevents), @sprintf("%.3f", wall),
                               string(output_digest(r); base=16, pad=16), o.sa0_ok, o.stop_ok, host), ","))
        end
        flush(cio)
    end
    close(cio)
    close(mio)
    n = length(done_cells(cpath))
    @printf(meta, "cells run here %d in %.1f s; rows now %d\n", n - length(done), time() - t_cells, n)
    close(meta)
    n == length(cells) || error("draw $d has $n cell rows, not $(length(cells))")
    run(`gzip -n -f $mpath`)
    open(io -> println(io, "$n cells, ", now()), donepath, "w")
    println("draw $d at width $w: $n cells")
end

main()

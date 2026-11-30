# KIM-227 item 5: a gradient's dual passes on separate processes instead of contending
# threads. Included by levers.jl. One job holds NPROC worker processes (Distributed, one
# thread each, each its own model and data); a gradient of B parameters at width W runs
# its ceil(B/W) passes one per worker, and its wall-clock is the slowest pass plus the
# round trip. Every (B, W) with ceil(B/W) ≤ NPROC, B in BLOCKS and W in PROC_WIDTHS, NREPEAT
# times after a warm-up; read against job 21842559's threaded figures (4 threads) and
# job 21842557's serial ones. CPU-s (the passes' own seconds, summed) beside wall-clock.

using Distributed

const NPROC = SMOKE ? 10 : 40
# Not 5: compiling width 5 took about an hour (job 21911127, GE; job 21913776, 81 min on
# the workers). The others are not quick either: W = 4 took 32–79 min and W = 10
# 813–1,321 s to warm up (jobs 21916783–85). Each width's warm-up time is reported.
const PROC_WIDTHS = SMOKE ? (1, 2) : (1, 2, 4, 10)
const WCACHE = Dict{Any, Any}()

"""On a worker: block and data for (place, B, tend), cached."""
function worker_prepare(place, B, tend)
    get!(WCACHE, (place, B, tend)) do
        m = MODEL_REF[]
        r = deserialize(joinpath(K195_RUN, "ranking.jls"))
        blk = make_block(m, r, place, B)
        (blk, make_data(m, blk; tend))
    end
    return myid()
end

"""On a worker: one dual pass of parameters `idx` at width W under lever `lever`."""
function worker_pass(place, B, idx, W, θ, lever, tend)
    m = MODEL_REF[]
    blk, data = WCACHE[(place, B, tend)]
    o = lever == "none" ? Opts() : first(lever_opts(m, lever))
    p = dual_pass2(m, blk, data, θ, idx, o; width = W, tend)
    return (partials = p.partials, seconds = p.seconds, stats = p.stats, value = p.value, pid = myid())
end

function start_workers(n)
    proj = dirname(Base.active_project())
    ps = addprocs(n; exeflags = ["--project=$proj", "--startup-file=no", "--threads=1", "--gcthreads=1"])
    file = joinpath(@__DIR__, "levers.jl")
    @everywhere ps include($file)
    @everywhere ps (MODEL_REF[] = load_model(); nothing)
    return ps
end

"""One gradient on the workers: passes of width W, pass c on worker ps[c]."""
function procs_gradient(ps, place, B, W, θ, lever; tend = T_END)
    pp = passes_w(B, W)
    local res
    wall = @elapsed res = asyncmap(c -> remotecall_fetch(worker_pass, ps[c], place, B, collect(pp[c]), W, θ, lever, tend),
                                  eachindex(pp))
    g = zeros(B)
    for (c, idx) in enumerate(pp); g[idx] .= res[c].partials; end
    return (grad = g, wall = wall, cpu = sum(x.seconds for x in res), pass_seconds = [x.seconds for x in res],
            steps = [nsteps(x.stats) for x in res], value = res[1].value)
end

function stage_procs(out, lever, place)
    env = environment()
    say("procs $lever $place on $(env.host), job $(env.job); starting $NPROC workers")
    tw = @elapsed (ps = start_workers(NPROC))
    say(@sprintf("workers up in %.1f s", tw))
    m = get_model()
    k195 = deserialize(joinpath(K195_RUN, "time.jls"))
    k195t = deserialize(joinpath(K195_RUN, "threaded.jls"))      # job 21842559, 4 threads
    rows = Any[]
    for B in BLOCKS
        θ = θstar(B)
        @sync for w in ps
            @async remotecall_fetch(worker_prepare, w, place, B, T_END)
            @async remotecall_fetch(worker_prepare, w, place, B, T_WARM)
        end
        ref = nothing
        for W in PROC_WIDTHS
            np = length(passes_w(B, W))
            np <= NPROC || continue
            tw = @elapsed procs_gradient(ps, place, B, W, θ, lever; tend = T_WARM)   # warm-up: compile width W everywhere
            reps = [procs_gradient(ps, place, B, W, θ, lever) for _ in 1:NREPEAT]
            ref === nothing && (ref = reps[1].grad)
            k = filter(x -> x.place == place && x.B == B, k195.rows)
            kt = filter(x -> x.place == place && x.B == B, k195t.rows)
            x = (place = place, B = B, W = W, nproc = np, warmup = tw, walls = [y.wall for y in reps], cpus = [y.cpu for y in reps],
                 pass_seconds = reps[1].pass_seconds, steps = reps[1].steps, grad = reps[1].grad,
                 vs_width1 = maxrel(reps[1].grad, ref), k195_serial = isempty(k) ? NaN : median(only(k).walls),
                 k195_threaded = isempty(kt) ? NaN : median(only(kt).walls))
            say(@sprintf("%s B = %d W = %d on %d processes: warm-up %.0f s; wall %s s (median %.1f), CPU %.0f s; steps %s; vs W = %d %.2e",
                         place, B, W, np, tw, join((@sprintf("%.1f", w) for w in x.walls), ", "), median(x.walls),
                         median(x.cpus), x.steps, PROC_WIDTHS[1], x.vs_width1))
            push!(rows, x)
            write_procs(out, env, lever, place, rows)       # after every row: a timeout keeps what ran
        end
    end
    rmprocs(ps)
end

function write_procs(out, env, lever, place, rows)
    nm = "procs_$(lever)_$(place)"
    serialize(joinpath(out, "$nm.jls"), (env = env, lever = lever, place = place, nproc = NPROC, rows = rows))
    open(joinpath(out, "$nm.md"), "w") do io
        header2(io, nm, env)
        println(io, "Lever $lever. A gradient's dual passes, width W, one per worker process ($NPROC workers, one thread each, " *
                    "on this node). Wall-clock is the slowest pass plus the round trip; CPU is the passes' seconds summed. " *
                    "KIM-195's serial median (job $K195_TIME_JOB) and its 4-thread median (job 21842559; B = 20 and 40 only) beside it; " *
                    "those ran on other nodes, so read the speed-ups as approximate.")
        println(io)
        println(io, "| block | B | W | processes | warm-up (s) | wall (s), repeats | wall median (s) | CPU median (s) | KIM-195 serial (s) | KIM-195 4 threads (s) | speed-up on wall vs serial | steps per pass |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|")
        for x in rows
            println(io, @sprintf("| %s | %d | %d | %d | %.0f | %s | %.1f | %.0f | %.1f | %.1f | %.2f× | %s |", x.place, x.B, x.W, x.nproc, x.warmup,
                                 join((@sprintf("%.1f", w) for w in x.walls), ", "), median(x.walls), median(x.cpus),
                                 x.k195_serial, x.k195_threaded, x.k195_serial / median(x.walls), x.steps))
        end
    end
end

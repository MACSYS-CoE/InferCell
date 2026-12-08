# KIM-261 item 4: a cell cycle on the native engine (`InferCell.simulate`), timed under
# the rule frozen at tag prereg/kim-259 (spec/prereg/kim-259.md), which KIM-259's spike
# was read against: seed 1, procids 1, 3 and 5, each to simulated minute 105
# (minutes = 106) once, after a warm-up cell (procid 1000, 2 simulated minutes), in one
# process on one thread; the median of the three times against 120 s. Run by
# test/syn3a/engine/timing.slurm on an EPYC 7543 node.
#
# A cell's time is the wall time of its `simulate` call: from entry (the cell's setup
# from the compiled engine inside) to the end of simulated minute 105, the last minute
# it runs. Building the model and the engine and the warm-up are outside the clock.
#
# Reported, not gated: bytes allocated and GC time per cell; per cell and minute the
# hooks, events, CellSA, CellV, M_pep_c, genes_total and agg_ATP, written to
# OUT_minutes.csv; and, where REF_MINUTES names KIM-259's job-22312920 records
# (InferCell's spike, bit-identical to SpeedyCell there), whether every shared column
# of every minute equals them.
#
# Environment: OUT (output prefix: OUT_cells.csv, OUT_minutes.csv, OUT_meta.txt);
# REF_MINUTES (optional).

using InferCell
using InferCell: syn3a_model, syn3a_engine, syn3a_param_names, simulate, syn3a_output_digest
using Dates, InteractiveUtils, LinearAlgebra, Printf, Statistics

const LINE_S = 120.0
const MINUTES = 106                 # blocks 0 … 105: 105 simulated minutes
const PROCIDS = [1, 3, 5]
const SEED = 1
const COLUMNS = ["CellSA", "CellV", "M_pep_c", "genes_total", "agg_ATP"]

function provenance(io, repo)
    println(io, "date ", now(), "  host ", gethostname())
    cpu = try
        only(filter(l -> startswith(l, "Model name"), readlines(`lscpu`)))
    catch
        "Model name: " * Sys.cpu_info()[1].model
    end
    println(io, "lscpu ", cpu)
    println(io, "slurm_job ", get(ENV, "SLURM_JOB_ID", "none"), " cpus_per_task ", get(ENV, "SLURM_CPUS_PER_TASK", "?"))
    println(io, "threads ", Threads.nthreads(), " gcthreads ", Threads.ngcthreads(), " blas_threads ", BLAS.get_num_threads())
    println(io, "infercell_git ", readchomp(`git -C $repo rev-parse HEAD`),
            " clean ", isempty(readchomp(`git -C $repo status --porcelain -- src test Project.toml Manifest.toml`)))
    versioninfo(io)
end

function one_cell(M, θ, procid)
    b0, g0, t0 = Base.gc_bytes(), Base.gc_time_ns(), time_ns()
    r = try
        simulate(M, θ; seed = SEED, procid, minutes = MINUTES, ode_failure = :record)
    catch e
        first(split(sprint(showerror, e), '\n'))
    end
    return r, (time_ns() - t0) / 1e9, Base.gc_bytes() - b0, (Base.gc_time_ns() - g0) / 1e9
end

function columns(M)
    ix = Dict(s => i for (i, s) in enumerate(M.names))
    genes = findall(endswith("_gene"), M.names)
    return X -> (Int(X[ix["CellSA"]]), Int(X[ix["CellV"]]), Int(X[ix["M_pep_c"]]), sum(Int, view(X, genes)),
                 Int(X[ix["M_atp_c"]]))
end

function main()
    out = get(ENV, "OUT", "")
    isempty(out) && error("set OUT")
    mkpath(dirname(out))
    repo = normpath(joinpath(@__DIR__, "..", "..", ".."))
    meta = open(out * "_meta.txt", "w")
    say(f) = foreach(io -> (f(io); flush(io)), (stdout, meta))
    say(io -> (println(io, "KIM-261 timing (rule: prereg/kim-259): procids $PROCIDS seed $SEED minutes $MINUTES");
               provenance(io, repo)))

    t_model = @elapsed begin
        M = syn3a_model()
        syn3a_engine(M)
    end
    θ = ones(length(syn3a_param_names(M)))
    t_warm = @elapsed simulate(M, θ; seed = SEED, procid = 1000, minutes = 3)
    say(io -> @printf(io, "model and engine %.2f s; warm-up (procid 1000, 2 simulated minutes, compilation inside) %.2f s\n",
                      t_model, t_warm))

    results = [one_cell(M, θ, p) for p in PROCIDS]
    col = columns(M)
    open(out * "_cells.csv", "w") do io
        println(io, "procid,seed,status,wall_s,minutes_run,nevents,digest,failure,t_short,bytes,gc_s")
        for (p, (r, w, bytes, gc)) in zip(PROCIDS, results)
            if r isa String
                println(io, join((p, SEED, "error: " * replace(r, ',' => ';'), @sprintf("%.3f", w), "", "", "", "", "",
                                  bytes, @sprintf("%.3f", gc)), ","))
                continue
            end
            tsh = (k = findfirst(<(InferCell.SYN3A_MIN_HEALTHY_HOOKS), r.hooks_per_minute); k === nothing ? -1 : k)
            println(io, join((p, SEED, r.failure === nothing ? "ok" : "ode_failure", @sprintf("%.3f", w),
                              length(r.hooks_per_minute), Int(r.nevents), string(syn3a_output_digest(r), base = 16, pad = 16),
                              r.failure === nothing ? "" : "$(r.failure[1]):$(r.failure[2])", tsh, bytes,
                              @sprintf("%.3f", gc)), ","))
        end
    end
    rows = String[]
    open(out * "_minutes.csv", "w") do io
        println(io, "procid,seed,minute,", join(COLUMNS[1:2], ","), ",hooks,wall_s,events,", join(COLUMNS[3:end], ","))
        for (p, (r, _...)) in zip(PROCIDS, results)
            r isa String && continue
            for k in 0:(size(r.record, 2) - 1)
                h, w, e = k == 0 ? (0, 0.0, 0) : (r.hooks_per_minute[k], r.minute_wall_s[k], Int(r.minute_events[k]))
                c = col(view(r.record, :, k + 1))
                line = string(p, ',', SEED, ',', k, ',', c[1], ',', c[2], ',', h, ',', @sprintf("%.4f", w), ',', e, ',',
                              join(c[3:end], ","))
                println(io, line)
                push!(rows, line)
            end
        end
    end

    say() do io
        for (p, (r, w, bytes, gc)) in zip(PROCIDS, results)
            r isa String && (println(io, "procid $p: error: $r"); continue)
            @printf(io, "procid %d: to minute 105 %.2f s; %.3f GiB allocated; GC %.2f s; minutes run %d; events %d; %s\n",
                    p, w, bytes / 2^30, gc, length(r.hooks_per_minute), r.nevents,
                    r.failure === nothing ? "no ODE failure" : "ODE failure $(r.failure)")
        end
        ref = get(ENV, "REF_MINUTES", "")
        if !isempty(ref) && !isfile(ref)
            println(io, "per-minute records: REF_MINUTES $ref is not a file; not compared")
        elseif !isempty(ref)
            # Every column but wall_s, minute by minute, against KIM-259's job-22312920 records.
            key(l) = (f = split(l, ','); vcat(f[1:6], f[8:end]))
            mine = Dict(key(l)[1:3] => key(l) for l in rows)
            theirs = [key(l) for l in Iterators.drop(eachline(ref), 1)]
            theirs = filter(t -> haskey(mine, t[1:3]), theirs)
            same = count(t -> mine[t[1:3]] == t, theirs)
            println(io, "per-minute records against $ref: $same of $(length(theirs)) minutes equal in every column but wall_s",
                    length(theirs) == length(rows) ? "" : " (the reference holds $(length(theirs)) of this run's $(length(rows)) minutes)")
        end
        readable = all(x -> x[1] isa InferCell.Syn3ARun && x[1].failure === nothing &&
                            length(x[1].hooks_per_minute) == MINUTES - 1, results)
        if readable
            med = median(x[2] for x in results)
            @printf(io, "VERDICT (prereg/kim-259's rule): median time to minute 105 = %.2f s against the %.0f s line: %s\n",
                    med, LINE_S, med <= LINE_S ? "PASS" : "FAIL")
        else
            println(io, "VERDICT (prereg/kim-259's rule): NOT READ: a cell did not reach minute 105 cleanly")
        end
    end
    close(meta)
end

main()

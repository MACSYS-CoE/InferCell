# KIM-306: find the windows where a gene's transcription birth rate is exactly 0
# at the window's start, in exact-chain checkpoints of KIM-245.
#
#     julia --project dev/scripts/m13_exact_mix/kim306_scan.jl <run> <out.tsv> <i>:<checkpoint.jls> ...
#
# `<run>` holds KIM-245's `data/ref_<i>.jls`; each `<i>:<file>` is a checkpoint of an
# exact chain on ref_i, as `run_exact` writes it ((; state, meta)). Read only: the
# checkpoints are deserialized and never written. Pass copies of a running chain's
# file, since the chain rewrites it.
#
# For each checkpoint, every cell's reference path is replayed at the checkpoint's θ
# (the drivers block 3 of the next sweep would use), and at each window's start the
# R_{m−1} birth rate of each gene is read as `advance_window!` reads it
# (`_birth_pieces`, with the reference's own walk events). Per checkpoint it prints:
#
# - (i)  the cell-windows with some gene at birth rate 0 over the whole window
#        (k = k2 = 0), out of all cell-windows;
# - (ii) of those, the ones whose reference has a birth of that gene, split by
#        whether every such birth falls in the window's last second.
#
# For each zero-rate window it also prints, second by second, transcription's rate
# constants and the pools its rebuild reads, so the cause of the zero shows.
# One row per zero-rate gene-window goes to `<out.tsv>`.

using InferCell
using InferCell: _birth_pieces, _only, _rebuild_pools
using Serialization
using Printf
using Dates

const N_PARTICLES = 20          # KIM-245's
const HORIZON = M0_HORIZON_S    # KIM-245's full-size runs

function tx_rebuild(d)
    rs = [r for r in d.rebuilds if r.model isa CoreATranscription]
    return only(rs)
end

function scan(run, out, specs)
    rows = String["ref\tchain_file\tsweep\tcell\twindow\tt0\tgene\ty_prev\ty_end\tk\tk2\tbirths\tbirths_last_second"]
    summary = String[]
    setups = Dict{Int, Any}()
    for spec in specs
        istr, file = split(spec, ':'; limit = 2)
        i = parse(Int, istr)
        g = get!(setups, i) do
            ds = deserialize(joinpath(run, "data", "ref_$i.jls")).ds
            gibbs_setup(ds; models = m13_models(), build = build_m13, targets = M13_TARGETS,
                        N = N_PARTICLES, horizon = HORIZON)
        end
        saved = deserialize(file)
        s = gibbs_resume(saved.state, g; threads = Threads.nthreads() > 1)
        tm = g.path_tmap
        W = g.window
        walkset = Set(tm.walk)
        labels = first(s.bases).events.labels
        ncw = 0
        zero_cw = 0
        hit_any = 0
        hit_last = 0
        zero_gw = 0
        for c in eachindex(s.paths)
            d = InferCell.restore(s.bases[c])
            r = PathReplay(join_path(s.paths[c], labels), d)
            rb = tx_rebuild(d)
            y = g.transcripts[c]
            for m in eachindex(s.paths[c])
                ncw += 1
                t0 = d.jump.t
                tlast = t0 + (W - 1) * d.interval
                ev = s.paths[c][m]
                walk = isempty(tm.walk) ? InferCell._NO_EVENTS : _only(ev, walkset)
                pieces = _birth_pieces(d, tm, d.jump.u, walk, t0, W * d.interval)
                yprev = [d.jump.u[st] for st in tm.states]
                zeros_here = [gi for gi in eachindex(pieces) if pieces[gi].k == 0 && pieces[gi].k2 == 0]
                if !isempty(zeros_here)
                    zero_cw += 1
                    any_hit = false
                    all_last = true
                    for gi in zeros_here
                        zero_gw += 1
                        bt = [x for (x, j) in zip(ev.times, ev.reactions) if j == tm.births[gi]]
                        nlast = count(>=(tlast), bt)
                        if !isempty(bt)
                            any_hit = true
                            nlast == length(bt) || (all_last = false)
                        end
                        push!(rows, join((i, basename(file), s.sweep, c, m, t0, gi, yprev[gi], y[gi, m],
                                          pieces[gi].k, pieces[gi].k2, length(bt), nlast), '\t'))
                    end
                    if any_hit
                        hit_any += 1
                        all_last && (hit_last += 1)
                    end
                    @printf("ref_%d %s sweep %d cell %d window %d [%g, %g): zero-rate genes %s, y %s -> %s\n",
                            i, basename(file), s.sweep, c, m, t0, t0 + W * d.interval, zeros_here,
                            yprev, y[:, m])
                    println("  pools ", rb.species, " = ", _rebuild_pools(d, rb),
                            "; transcription slots ", d.jump.p[rb.fill_idxs])
                end
                # Replay the window a second at a time; in a zero-rate window, print
                # each second's transcription constants and pools.
                for k in 1:W
                    InferCell.replay_step!(d, r)
                    if !isempty(zeros_here)
                        @printf("  t=%6.1f slots=%s pools=%s\n", d.jump.t,
                                round.(d.jump.p[rb.fill_idxs]; sigdigits = 4),
                                round.(_rebuild_pools(d, rb); sigdigits = 4))
                    end
                end
                [d.jump.u[st] for st in tm.states] == y[:, m] ||
                    error("cell $c window $m: the replay ends off the observed transcripts")
            end
        end
        line = @sprintf("ref_%d %s (sweep %d): cell-windows %d; (i) with a zero-rate gene %d (gene-windows %d); (ii) reference has a birth of that gene %d, all in the last second %d",
                        i, file, s.sweep, ncw, zero_cw, zero_gw, hit_any, hit_last)
        println(line)
        push!(summary, line)
        flush(stdout)
    end
    open(out, "w") do io
        foreach(l -> println(io, l), rows)
    end
    println("\nSUMMARY ", now())
    foreach(println, summary)
end

length(ARGS) >= 3 || error("usage: kim306_scan.jl <run> <out.tsv> <i>:<checkpoint.jls> ...")
scan(ARGS[1], ARGS[2], ARGS[3:end])

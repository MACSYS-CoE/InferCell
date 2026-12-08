# The native engine (KIM-261): the full syn3A cell's process blocks run as one
# stochastic loop on `InferCell.SSA`, from the model definition (`../model/`). The CME
# network is the vendored LM export (`cme/`), every reaction in table order; the blocks
# partition its reactions (each reaction's block is kept in `reaction_block`), and one
# network holds them all, so one SSA draws across every block. The design
# is SpeedyCell's (syn3a-ensemble `code/SpeedyCell` at 2075809: `run_cell!` in
# Cell/cell.jl, `advance!` in CME/segment.jl), which KIM-259's spike reproduced bit for
# bit; this is that spike, in `src/`, on the parameterised path.
#
# One cell, minute by minute, as the reference records it (its first minute,
# `MinCell_CMEODE.py`, is discarded, so simulated minute k is the reference's restart
# minute k):
#   1. the CME rate constants are rebuilt from the counts through the rate DAG
#      (`params/nodes.csv`, each named CME constant its published value times θ);
#   2. exact SSA runs on a clock from 0 to 60 s, the reactions of every CME block in one
#      network in table order, with two-level selection over blocks of 48 reactions; the
#      hook fires at the first event at or after each whole second;
#   3. at each hook the enzyme levels p and the ODE's initial state y0 are rebuilt from
#      the counts through the hook DAG (the published `nodes.csv`), the 146-species ODE is
#      integrated over `syn3a_ode_span(t, t_prev)` at the named ODE constants k (θ), and
#      the result is written back: the counts, the cost payments and the growth rule
#      (`syn3a_writeback!`);
#   4. at 60 s the minute ends and the next restarts the clock at 0.
# Replication, DnaA, charging and the rest are CME reactions like any other; growth is
# the writeback's surface area and volume.

const _SYN3A_BLOCKSIZE = 48              # the SSA's selection block (LowPrecSSA's for syn3A, ≈ √M)
"The recorded minutes of a cell cycle: blocks 0 … 105, so 105 simulated minutes (`prereg/kim-259`'s T)."
const SYN3A_CYCLE_MINUTES = 106
"A healthy minute has at least this many hooks; fewer means seconds with no CME event (SpeedyCell's `MIN_HEALTHY_HOOKS`)."
const SYN3A_MIN_HEALTHY_HOOKS = 59

"""
    Syn3AEngine

The compiled, read-only engine on a `Syn3AModel`: the CME network (`InferCell.SSA`, the
LM export's, every block's reactions in table order), the process blocks and each
reaction's block, the SSA's affected-block lists, the rate and hook programs (each cell
takes its own registers), and every procid's initial-count overrides. Build it
with `syn3a_engine`; run it with `simulate`.
"""
struct Syn3AEngine{N}
    model::Syn3AModel
    blocks::Vector{Syn3ABlock}
    reaction_block::Vector{Symbol}   # each CME reaction's block
    net::N
    x0::Vector{Int32}
    bptr::Vector{Int32}
    blist::Vector{Int32}
    rates::Syn3AProgram          # roots: each reaction's rate node (params/rate_rules.csv)
    hook::Syn3AProgram           # roots: the enzyme nodes, then the ODE's initial-state nodes
    overrides::Dict{Int, Vector{Tuple{Int, Int32}}}
end

function _syn3a_load_engine(m::Syn3AModel)
    dir = SYN3A_MODEL_DIR
    cme = SSA.load_lm_export(joinpath(dir, "cme"))
    cme.species == m.names || error("the SSA's species are not the model definition's")
    cme.x0 == Int32.(m.x0) || error("the SSA's initial counts are not the model definition's")
    # The hook ODE is compiled from the vendored tables (ode.jl), so the model must be theirs.
    m.ode_ids == SYN3A_FLUX_ODE_IDS && m.enzyme_nodes == SYN3A_FLUX_ENZYME_NODES && m.S == _SYN3A_STOICH ||
        error("the model's ODE tables are not the vendored ones the engine's hook ODE is compiled from")
    blocks = syn3a_blocks(m)
    length(cme.net.kind) == m.nr || error("the SSA's network has $(length(cme.net.kind)) reactions, not $(m.nr)")
    reaction_block = Vector{Symbol}(undef, m.nr)
    seen = falses(m.nr)
    for b in blocks, j in b.cme_reactions
        seen[j] && error("CME reaction $j is in two blocks")
        seen[j] = true
        reaction_block[j] = b.name
    end
    all(seen) || error("the blocks do not cover the CME reactions")
    bptr, blist = SSA.affected_blocks(cme.net, _SYN3A_BLOCKSIZE)
    overrides = Dict{Int, Vector{Tuple{Int, Int32}}}()
    for r in _syn3a_csvrows(joinpath(dir, "cme", "initial_counts.csv"))
        p, i, c = parse.(Int, r)
        push!(get!(overrides, p, Tuple{Int, Int32}[]), (i, Int32(c)))
    end
    return Syn3AEngine(m, blocks, reaction_block, cme.net, cme.x0, bptr, blist, Syn3AProgram(m.rate_dag, m.rate_nodes),
                       Syn3AProgram(m.hook_dag, vcat(m.enzyme_nodes, m.init_nodes)), overrides)
end

const _SYN3A_ENGINE = Ref{Any}(nothing)

"""
    syn3a_engine(m = syn3a_model()) -> Syn3AEngine

The native engine on the model definition `m`, compiled on first use and cached.
"""
syn3a_engine(m::Syn3AModel = syn3a_model()) = lock(_SYN3A_MODEL_LOCK) do
    e = _SYN3A_ENGINE[]
    e !== nothing && e.model === m && return e
    e = _syn3a_load_engine(m)
    _SYN3A_ENGINE[] = e
    return e
end

"""
    syn3a_initial_counts(e, procid) -> Vector{Int32}

The procid's initial counts: procid 1's (`cme/species.csv`) with its Poisson mRNA draws
(`cme/initial_counts.csv`) in place.
"""
function syn3a_initial_counts(e::Syn3AEngine, procid::Integer)
    procid == 1 || haskey(e.overrides, procid) || throw(ArgumentError("no initial counts for procid $procid"))
    x = copy(e.x0)
    for (i, c) in get(e.overrides, procid, Tuple{Int, Int32}[])
        x[i] = c
    end
    return x
end

# ---------------------------------------------------------------------------------------
# One cell's CME

"""
    _Syn3ACME

One cell's CME state on `InferCell.SSA`: its own copy of the network's rate constants,
its counts, propensities and block sums (as the SSA helpers' 1-row matrices), its
Philox key, and the restart state: the time and Philox counter of the next draw, and the
counts and rates at the end of the last segment.
"""
mutable struct _Syn3ACME{N}
    const net::N
    const X::SSA.OneRow{Int32, Vector{Int32}}
    const A::SSA.OneRow{Float64, Vector{Float64}}
    const S::SSA.OneRow{Float64, Vector{Float64}}
    const bptr::Vector{Int32}
    const blist::Vector{Int32}
    const key::NTuple{2, UInt32}
    t::Float64
    ctr::UInt64
    nevents::UInt64
    t_end::Float64
    const X_end::Vector{Int32}
    const rate_end::Vector{Float64}
end

function _Syn3ACME(e::Syn3AEngine, x0::Vector{Int32}, key::NTuple{2, UInt32})
    net = SSA.with_precision(Float64, e.net)             # its own rate vector
    M = length(net.kind)
    return _Syn3ACME(net, SSA.OneRow(copy(x0)), SSA.OneRow(zeros(M)), SSA.OneRow(zeros(cld(M, _SYN3A_BLOCKSIZE))),
                     e.bptr, e.blist, key, 0.0, UInt64(0), UInt64(0), 0.0, copy(x0), copy(net.rate))
end

"""
    _syn3a_advance!(c, t_end, t_stop) -> Bool

Exact SSA from the cell's state: fire every event at or before `t_end`, stopping just
after firing the first event at or after `t_stop` (then returning true). Event n draws
Philox counter n under the cell's key. A segment that ends at `t_end` keeps the counter
of its undrawn event; if the counts or rates have changed since (a writeback, a rate
rebuild), that pending draw is discarded and the next is drawn afresh from the segment's
end (exact, by memorylessness).
"""
function _syn3a_advance!(c::_Syn3ACME, t_end::Float64, t_stop::Float64)
    t_end >= c.t_end || throw(ArgumentError("segment end $t_end is before the last, $(c.t_end)"))
    X, A, S, net = c.X, c.A, c.S, c.net
    if X.v != c.X_end || net.rate != c.rate_end
        c.ctr += 1
        c.t = c.t_end
    end
    t, ev, nev = c.t, c.ctr, c.nevents
    stopped = false
    B = _SYN3A_BLOCKSIZE
    @inbounds begin
        M = length(net.kind)
        nb = length(S.v)
        for j in 1:M
            A[1, j] = SSA.propensity(net, X, 1, j)
        end
        for b in 1:nb
            S[1, b] = SSA.block_sum(A, 1, b, B, M, Float64)
        end
        while true
            a0 = 0.0
            for b in 1:nb
                a0 += S[1, b]
            end
            isfinite(a0) || error("non-finite total propensity at t = $t")
            t_next, u2 = SSA.next_time(t, a0, c.key, ev, 1.0)
            t_next > t_end && break
            # Two-level selection: the block, then the reaction in it. The last positive
            # entry is taken if rounding leaves the scan short of the threshold.
            thr = u2 * a0
            cum, base, bsel = 0.0, 0.0, 0
            for b in 1:nb
                s = S[1, b]
                if s > 0.0
                    bsel = b
                    base = cum
                    cum += s
                    cum > thr && break
                end
            end
            cum, jsel = base, 0
            for j in ((bsel - 1) * B + 1):min(bsel * B, M)
                a = A[1, j]
                if a > 0.0
                    jsel = j
                    cum += a
                    cum > thr && break
                end
            end
            SSA.fire!(X, A, net, 1, jsel)
            for q in c.bptr[jsel]:(c.bptr[jsel + 1] - Int32(1))
                b = c.blist[q]
                S[1, b] = SSA.block_sum(A, 1, b, B, M, Float64)
            end
            t = t_next
            ev += 1
            nev += 1
            if t >= t_stop
                stopped = true
                break
            end
        end
    end
    c.t, c.ctr, c.nevents, c.t_end = t, ev, nev, stopped ? t : t_end
    copyto!(c.X_end, X.v)
    copyto!(c.rate_end, net.rate)
    return stopped
end

"A new minute's clock at 0; the pending draw is discarded."
function _syn3a_restart_clock!(c::_Syn3ACME)
    c.ctr += 1
    c.t = c.t_end = 0.0
    return c
end

"Rebuild every rate constant from the counts, through the rate program."
function _syn3a_rebuild_rates!(c::_Syn3ACME, prog::Syn3AProgram)
    _syn3a_run!(prog, c.X.v)
    r = c.net.rate
    @inbounds for j in eachindex(r)
        r[j] = _syn3a_root(prog, j)
    end
    return c
end

# ---------------------------------------------------------------------------------------
# One cell

"""
    Syn3ARun

One cell's run of the native engine. `record[:, k+1]` holds the counts after simulated
minute k (block k). Per simulated minute: its hooks, CME events and wall time. `spans`
is every hook's ODE span, in order; `min_count` the smallest count after any hook or at
any minute's end. A run that ended before `minutes` records only what completed:
`stopped` is the minute after which `stop` returned true (or 0), and `failure` the
(minute, retcode) of a failed ODE step (or `nothing`). The fields are SpeedyCell's
`CellRun`'s, so `syn3a_output_digest` is its `output_digest`.
"""
struct Syn3ARun
    procid::Int
    seed::Int
    minutes::Int
    record::Matrix{Int32}
    spans::Vector{Float64}
    hooks_per_minute::Vector{Int}
    min_count::Int
    nevents::UInt64
    minute_events::Vector{UInt64}
    minute_wall_s::Vector{Float64}
    stopped::Int
    failure::Union{Nothing, Tuple{Int, String}}
end

"""
    syn3a_collapse_stop(k, X, n) -> Bool

A `stop` for `simulate` that ends a cell at collapse: after the first simulated minute
with fewer than `SYN3A_MIN_HEALTHY_HOOKS` hooks (SpeedyCell's `collapse_stop`).
"""
syn3a_collapse_stop(k, X, n) = n < SYN3A_MIN_HEALTHY_HOOKS

"""
    simulate(M::Syn3AModel, θ; seed, procid = 1, minutes = SYN3A_CYCLE_MINUTES, stop = nothing,
             ode_failure = :record) -> Syn3ARun

One full syn3A cell on InferCell's native engine, from `procid`'s initial counts at the
multipliers θ (838, in `syn3a_param_names` order; `ones` is the published model), for
`minutes` recorded minutes (blocks 0 … minutes−1), with Philox key
`InferCell.SSA.rng_key(seed, procid)`. A cell's output depends only on these arguments.

`stop(k, X, n)` is called after each simulated minute k with a copy of its end counts
and its hook count; true ends the run there (`syn3a_collapse_stop` ends it at collapse).
`ode_failure = :record` ends the run at a failed ODE step and records it in `failure`;
`:throw` throws. Neither changes the minutes that do run.
"""
function simulate(M::Syn3AModel, θ::AbstractVector{<:Real}; seed::Integer, procid::Integer = 1,
                  minutes::Integer = SYN3A_CYCLE_MINUTES, stop = nothing, ode_failure::Symbol = :record)
    ode_failure in (:throw, :record) || throw(ArgumentError("ode_failure must be :throw or :record, not $ode_failure"))
    minutes >= 1 || throw(ArgumentError("minutes must be at least 1"))
    length(θ) == _syn3a_nparams(M) || throw(DimensionMismatch("θ has $(length(θ)) multipliers, not $(_syn3a_nparams(M))"))
    all(v -> isfinite(v) && v >= 0, θ) || throw(ArgumentError("every multiplier must be finite and ≥ 0"))
    e = syn3a_engine(M)
    θ64 = Float64.(θ)
    c = _Syn3ACME(e, syn3a_initial_counts(e, procid), SSA.rng_key(seed, procid))
    rates, hook = _syn3a_own(e.rates), _syn3a_own(e.hook)
    _syn3a_set_params!(rates, syn3a_cme_constants(M, θ64))
    return _syn3a_run_cell!(c, e, rates, hook, syn3a_ode_constants(M, θ64), Int(procid), Int(seed), Int(minutes),
                            stop, ode_failure === :record)     # a function barrier
end

function _syn3a_run_cell!(c::_Syn3ACME, e::Syn3AEngine, rates::Syn3AProgram, hook::Syn3AProgram,
                          k::Vector{Float64}, procid::Int, seed::Int, minutes::Int, stop, record_failure::Bool)
    m = e.model
    w = _Syn3AJacWork()
    ne = length(m.enzyme_nodes)
    ny = length(m.init_nodes)
    X = c.X.v
    record = Matrix{Int32}(undef, length(X), minutes)
    record[:, 1] = X
    spans = Float64[]
    hooks = Int[]
    events = UInt64[]
    walls = Float64[]
    min_count = Int(minimum(X))
    stopped, failure, done = 0, nothing, 0
    for kmin in 1:(minutes - 1)
        t_min, ev0 = time_ns(), c.nevents
        kmin > 1 && _syn3a_restart_clock!(c)
        _syn3a_rebuild_rates!(c, rates)
        t_prev, t_next_hook, n = 0.0, SYN3A_HOOK_S, 0
        while true
            _syn3a_advance!(c, SYN3A_MINUTE_S, t_next_hook - SYN3A_HOOK_SLACK) || break
            t_hook = c.t
            span = syn3a_ode_span(t_hook, t_prev)
            _syn3a_run!(hook, X)
            p = Float64[_syn3a_root(hook, i) for i in 1:ne]
            y0 = Float64[_syn3a_root(hook, ne + i) for i in 1:ny]
            sol = _syn3a_ode_step(y0, span, _Syn3AHookParams(p, k, w))
            if !successful_retcode(sol)
                record_failure || error("ODE step failed in minute $kmin: $(sol.retcode)")
                failure = (kmin, string(sol.retcode))
                break
            end
            syn3a_writeback!(X, m, sol.u[end])
            push!(spans, span)
            min_count = min(min_count, Int(minimum(X)))
            t_prev = t_hook
            t_next_hook += SYN3A_HOOK_S
            n += 1
        end
        failure === nothing || break
        _syn3a_advance!(c, SYN3A_MINUTE_S, Inf)          # the rest of the minute, to 60 s
        record[:, kmin + 1] = X
        min_count = min(min_count, Int(minimum(X)))
        push!(hooks, n)
        push!(events, c.nevents - ev0)
        push!(walls, (time_ns() - t_min) / 1e9)
        done = kmin
        if stop !== nothing && stop(kmin, copy(X), n)
            stopped = kmin
            break
        end
    end
    done < minutes - 1 && (record = record[:, 1:(done + 1)])
    return Syn3ARun(procid, seed, minutes, record, spans, hooks, min_count, c.nevents, events, walls, stopped, failure)
end

# ---------------------------------------------------------------------------------------
# Many cells, and what a run's output is

"""
    simulate_cells(M, θ, jobs; minutes = SYN3A_CYCLE_MINUTES, threaded = true, kwargs...) -> Vector{Syn3ARun}

One cell per `(procid, seed)` in `jobs`, at θ: serially, or on threads
(`Threads.@threads :dynamic`). Every cell owns its state, Philox stream, programs and
Jacobian work and reads the engine only, so a cell's output does not depend on the
thread that runs it. `kwargs` go to `simulate`.
"""
function simulate_cells(M::Syn3AModel, θ, jobs::AbstractVector; minutes::Integer = SYN3A_CYCLE_MINUTES,
                        threaded::Bool = true, kwargs...)
    syn3a_engine(M)                                      # compiled once, before the threads start
    runs = Vector{Syn3ARun}(undef, length(jobs))
    run_one(j) = (runs[j] = simulate(M, θ; procid = jobs[j][1], seed = jobs[j][2], minutes, kwargs...))
    if threaded
        Threads.@threads :dynamic for j in eachindex(jobs)
            run_one(j)
        end
    else
        foreach(run_one, eachindex(jobs))
    end
    return runs
end

"""
    syn3a_same_output(a, b) -> Bool

Whether two runs gave the same output: SpeedyCell's `same_output` (the event count, the
counts at every recorded minute, the hook schedule, the smallest count, the early end).
"""
syn3a_same_output(a::Syn3ARun, b::Syn3ARun) =
    (a.procid, a.seed, a.minutes, a.nevents, a.min_count, a.stopped, a.failure) ==
    (b.procid, b.seed, b.minutes, b.nevents, b.min_count, b.stopped, b.failure) &&
    a.record == b.record && a.spans == b.spans && a.hooks_per_minute == b.hooks_per_minute

"""
    syn3a_output_digest(run) -> UInt64

SpeedyCell's `output_digest`: a 64-bit FNV-1a over every byte `syn3a_same_output`
compares (with SpeedyCell's `jitter`, always true here), so a run can be compared with a
SpeedyCell run of the same cell.
"""
function syn3a_output_digest(r::Syn3ARun)
    h = 0xcbf29ce484222325
    for v in (Int64[r.procid, r.seed, r.minutes, true, r.min_count], UInt64[r.nevents], r.record, r.spans,
              Int64.(r.hooks_per_minute))
        h = _syn3a_fnv1a(h, reinterpret(UInt8, vec(v)))
    end
    if r.stopped != 0 || r.failure !== nothing
        fk, fr = r.failure === nothing ? (0, "") : r.failure
        h = _syn3a_fnv1a(h, reinterpret(UInt8, Int64[r.stopped, fk]))
        h = _syn3a_fnv1a(h, codeunits(fr))
    end
    return h
end

function _syn3a_fnv1a(h::UInt64, bytes)
    for b in bytes
        h = (h ⊻ b) * 0x00000100000001b3
    end
    return h
end

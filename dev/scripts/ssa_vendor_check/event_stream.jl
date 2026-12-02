# KIM-237, item 3: is InferCell.SSA's event stream LowPrecSSA's, bit for bit?
#
#   julia -t 1 --project=dev/scripts/m14_stack_spike/env event_stream.jl both <outdir>
#   julia -t 1 event_stream.jl vendored <outdir>     # Julia 1.10.5, after `both`
#   julia -t 1 event_stream.jl smoke <outdir>        # vendored only, 2 s, no comparison
#
# Run by check.slurm (launch.sh submits it). The model is the CME of syn3a-ensemble's
# data/model at the pin (dev/scripts/m14_stack_spike/SYN3A_PIN), checked here: HEAD at
# the pin, code/SpeedyCell and data/model clean. It is one cell's CME alone, at the
# rate constants of reactions.csv held fixed, for 6 minutes: the full cell (run_cell, with
# the ODE and the minute-boundary rate updates) cannot call the vendored copy until
# SpeedyCell is ported (KIM-238).
#
# `both` (Julia 1.11.9, KIM-235's environment): loads LowPrecSSA at cb0abb6 by its PkgId
# (SpeedyCell's dependency, not a direct one of env/) and the vendored src/ssa/ files
# standalone into the module Main.SSA, without loading InferCell. For each precision arm
# it builds the model with each implementation's own `load_lm_export`, checks the two
# networks field by field, then runs one event loop, SpeedyCell's blocked SSA loop
# (CME/segment.jl at the pin), once on each implementation's functions, from the same
# Philox key. Every fired event's reaction index and the bits of its time are kept; the
# streams must be equal, and their SHA-256 digests, event counts and the counts at each
# minute are written. As an anchor outside this loop, LowPrecSSA's own runner
# (`simulate_threaded(BlockedMethod(48), …; ntraj = 1)`, whose trajectory 1 has the same
# key) must give the same event count and the same counts at each minute.
#
# `vendored` (Julia 1.10.5, InferCell's version): the vendored arm alone, compared with
# what `both` wrote. Exits 1 on any mismatch, in either mode.

using SHA, Printf, UUIDs

const MODE = get(ARGS, 1, "")
MODE in ("both", "vendored", "smoke") || error("the first argument must be both, vendored or smoke")
const OUT = abspath(get(ARGS, 2, ""))
isdir(OUT) || error("the output directory $OUT does not exist")

const ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
const SYN3A = get(ENV, "SYN3A_ENSEMBLE", "/fred/oz022/tkimpson/syn3a-ensemble")
const SYN3A_PIN = strip(read(joinpath(ROOT, "dev", "scripts", "m14_stack_spike", "SYN3A_PIN"), String))
const CME_DIR = joinpath(SYN3A, "data", "model", "cme")
const T_END = MODE == "smoke" ? 2.0 : 360.0     # seconds
const TOBS = MODE == "smoke" ? [1.0, 2.0] : collect(60.0:60.0:T_END)
const SEED = 1
const TRAJ = 0             # rng_key(SEED, 0): LowPrecSSA's key for trajectory 1 of a batch
const BLOCKSIZE = 48       # SpeedyCell's CME.DEFAULT_BLOCKSIZE at the pin
const ARMS = ((Float64, Float64), (Float32, Float32))
const LOWPREC = Base.PkgId(UUID("8b3e6f21-4c9a-4d17-b2e5-7a1f0c9d3e48"), "LowPrecSSA")
const REFERENCE = joinpath(OUT, "event_stream_both.csv")

function check_pin()
    head = readchomp(`git -C $SYN3A rev-parse HEAD`)
    head == SYN3A_PIN || error("syn3a-ensemble is at $head, not the pin $SYN3A_PIN")
    st = readchomp(`git -C $SYN3A status --porcelain -- code/SpeedyCell data/model`)
    isempty(st) || error("syn3a-ensemble's code/SpeedyCell or data/model is not clean:\n$st")
    return head
end

# The vendored files, standalone: Main.SSA, with no InferCell in the process.
include(joinpath(ROOT, "src", "ssa", "SSA.jl"))
isdefined(Main, :InferCell) && error("InferCell is loaded; this check must run without it")
# LowPrecSSA at top level, so that main() runs in a world that has its methods.
const LP = MODE == "both" ? Base.require(LOWPREC) : nothing

# One cell's state for implementation `L`, as SpeedyCell's CMECell builds it.
function setup(L, model, ::Type{Tprop}, ::Type{Tacc}) where {Tprop,Tacc}
    net = L.with_precision(Tprop, model.net)
    bptr, blist = L.affected_blocks(net, BLOCKSIZE)
    M = L.nreactions(net)
    return (; net, bptr, blist, X=L.OneRow(copy(model.x0)), A=L.OneRow(zeros(Tprop, M)),
            S=L.OneRow(zeros(Tacc, cld(M, BLOCKSIZE))))
end

# SpeedyCell's blocked SSA loop (`advance!` in CME/segment.jl at the pin), from t = 0 and
# counter 0, on the helpers passed in. It stops as LowPrecSSA's runners do: the first
# event after the last observation time is drawn and not fired. Returns the stream as
# (reaction index, bits of t) per fired event, and the counts at each observation time.
function run_events(propensity, block_sum, next_time, fire!, st, key, tobs, ::Type{Tacc}) where {Tacc}
    (; net, bptr, blist, X, A, S) = st
    B = Int32(BLOCKSIZE)
    stream = UInt64[]
    Y = zeros(Int32, length(X.v), length(tobs))
    t, ev, iobs = 0.0, UInt64(0), 1
    @inbounds begin
        M = length(net.kind)
        nb = size(S, 2)
        for j in 1:M
            A[1, j] = propensity(net, X, 1, j)
        end
        for b in 1:nb
            S[1, b] = block_sum(A, 1, b, B, M, Tacc)
        end
        while true
            a0 = zero(Tacc)
            for b in 1:nb
                a0 += S[1, b]
            end
            isfinite(a0) || error("non-finite total propensity at t = $t")
            t_next, u2 = next_time(t, a0, key, ev, 1.0)
            while iobs <= length(tobs) && tobs[iobs] < t_next
                Y[:, iobs] .= X.v
                iobs += 1
            end
            iobs > length(tobs) && break
            threshold = u2 * a0
            cum = zero(Tacc)
            base = zero(Tacc)
            bsel = 0
            for b in 1:nb
                s = S[1, b]
                if s > zero(Tacc)
                    bsel = b
                    base = cum
                    cum += s
                    cum > threshold && break
                end
            end
            cum = base
            jsel = 0
            for j in ((bsel - 1) * B + 1):min(bsel * B, M)
                a = Tacc(A[1, j])
                if a > zero(Tacc)
                    jsel = j
                    cum += a
                    cum > threshold && break
                end
            end
            fire!(X, A, net, 1, jsel)
            for p in bptr[jsel]:(bptr[jsel+1]-Int32(1))
                b = blist[p]
                S[1, b] = block_sum(A, 1, b, B, M, Tacc)
            end
            push!(stream, UInt64(jsel), reinterpret(UInt64, t_next))
            t = t_next
            ev += 1
        end
    end
    return (; nevents=ev, stream, Y, t_last=t)
end

function run_arm(L, model, Tprop, Tacc)
    st = setup(L, model, Tprop, Tacc)
    key = L.rng_key(SEED, TRAJ)
    secs = @elapsed r = run_events(L.propensity, L.block_sum, L.next_time, L.fire!, st, key, TOBS, Tacc)
    digest = bytes2hex(sha256(Vector{UInt8}(reinterpret(UInt8, r.stream))))
    counts_digest = bytes2hex(sha256(Vector{UInt8}(reinterpret(UInt8, vec(r.Y)))))
    return (; r..., digest, counts_digest, secs)
end

# The two implementations' types are distinct, so compare names, parameters and fields.
same_net(a, b) = nameof(typeof(a)) == nameof(typeof(b)) && typeof(a).parameters == typeof(b).parameters &&
                 fieldnames(typeof(a)) == fieldnames(typeof(b)) &&
                 all(getfield(a, f) == getfield(b, f) for f in fieldnames(typeof(a)))

row(impl, Tprop, Tacc, r) = join((impl, Tprop, Tacc, Int(r.nevents), string(reinterpret(UInt64, r.t_last); base=16),
                                  r.digest, r.counts_digest, @sprintf("%.1f", r.secs)), ',')
const HEADER = "impl,Tprop,Tacc,nevents,t_last_bits,digest_events_sha256,digest_counts_sha256,seconds"

function provenance(io, syn3a_head)
    println(io, "mode ", MODE, "  julia ", VERSION, "  host ", gethostname(), "  slurm_job ",
            get(ENV, "SLURM_JOB_ID", "none"))
    println(io, "cpu ", Sys.cpu_info()[1].model, "  threads ", Threads.nthreads())
    println(io, "infercell_git ", readchomp(`git -C $ROOT rev-parse HEAD`),
            isempty(readchomp(`git -C $ROOT status --porcelain -- src/ssa dev/scripts/ssa_vendor_check`)) ?
            " (src/ssa and dev/scripts/ssa_vendor_check clean)" : " (DIRTY)")
    println(io, "syn3a_ensemble_git ", syn3a_head, " (pin ", SYN3A_PIN, "; code/SpeedyCell and data/model clean)")
    println(io, "cme ", CME_DIR, "  t_end ", T_END, " s  tobs ", TOBS, "  key rng_key(", SEED, ", ", TRAJ,
            ")  blocksize ", BLOCKSIZE)
    println(io, "vendored ", pathof_ssa())
    println(io, "event digest: SHA-256 of the fired events' (reaction index, reinterpret(UInt64, t)) as " *
                "little-endian UInt64 pairs; counts digest: of the Int32 counts at each tobs, species-fastest")
end
pathof_ssa() = joinpath(ROOT, "src", "ssa", "SSA.jl")

function main_both(syn3a_head)
    path = pathof(LP)
    endswith(path, joinpath("LowPrecSSA", "0tUmM", "src", "LowPrecSSA.jl")) ||
        error("LowPrecSSA loaded from $path, not the pinned depot tree LowPrecSSA/0tUmM")
    V = Main.SSA
    mv, ml = V.load_lm_export(CME_DIR), LP.load_lm_export(CME_DIR)
    open(joinpath(OUT, "meta_both.txt"), "w") do io
        provenance(io, syn3a_head)
        println(io, "lowprecssa ", path)
    end
    ok = Ref(true)
    check(name, cond) = (println(cond ? "PASS " : "FAIL ", name); ok[] &= cond; cond)
    check("model: name, x0 and species equal", mv.name == ml.name && mv.x0 == ml.x0 && mv.species == ml.species)
    check("model: network equal field by field", same_net(mv.net, ml.net))
    rows = String[HEADER]
    for (Tprop, Tacc) in ARMS
        nv, nl = V.with_precision(Tprop, mv.net), LP.with_precision(Tprop, ml.net)
        check("$Tprop: with_precision networks equal", same_net(nv, nl))
        check("$Tprop: affected_blocks equal", V.affected_blocks(nv, BLOCKSIZE) == LP.affected_blocks(nl, BLOCKSIZE))
        rv = run_arm(V, mv, Tprop, Tacc)
        rl = run_arm(LP, ml, Tprop, Tacc)
        push!(rows, row("vendored", Tprop, Tacc, rv), row("lowprecssa", Tprop, Tacc, rl))
        if !check("($Tprop, $Tacc): event streams equal ($(Int(rv.nevents)) and $(Int(rl.nevents)) events)",
                  rv.stream == rl.stream)
            n = min(length(rv.stream), length(rl.stream))
            i = findfirst(k -> rv.stream[k] != rl.stream[k], 1:n)
            println("  first difference at event ", i === nothing ? n ÷ 2 : (i - 1) ÷ 2)
        end
        check("($Tprop, $Tacc): digests equal ($(rv.digest))", rv.digest == rl.digest)
        check("($Tprop, $Tacc): counts at each minute equal", rv.Y == rl.Y)
        # The anchor: LowPrecSSA's own runner, trajectory 1 of a one-trajectory batch.
        Y, nev = LP.simulate_threaded(LP.BlockedMethod(BLOCKSIZE), ml; ntraj=1, tobs=TOBS, seed=SEED, Tprop, Tacc,
                                      ntasks=1)
        check("($Tprop, $Tacc): LowPrecSSA's simulate_threaded gives $(Int(nev[1])) events", nev[1] == rv.nevents)
        check("($Tprop, $Tacc): LowPrecSSA's simulate_threaded counts at each minute equal", Y[1, :, :] == rv.Y)
        @printf("(%s, %s): %d events, %.1f s vendored, %.1f s LowPrecSSA\n", Tprop, Tacc, rv.nevents, rv.secs, rl.secs)
    end
    write(REFERENCE, join(rows, '\n') * '\n')
    return ok[]
end

function main_vendored(syn3a_head)
    V = Main.SSA
    m = V.load_lm_export(CME_DIR)
    open(joinpath(OUT, MODE == "smoke" ? "meta_smoke.txt" : "meta_vendored.txt"), "w") do io
        provenance(io, syn3a_head)
    end
    ref = MODE == "smoke" ? nothing :
          Dict((f[1], f[2], f[3]) => f for f in (split(l, ',') for l in readlines(REFERENCE)[2:end]))
    ok = true
    rows = String[HEADER]
    for (Tprop, Tacc) in ARMS
        r = run_arm(V, m, Tprop, Tacc)
        line = row("vendored", Tprop, Tacc, r)
        push!(rows, line)
        println(line)
        ref === nothing && continue
        for impl in ("vendored", "lowprecssa")
            f = ref[(impl, string(Tprop), string(Tacc))]
            same = (f[4], f[5], f[6], f[7]) == Tuple(split(line, ',')[4:7])
            println(same ? "PASS " : "FAIL ", "($Tprop, $Tacc) on Julia $VERSION: events, last time and digests ",
                    same ? "equal" : "differ from", " the $impl arm on 1.11.9")
            ok &= same
        end
    end
    write(joinpath(OUT, "event_stream_$(MODE)_julia$(VERSION).csv"), join(rows, '\n') * '\n')
    return ok
end

function main()
    syn3a_head = check_pin()
    println("syn3a-ensemble at ", syn3a_head, " (the pin), code/SpeedyCell and data/model clean")
    ok = MODE == "both" ? main_both(syn3a_head) : main_vendored(syn3a_head)
    println(ok ? "ALL PASS" : "SOME CHECKS FAILED")
    exit(ok ? 0 : 1)
end

main()

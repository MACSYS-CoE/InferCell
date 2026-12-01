# KIM-235: do SpeedyCell's digests at the pin reproduce in the combined environment?
#
# Runs, in one process:
#   - the golden run of SpeedyCell's own test (test/early_stop.jl): run_cell(m, 2; seed=1,
#     minutes=6) must give 5,168,483 events and digest 0x4eec80217dcaa9cb;
#   - KIM-56's six cells: run_cell(m, p; seed=1, minutes=181, ode_failure=:record) for
#     p in 1:6, published path (params=nothing), each compared in code with
#     fullcell_params_kim56/results/check.csv (digest_published and nevents).
#
# LOAD picks what is in the process before SpeedyCell:
#   infercell  `using InferCell` first, so the extensions its dependencies trigger in
#              the SciML packages are loaded (the combined state). If InferCell does
#              not load, the error is printed and each of its direct dependencies is
#              loaded instead, by its PkgId; the log says so.
#   none       SpeedyCell alone, in the same environment.
# OUT is the output directory (digests.csv, meta.txt). Exits non-zero on any mismatch.

using UUIDs, TOML, Printf, Dates, InteractiveUtils

const COPY = "/fred/oz022/tkimpson/infercell-kim235-2026-12-01/InferCell"
const KIM56 = joinpath(@__DIR__, "..", "fullcell_params_kim56", "results", "check.csv")
const GOLDEN = (procid=2, minutes=6, nevents=5168483, digest=0x4eec80217dcaa9cb)
const LOAD = get(ENV, "LOAD", "")
LOAD in ("infercell", "none") || error("LOAD must be infercell or none")

loaded_as = "none"
if LOAD == "infercell"
    try
        @eval using InferCell
        global loaded_as = "InferCell"
    catch e
        println("InferCell DID NOT LOAD:")
        showerror(stdout, e)
        println()
        deps = TOML.parsefile(joinpath(COPY, "Project.toml"))["deps"]
        failed = String[]
        for (name, uuid) in sort(collect(deps))
            try
                Base.require(Base.PkgId(UUID(uuid), name))
            catch e2
                push!(failed, name)
                println("dependency $name did not load: ", first(sprint(showerror, e2), 400))
            end
        end
        global loaded_as = "InferCell's direct dependencies" * (isempty(failed) ? "" : " except " * join(failed, ", "))
    end
end
import SpeedyCell
using SpeedyCell.Cell

function loaded_report(io)
    println(io, "loaded before SpeedyCell: ", loaded_as)
    mods = collect(values(Base.loaded_modules))
    println(io, "modules loaded: ", length(mods))
    for n in ("SciMLBase", "DiffEqBase", "OrdinaryDiffEqCore", "OrdinaryDiffEqBDF", "LinearSolve", "ForwardDiff",
              "SparseArrays", "LowPrecSSA", "EnzymeCore", "Enzyme", "LLVM", "Turing", "InferCell", "SpeedyCell")
        i = findfirst(m -> nameof(m) == Symbol(n), mods)
        println(io, "  ", rpad(n, 20), i === nothing ? "not loaded" : string(pkgversion(mods[i])))
    end
    exts = sort([string(nameof(m)) for m in mods if endswith(string(nameof(m)), "Ext")])
    println(io, "extensions loaded (", length(exts), "): ", join(exts, " "))
end

function provenance(io)
    println(io, "date ", now(), "  host ", gethostname(), "  slurm_job ", get(ENV, "SLURM_JOB_ID", "none"))
    println(io, "infercell_git ", readchomp(`git -C $(@__DIR__) rev-parse HEAD`))
    println(io, "copy ", readchomp(joinpath(COPY, ".kim235_source")))
    println(io, "speedycell_path ", pathof(SpeedyCell))
    println(io, "active_project ", Base.active_project())
    versioninfo(io)
    loaded_report(io)
end

function kim56_reference()
    lines = readlines(KIM56)
    h = split(lines[1], ',')
    ip, idg, ine = findfirst(==("procid"), h), findfirst(==("digest_published"), h), findfirst(==("nevents"), h)
    ref = Dict(parse(Int, f[ip]) => (digest=parse(UInt64, f[idg]; base=16), nevents=parse(Int, f[ine]))
               for f in (split(l, ',') for l in lines[2:end]))
    sort(collect(keys(ref))) == 1:6 || error("$KIM56 should hold procids 1 to 6")
    ref
end

function main()
    out = get(ENV, "OUT", "")
    isempty(out) && error("set OUT")
    mkpath(out)
    open(provenance, joinpath(out, "meta.txt"), "w")
    provenance(stdout)
    ref = kim56_reference()
    m = CellModel()
    rows = String[]
    ok = true
    t = time()
    r = run_cell(m, GOLDEN.procid; seed=1, minutes=GOLDEN.minutes)
    d = output_digest(r)
    good = d == GOLDEN.digest && r.nevents == GOLDEN.nevents
    ok &= good
    @printf("golden: procid %d, %d min: digest %016x (want %016x), events %d (want %d): %s  (%.0f s)\n",
            GOLDEN.procid, GOLDEN.minutes, d, GOLDEN.digest, r.nevents, GOLDEN.nevents,
            good ? "same" : "DIFFERENT", time() - t)
    push!(rows, @sprintf("golden,%d,%d,%016x,%016x,%d,%d,%s", GOLDEN.procid, GOLDEN.minutes, d, GOLDEN.digest,
                         r.nevents, GOLDEN.nevents, good))
    flush(stdout)
    for p in sort(collect(keys(ref)))
        t = time()
        r = run_cell(m, p; seed=1, minutes=181, ode_failure=:record)
        d = output_digest(r)
        good = d == ref[p].digest && r.nevents == ref[p].nevents
        ok &= good
        @printf("kim56: procid %d, 181 min: digest %016x (want %016x), events %d (want %d), failure %s: %s  (%.0f s)\n",
                p, d, ref[p].digest, r.nevents, ref[p].nevents, something(r.failure, "none"),
                good ? "same" : "DIFFERENT", time() - t)
        push!(rows, @sprintf("kim56,%d,181,%016x,%016x,%d,%d,%s", p, d, ref[p].digest, r.nevents, ref[p].nevents, good))
        flush(stdout)
    end
    open(joinpath(out, "digests.csv"), "w") do io
        println(io, "run,procid,minutes,digest,digest_ref,nevents,nevents_ref,same")
        foreach(l -> println(io, l), rows)
    end
    println("load=", LOAD, " (", loaded_as, "): ", count(endswith(",true"), rows), " of ", length(rows), " runs same")
    println(ok ? "DIGESTS REPRODUCE" : "DIGESTS DIFFER")
    ok || exit(1)
end

main()

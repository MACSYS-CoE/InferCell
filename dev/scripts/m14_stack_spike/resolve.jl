# KIM-235: resolves one Julia 1.11 environment that holds InferCell (the patched copy
# made by make_copy.sh, developed by path) and SpeedyCell at the pin (by path, as in
# KIM-56), holding the versions of KIM-56's Manifest for SpeedyCell's dependencies.
# Run on the login node (it needs the network the first time) with Julia 1.11.9 and
# the depot stack of spike.slurm, after make_copy.sh:
#
#   D=/fred/oz022/tkimpson/infercell-kim235-2026-12-01/depot
#   JULIA_DEPOT_PATH=$D:/fred/oz022/tkimpson/infercell-kim183-2026-11-26/depot:/fred/oz022/tkimpson/julia_depot \
#     /fred/oz022/tkimpson/julia-1.11.9/bin/julia dev/scripts/m14_stack_spike/resolve.jl > <a log outside the tree>
#
# The run of record wrote results/resolve.txt this way. It needs the General registry
# in the spike depot ($D/registries, tree 1664958, added on 2026-12-01 by
# `JULIA_DEPOT_PATH=$D /fred/oz022/tkimpson/julia-1.11.9/bin/julia -e 'using Pkg; Pkg.Registry.add("General")'`): the shared
# depot's snapshot of 2026-11-15 has no Enzyme that accepts LLVM 10, so every resolve
# fails on it. A registry added later than 2026-12-01 may resolve to newer versions of
# the packages outside the pin.
#
# Every resolve starts from KIM-56's Project and Manifest and uses Pkg.PRESERVE_ALL, so
# a package already in the pin's Manifest keeps its version unless it is named in
# FREE. It does, in order:
#   1. probes, each in a temporary environment, that show which changes are needed:
#      the copy's compat with nothing freed; then the final setting with one widened
#      bound put back as it was (each must fail for that bound to count as needed);
#      then the copy without SciMLSensitivity, with nothing freed;
#   2. the environment of record, written to env/: FREE added, the copy developed,
#      then what Pkg.test's sandbox puts on the load path besides InferCell: its
#      direct dependencies and its test target (the suite runs test/runtests.jl in
#      env/ directly), each one already in the Manifest held at its version;
#   3. the diff of env/Manifest.toml against the pin's, written to
#      results/manifest_diff.txt.
# The registry is not updated (Pkg.UPDATED_REGISTRY_THIS_SESSION). Pkg reads every
# General registry the depot stack holds; the reachable ones and their tree hashes are
# printed first.

using Pkg, TOML

const HERE = @__DIR__
const PIN_ENV = joinpath(HERE, "..", "fullcell_params_kim56")
const ENV_DIR = joinpath(HERE, "env")
const COPY = "/fred/oz022/tkimpson/infercell-kim235-2026-12-01/InferCell"
# The pin's packages that must move. Enzyme (needed by SciMLSensitivity 7) accepts
# LLVM 10 only from 0.13.221, which needs LLVM >= 10.4.3 and a newer EnzymeCore than
# the pin's; LLVMExtra_jll moves with LLVM. Enzyme itself is not in the pin.
const FREE = ["LLVM", "LLVMExtra_jll", "EnzymeCore", "Enzyme"]
# compat.patch's four bounds, as the copy has them, and as InferCell has them.
const WIDENED = [("SciMLBase", "2, 3", "2"), ("ForwardDiff", "0.10, 1", "0.10"),
                 ("OrdinaryDiffEq", "6, 7", "6"), ("Turing", "0.39 - 0.49", "0.39")]
# More Turing probes, for the lowest minor that resolves: the pin's StatsFuns allows
# Turing >= 0.46.1 only.
const TURING_EXTRA = ["0.39 - 0.45", "0.46", "0.47"]

VERSION == v"1.11.9" || error("run resolve.jl with Julia 1.11.9, not $VERSION")
Pkg.UPDATED_REGISTRY_THIS_SESSION[] = true
ENV["JULIA_PKG_PRECOMPILE_AUTO"] = "0"

manifest_versions(path) = Dict(k => get(v[1], "version", get(v[1], "path", "stdlib"))
                               for (k, v) in TOML.parsefile(path)["deps"])

function fresh_env(dir)
    mkpath(dir)
    for f in ("Project.toml", "Manifest.toml")
        cp(joinpath(PIN_ENV, f), joinpath(dir, f); force=true)
    end
    dir
end

# A stand-in for the copy with a different Project.toml. Pkg.develop reads only the
# Project to resolve; src is linked so it is still a package.
function variant(dir, edit)
    mkpath(dir)
    p = TOML.parsefile(joinpath(COPY, "Project.toml"))
    edit(p)
    open(io -> TOML.print(io, p; sorted=true), joinpath(dir, "Project.toml"), "w")
    islink(joinpath(dir, "src")) || symlink(joinpath(COPY, "src"), joinpath(dir, "src"))
    dir
end

function try_resolve(label, pkgdir; free=FREE)
    env = fresh_env(mktempdir())
    Pkg.activate(env; io=devnull)
    err = nothing
    try
        isempty(free) || Pkg.add([PackageSpec(name=n) for n in free]; preserve=PRESERVE_ALL, io=devnull)
        Pkg.develop(path=pkgdir; preserve=PRESERVE_ALL, io=devnull)
    catch e
        err = sprint(showerror, e)
    end
    println("\n## probe: ", label)
    if err === nothing
        pin, new = manifest_versions(joinpath(PIN_ENV, "Manifest.toml")), manifest_versions(joinpath(env, "Manifest.toml"))
        moved = sort([k for k in keys(pin) if get(new, k, nothing) != pin[k]])
        println("RESOLVES; Turing ", get(new, "Turing", "-"), "; pin packages moved: ",
                isempty(moved) ? "none" : join(("$k $(pin[k]) => $(get(new, k, "dropped"))" for k in moved), ", "))
    else
        println("FAILS:")
        println(err)
    end
    err === nothing
end

function registries()
    for r in Pkg.Registry.reachable_registries()
        println("registry ", r.path, "  tree ", something(r.tree_info, "unknown"))
    end
end

function probes()
    tmp = mktempdir()
    try_resolve("the copy's compat (compat.patch), nothing freed", COPY; free=String[])
    for (name, widened, old) in WIDENED
        try_resolve("final setting, but $name = \"$old\" as in InferCell (needed if this fails)",
                    variant(joinpath(tmp, name), p -> p["compat"][name] = old))
    end
    for b in TURING_EXTRA
        try_resolve("final setting, but Turing = \"$b\"",
                    variant(joinpath(tmp, "Turing_" * b), p -> p["compat"]["Turing"] = b))
    end
    try_resolve("the copy without SciMLSensitivity (a source change, not made), nothing freed",
                variant(joinpath(tmp, "noSciMLSensitivity"),
                        p -> (delete!(p["deps"], "SciMLSensitivity"); delete!(p["compat"], "SciMLSensitivity")));
                free=String[])
end

function environment_of_record()
    fresh_env(ENV_DIR)
    Pkg.activate(ENV_DIR)
    Pkg.add([PackageSpec(name=n) for n in FREE]; preserve=PRESERVE_ALL)
    Pkg.develop(path=COPY; preserve=PRESERVE_ALL)
    have = manifest_versions(joinpath(ENV_DIR, "Manifest.toml"))
    proj = TOML.parsefile(joinpath(COPY, "Project.toml"))
    test_deps = sort(unique(vcat(collect(keys(proj["deps"])), proj["targets"]["test"])))
    specs = [haskey(have, n) && have[n] != "stdlib" ? PackageSpec(name=n, version=VersionNumber(have[n])) :
             PackageSpec(name=n) for n in test_deps]
    Pkg.add(specs; preserve=PRESERVE_ALL)
    Pkg.instantiate()
end

function diff_against_pin(io)
    pin = manifest_versions(joinpath(PIN_ENV, "Manifest.toml"))
    new = manifest_versions(joinpath(ENV_DIR, "Manifest.toml"))
    println(io, "KIM-56 pin Manifest: ", length(pin), " packages; env/Manifest.toml: ", length(new))
    moved = sort([k for k in keys(pin) if get(new, k, nothing) != pin[k]])
    println(io, "pin packages whose version differs: ", length(moved))
    for k in moved
        println(io, "  ", k, " ", pin[k], " => ", get(new, k, "dropped"))
    end
    ic = manifest_versions(joinpath(HERE, "..", "..", "..", "Manifest.toml"))
    println(io, "\nInferCell's direct dependencies and others of note: root Manifest (Julia 1.10) => env/")
    deps = sort(collect(keys(TOML.parsefile(joinpath(COPY, "Project.toml"))["deps"])))
    for k in vcat(deps, ["DynamicPPL", "AdvancedHMC", "Bijectors", "DiffEqBase", "LinearSolve",
                         "OrdinaryDiffEqCore", "Optim", "Enzyme", "Zygote", "ReverseDiff"])
        println(io, "  ", rpad(k, 20), rpad(get(ic, k, "-"), 12), " => ", get(new, k, "-"))
    end
    reg = [k for k in keys(ic) if ic[k] != "stdlib" && !(k in ("InferCell",))]
    println(io, "root Manifest: ", length(ic), " packages, ", length(reg), " with a version. Of those, in env/: ",
            count(k -> get(new, k, nothing) == ic[k], reg), " at the same version, ",
            count(k -> haskey(new, k) && new[k] != ic[k], reg), " at another, ",
            count(k -> !haskey(new, k), reg), " absent")
end

function main()
    isfile(joinpath(COPY, ".kim235_source")) || error("run make_copy.sh first")
    println("copy: ", COPY, " (", readchomp(joinpath(COPY, ".kim235_source")), ")")
    registries()
    probes()
    environment_of_record()
    println("\n## environment of record (env/)")
    diff_against_pin(stdout)
    mkpath(joinpath(HERE, "results"))
    open(diff_against_pin, joinpath(HERE, "results", "manifest_diff.txt"), "w")
end

main()

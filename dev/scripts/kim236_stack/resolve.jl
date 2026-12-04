# KIM-236 item 2: resolve the root Manifest on Julia 1.11.9 at KIM-235's versions.
#
# Seeds the root Manifest.toml with the spike's (dev/scripts/m14_stack_spike/env/,
# which held SpeedyCell at the pin and InferCell with the four widened bounds), less
# the two path entries (InferCell itself and SpeedyCell), then `Pkg.resolve()`. With
# a Manifest present, resolve keeps each package's version unless the Project's
# compat forbids it, and drops what the root Project does not need. Then it diffs
# the version of every package the two Manifests share and writes the diff.
#
# Run on the login node (it may download), from the root of the worktree, after
# Project.toml's compat is set:
#
#   JULIA_DEPOT_PATH=/fred/oz022/tkimpson/infercell-depot-1.11:/fred/oz022/tkimpson/julia_depot \
#   JULIA_PKG_PRECOMPILE_AUTO=0 /fred/oz022/tkimpson/julia-1.11.9/bin/julia --startup-file=no \
#     dev/scripts/kim236_stack/resolve.jl > dev/scripts/kim236_stack/results/resolve.txt
#
# The diff goes to dev/scripts/kim236_stack/results/manifest_diff.txt.
#
# One step of two. Its committed outputs (results/resolve.txt, results/manifest_diff.txt)
# describe the Manifest at e26d290, with SciMLSensitivity. drop_sensitivity.jl then made
# the Manifest committed since 64766ab, so to rebuild that, run this script and then
# that one. Run alone at a later commit, this script would undo the second step.

using Pkg
using TOML

const ROOT = pwd()
const SPIKE = joinpath(ROOT, "dev/scripts/m14_stack_spike/env/Manifest.toml")
const DROP = ("InferCell", "SpeedyCell")
const OUT = joinpath(ROOT, "dev/scripts/kim236_stack/results")

isfile(joinpath(ROOT, "Project.toml")) && isfile(SPIKE) ||
    error("run from the worktree root; $SPIKE must exist")
VERSION == v"1.11.9" || error("Julia 1.11.9 is required, not $VERSION")

versions(m) = Dict(name => get(only(e), "version", "stdlib")
                   for (name, e) in m["deps"] if !(name in DROP))

function main()
    spike = TOML.parsefile(SPIKE)
    seed = deepcopy(spike)
    for d in DROP
        delete!(seed["deps"], d)
    end
    for (_, es) in seed["deps"], e in es
        haskey(e, "deps") && e["deps"] isa Vector &&
            (e["deps"] = filter(!in(DROP), e["deps"]))
        haskey(e, "deps") && e["deps"] isa Dict && foreach(d -> delete!(e["deps"], d), DROP)
    end
    delete!(seed, "project_hash")
    open(io -> TOML.print(io, seed; sorted = true), joinpath(ROOT, "Manifest.toml"), "w")
    println("seeded Manifest.toml from $SPIKE (", length(seed["deps"]), " entries)")

    Pkg.activate(ROOT)
    Pkg.resolve()
    Pkg.status()

    root = TOML.parsefile(joinpath(ROOT, "Manifest.toml"))
    a, b = versions(spike), versions(root)
    shared = sort!(collect(intersect(keys(a), keys(b))))
    moved = [(n, a[n], b[n]) for n in shared if a[n] != b[n]]
    only_root = sort!(collect(setdiff(keys(b), keys(a))))
    mkpath(OUT)
    open(joinpath(OUT, "manifest_diff.txt"), "w") do io
        println(io, "# root Manifest (julia ", root["julia_version"], ") against the spike's ",
                "env/Manifest.toml: ", length(shared), " packages shared, ",
                length(moved), " at a different version")
        foreach(m -> println(io, "moved\t", m[1], "\t", m[2], "\t", m[3]), moved)
        foreach(n -> println(io, "root_only\t", n, "\t", b[n]), only_root)
        println(io, "spike_only\t", length(setdiff(keys(a), keys(b))),
                " packages (SpeedyCell's and the spike's extra direct deps)")
    end
    print(read(joinpath(OUT, "manifest_diff.txt"), String))
end

main()

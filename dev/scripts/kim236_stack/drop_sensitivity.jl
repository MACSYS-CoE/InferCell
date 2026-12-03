# KIM-236 item 6: drop SciMLSensitivity from the root environment, then hold the pin.
#
# SciMLSensitivity 7 needs Enzyme, and Enzyme needed LLVM, LLVMExtra_jll and EnzymeCore
# freed from the pin's versions (KIM-235's note, §1). With it gone, this script puts
# every package the root Manifest shares with the pin's (KIM-56's
# dev/scripts/fullcell_params_kim56/Manifest.toml) back at the pin's version: each one
# that moved is added at that exact version, then removed from the Project again, which
# leaves it in the Manifest as an indirect dependency at that version. Then it diffs the
# two Manifests and writes the diff.
#
# Run on the login node (it may download), from the root of the worktree, after the
# source no longer imports SciMLSensitivity:
#
#   JULIA_DEPOT_PATH=/fred/oz022/tkimpson/infercell-depot-1.11:/fred/oz022/tkimpson/julia_depot \
#   JULIA_PKG_PRECOMPILE_AUTO=0 /fred/oz022/tkimpson/julia-1.11.9/bin/julia --startup-file=no \
#     dev/scripts/kim236_stack/drop_sensitivity.jl > dev/scripts/kim236_stack/results/drop_sensitivity.txt
#
# The diff goes to dev/scripts/kim236_stack/results/pin_diff.txt.
#
# The second step of two, after resolve.jl; its outputs describe the Manifest at 64766ab.

using Pkg
using TOML

const ROOT = pwd()
const PIN = joinpath(ROOT, "dev/scripts/fullcell_params_kim56/Manifest.toml")
const OUT = joinpath(ROOT, "dev/scripts/kim236_stack/results")

isfile(joinpath(ROOT, "Project.toml")) && isfile(PIN) ||
    error("run from the worktree root; $PIN must exist")
VERSION == v"1.11.9" || error("Julia 1.11.9 is required, not $VERSION")

versions(path) = Dict(name => get(only(e), "version", "stdlib")
                      for (name, e) in TOML.parsefile(path)["deps"])

function moved_from_pin()
    pin, root = versions(PIN), versions(joinpath(ROOT, "Manifest.toml"))
    shared = sort!(collect(intersect(keys(pin), keys(root))))
    return pin, root, shared, [n for n in shared if pin[n] != root[n]]
end

function main()
    Pkg.activate(ROOT)
    direct = keys(TOML.parsefile(joinpath(ROOT, "Project.toml"))["deps"])
    "SciMLSensitivity" in direct && Pkg.rm("SciMLSensitivity")

    pin, root, _, moved = moved_from_pin()
    println("after the removal, moved from the pin: ",
            isempty(moved) ? "none" : join(("$n $(root[n]) (pin $(pin[n]))" for n in moved), ", "))
    if !isempty(moved)
        any(in(direct), moved) && error("a moved package is a direct dependency: $moved")
        # The pin's version without its build suffix: `0.0.52+0` → `0.0.52`.
        Pkg.add([PackageSpec(name = n, version = VersionNumber(split(pin[n], '+')[1]))
                 for n in moved]; preserve = Pkg.PRESERVE_ALL)
        Pkg.rm(moved)
    end
    Pkg.resolve()
    Pkg.status()

    pin, root, shared, moved = moved_from_pin()
    mkpath(OUT)
    open(joinpath(OUT, "pin_diff.txt"), "w") do io
        println(io, "# root Manifest (julia ", TOML.parsefile(joinpath(ROOT, "Manifest.toml"))["julia_version"],
                ") against the pin's (", relpath(PIN, ROOT), "): ", length(pin), " pin packages, ",
                length(shared), " shared, ", length(moved), " at a different version")
        for n in moved
            println(io, "moved\t", n, "\t", pin[n], "\t", root[n])
        end
        println(io, "pin_only\t", join(sort!(collect(setdiff(keys(pin), keys(root)))), ", "))
        println(io, "root_only\t", length(setdiff(keys(root), keys(pin))), " packages")
    end
    println(read(joinpath(OUT, "pin_diff.txt"), String))
    isempty(moved) || error("the pin does not hold: $moved")
end

main()

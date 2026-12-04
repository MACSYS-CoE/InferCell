# KIM-236: count each test file's assertions on whichever stack runs it, so two
# stacks' suite totals can be reconciled file by file. Loads the suite's helper
# files as runtests.jl does, then runs each named test file in its own top-level
# testset and prints one line per file: passes, fails, errors. Asserts nothing.
#
#   julia --project=<tree> dev/scripts/kim236_stack/count_tests.jl test_a.jl test_b.jl …
using Test, InferCell, JumpProcesses, Random

const TESTDIR = joinpath(pkgdir(InferCell), "test")
for f in unique(m.captures[1] for m in eachmatch(r"include\(\"([a-z_0-9]+\.jl)\"\)",
                                                 read(joinpath(TESTDIR, "runtests.jl"), String)))
    startswith(f, "test_") || include(joinpath(TESTDIR, f))
end

function tally(ts)
    p, fl, e = ts.n_passed, 0, 0
    for r in ts.results
        if r isa Test.DefaultTestSet
            p, fl, e = (p, fl, e) .+ tally(r)
        elseif r isa Test.Fail
            fl += 1
        elseif r isa Test.Error
            e += 1
        end
    end
    return (p, fl, e)
end

# Each file's tests go into a testset pushed by hand, so a failure is counted, not thrown.
function run_file(f)
    ts = Test.DefaultTestSet(f)
    Test.push_testset(ts)
    try
        include(joinpath(TESTDIR, f))
    catch err
        println("count\t", f, "\tthrew outside a testset: ", sprint(showerror, err))
    finally
        Test.pop_testset()
    end
    return tally(ts)
end

counts = [(f, run_file(f)) for f in ARGS]
for (f, (p, fl, e)) in counts
    println("count\t", f, "\tpass ", p, "\tfail ", fl, "\terror ", e)
end

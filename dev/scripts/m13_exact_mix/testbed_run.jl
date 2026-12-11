# KIM-286: the three gated steps that test the translation part of k_chg's joint move,
# and their reading rule (frozen in spec/prereg/kim-286.md, tag prereg/kim-286).
#
#   julia --project dev/scripts/m13_exact_mix/testbed_run.jl pairs <outdir> <arm> <first> <count> [seed0]
#   julia --project dev/scripts/m13_exact_mix/testbed_run.jl chains <outdir> <arm> <first> <count> [L] [seed0]
#   julia --project dev/scripts/m13_exact_mix/testbed_run.jl read <rundir> <step> [lost...]
#
# The test bed is testbed_size.jl's `testbed_setup(0.03, 4)`. `arm` is `sabotage_tl`
# (the planted error, `_sabotage_tl_move!`) or `joint_only` (the real move).
# - `pairs`: PAIR_PROPOSALS steps of k_chg's move alone from each of `count` Geweke
#   states, with `pair_stats` before and after, one row per state in
#   pairs_<first>.tsv. State i is seeded seed0 + i in both arms, and both moves draw
#   the same numbers in the same order, so the arms share states and proposals.
# - `chains`: geweke_joint.jl's chains on this bed.
# - `read`: step 1 is the planted error's pairs, step 2 its chains, step 3 the real
#   move's chains and pairs. They are read from <rundir>/{pairs,chains}_<arm>/. A
#   missing unit is an error unless it is declared lost, as `pairs_<arm>:<i>` or
#   `chains_<arm>:<i>`. Step 3 reads all four and prints the verdict of the whole rule.
# The log of a `pairs` job holds no statistic and no acceptance, so it can be read at
# any time.

include(joinpath(@__DIR__, "testbed_size.jl"))

const BED_SCALE, BED_WINDOWS = 0.03, 4
const BED = "scaled-down M13 with k_chg centred at $BED_SCALE of D14, $BED_WINDOWS windows"
bed_setup() = testbed_setup(BED_SCALE, BED_WINDOWS)
const ARMS = ("sabotage_tl", "joint_only")
const NSTATES, NCHAINS, CHAIN_STEPS = 400, 64, 40
const MAX_LOST = Dict("pairs" => 4, "chains" => 2)
const PAIR_RUN_SEED, CHAIN_RUN_SEED = 286_200_000, 286_500_000
const PAIR_NAMES = ("z", "z²", "l", "z·l")

function run_pairs(outdir, arm, first_, count_, seed0 = string(PAIR_RUN_SEED))
    arm in ARMS || error("arm must be one of $ARMS, not $arm")
    first_, count_, seed0 = parse.(Int, (first_, count_, seed0))
    mkpath(outdir)
    g = bed_setup()
    open(joinpath(outdir, "pairs_$(lpad(first_, 4, '0')).tsv"), "w") do io
        println(io, "arm\tseed0\ti\tb1\tb2\tb3\tb4\ta1\ta2\ta3\ta4\taccepted")
        for i in first_:(first_ + count_ - 1)
            t0 = time()
            gl, s, mv = geweke_state(Xoshiro(seed0 + i), g)
            μ, sd = params(gl.cme_priors[mv.k])
            labels = first(s.bases).events.labels
            tl = _tl_channels(gl, mv, labels)
            before = pair_stats(s, mv, tl, μ, sd)
            acc = arm == "joint_only" ?
                joint_rate_move!(s, gl, mv; threads = false, proposals = PAIR_PROPOSALS) :
                _sabotage_tl_move!(s, gl, mv,
                                   InferCell.block2_reactions(gl.models, labels, gl.tmap, :k_chg);
                                   proposals = PAIR_PROPOSALS)
            println(io, join((arm, seed0, i, before..., pair_stats(s, mv, tl, μ, sd)..., acc), '\t'))
            flush(io)
            println("state $i ($arm): ", round(time() - t0; digits = 1), " s")
            flush(stdout)
        end
    end
end

# The units in `ids`, checked against 1:n: no duplicate or stray, and every missing one
# declared lost, at most MAX_LOST of them.
function check_units(kind, arm, ids, n, lost)
    declared = sort([parse(Int, split(x, ':')[2]) for x in lost if startswith(x, "$(kind)_$arm:")])
    allunique(ids) || error("$kind of $arm: a unit appears twice")
    missing_ = setdiff(1:n, ids)
    (issubset(ids, 1:n) && missing_ == declared) ||
        error("$kind of $arm: not 1 to $n; missing $missing_, declared lost $declared")
    length(declared) <= MAX_LOST[kind] ||
        error("STOP: $(length(declared)) $kind of $arm lost, more than $(MAX_LOST[kind])")
    println("$kind of $arm: $(length(ids)) of $n; lost: ", isempty(declared) ? "none" : declared)
end

# Every |z| ≤ 3? A z that is not a number is neither a pass nor a fail.
function all_within(z)
    all(isfinite, z) || error("a z is not finite: $z")
    return all(abs.(z) .<= GEWEKE_ZMAX)
end

function pair_rows(rundir, arm)
    dir = joinpath(rundir, "pairs_$arm")
    rows = [split(l, '\t') for f in readdir(dir; join = true) if endswith(f, ".tsv")
            for l in readlines(f)[2:end]]
    all(r -> r[1] == arm && r[2] == string(PAIR_RUN_SEED), rows) ||
        error("$dir holds rows of another arm or seed")
    return Dict(parse(Int, r[3]) => parse.(Float64, r[4:12]) for r in rows), parse.(Int, getindex.(rows, 3))
end

# z = mean(after − before) / SE for pair_stats' four statistics.
function read_pairs(rundir, arm, lost)
    rows, ids = pair_rows(rundir, arm)
    check_units("pairs", arm, ids, NSTATES, lost)
    D = reduce(vcat, (permutedims(r[5:8] .- r[1:4]) for r in values(rows)))
    n = size(D, 1)
    z = [mean(D[:, k]) / (std(D[:, k]) / sqrt(n)) for k in 1:4]
    println("\nBefore/after check ($arm), $BED: $n states × $PAIR_PROPOSALS proposals, state i seeded ",
            "$PAIR_RUN_SEED + i; accepted ", round(Int, sum(r[9] for r in values(rows))), " / ",
            n * PAIR_PROPOSALS)
    println("| statistic | mean(after − before) | SE | z |\n|---|---|---|---|")
    for k in 1:4
        @printf("| %s | %+.4f | %.4f | %+.2f |\n", PAIR_NAMES[k], mean(D[:, k]), std(D[:, k]) / sqrt(n), z[k])
    end
    pass = all_within(z)
    println("max |z| = ", round(maximum(abs, z); digits = 2), " over 4 tests: ", pass ? "PASS" : "FAIL", "\n")
    return pass
end

function read_chains(rundir, arm, lost)
    dir = joinpath(rundir, "chains_$arm")
    xs = [deserialize(f) for f in readdir(dir; join = true) if endswith(f, ".jls")]
    check_units("chains", arm, [x.i for x in xs], NCHAINS, lost)
    all(x -> x.L == CHAIN_STEPS && x.seed0 == CHAIN_RUN_SEED, xs) ||
        error("$dir holds chains of another length or seed")
    z = merge_chains(dir, arm; setup = bed_setup, bed = BED)
    println()
    return all_within(z)
end

function read_step(rundir, step, lost...)
    all(x -> occursin(r"^(pairs|chains)_(sabotage_tl|joint_only):\d+$", x), lost) ||
        error("a lost unit is written pairs_<arm>:<i> or chains_<arm>:<i>, not $lost")
    sab, real = ARMS
    if step == "1"
        println("STEP 1: ", read_pairs(rundir, sab, lost) ? "STOP, the planted error passes" :
                            "go on, the planted error fails")
    elseif step == "2"
        println("STEP 2: ", read_chains(rundir, sab, lost) ? "STOP, the planted error passes" :
                            "go on, the planted error fails")
    elseif step == "3"
        a, b = first(pair_rows(rundir, sab)), first(pair_rows(rundir, real))
        all(a[i][1:4] == b[i][1:4] for i in intersect(keys(a), keys(b))) ||
            error("STOP: the two arms' states differ before the move")
        sab_pass = [read_pairs(rundir, sab, lost), read_chains(rundir, sab, lost)]
        real_pass = [read_pairs(rundir, real, lost), read_chains(rundir, real, lost)]
        println("VERDICT (frozen rule, spec/prereg/kim-286.md): ",
                !any(sab_pass) && all(real_pass) ? "VALIDATED" : "NOT VALIDATED", "; planted error fails ",
                count(!, sab_pass), " of 2 checks, real move passes ", count(real_pass), " of 2")
    else
        error("step must be 1, 2 or 3, not $step")
    end
end

function bed_main(cmd, args...)
    if cmd == "pairs"
        run_pairs(args...)
    elseif cmd == "chains"
        outdir, arm, first_, count_ = args[1:4]
        arm in ARMS || error("arm must be one of $ARMS, not $arm")
        L = get(args, 5, string(CHAIN_STEPS))
        seed0 = get(args, 6, string(CHAIN_RUN_SEED))
        run_chains(outdir, first_, count_, L, arm, seed0; setup = bed_setup, bed = BED)
    elseif cmd == "read"
        read_step(args...)
    else
        error("the command must be pairs, chains or read, not $cmd")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    bed_main(ARGS...)
end

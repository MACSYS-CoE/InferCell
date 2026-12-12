# KIM-265 item 2: the mixing pilot of the exact sampler with the joint move, on
# KIM-245's three reference datasets, from KIM-245's starts, read by KIM-245's
# prereg §5 measures (spec/prereg/kim-245.md at the tag prereg/kim-245). KIM-268
# item 6 reruns it with k_chg's wider S and a scale per dataset (KCHG_SCALES).
#
#   julia --project=<tree> dev/scripts/m13_exact_mix/pilot.jl setup <kim245_run> <out>
#   julia --project=<tree> --threads=5 dev/scripts/m13_exact_mix/pilot.jl exact <k> <c> <sweeps> <out>
#   julia --project=<tree> dev/scripts/m13_exact_mix/pilot.jl report <kim245_run> <out> [<kim265_out>]
#
# - `setup` links KIM-245's reference datasets and its selection into <out>, after
#   checking each file's SHA-256 against the one recorded at the first setup
#   (`<out>/inputs.sha256`), so every chain reads the same bytes. It also writes
#   k_chg's scale for each dataset to `<out>/kchg_scales.tsv`, or checks it against
#   KCHG_SCALES if the file is there.
# - `exact` is KIM-245's own `run_exact`, unchanged: the same setup, N = 20, the same
#   prior-drawn start from the same seed, a checkpoint after every sweep. The sweep is
#   the one in <tree>'s src, which now makes the joint move (KIM-265). It refuses a
#   start that differs from KIM-245's chain on the same dataset. Before it runs, it
#   sets k_chg's entry of InferCell's JOINT_SCALES, which `gibbs_sweep!` reads by
#   default, to the dataset's scale in `<out>/kchg_scales.tsv`; k_b keeps its default.
# - `report` writes `<out>/pilot_projection.md`: per dataset and coordinate, the step
#   and spread of prereg §5, beside KIM-245's on the same chains (and KIM-265's, if
#   <kim265_out> is given); the joint move's acceptance and scales; the CPU-h per
#   sweep; and the exact lower-bound and diffusive projections. R1's line and the
#   data's are KIM-245's, from sacct, and are named as such; the report says if any R1
#   job has not finished.
#
# KIM-245's check.jl is included from its tree at the tag (1b9e203), so the stages,
# the files and the measures are its own.

const KIM245_TREE = "/fred/oz022/tkimpson/infercell-kim245-2026-12-06/tree"
const KIM245_COMMIT = "1b9e203"
let head = strip(read(`git -C $KIM245_TREE rev-parse --short HEAD`, String))
    head == KIM245_COMMIT || error("KIM-245's tree is at $head, not $KIM245_COMMIT")
end
include(joinpath(KIM245_TREE, "dev", "scripts", "m13_exact_check", "check.jl"))
using SHA

const PILOT_SWEEPS = 10

"""
k_chg's joint-move scale on ln k_chg for each reference dataset `i` (KIM-268 item 4),
fixed before the pilot from the probe's Δ table on KIM-245's sweep-10 checkpoints
(jobs 22445741 on ref_1 and 22445742 on ref_3, at 3e36ba0; `probe_result.md`).
`scale_from_probe.jl` gives the expected acceptance E[min(1, exp Δ)], δ ~ N(0, w²),
with Δ interpolated in the table:
- ref_1: 0.970, 0.977, 0.983, 0.987, 0.978 and 0.958 at w = 0.01, 0.02, 0.03, 0.05,
  0.1 and 0.15. The 0.3-0.5 band of the plan cannot be reached inside the table's
  ±0.3, so w = 0.1, which keeps 3w inside it (0.3% of draws clipped).
- ref_3: 0.256, 0.272, 0.325, 0.386, 0.440 and 0.459 at the same w. Every w from 0.03
  up is in the band. w = 0.03, the smallest: the estimate includes the table's slope
  at this start (+12.0 at +0.3, −30.3 at −0.3), which is uphill for half the
  proposals and favours a larger w, so the acceptance away from this start may be
  lower.
- ref_2 had no probe; it takes ref_1's, as KIM-265's acceptances on the two were
  alike (185/200 and 197/200).
5 proposals per sweep (JOINT_PROPOSALS), as in KIM-265.
"""
const KCHG_SCALES = Dict(1 => 0.1, 2 => 0.1, 3 => 0.03)
const KCHG_SCALES_FILE = "kchg_scales.tsv"

_sha(f) = bytes2hex(open(sha256, f))

function pilot_setup(run, out)
    mkpath(joinpath(out, "data"))
    files = vcat(["ref_selected.tsv"], ["data/ref_$i.jls" for i in selected(run)])
    lines = String[]
    for f in files
        src = joinpath(run, f)
        dst = joinpath(out, f)
        islink(dst) || isfile(dst) || symlink(src, dst)
        realpath(dst) == realpath(src) || error("$dst does not point at $src")
        push!(lines, "$(_sha(src))  $f")
    end
    shafile = joinpath(out, "inputs.sha256")
    if isfile(shafile)
        readlines(shafile) == lines || error("KIM-245's inputs changed since the first setup")
    else
        write(shafile, join(lines, "\n") * "\n")
    end
    println(join(lines, "\n"))
    scales = ["$i\t$(KCHG_SCALES[i])" for i in selected(out)]
    scalefile = joinpath(out, KCHG_SCALES_FILE)
    if isfile(scalefile)
        readlines(scalefile) == scales || error("$scalefile differs from KCHG_SCALES")
    else
        write(scalefile, join(scales, "\n") * "\n")
    end
    println("k_chg's scale by dataset: ", join(scales, ", "))
end

"k_chg's scale for dataset i, from `<out>/kchg_scales.tsv`, which must equal KCHG_SCALES."
function kchg_scale(out, i)
    d = Dict(parse(Int, a) => parse(Float64, b)
             for (a, b) in split.(readlines(joinpath(out, KCHG_SCALES_FILE)), '\t'))
    d == Dict(j => KCHG_SCALES[j] for j in selected(out)) ||
        error("$(joinpath(out, KCHG_SCALES_FILE)) differs from KCHG_SCALES")
    return d[i]
end

function pilot_exact(k, c, sweeps, out)
    # Before any sweep: the start this chain will draw (run_exact's recipe) must be
    # KIM-245's for the same dataset and chain.
    i = selected(out)[parse(Int, k)]
    ci = parse(Int, c)
    run = dirname(realpath(joinpath(out, "ref_selected.tsv")))
    theirs = deserialize(exact_file(run, i, ci)).meta.start
    if !isfile(exact_file(out, i, ci))
        g = exact_setup(deserialize(data_file(out, "ref_$i")).ds)
        rng = Xoshiro(EXACT_START_SEED0 + 10i + ci)
        v = Dict(draw_truth(rng, g.models; names = M13_TARGETS, purpose = :calibration).values)
        mine = (cme = [v[n] for n in g.cme], u = [log(v[f]) for f in g.forwards],
                σ = rand(rng, g.sigma_prior))
        mine == theirs || error("ref_$i chain $c would start at $mine, not at KIM-245's $theirs")
        println("start of ref_$i chain $c equals KIM-245's: ", mine)
    end
    # run_exact calls gibbs_sweep!(s, g), whose joint_scales default is JOINT_SCALES
    # itself, read at each call; so k_chg's entry, set here, is the scale it runs.
    JOINT_SCALES[:k_chg] = kchg_scale(out, i)
    println("joint move scales: ", JOINT_SCALES, "; proposals per sweep: ", JOINT_PROPOSALS)
    run_exact(k, c, sweeps, out)
    deserialize(exact_file(out, i, ci)).meta.start == theirs || error("the saved start differs")
end

# Prereg §5's measures for one run's chains on dataset i.
function _measures(out, i)
    trs = [exact_trace(out, i, c) for c in 1:NCHAIN_EXACT]
    steps = reduce(vcat, [diff(vcat(permutedims(t.start), t.X); dims = 1) for t in trs])
    step = vec(sqrt.(mean(steps .^ 2; dims = 1)))
    spread = vec(std(reduce(vcat, [permutedims(t.X[end, :]) for t in trs]); dims = 1))
    cost = [t.wall[k] * t.cpus[k] / 3600 for t in trs for k in eachindex(t.wall)]
    return (; trs, step, spread, cost)
end

function pilot_report(run, out, prev = nothing)
    io = open(joinpath(out, "pilot_projection.md"), "w")
    say(io, "# KIM-268 pilot: the exact sampler with k_chg's wider joint move\n")
    say(io, "Report at commit $COMMIT, $(now()); KIM-245's check.jl at $KIM245_COMMIT. ",
        "Every CPU-h is wall × cores held, as prereg §5 bills it, or sacct where named.\n")
    cost_sweep = Float64[]
    lower_total = 0.0
    diff_total = 0.0
    for i in selected(out)
        new = _measures(out, i)
        old = _measures(run, i)
        mid = prev === nothing ? nothing : _measures(prev, i)
        append!(cost_sweep, new.cost)
        ballistic = new.spread ./ new.step
        diffusive = ballistic .^ 2
        lower_total += NCHAIN_EXACT * maximum(ballistic)
        diff_total += NCHAIN_EXACT * maximum(diffusive)
        acc = Dict(n => [get(t.joint, n, 0) for c in 1:NCHAIN_EXACT
                         for t in deserialize(exact_file(out, i, c)).state.trace] for n in (:k_chg, :k_b))
        say(io, "## ref_$i (seed $(REF_SEED0 + i)), sweeps per chain ",
            join([size(t.X, 1) for t in new.trs], ", "), "\n")
        say(io, "Joint move at w = ", kchg_scale(out, i), " on ln k_chg and ", JOINT_SCALES[:k_b],
            " on ln k_b, ", JOINT_PROPOSALS, " proposals each per sweep. Accepted: k_chg ",
            sum(acc[:k_chg]), " of ", JOINT_PROPOSALS * length(acc[:k_chg]),
            " proposals, k_b ", sum(acc[:k_b]), " of ", JOINT_PROPOSALS * length(acc[:k_b]), ".\n")
        if mid === nothing
            say(io, "| coordinate | step (KIM-245) | step (KIM-268) | spread (KIM-245) | spread (KIM-268) | ballistic (KIM-268) | diffusive (KIM-268) |")
            say(io, "|---|---|---|---|---|---|---|")
            for q in 1:P
                say(io, @sprintf("| %s | %.3g | %.3g | %.3g | %.3g | %.3g | %.3g |", PNAMES[q],
                                 old.step[q], new.step[q], old.spread[q], new.spread[q],
                                 ballistic[q], diffusive[q]))
            end
        else
            say(io, "| coordinate | step (KIM-245) | step (KIM-265) | step (KIM-268) | spread (KIM-245) | spread (KIM-265) | spread (KIM-268) | ballistic (KIM-268) | diffusive (KIM-268) |")
            say(io, "|---|---|---|---|---|---|---|---|---|")
            for q in 1:P
                say(io, @sprintf("| %s | %.3g | %.3g | %.3g | %.3g | %.3g | %.3g | %.3g | %.3g |", PNAMES[q],
                                 old.step[q], mid.step[q], new.step[q], old.spread[q],
                                 mid.spread[q], new.spread[q], ballistic[q], diffusive[q]))
            end
        end
        say(io)
    end
    cs = median(cost_sweep)
    say(io, @sprintf("Median CPU-h per sweep: %.3f over %d sweeps (KIM-245: 3.704; KIM-265: 5.009).\n", cs,
                     length(cost_sweep)))
    exact_lower = lower_total * cs
    exact_diff = diff_total * cs
    # R1 and the data: KIM-245's jobs, by sacct, projected as its `project` does.
    jobs = jobs_tsv(run)
    states = Dict{String, String}()
    for j in jobs
        o = try read(`sacct -j $(j[2]) -n -P -X -o State`, String) catch; "" end
        states[j[2]] = strip(o)
    end
    r1 = [j for j in jobs if startswith(j[1], "prep_") || startswith(j[1], "chain_")]
    unfinished = [j[1] * " (" * j[2] * ", " * states[j[2]] * ")" for j in r1
                  if states[j[2]] != "COMPLETED"]
    prep = Dict(a => Float64[] for a in ("ca", "pm"))
    chain = Dict(a => Float64[] for a in ("ca", "pm"))
    for j in r1, a in ("ca", "pm")
        v = sacct_cpuh(j[2])
        v === nothing && continue
        startswith(j[1], "prep_$a") && push!(prep[a], v)
        startswith(j[1], "chain_$a") && push!(chain[a], v)
    end
    r1_total = sum(NSBC * (mean(prep[a]) + NCHAIN_SBC * mean(chain[a])) +
                   NREF_DATASETS * (mean(prep[a]) + NCHAIN_REF * mean(chain[a])) for a in ("ca", "pm"))
    data_cpuh = sum(something(sacct_cpuh(j[2]), 0.0) for j in jobs if startswith(j[1], "data_");
                    init = 0.0)
    say(io, "## Against the cap\n")
    isempty(unfinished) ||
        say(io, "**R1's line is an underestimate:** these KIM-245 jobs had not completed: ",
            join(unfinished, "; "), ". Each is billed at its CPU time so far.\n")
    say(io, @sprintf("| line | CPU-h |\n|---|---|\n| R1 (KIM-245's jobs, projected) | %.0f |\n| data (KIM-245's jobs) | %.1f |\n| exact, ballistic lower bound | %.0f |\n| exact, diffusive | %.0f |\n| exact pilot spent (this run) | %.1f |",
                     r1_total, data_cpuh, exact_lower, exact_diff, sum(cost_sweep)))
    total_lower = r1_total + exact_lower + data_cpuh
    total_diff = r1_total + exact_diff + data_cpuh
    # A total is NaN when sacct no longer has KIM-245's R1 jobs (mean of no values).
    verdict = !(isfinite(total_lower) && isfinite(total_diff)) ? "UNKNOWN (a cost is missing)" :
              total_lower > CAP_CPUH ? "OVER" :
              total_diff > CAP_CPUH ? "UNDER ONLY ON THE LOWER BOUND" : "UNDER"
    say(io, @sprintf("\n**Projection by prereg §5: %.0f CPU-h with the exact lower bound, %.0f with the diffusive projection, against the %.0f cap: %s.** ",
                     total_lower, total_diff, CAP_CPUH, verdict),
        @sprintf("Exact alone: lower bound %.0f, diffusive %.0f.", exact_lower, exact_diff))
    close(io)
end

function pilot_main(stage, args...)
    stage == "setup" ? pilot_setup(args...) :
    stage == "exact" ? pilot_exact(args...) :
    stage == "report" ? pilot_report(args...) :
    error("stage must be setup, exact or report, not $stage")
end

pilot_main(ARGS...)

# KIM-242 item 5: the exact sampler's cost on M13 at M0's production settings.
#
# Builds `m13_dataset(seed; ncells)` (50 cells and 10 windows in production), sets
# the chain up as `_infer_exact` does (PG at N = 20, a start drawn from the prior),
# draws the start path by plain SMC (`gibbs_init`), then runs sweeps one at a time,
# checkpointing after each, so a timeout still leaves every finished sweep's time.
#
#   julia --project dev/scripts/m13_exact/m13_sweeps.jl data <outdir> <seed> <ncells>
#   julia --project --threads=<k> dev/scripts/m13_exact/m13_sweeps.jl run <outdir> <seed> <ncells> <sweeps>
#   julia --project dev/scripts/m13_exact/m13_sweeps.jl report <outdir>...
#
# `data` builds the dataset alone and serialises it, on one core: the forward runs
# are serial (about 40 s a cell), so building it inside a threaded job would hold
# idle cores. `run` reads that file when it is there.
#
# `report` prints each run's wall seconds per sweep by block. CPU-s per sweep is
# quoted from Slurm (sacct's CPUTimeRAW over the job) in the result, not from here.

using InferCell
using Random
using Serialization
using Statistics

const N = 20

_dsfile(outdir, seed, ncells) = joinpath(outdir, "ds_$(seed)_c$(ncells).jls")

function build_data(outdir, seed, ncells)
    seed, ncells = parse.(Int, (seed, ncells))
    mkpath(outdir)
    t = time()
    ds = m13_dataset(seed; ncells)
    secs = time() - t
    serialize(_dsfile(outdir, seed, ncells), (; ds, seconds = secs))
    println("dataset $seed, $ncells cells: ", round(secs; digits = 1), " s wall")
end

function run_sweeps(outdir, seed, ncells, nsweeps)
    seed, ncells, nsweeps = parse.(Int, (seed, ncells, nsweeps))
    mkpath(outdir)
    tag = "m13_$(seed)_c$(ncells)"
    dsf = _dsfile(outdir, seed, ncells)
    t = time()
    ds = isfile(dsf) ? deserialize(dsf).ds : m13_dataset(seed; ncells)
    tds = time() - t
    println("dataset $seed, $ncells cells: ", round(tds; digits = 1), " s wall",
            isfile(dsf) ? " (read from $dsf)" : "", "; threads ", Threads.nthreads())
    models = m13_models()
    t = time()
    g = gibbs_setup(ds; models, build = build_m13, targets = M13_TARGETS, N,
                    horizon = ds.times[end])
    tsetup = time() - t
    rng = Xoshiro(seed + 242)
    v = Dict(draw_truth(rng, models; names = M13_TARGETS, purpose = :calibration).values)
    start = (cme = [v[n] for n in g.cme], u = [log(v[f]) for f in g.forwards],
             σ = rand(rng, g.sigma_prior))
    t = time()
    s = gibbs_init(rng, g; start...)
    tinit = time() - t
    println("setup ", round(tsetup; digits = 1), " s, init (plain SMC) ", round(tinit; digits = 1),
            " s wall; cme = ", g.cme, ", forwards = ", g.forwards)
    flush(stdout)
    meta = (; seed, ncells, N, threads = Threads.nthreads(), cme = g.cme, forwards = g.forwards,
            truth = ds.truth, sigma = ds.sigma, start, seconds = (dataset = tds, setup = tsetup,
            init = tinit))
    for k in 1:nsweeps
        t = time()
        gibbs_sweep!(s, g)
        tw = time() - t
        sec = s.trace[end].seconds
        println("sweep $k: ", round(tw; digits = 1), " s wall (b3 ", round(sec.b3; digits = 1),
                ", b1 ", round(sec.b1; digits = 1), ", b2 ", round(sec.b2; digits = 3),
                ", rebuild ", round(sec.rebuild; digits = 1), "); windows changed ",
                count(s.trace[end].changed), "/", length(s.trace[end].changed),
                "; cme ", round.(s.cme; sigdigits = 4))
        flush(stdout)
        serialize(joinpath(outdir, "$tag.jls"), (; meta, state = gibbs_checkpoint(s)))
    end
end

function report(dirs...)
    for dir in dirs, f in filter(f -> startswith(basename(f), "m13_") && endswith(f, ".jls"),
                                 readdir(dir; join = true))
        x = deserialize(f)
        tr = x.state.trace
        b3 = [t.seconds.b3 for t in tr]
        tot = [sum(t.seconds) for t in tr]
        println(basename(f), ": ", length(tr), " sweeps at ", x.meta.threads, " threads; wall s/sweep ",
                round.(tot; digits = 1), " (b3 ", round.(b3; digits = 1), "); init ",
                round(x.meta.seconds.init; digits = 1))
    end
end

function main(mode, args...)
    mode == "run" ? run_sweeps(args...) : mode == "data" ? build_data(args...) :
        mode == "report" ? report(args...) : error("mode must be data, run or report, not $mode")
end

main(ARGS...)

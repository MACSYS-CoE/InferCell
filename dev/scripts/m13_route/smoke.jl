# KIM-243 item 5: route R1 end to end on one M13 dataset, per arm (CA and PM): the
# cost of a posterior, for gate 3's sizing (KIM-244). No pass/fail against gate 3,
# whose rule is set in KIM-244.
#
# Adapted from dev/scripts/mixed_nuts_89.jl's stages, at δ = 0 and S = 0 (pass 1: no
# reference ensemble is run; its cost is projected from KIM-241's measured wall time
# per M13 cell):
#   data  <outdir>          m13_dataset(SEED) at NCELLS cells and HORIZON s;
#   map   <outdir> <arm>    the density's and gradient's cost at the prior median
#                           (median of 3, after a compiling call), then the MAP
#                           (reference_theta) from the prior median;
#   nuts  <outdir> <arm>    one NUTS chain, NADAPT + NDRAW steps, from the MAP;
#   merge <outdir>          the table: seconds per stage, leapfrog steps, CPU-h.
#
#   julia --project dev/scripts/m13_route/smoke.jl <stage> <outdir> [arm]
# Environment: SEED (24_100_001), NCELLS (50), HORIZON (600), NADAPT (50), NDRAW (50).

using InferCell
using Random
using Serialization
using Statistics
using Printf
using Dates
using ForwardDiff
using Turing: sample, NUTS
using MCMCChains

envnum(T, k, default) = (v = strip(get(ENV, k, "")); isempty(v) ? default : parse(T, v))
const SEED = envnum(Int, "SEED", 24_100_001)
const NCELLS = envnum(Int, "NCELLS", 50)
const HORIZON = envnum(Float64, "HORIZON", 600.0)
const NADAPT = envnum(Int, "NADAPT", 50)
const NDRAW = envnum(Int, "NDRAW", 50)
const COMMIT = strip(read(`git rev-parse --short HEAD`, String))
# KIM-241's wall seconds per warm 600 s M13 cell on one milan core, run 3's median
# (dev/scripts/m13_model/ensemble_result.md), for the reference ensemble's projection.
const M13_CELL_S = 35.77
const NREF = 800
job() = get(ENV, "SLURM_JOB_ID", "none")

ds_file(out) = joinpath(out, "dataset.jls")
map_file(out, arm) = joinpath(out, "map_$arm.jls")
nuts_file(out, arm) = joinpath(out, "nuts_$arm.jls")
setup(ds, arm) = mixed_setup(ds; models = m13_models(), targets = M13_TARGETS,
                             closure = Symbol(arm))

function run_data(out)
    mkpath(out)
    t = @elapsed ds = m13_dataset(SEED; ncells = NCELLS, horizon = HORIZON)
    serialize(ds_file(out), (; ds, seconds = t, commit = COMMIT, job = job()))
    @printf("%s data: m13_dataset(%d), %d cells, %.0f s, in %.0f s; truth %s, σ %.4g\n",
            now(), SEED, NCELLS, HORIZON, t, ds.truth.values, ds.sigma)
end

function run_map(out, arm)
    d = deserialize(ds_file(out))
    s = setup(d.ds, arm)
    x0 = mixed_prior_median(s)
    ℓ(z) = mixed_logdensity(s, z)
    ℓ(x0)
    ForwardDiff.gradient(ℓ, x0)
    dens = [@elapsed(ℓ(x0)) for _ in 1:3]
    grad = [@elapsed(ForwardDiff.gradient(ℓ, x0)) for _ in 1:3]
    t = @elapsed ref = reference_theta(s)
    truth = Dict(d.ds.truth.values)
    xt = vcat([log(truth[n]) for n in s.names], log(d.ds.sigma))
    serialize(map_file(out, arm), (; arm, ref, x0, xt, logdensity_truth = ℓ(xt),
                                   density_s = median(dens), gradient_s = median(grad),
                                   map_s = t, names = mixed_parameter_names(s),
                                   commit = COMMIT, job = job()))
    @printf("%s map %s: %s in %.0f s, log density %.3f (at the truth %.3f); density %.2f s, gradient %.2f s\n",
            now(), arm, ref.method, t, ref.logdensity, ℓ(xt), median(dens), median(grad))
end

function run_nuts(out, arm)
    d = deserialize(ds_file(out))
    m = deserialize(map_file(out, arm))
    s = setup(d.ds, arm)
    seed = only(mixed_chain_seeds(d.ds, 1; arm = arm == "ca" ? 0 : 1))
    t = @elapsed chain = sample(Xoshiro(seed), mixed_model(s), NUTS(NADAPT, 0.8), NDRAW;
                                initial_params = m.ref.x, progress = false)
    serialize(nuts_file(out, arm), (; arm, chain, seconds = t, seed, commit = COMMIT, job = job()))
    @printf("%s nuts %s: %d + %d steps in %.0f s, %d leapfrog steps in the draws\n",
            now(), arm, NADAPT, NDRAW, t, sum(chain[:n_steps]))
end

function run_merge(out)
    d = deserialize(ds_file(out))
    println("# KIM-243 item 5: route R1 smoke on m13_dataset($SEED)\n")
    println("$(NCELLS) cells, $(HORIZON) s; data at `$(d.commit)` (job $(d.job), ",
            @sprintf("%.0f s). ", d.seconds), "δ = 0, S = 0 (no reference ensemble run). ",
            "One chain per arm, $(NADAPT) adaptation + $(NDRAW) draws, from the MAP. ",
            "No pass/fail against gate 3 (KIM-244).\n")
    println("| arm | density (s) | gradient (s) | MAP (s, method) | NUTS (s) | leapfrog steps (draws) | divergent | tree depth (median) | CPU-h, this smoke | jobs |")
    println("|---|---|---|---|---|---|---|---|---|---|")
    for arm in ("ca", "pm")
        isfile(map_file(out, arm)) && isfile(nuts_file(out, arm)) || continue
        m = deserialize(map_file(out, arm))
        n = deserialize(nuts_file(out, arm))
        ch = n.chain
        cpu = (m.map_s + n.seconds) / 3600
        @printf("| %s | %.2f | %.2f | %.0f, %s | %.0f | %d | %d | %.0f | %.2f | %s, %s |\n",
                arm, m.density_s, m.gradient_s, m.map_s, m.ref.method, n.seconds,
                sum(ch[:n_steps]), sum(ch[:numerical_error]), median(ch[:tree_depth]), cpu,
                m.job, n.job)
    end
    @printf("\nThe data took %.2f CPU-h. A reference ensemble of %d cells at %.2f s each (KIM-241's warm median) would add %.1f CPU-h per arm.\n",
            d.seconds / 3600, NREF, M13_CELL_S, NREF * M13_CELL_S / 3600)
    println("\n## Posterior summaries (information only)\n")
    for arm in ("ca", "pm")
        isfile(nuts_file(out, arm)) || continue
        m = deserialize(map_file(out, arm))
        ch = deserialize(nuts_file(out, arm)).chain
        println("### $(arm)\n")
        println("| coordinate | truth | MAP | mean | sd |")
        println("|---|---|---|---|---|")
        for (i, nm) in enumerate(m.names)
            v = vec(ch[Symbol("x[$i]")])
            @printf("| %s | %.4f | %.4f | %.4f | %.4f |\n", nm, m.xt[i], m.ref.x[i], mean(v), std(v))
        end
        println()
    end
end

function main(args)
    stage, out = args[1], args[2]
    if stage == "data"
        run_data(out)
    elseif stage == "map"
        run_map(out, args[3])
    elseif stage == "nuts"
        run_nuts(out, args[3])
    elseif stage == "merge"
        run_merge(out)
    else
        error("unknown stage $stage")
    end
end

main(ARGS)

# KIM-261 item 2: SpeedyCell's own values at fixed states, the reference the native
# engine's component tests (test/syn3a/engine/test_syn3a_engine.jl) compare against.
#
#   julia --project=dev/scripts/fullcell_params_kim56 \
#       dev/scripts/syn3a_reference_dump/engine_dump.jl <outdir>
#
# Runs in KIM-56's environment, which develops syn3a-ensemble's SpeedyCell by path;
# KIM-56's adapter.jl refuses syn3a-ensemble at any commit but its pin (2075809), with
# code/SpeedyCell or data/model modified, or with a `param_names()` other than the
# committed results/param_names.csv. Writes engine_defaults.txt (θ = ones(838)) and
# engine_theta.txt (reference_dump.jl's θ: exp(ln 2 · u), u ~ U(−1, 1) from
# Xoshiro(233)), both on SpeedyCell's parameterised path (`Params`).
#
# Each file holds, as `[name] n` and then n values (floats by repr, which round-trips):
#   theta                  the 838 multipliers, in param_names() order;
#   run                    procid 1, seed 1, 3 recorded minutes at θ: nevents, then
#                          output_digest (hex), then min_count;
#   spans                  ode_span(t, t_prev) at SPAN_PAIRS' (t, t_prev), in order;
# and for each fixed state s (a name in the header's `states` line):
#   s.X                    the counts (CME species order);
#   s.rates                every CME rate constant, rebuilt from s.X by the
#                          parameterised rate rules (CMECell's update_rates!);
#   s.prop                 every propensity at s.X and those rates (LowPrecSSA's);
#   s.p, s.y0              the hook's enzyme levels and ODE initial state (hook_inputs);
#   s.du                   rhs_params!(du, y0, RateParams(p, k), 0);
#   s.J                    jac_params!'s stored entries at y0 (JAC_PROTOTYPE's order);
#   s.y                    the hook's ODE step from s.X over SPAN s (make_problem_params,
#                          ode_solve: FBDF with KLU, rtol 1e-8, atol 1e-12);
#   s.Xw                   writeback!(copy(s.X), wb, s.y).
# The states: m1 and m2, the counts after simulated minutes 1 and 2 of the run above
# (record[:, 2], record[:, 3]). In engine_defaults.txt also: clamp, m2 with every cost
# counter far above its pool (each pays its pool and carries the rest; the NMP counters
# have no pool); cap, m2 with CellSA past the volume cap (V = 6.70e-17 L, CellV 670).

include(joinpath(@__DIR__, "..", "fullcell_params_kim56", "adapter.jl"))   # check_pin, check_names, params_from_vector
using SpeedyCell
using SpeedyCell.Cell: CellModel, Params, run_cell, output_digest, writeback!, ode_span, ode_solve
using Random
using Dates
using SparseArrays: nonzeros
const CME = SpeedyCell.CME
const ODE = SpeedyCell.ODE
const LowPrecSSA = SpeedyCell.Cell.LowPrecSSA

const THETA_SEED = 233          # reference_dump.jl's
const SPAN = 1.1                # the ODE step's span at every state (a real one: ode_span(1.01, 0))
const MINUTES = 3

theta_draw() = exp.(log(2) .* (2 .* rand(Xoshiro(THETA_SEED), length(param_names())) .- 1))

# Hook gaps near the rounding edges (1.004 s integrates 0.1 ten times, 1.01 s 1.1 s),
# then 200 drawn ones.
function span_pairs()
    pairs = [(1.004, 0.0), (1.005, 0.0), (1.006, 0.0), (1.01, 0.0), (1.0, 0.0), (0.04, 0.0), (2.5, 1.0),
             (59.000000001, 58.0), (1.0000000005, 0.0), (37.125, 36.115)]
    rng = Xoshiro(261)
    for _ in 1:200
        t_prev = 60 * rand(rng)
        push!(pairs, (t_prev + 0.95 + 0.2 * rand(rng), t_prev))
    end
    return pairs
end

function state_values(model, P, X)
    names = model.cme.species
    cme = LowPrecSSA.Model(model.cme.name, model.cme.net, Int32.(X), names)
    cell = CME.CMECell(cme, LowPrecSSA.rng_key(1, 1))
    CME.update_rates!(cell, SpeedyCell.Cell.cell_rules(P.rules))
    rates = copy(CME.rates(cell))
    M = length(rates)
    prop = [LowPrecSSA.propensity(cell.net, cell.X, 1, j) for j in 1:M]
    p, y0 = ODE.hook_inputs(X)
    rp = ODE.RateParams(p, P.k)
    du = zeros(length(y0))
    ODE.rhs_params!(du, y0, rp, 0.0)
    J = copy(ODE.JAC_PROTOTYPE)
    ODE.jac_params!(J, y0, rp, 0.0)
    y = ode_solve(ODE.make_problem_params(X, SPAN, P.k))
    Xw = writeback!(copy(X), model.wb, y)
    return (; X, rates, prop, p, y0, du, J = copy(nonzeros(J)), y, Xw)
end

function dump_one(path, label, θ, model, header; extra::Bool)
    P = params_from_vector(model, θ)
    run = run_cell(model, 1; seed = 1, minutes = MINUTES, params = P)
    states = Pair{String, Vector{Int}}["m1" => Int.(run.record[:, 2]), "m2" => Int.(run.record[:, 3])]
    if extra
        wb = model.wb
        Xc = copy(last(states[2]))
        for (c, _) in wb.hydro
            Xc[c] = 1_000_000_000
        end
        for list in (wb.ntp, wb.dntp, wb.nmp), (c, _) in list
            Xc[c] = 100_000_000
        end
        for (c, _, _) in wb.aatrna
            Xc[c] = 100_000_000
        end
        push!(states, "clamp" => Xc)
        Xv = copy(last(states[2]))
        Xv[wb.cellsa] = 2_000_000
        push!(states, "cap" => Xv)
    end
    pairs = span_pairs()
    open(path, "w") do io
        foreach(l -> println(io, "# ", l), header)
        println(io, "# θ: ", label)
        println(io, "# states: ", join(first.(states), " "), "; SPAN ", repr(SPAN), "; run: procid 1, seed 1, minutes $MINUTES")
        println(io, "# span pairs (t, t_prev): ", join(("($(repr(a)), $(repr(b)))" for (a, b) in pairs), " "))
        sec(name, v) = (println(io, "[", name, "] ", length(v)); foreach(x -> println(io, repr(x)), v))
        sec("theta", θ)
        println(io, "[run] 3")
        println(io, Int(run.nevents)); println(io, string(output_digest(run), base = 16, pad = 16)); println(io, run.min_count)
        sec("spans", [ode_span(t, tp) for (t, tp) in pairs])
        for (s, X) in states
            v = state_values(model, P, X)
            for f in (:X, :rates, :prop, :p, :y0, :du, :J, :y, :Xw)
                sec("$s.$f", getfield(v, f))
            end
        end
    end
    println("wrote $path ($label): run nevents $(run.nevents), digest $(string(output_digest(run), base = 16)); ",
            "states ", join(first.(states), ", "))
end

function main()
    length(ARGS) == 1 || error("usage: engine_dump.jl <outdir>")
    out = abspath(ARGS[1])
    mkpath(out)
    model = CellModel()
    θ = theta_draw()
    allunique(θ) && all(x -> 0.5 <= x <= 2, θ) || error("the drawn multipliers are not distinct in [0.5, 2]")
    cpu = try
        strip(split(first(filter(l -> startswith(l, "Model name"), readlines(`lscpu`))), ':')[2])
    catch
        "unknown"
    end
    header = ["SpeedyCell's values for KIM-261's engine tests. Generated by dev/scripts/syn3a_reference_dump/engine_dump.jl. Do not edit by hand.",
              "Code: InferCell $(readchomp(`git -C $(@__DIR__) rev-parse HEAD`)); syn3a-ensemble $(readchomp(`git -C $SYN3A rev-parse HEAD`)) " *
              "(pin $SYN3A_PIN; code/SpeedyCell and data/model clean, checked by KIM-56's adapter.jl)",
              "Job $(get(ENV, "SLURM_JOB_ID", "none")) on $(gethostname()) ($cpu); Julia $VERSION; $(now())",
              "Floats by `repr`, which round-trips them."]
    dump_one(joinpath(out, "engine_defaults.txt"), "the defaults, ones(838)", ones(length(param_names())), model, header;
             extra = true)
    dump_one(joinpath(out, "engine_theta.txt"),
             "exp(ln 2 · u), u ~ U(−1, 1) from Xoshiro($THETA_SEED), one per named constant, all distinct, in [0.5, 2]",
             θ, model, header; extra = false)
end

main()

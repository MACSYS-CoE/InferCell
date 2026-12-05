# KIM-233 item 4: SpeedyCell's own values at the pin, the reference the whole-cell mean
# field's tests compare InferCell's model definition against. Generalises KIM-195's
# dev/scripts/fullcell_route_cost/reference_speedycell.jl to any multipliers θ.
#
#   julia --project=dev/scripts/fullcell_params_kim56 \
#       dev/scripts/syn3a_reference_dump/reference_dump.jl <outdir>
#
# Runs in KIM-56's environment, which develops syn3a-ensemble's SpeedyCell by path;
# KIM-56's adapter.jl refuses syn3a-ensemble at any commit but its SYN3A_PIN (2075809)
# or with code/SpeedyCell or data/model modified, and a `param_names()` other than the
# committed results/param_names.csv. Writes two files to <outdir>:
#   speedycell_defaults.txt   θ = ones(838), the published model;
#   speedycell_theta.txt      θ with a distinct multiplier on every one of the 838
#                             named constants, exp(ln 2 · u), u ~ U(−1, 1), from
#                             Xoshiro(THETA_SEED): each in [0.5, 2].
# The multipliers enter through `Params(model; multipliers)` (adapter.jl's
# `params_from_vector`). Each file holds, as `[name] n` and then n values:
#   theta            the 838 multipliers, in param_names() order
#   rates, p, y0     at procid 1's initial counts x0: the CME rate constants from the
#                    parameterised rules (CME.evaluate_rates!), the hook's enzyme
#                    concentrations and ODE initial state (ODE.hook_inputs)
#   flux_params      the 175 ODE fluxes at (y0, p) through the parameterised rates at θ
#                    (ODE.flux_params!)
#   flux             the published fluxes at (y0, p) (ODE.flux!; θ-free)
#   x1               x0 .+ 1, with the surface areas of lipid_sa! and the CellV of
#                    cell_volume, as the hook writes them
#   rates1, p1, y1, flux1, V1   the same at x1 (flux1 through the parameterised rates)
#   pay              the hook's payments as WriteBack lists them: kind, counter, pool,
#                    then the species it adds to (1-based)
# Every float is written with repr, so it round-trips exactly.

include(joinpath(@__DIR__, "..", "fullcell_params_kim56", "adapter.jl"))   # check_pin, check_names
using SpeedyCell
using Random
using Dates
const CME = SpeedyCell.CME
const ODE = SpeedyCell.ODE

const THETA_SEED = 233
const MODEL = joinpath(SYN3A, "data", "model")

theta_draw() = exp.(log(2) .* (2 .* rand(Xoshiro(THETA_SEED), length(param_names())) .- 1))

function dump_one(path, label, θ, model, names, x0, header)
    P = params_from_vector(model, θ)
    k = P.k
    nr = CME.nrules(P.rules)
    rates = CME.evaluate_rates!(zeros(nr), P.rules, x0)
    p, y0 = ODE.hook_inputs(x0)
    Fp = zeros(ODE.N_REACTIONS); ODE.flux_params!(Fp, y0, ODE.RateParams(p, k))
    F = zeros(ODE.N_REACTIONS); ODE.flux!(F, y0, p)
    wb = SpeedyCell.Cell.WriteBack(names)
    x1 = x0 .+ 1
    SpeedyCell.Cell.lipid_sa!(x1, wb)
    V1, cellv1 = SpeedyCell.Cell.cell_volume(x1[wb.cellsa])
    x1[wb.cellv] = cellv1
    rates1 = CME.evaluate_rates!(zeros(nr), P.rules, x1)
    p1, y1 = ODE.hook_inputs(x1)
    F1 = zeros(ODE.N_REACTIONS); ODE.flux_params!(F1, y1, ODE.RateParams(p1, k))
    pay = String[]
    for (c, translat) in wb.hydro
        pool, made = translat ? (wb.gtp, wb.gdp) : (wb.atp, wb.adp)
        push!(pay, "hydro,$c,$pool,$made;$(wb.pi)")
    end
    for list in (wb.ntp, wb.dntp), (c, m) in list
        push!(pay, "ntp,$c,$m,$(wb.ppi)")
    end
    for (c, m) in wb.nmp
        push!(pay, "nmp,$c,0,$m")
    end
    for (c, ch, un) in wb.aatrna
        push!(pay, "aatrna,$c,$ch,$un")
    end
    open(path, "w") do io
        foreach(l -> println(io, "# ", l), header)
        println(io, "# θ: ", label)
        println(io, "# flux_params == flux bitwise: ", Fp == F)
        sec(name, v) = (println(io, "[", name, "] ", length(v)); foreach(x -> println(io, repr(x)), v))
        sec("theta", θ)
        sec("rates", rates); sec("p", p); sec("y0", y0); sec("flux_params", Fp); sec("flux", F)
        sec("x1", x1); sec("rates1", rates1); sec("p1", p1); sec("y1", y1); sec("flux1", F1); sec("V1", [V1])
        println(io, "[pay] ", length(pay))
        foreach(l -> println(io, l), pay)
    end
    println("wrote $path ($label): ", nr, " rates, ", length(p), " enzymes, ", length(y0), " ODE species, ",
            length(F), " fluxes; flux_params == flux: ", Fp == F)
end

function main()
    length(ARGS) == 1 || error("usage: reference_dump.jl <outdir>")
    out = abspath(ARGS[1])
    mkpath(out)
    names = String[]; x0 = Int[]
    for l in Iterators.drop(eachline(joinpath(MODEL, "cme", "species.csv")), 1)
        _, nm, c = split(l, ',')
        push!(names, nm); push!(x0, parse(Int, c))
    end
    names == ODE.CME_NAMES || error("species order differs from SpeedyCell's")
    model = SpeedyCell.Cell.CellModel()
    θ = theta_draw()
    allunique(θ) && all(x -> 0.5 <= x <= 2, θ) || error("the drawn multipliers are not distinct in [0.5, 2]")
    cpu = try
        strip(split(first(filter(l -> startswith(l, "Model name"), readlines(`lscpu`))), ':')[2])
    catch
        "unknown"
    end
    header = ["SpeedyCell's values for KIM-233's tests. Generated by dev/scripts/syn3a_reference_dump/reference_dump.jl. Do not edit by hand.",
              "Code: InferCell $(readchomp(`git -C $(@__DIR__) rev-parse HEAD`)); syn3a-ensemble $(readchomp(`git -C $SYN3A rev-parse HEAD`)) " *
              "(pin $SYN3A_PIN; code/SpeedyCell and data/model clean, checked by KIM-56's adapter.jl)",
              "Job $(get(ENV, "SLURM_JOB_ID", "none")) on $(gethostname()) ($cpu); Julia $VERSION; $(now())",
              "Floats by `repr`, which round-trips them."]
    dump_one(joinpath(out, "speedycell_defaults.txt"), "the defaults, ones(838)", ones(length(param_names())),
             model, names, x0, header)
    dump_one(joinpath(out, "speedycell_theta.txt"),
             "exp(ln 2 · u), u ~ U(−1, 1) from Xoshiro($THETA_SEED), one per named constant, all distinct, in [0.5, 2]",
             θ, model, names, x0, header)
end

main()

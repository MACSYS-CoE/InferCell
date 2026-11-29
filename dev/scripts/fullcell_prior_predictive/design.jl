# KIM-58: the prior predictive's design. It holds the widths, the random streams and the
# seed blocks, and it checks the prior table. draws.jl, run_draw.jl and check.jl include
# it. It does not load SpeedyCell.
#
# The design is spec/prereg/kim-180.md §2, with the Decision log entry of 2026-11-29
# ("KIM-58: each cell stops at its own t_SA2, and each draw takes 100 procids at
# random"). README.md sets it out.

using Random, SHA

const HERE = @__DIR__
const REPO = normpath(joinpath(HERE, "..", "..", ".."))
const PRIOR_TABLE = joinpath(REPO, "src", "organisms", "syn3a", "data", "prior_table.tsv")
const PRIOR_TABLE_SHA = "eff755a9b13849eff19c658f2d9f7ae391df568c19339e60b4fae9d246386cd2"   # KIM-57, PR #215
const PARAM_NAMES_CSV = joinpath(HERE, "..", "fullcell_params_kim56", "results", "param_names.csv")

const MINUTES = 181          # recorded minutes 0 … 180 (prereg §1)
const N_PROCIDS = 1000       # initial states: procid 1 (cme/species.csv) and 2–1000 (cme/initial_counts.csv)

# A width is (name, factor on s = ln 2, which constants it perturbs). The smoke widths are
# prereg §2's: gSD √2, 2 and 4 on every constant. Production's are gSD 1.140, 1.3 and 1.690
# (PROD_WIDTHS, below). The pilot set is the
# ladder and the module split of the Decision log entry of 2026-11-29 ("gSD 2 kills most
# cells…"): gSD 1.05 … 1.5 on every constant, and gSD 2 on the ODE or the CME constants
# only (the others stay at multiplier 1).
const STD_WIDTHS = [("half", 0.5, :all), ("default", 1.0, :all), ("double", 2.0, :all)]   # gSD 2: the smoke
# Production: the default width is gSD 1.3, the rule's output on the pilot (Decision log
# 2026-11-29, "KIM-58: the default width is gSD 1.3…"). Half and double are s/2 and 2s around
# it: gSD 1.140 and 1.690.
const PROD_GSD = 1.3
const PROD_WIDTHS = [(w, f * log(PROD_GSD) / log(2), :all) for (w, f) in (("half", 0.5), ("default", 1.0), ("double", 2.0))]
const PILOT_WIDTHS = vcat([("g$g", log(parse(Float64, g)) / log(2), :all) for g in ("1.05", "1.1", "1.2", "1.3", "1.5")],
                          [("ode2", 1.0, :ODE), ("cme2", 1.0, :CME)])

# Two sets with disjoint streams and seed blocks. The smoke never enters a result.
#   cell seed = seed_base + seed_width·w + 100·d + j,  w = width index, d = 0-based draw, j = 1 … ncells
# Production spans 59,000,001 … 61,100,000; the smoke 58,910,001 … 58,930,9xx. All are
# disjoint from seed 1 (every default run), from syn3a-ensemble's reserved blocks (below
# 1,000; 10⁶ … 1,036,095; 2,000,000 + 16·draw + j, prereg/demo.md) and from each other.
# The pilot spans 58,810,001 … 58,871,9xx, below the smoke's block.
const SETS = Dict(
    "production" => (ndraws=1000, ncells=100, z_stream=58_100, procid_stream=58_200,
                     seed_base=58_000_000, seed_width=1_000_000, widths=PROD_WIDTHS),
    "smoke"      => (ndraws=10, ncells=5, z_stream=58_910, procid_stream=58_920,
                     seed_base=58_900_000, seed_width=10_000, widths=STD_WIDTHS),
    "pilot"      => (ndraws=20, ncells=5, z_stream=58_810, procid_stream=58_820,
                     seed_base=58_800_000, seed_width=10_000, widths=PILOT_WIDTHS),
)

width_names(setname) = [first(w) for w in SETS[setname].widths]
width_index(setname, w::AbstractString) = findfirst(x -> first(x) == w, SETS[setname].widths)
width_spec(setname, w::AbstractString) = SETS[setname].widths[width_index(setname, w)]

cell_seed(set, w::Integer, d::Integer, j::Integer) = set.seed_base + set.seed_width * w + 100 * d + j

"""The 838 names in `param_names()` order, from KIM-56's committed table."""
function param_names_committed(csv=PARAM_NAMES_CSV)
    lines = collect(Iterators.drop(eachline(csv), 1))
    names = [String(split(l, ',')[2]) for l in lines]
    any(n -> occursin(',', n) || occursin('"', n), names) && error("a name holds a comma or a quote")
    return names
end

"""
Read KIM-57's prior table and check it is the one the draws assume. That means its SHA,
its IDs equal to `param_names.csv` in order, the centre equal to the published value on
every row, and a geometric SD of 2 on every row. It returns (names, s, modules), with
s = ln 2 and each row's Module (:ODE or :CME).
"""
function prior_from_table(path=PRIOR_TABLE)
    sha = bytes2hex(open(sha256, path))
    sha == PRIOR_TABLE_SHA || error("$path has sha256 $sha, not KIM-57's $PRIOR_TABLE_SHA")
    lines = [l for l in eachline(path) if !startswith(l, "!!") && !startswith(l, "%")]
    header = split(first(lines), '\t')
    col(name) = (i = findfirst(==("!" * name), header); i === nothing ? error("no column $name") : i)
    iid, ic, idf, ig = col("ID"), col("Centre"), col("Default"), col("GeometricStdUsed")
    rows = [split(l, '\t') for l in lines[2:end] if !isempty(l)]
    ids = [String(r[iid]) for r in rows]
    ids == param_names_committed() || error("the prior table's IDs differ from param_names.csv")
    all(r -> r[ic] == r[idf], rows) || error("a prior centre differs from the published value")
    gsd = unique(parse.(Float64, [r[ig] for r in rows]))
    gsd == [2.0] || error("GeometricStdUsed is $gsd, not 2 on every row")
    modules = [Symbol(r[col("Module")]) for r in rows]
    all(in((:ODE, :CME)), modules) || error("a Module other than ODE or CME")
    return ids, log(2.0), modules
end

"""
The draws of one set at one width. u is ndraws × 838 (log multipliers, u = s_w·z, and 0 for
a constant the width does not perturb). procids
is ndraws × ncells (distinct, from 1 … 1000), and seeds is ndraws × ncells. Draw d (1-based
row) comes after rows 1 … d−1 on its stream, so a longer set has a shorter one as its prefix.
"""
function make_draws(setname::AbstractString, w::AbstractString; s=log(2.0), modules)
    set = SETS[setname]
    k = width_index(setname, w)
    _, factor, which = width_spec(setname, w)
    sw = factor * s
    np = length(modules)
    on = which === :all ? trues(np) : modules .== which   # constants off the mask keep u = 0
    zr = Xoshiro(set.z_stream + k)
    pr = Xoshiro(set.procid_stream + k)
    u = Matrix{Float64}(undef, set.ndraws, np)
    procids = Matrix{Int}(undef, set.ndraws, set.ncells)
    seeds = similar(procids)
    for d in 1:set.ndraws
        u[d, :] = sw .* randn(zr, np) .* on
        procids[d, :] = randperm(pr, N_PROCIDS)[1:set.ncells]
        seeds[d, :] = [cell_seed(set, k, d - 1, j) for j in 1:set.ncells]
    end
    return (; u, procids, seeds, sw, on)
end

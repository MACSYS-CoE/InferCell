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

# Width factor on s = ln(gSD), gSD = 2 (prereg §2): gSD √2, 2 and 4.
const WIDTHS = ("half" => 0.5, "default" => 1.0, "double" => 2.0)
width_factor(w::AbstractString) = Dict(WIDTHS)[w]
width_index(w::AbstractString) = findfirst(p -> first(p) == w, WIDTHS)   # 1, 2, 3

# Two sets with disjoint streams and seed blocks. The smoke never enters a result.
#   cell seed = seed_base + seed_width·w + 100·d + j,  w = width index, d = 0-based draw, j = 1 … ncells
# Production spans 59,000,101 … 61,099,9xx; the smoke 58,910,001 … 58,930,9xx. Both are
# disjoint from seed 1 (every default run), from syn3a-ensemble's reserved blocks (below
# 1,000; 10⁶ … 1,036,095; 2,000,000 + 16·draw + j, prereg/demo.md) and from each other.
const SETS = Dict(
    "production" => (ndraws=1000, ncells=100, z_stream=58_100, procid_stream=58_200,
                     seed_base=58_000_000, seed_width=1_000_000),
    "smoke"      => (ndraws=10, ncells=5, z_stream=58_910, procid_stream=58_920,
                     seed_base=58_900_000, seed_width=10_000),
)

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
every row, and a geometric SD of 2 on every row. It returns (names, s), with s = ln 2.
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
    return ids, log(2.0)
end

"""
The draws of one set at one width. u is ndraws × 838 (log multipliers, u = s·z). procids
is ndraws × ncells (distinct, from 1 … 1000), and seeds is ndraws × ncells. Draw d (1-based
row) comes after rows 1 … d−1 on its stream, so a longer set has a shorter one as its prefix.
"""
function make_draws(setname::AbstractString, w::AbstractString; s=log(2.0), np=838)
    set = SETS[setname]
    k = width_index(w)
    sw = width_factor(w) * s
    zr = Xoshiro(set.z_stream + k)
    pr = Xoshiro(set.procid_stream + k)
    u = Matrix{Float64}(undef, set.ndraws, np)
    procids = Matrix{Int}(undef, set.ndraws, set.ncells)
    seeds = similar(procids)
    for d in 1:set.ndraws
        u[d, :] = sw .* randn(zr, np)
        procids[d, :] = randperm(pr, N_PROCIDS)[1:set.ncells]
        seeds[d, :] = [cell_seed(set, k, d - 1, j) for j in 1:set.ncells]
    end
    return (; u, procids, seeds, sw)
end

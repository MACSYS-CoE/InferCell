# KIM-186: what synthetic_check.jl and rule.jl share, so the check runs the rule's own
# code path (prereg/kim-180 §4 with Amendment 1; Decision log 2026-11-30).
using InferCell, Random, Statistics, Printf

const SEED = 20261128          # §4.1–4.3 and Amendment 1 item 5
const BOOT = 1000              # §4.2
const PERMS = 1000             # §4.3
const BINS = 20                # §4.2
const TARGET, CAP = 0.80, 25   # §4.4
const Z90 = 1.6448536269514722 # a 90% normal interval: point ± Z90·SE
# Module shares: 90% joint over the 6 modules, Bonferroni (Tom's call of 2026-11-30,
# after the gate's module check, job 21990473, and before §4 was read).
const Z_JOINT = 2.3939797998185104
const MODULES = ["ode_central_aa", "ode_nucleotide", "ode_lipid", "ode_transport_other",
                 "cme_gene_expression", "cme_replication"]

function read_table(path; delim = ',')
    lines = filter(!isempty, readlines(path))
    return split(lines[1], delim), [split(l, delim) for l in lines[2:end]]
end

read_modules(path) = (t = read_table(path; delim = '\t'); (String.(first.(t[2])), String.(last.(t[2]))))

# vd_<width>.csv from vd.py, the ranked draws only, in draw order.
function read_vd(path)
    h, rows = read_table(path)
    col(n) = findfirst(==(n), h)
    rk = filter(r -> r[col("ranked")] == "True", rows)
    return (; draw = parse.(Int, getindex.(rk, col("draw"))),
            T = parse.(Float64, getindex.(rk, col("T"))),
            v = parse.(Float64, getindex.(rk, col("v_d"))),
            healthy = parse.(Int, getindex.(rk, col("healthy"))))
end

# Every draw of vd_<width>.csv, ranked or not: its collapse share (prereg §1, §6), the
# unhealthy fraction of its returned cells, with the binomial variance c(1 − c)/n of
# that fraction as its Monte Carlo variance, and whether it was censored.
function read_draws_all(path)
    h, rows = read_table(path)
    col(n) = findfirst(==(n), h)
    healthy = parse.(Int, getindex.(rows, col("healthy")))
    returned = parse.(Int, getindex.(rows, col("returned")))
    c = 1 .- healthy ./ returned
    return (; draw = parse.(Int, getindex.(rows, col("draw"))), collapse = c,
            v = c .* (1 .- c) ./ returned, ranked = getindex.(rows, col("ranked")) .== "True")
end

# KIM-58's u.csv: one row per draw, `draw` then the 838 log-multipliers.
function read_u(path)
    h, rows = read_table(path)
    h[1] == "draw" || error("$path: first column is $(h[1])")
    draws = parse.(Int, first.(rows))
    U = [parse(Float64, rows[d][i + 1]) for d in eachindex(rows), i in 1:(length(h) - 1)]
    return draws, String.(h[2:end]), U
end

normal_interval(x, se; z = Z90) = (x - z * se, x + z * se)

# The tie rule's second stage (Amendment 1 item 5) for select_block: the mean of S at
# the half and double widths, `point`, and its replicates, `boot`. One Xoshiro(seed)
# stream resamples the half design's rows and then the double's in each replicate.
# h and d are (U, T, v).
function stage2(h, d; reps = BOOT, seed = SEED)
    rng = Xoshiro(seed)
    Nh, Nd = length(h[2]), length(d[2])
    mh, md = zeros(Int, Nh, reps), zeros(Int, Nd, reps)
    for r in 1:reps
        for _ in 1:Nh
            mh[rand(rng, 1:Nh), r] += 1
        end
        for _ in 1:Nd
            md[rand(rng, 1:Nd), r] += 1
        end
    end
    bh = first_order_bootstrap(h...; bins = BINS, mults = mh)
    bd = first_order_bootstrap(d...; bins = BINS, mults = md)
    point = (first_order_indices(h...; bins = BINS).S .+ first_order_indices(d...; bins = BINS).S) ./ 2
    return (; point, boot = (bh.S .+ bd.S) ./ 2)
end

# Everything §4 computes on one design, plus the module shares (Tom's calls of
# 2026-11-30): the sum of binned S_i and the sum of linear indices L_i per module,
# each with a bootstrap SE on §4.2's replicates and a 90% normal interval.
function analyse(U, T, v, groups; boot = BOOT, perms = PERMS, seed = SEED)
    pt = first_order_indices(U, T, v; bins = BINS)
    bs = first_order_bootstrap(U, T, v; bins = BINS, reps = boot, rng = Xoshiro(seed))
    pm = permutation_threshold(U, T, v; bins = BINS, reps = perms, rng = Xoshiro(seed))
    lin = linear_indices(U, T, v)
    Lboot = permutedims(reduce(hcat, (linear_indices(U, T, v; mult = view(bs.mults, :, r)).L
                                      for r in 1:size(bs.mults, 2))))
    se = vec(std(bs.S; dims = 1))
    Lse = vec(std(Lboot; dims = 1))
    mods = map(MODULES) do g
        idx = findall(==(g), groups)
        s, l = sum(pt.S[idx]), sum(lin.L[idx])
        s_se, l_se = std(vec(sum(bs.S[:, idx]; dims = 2))), std(vec(sum(Lboot[:, idx]; dims = 2)))
        (; name = g, n = length(idx), S = s, S_se = s_se, L = l, L_se = l_se)
    end
    resid = 1 - sum(lin.L)
    resid_se = std(1 .- vec(sum(Lboot; dims = 2)))
    return (; N = length(T), S = pt.S, V = pt.V, Sboot = bs.S, se, c = pm.c, maxima = pm.maxima,
            L = lin.L, Lboot, Lse, mods, resid, resid_se)
end

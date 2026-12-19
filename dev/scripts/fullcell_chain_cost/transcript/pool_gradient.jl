# KIM-228 (Linear M11, under KIM-194): the transcript factor's gradient through its pool
# inputs, on KIM-185's 455-gene stand-in factor, timed against the B-wide dual pass that
# R1 runs now.
#
# Why. Under R1 the factor reads its birth rates from the mean-field pools, so every one of
# the block's B partials rides through all 455 genes: KIM-195 priced that at KIM-185's
# 194.11 s per width-12 pass (job 21665221), 28.5 s on 16 workers by argument. But the
# factor depends on θ only through the pools. So ∂ℓ/∂pools, taken once, can be contracted
# with the mean field's pool Jacobian, or fed to an adjoint as its source term.
#
# How. Window m of gene g's term reads g's rates only through k[g, m] and k[g, m + 1] (and
# μ_g, which is not a pool): src/transcript_factor.jl's `_window_distribution`. So one pass
# per window with Dual width 2 on (k_m, k_{m+1}) gives every ∂ℓ/∂k[g, j], at the cost of
# KIM-185's per-gene Chunk{2} pass, whatever B is. Through the public `transcript_loglik`
# the windows are summed inside the call, and the same derivative would need 53 partials
# per gene. So the loop below mirrors src's `_cell_loglik` (the same window distribution,
# the same per-(window, start count, cap) cache over cells, `_check_rates` first) and calls
# src's internal `InferCell._window_distribution`. src is not edited. Check (b) compares
# the result with src's public call, so a change in src cannot pass silently.
# Then ∂k[g, j]/∂P_j, a 4-vector, comes from ForwardDiff through `rate_constants`, and
# ∂ℓ/∂P_j = Σ_g ∂ℓ/∂k[g, j] · ∂k[g, j]/∂P_j.
#
# The factor and its data are KIM-185's, by including its driver (unchanged but for its
# program guard, Decision log 2026-11-30). The pools P are 4 NTPs (TRANSCRIPTION_POOLS
# order: ATP, CTP, GTP, UTP) at the 53 switch times (t = 0 and the 52 window ends), so
# 212 inputs. KIM-185's stand-in has no own-protein counts and no CellV, which the full
# cell's transcription reads (KIM-177). The path goes through ∂ℓ/∂k, so those would change
# only the rate-law step; that is argued in the result note, not measured here.
#
# The checks, fixed before any number was read (KIM-228's issue and this header, first commit):
#   item 1  the input count, 4 × 53 = 212; `rate_constants` does not read its time argument
#           (k unchanged bitwise when the switch times shift); and a stand-in θ (10 coordinates)
#           that enters only through the pools gives a value equal to the plain one and
#           partials exactly 0 when the pools are held fixed. The last is structural, not evidence.
#   (a)     central differences of ℓ on FD_INPUTS, h = FD_STEP · |P_j|, one Richardson step
#           (4 D(h/2) − D(h)) / 3, each difference summed gene by gene (each gene's two
#           values by src's public `transcript_loglik`) to keep cancellation down;
#           |FD − AD| / |AD| ≤ FD_REL on every input.
#   (b)     the contraction (∂ℓ/∂P)ᵀ J against the R1-shaped width-10 pass: P as duals seeded
#           with J's rows, through `rate_constants` and src's public `transcript_loglik` on the
#           whole factors. max_b |Δ_b| / max_b |g_b| ≤ CONTRACT_REL (KIM-185's convention); the
#           worst single column is reported too; values within VALUE_REL relative.
#           J is 212 × 10, J[(i, j), b] = 0.1 · |P_j[i]| · N(0, 1), from Xoshiro(J_SEED).
#   (c)     the threaded results equal one worker's bit for bit.
# The identity check: KIM-185's 455-gene density at the truth, −1557198.882524 (its serial.md,
# job 21665221), reproduced at this commit, and its data.jls equal to this commit's data
# where it still deserialises.
#
# Usage: julia --project dev/scripts/fullcell_chain_cost/transcript/pool_gradient.jl <stage> <out>
# Submit through pool_gradient.sh beside this file. Stages:
#   data <out>      KIM-185's data stage (data.jls, data.md), then the identity check against
#                   KIM-185's run (pg_data.md);
#   serial <out>    one thread: item 1, the identity check, the pool gradient (NREP), the
#                   width-10 R1 pass (NREP_WIDE), KIM-185's width-12 pass (NREP_WIDE), and
#                   checks (a) and (b). pg_serial.jls, pg_serial.md, pool_gradient.tsv;
#   threaded <out>  W workers over genes for W in WORKERS (default 1,4,16): the pool gradient
#                   and the width-10 pass per gene, with check (c), the per-gene width-10 sum
#                   against the whole factor, and check (b) at the largest W. pg_threaded.jls/md.
# SMOKE=1: KIM-185's smoke sizes (3 cells, 12 genes, 3 windows). A plumbing pass, never a result.

include(joinpath(@__DIR__, "..", "..", "fullcell_timing_transcript_kim185.jl"))
using InferCell: _window_distribution, _check_rates
using LinearAlgebra: norm

const KIM185_RUN = "/fred/oz022/tkimpson/infercell-kim185-2026-11-26/run"
const KIM185_DENSITY = -1557198.882524   # KIM-185 serial.md, job 21665221 (printed to 6 decimals)
const FD_INPUTS = [(:M_atp_c, 1), (:M_gtp_c, 13), (:M_ctp_c, 27), (:M_utp_c, 40), (:M_atp_c, 53)]
const FD_STEP = 1e-4
const FD_REL = 1e-6
const J_SEED = 22_800_001
const J_COLS = 10
const J_SCALE = 0.1
const CONTRACT_REL = 1e-8
const VALUE_REL = 1e-12
const NREP_WIDE = SMOKE ? 1 : 3

struct WindowTag end
struct PoolTag end

# ---------------------------------------------------------------- the pool inputs

# P as a vector over switch times of 4-vectors (TRANSCRIPTION_POOLS order), and its flat
# index: pool i at switch j is input i + 4(j − 1), column-major over a 4 × (M + 1) array.
pool_inputs(d) = [Vector{Float64}(p) for p in d.pools]
pidx(i, j) = i + 4 * (j - 1)

# Gene g's birth rates at the switch times, from promoter strength S and pools P (any eltype).
gene_rates(b::GeneBlock, S, P) = [rate_constants([S], t, b.mod, p)[1] for (t, p) in zip(b.times, P)]

# Gene g's term at pools P, by src's public factor.
gene_ll_pools(b::GeneBlock, S, μ, P) = transcript_loglik(b.fs, reshape(gene_rates(b, S, P), 1, :), [μ])

# ---------------------------------------------------------------- ∂ℓ/∂pools

# Gene g's value, ∂ℓ_g/∂k[g, :] and ∂ℓ_g/∂P (4 × (M + 1)), one Dual{2} pass per window.
function gene_pool_gradient(b::GeneBlock, S::Float64, μ::Float64, P::Vector{Vector{Float64}})
    k = gene_rates(b, S, P)
    M = length(k) - 1
    K = reshape(k, 1, :)
    for f in b.fs
        _check_rates(f, K, [μ])   # what src's transcript_loglik checks first
    end
    D = ForwardDiff.Dual{WindowTag, Float64, 2}
    k0 = [D(k[m], ForwardDiff.Partials((1.0, 0.0))) for m in 1:M]
    k1 = [D(k[m + 1], ForwardDiff.Partials((0.0, 1.0))) for m in 1:M]
    cache = Dict{NTuple{3, Int}, Vector{D}}()
    buf1 = D[]
    buf2 = D[]
    val = 0.0
    gk = zeros(M + 1)
    for f in b.fs
        cap = only(f.caps)
        for m in 1:M
            a = m == 1 ? f.y0[1] : f.y[1, m - 1]
            v = get!(() -> _window_distribution(f, 1, a, k0[m], k1[m], μ, buf1, buf2), cache, (m, a, cap))
            t = log(v[f.y[1, m] + 1])
            val += ForwardDiff.value(t)
            gk[m] += ForwardDiff.partials(t, 1)
            gk[m + 1] += ForwardDiff.partials(t, 2)
        end
    end
    gP = zeros(4, M + 1)
    for j in 1:(M + 1)
        r = p -> rate_constants([S], b.times[j], b.mod, p)[1]
        gP[:, j] .= gk[j] .* ForwardDiff.gradient(r, P[j])
    end
    return (val, gk, gP)
end

# The whole factor's value, ∂ℓ/∂k (genes × (M + 1)) and ∂ℓ/∂P (4 × (M + 1)), threaded over
# genes; the results land in gene order and are summed in that order, so every W gives the
# same bits. This is the callable KIM-194 contracts with the mean field's pool Jacobian.
function pool_gradient(bs, d, x, P; workers = 1, order = eachindex(bs))
    kd = exp(x[end])
    r = over_genes(length(bs), workers, order) do g
        gene_pool_gradient(bs[g], exp(x[g]), kd / bs[g].len, P)
    end
    value = foldl(+, (q[1] for q in r))
    Gk = reduce(vcat, [permutedims(q[2]) for q in r])
    gP = foldl(+, (q[3] for q in r))
    return (; value, Gk, gP)
end

contract(gP, J) = J' * vec(gP)

# ---------------------------------------------------------------- the R1-shaped wide pass

# A fixed stand-in pool Jacobian, 4(M + 1) × J_COLS, scaled to each pool's magnitude.
function stand_in_jacobian(P)
    rng = Xoshiro(J_SEED)
    J = randn(rng, 4 * length(P), J_COLS)
    for j in eachindex(P), i in 1:4
        J[pidx(i, j), :] .*= J_SCALE * abs(P[j][i])
    end
    return J
end

# P as duals whose partials are J's rows: what the mean field's pools are under θ-duals.
function seeded_pools(P, J, ::Val{N}) where {N}
    D = ForwardDiff.Dual{PoolTag, Float64, N}
    return [[D(P[j][i], ForwardDiff.Partials(ntuple(b -> J[pidx(i, j), b], N))) for i in 1:4] for j in eachindex(P)]
end

# The whole factor at pools Pd, by src's public call on the whole-factor list.
function wide_whole(fs, bs, d, x, Pd)
    k = reduce(vcat, [permutedims(gene_rates(bs[g], exp(x[g]), Pd)) for g in eachindex(bs)])
    return transcript_loglik(fs, k, exp(x[end]) ./ d.lens)
end

# The same, gene by gene, threaded; summed in gene order.
function wide_pergene(bs, x, Pd; workers = 1, order = eachindex(bs))
    kd = exp(x[end])
    r = over_genes(length(bs), workers, order) do g
        gene_ll_pools(bs[g], exp(x[g]), kd / bs[g].len, Pd)
    end
    return foldl(+, r)
end

partials_vec(w) = collect(ForwardDiff.partials(w))

# Bitwise equality of two duals, value and partials. ForwardDiff's == compares values only.
same_dual(a, b) = ForwardDiff.value(a) == ForwardDiff.value(b) && partials_vec(a) == partials_vec(b)

# Check (b): the contraction against a wide pass's partials.
function contraction_check(pg, J, w)
    gw = partials_vec(w)
    gc = contract(pg.gP, J)
    rel = maximum(abs.(gc .- gw)) / maximum(abs.(gw))
    col = maximum(abs.(gc .- gw) ./ abs.(gw))
    vrel = abs(pg.value - ForwardDiff.value(w)) / abs(ForwardDiff.value(w))
    return (; rel, col, vrel, gw, gc, pass = rel <= CONTRACT_REL && vrel <= VALUE_REL)
end

# ---------------------------------------------------------------- the checks

# Item 1. The input count; `rate_constants` ignores its time argument; and a θ that enters
# only through the pools, with the pools held fixed, leaves the value and gives 0 partials.
function item1_check(bs, d, x, P)
    n = 4 * length(P)
    sub = 1:min(6, length(bs))
    tshift = all(sub) do g
        b = bs[g]
        moved = GeneBlock(b.fs, b.mod, b.len, b.times .+ 17.0, b.pools)
        gene_rates(moved, exp(x[g]), P) == gene_rates(b, exp(x[g]), P)
    end
    θ = zeros(J_COLS)
    fsub = [TranscriptFactor(d.y0[sub], d.y[c, sub, :]; kmax = d.kmax[sub], μmin = d.μmin[sub]) for c in axes(d.y, 1)]
    dsub = (; lens = d.lens[sub])
    xs = vcat(x[sub], x[end])
    plain = wide_whole(fsub, bs[sub], dsub, xs, P)
    fixed = th -> wide_whole(fsub, bs[sub], dsub, xs, P)   # θ reaches the factor only via P; P held
    res = DR.GradientResult(θ)
    ForwardDiff.gradient!(res, fixed, θ)
    zero_partials = all(iszero, DR.gradient(res))
    same_value = DR.value(res) == plain
    inputs = ["pools: $(join(TRANSCRIPTION_POOLS, ", ")) at $(length(P)) switch times ($n inputs)",
              "per gene: promoter strength S_g (log S_g a coordinate of KIM-185's block)",
              "per gene: μ_g = krnadeg / len_g (krnadeg a coordinate of KIM-185's block)",
              "constants: the gene's length, base counts and first two bases; rnap_conc = $(bs[1].mod.rnap_conc); base mapping :$(bs[1].mod.base_mapping)",
              "data: each factor's y0, y, caps, kmax, μmin, τ = $(bs[1].fs[1].τ) s, switch = $(bs[1].fs[1].switch) s"]
    say("item 1: $n pool inputs; time-argument independence ", tshift, "; θ only through fixed pools: value unchanged ",
        same_value, ", partials all zero ", zero_partials)
    (tshift && zero_partials && same_value) || error("item 1's check failed")
    return (; n, tshift, zero_partials, same_value, inputs, genes_checked = length(sub))
end

function perturbed(P, i, j, δ)
    Q = [copy(p) for p in P]
    Q[j][i] += δ
    return Q
end

# Check (a): central differences, each difference summed gene by gene.
function fd_check(bs, d, x, P, pg; workers = 1, order = eachindex(bs))
    kd = exp(x[end])
    M1 = length(P)
    map(FD_INPUTS) do (sp, j0)
        i = findfirst(==(sp), TRANSCRIPTION_POOLS)
        j = min(j0, M1)
        h = FD_STEP * abs(P[j][i])
        function D(hh)
            Pp, Pm = perturbed(P, i, j, hh), perturbed(P, i, j, -hh)
            r = over_genes(length(bs), workers, order) do g
                b = bs[g]
                gene_ll_pools(b, exp(x[g]), kd / b.len, Pp) - gene_ll_pools(b, exp(x[g]), kd / b.len, Pm)
            end
            return foldl(+, r) / (2hh)
        end
        d1, d2 = D(h), D(h / 2)
        dr = (4d2 - d1) / 3
        ad = pg.gP[i, j]
        rel, rel1 = abs(dr - ad) / abs(ad), abs(d1 - ad) / abs(ad)
        say(@sprintf("check (a) %s at switch %d: AD %.12e, FD(h) %.12e, Richardson %.12e, rel. %.2e (FD(h) alone %.2e)",
                     sp, j, ad, d1, dr, rel, rel1))
        (; pool = sp, switch = j, h, ad, fd_h = d1, fd_h2 = d2, richardson = dr, rel, rel_h = rel1, pass = rel <= FD_REL)
    end
end

# ---------------------------------------------------------------- stages

function run_pg_data(out)
    run_data(out)
    d = load(out, "data")
    fields = (:y, :y0, :k, :μ, :pools, :times, :logS, :lens, :kmax, :μmin, :caps)
    r = try
        deserialize(joinpath(KIM185_RUN, "data.jls")).result
    catch e
        e
    end
    # Only the deserialisation is caught: a missing field below raises.
    cmp = r isa Exception ? (; loaded = false, equal = missing, fields = Symbol[], err = sprint(showerror, r)) :
          (; loaded = true, equal = SMOKE ? missing : all(getproperty(d, s) == getproperty(r, s) for s in fields),
           fields = collect(fields), err = "")
    say("KIM-185's data.jls: loaded ", cmp.loaded, ", equal ", cmp.equal, cmp.loaded ? "" : " ($(first(cmp.err, 200)))")
    cmp.equal === false && error("this commit's data differ from KIM-185's data.jls")
    save(out, "pg_data", cmp; stage = "data")
    open(joinpath(out, "pg_data.md"), "w") do io
        println(io, "# KIM-228: the data, against KIM-185's\n")
        println(io, "Commit `", COMMIT, "`, job ", JOB, ", on ", RAN_ON.host, ". SMOKE = ", SMOKE, ".\n")
        println(io, "- KIM-185's data stage ran unchanged at this commit (`data.md` beside this file).")
        println(io, "- KIM-185's `", joinpath(KIM185_RUN, "data.jls"), "`: deserialised ", cmp.loaded,
                cmp.loaded ? "; fields $(join(cmp.fields, ", ")) equal to this commit's: $(cmp.equal)." :
                             "; it does not deserialise at this commit ($(first(cmp.err, 300))). The density check in `pg_serial.md` stands in.")
    end
    print(read(joinpath(out, "pg_data.md"), String))
end

function pg_setup(out)
    d = load(out, "data")
    bs = blocks(d)
    x = vcat(d.logS, log(d.krnadeg))
    order = sortperm([sum(f.caps[1] for f in b.fs) for b in bs]; rev = true)
    P = pool_inputs(d)
    J = stand_in_jacobian(P)
    # compile on a one-cell copy, with the same types
    tiny = blocks(d; cells = 1:1)
    ftiny = whole_factors(d; cells = 1:1)
    pool_gradient(tiny, d, x, P)
    wide_whole(ftiny, tiny, d, x, seeded_pools(P, J, Val(J_COLS)))
    wide_pergene(tiny, x, seeded_pools(P, J, Val(J_COLS)))
    return d, bs, x, order, P, J
end

strip_(v) = [Base.structdiff(r, (; value = 0)) for r in v]

function run_pg_serial(out)
    env = environment()
    say("serial: ", env)
    d, bs, x, order, P, J = pg_setup(out)
    G = length(bs)
    fs = whole_factors(d)
    # Identity: KIM-185's density at the truth.
    dens = density(bs, d, x)
    drel = abs(dens - KIM185_DENSITY) / abs(KIM185_DENSITY)
    say(@sprintf("identity: density at the truth %.6f, KIM-185's %.6f, rel. diff %.2e", dens, KIM185_DENSITY, drel))
    SMOKE || drel < 1e-11 || error("the density at the truth is not KIM-185's")
    it1 = item1_check(bs, d, x, P)
    # The pool gradient.
    tp = reps(() -> pool_gradient(bs, d, x, P), NREP)
    pg = tp[1].value
    say(@sprintf("pool gradient, serial: %s s (median %.2f); value %.10f; |∂ℓ/∂P| %.6g", fmt(tp), med(tp), pg.value, norm(pg.gP)))
    # The R1-shaped width-10 pass on the whole factor, and check (b).
    Pd = seeded_pools(P, J, Val(J_COLS))
    tw = reps(() -> wide_whole(fs, bs, d, x, Pd), NREP_WIDE)
    cb = contraction_check(pg, J, tw[1].value)
    say(@sprintf("width-%d pass, serial: %s s (median %.2f); check (b): max |Δ| / max |g| %.2e, worst column %.2e, value rel. %.2e: %s",
                 J_COLS, fmt(tw), med(tw), cb.rel, cb.col, cb.vrel, cb.pass ? "PASS" : "FAIL"))
    # KIM-185's width-12 pass, timed to tie back to its 194.11 s.
    N = ForwardDiff.pickchunksize(G + 1)
    naive_pass(whole_factors(d; cells = 1:1), bs, d, x, Val(N))
    tn = reps(() -> naive_pass(fs, bs, d, x, Val(N)), NREP_WIDE)
    say(@sprintf("KIM-185's width-%d pass: %s s (median %.2f)", N, fmt(tn), med(tn)))
    # Check (a).
    ca = fd_check(bs, d, x, P, pg)
    s = (; env, G, ncells = size(d.y, 1), nwindows = size(d.y, 3), density = dens, density_rel = drel, item1 = it1,
         pool = strip_(tp), value = pg.value, Gk = pg.Gk, gP = pg.gP, J, wide = strip_(tw), wide_value = ForwardDiff.value(tw[1].value),
         check_b = Base.structdiff(cb, (; gw = 0, gc = 0)), gw = cb.gw, gc = cb.gc, naive = (; chunk = N, pass = strip_(tn)),
         check_a = ca)
    save(out, "pg_serial", s; stage = "serial")
    write_pool_tsv(out, d, pg)
    write_pg_serial_md(out, s)
    all(c.pass for c in ca) && cb.pass || SMOKE || error("check (a) or (b) failed; see pg_serial.md")
end

# ∂ℓ/∂P as a table, for KIM-194: one row per (switch, pool).
function write_pool_tsv(out, d, pg)
    open(joinpath(out, "pool_gradient.tsv"), "w") do io
        println(io, "switch\tt_s\tpool\tdl_dP")
        for j in axes(pg.gP, 2), i in 1:4
            println(io, j, '\t', d.times[j], '\t', TRANSCRIPTION_POOLS[i], '\t', @sprintf("%.17g", pg.gP[i, j]))
        end
    end
end

function write_pg_serial_md(out, s)
    io = IOBuffer()
    p(xs...) = println(io, xs...)
    e = s.env
    p("# KIM-228: the transcript factor's gradient through its pools, serial\n")
    p("Commit `", COMMIT, "`, job ", JOB, ", on ", e.host, " (", e.cpu, "), Julia ", e.julia, ", ForwardDiff ", e.forwarddiff, ", ",
      e.threads, " thread(s), BLAS ", e.blas, " thread(s). SMOKE = ", SMOKE, ". ", s.ncells, " cells × ", s.G, " genes × ",
      s.nwindows, " windows. A full GC ran before each call; each call's types compiled first on a one-cell copy.\n")
    p("## Identity and item 1\n")
    p(@sprintf("- **KIM-185's density at the truth:** %.6f here, against %.6f (job 21665221), rel. diff %.2e.", s.density, KIM185_DENSITY, s.density_rel))
    it = s.item1
    p("- **Pool inputs:** ", it.n, ". `rate_constants` gives the same rates bitwise with the switch times moved by 17 s: ", it.tshift,
      ". A θ of ", J_COLS, " coordinates entering only through the pools, pools held fixed (genes 1–", it.genes_checked,
      "): value unchanged ", it.same_value, ", partials all zero ", it.zero_partials, ". This last is structural.")
    p("- **What the factor reads:**")
    for l in it.inputs
        p("  - ", l)
    end
    p("\n## Timing\n")
    p("| call | AD | each, s | median, s | GiB allocated (median) | GC s (median) |")
    p("|---|---|---|---|---|---|")
    row(name, ad, v) = p("| ", name, " | ", ad, " | ", fmt(v), " | ", @sprintf("%.2f", med(v)), " | ", @sprintf("%.2f", med(v, :gib)), " | ",
                         @sprintf("%.2f", med(v, :gc)), " |")
    row("pool gradient (value, ∂ℓ/∂k, ∂ℓ/∂P)", "ForwardDiff, Dual width 2 per window on (k_m, k_{m+1})", s.pool)
    row("R1-shaped pass, whole factor", "pools as Dual width $(J_COLS), seeded with J", s.wide)
    row("KIM-185's naive pass, whole factor", "Dual width $(s.naive.chunk) over log S and log krnadeg", s.naive.pass)
    p("\n## Check (b): the contraction against the width-", J_COLS, " pass\n")
    c = s.check_b
    p(@sprintf("max_b |Δ_b| / max_b |g_b| = %.2e (tolerance %.0e); worst single column %.2e; value %.10f against %.10f, rel. %.2e. **%s**\n",
               c.rel, CONTRACT_REL, c.col, s.value, s.wide_value, c.vrel, c.pass ? "PASS" : "FAIL"))
    p("| column | width-", J_COLS, " pass | (∂ℓ/∂P)ᵀ J | rel. diff |")
    p("|---|---|---|---|")
    for b in eachindex(s.gw)
        p(@sprintf("| %d | %.12e | %.12e | %.2e |", b, s.gw[b], s.gc[b], abs(s.gc[b] - s.gw[b]) / abs(s.gw[b])))
    end
    p("\n## Check (a): central differences\n")
    p("h = ", FD_STEP, " · |P_j|; Richardson (4 D(h/2) − D(h)) / 3; differences summed gene by gene. Tolerance ", FD_REL, ".\n")
    p("| pool | switch | ∂ℓ/∂P (AD) | Richardson | rel. diff | D(h) alone, rel. | verdict |")
    p("|---|---|---|---|---|---|---|")
    for r in s.check_a
        p(@sprintf("| %s | %d | %.12e | %.12e | %.2e | %.2e | %s |", r.pool, r.switch, r.ad, r.richardson, r.rel, r.rel_h,
                   r.pass ? "PASS" : "FAIL"))
    end
    write(joinpath(out, "pg_serial.md"), String(take!(io)))
    print(read(joinpath(out, "pg_serial.md"), String))
end

function run_pg_threaded(out)
    env = environment()
    say("threaded: ", env)
    d, bs, x, order, P, J = pg_setup(out)
    wenv = strip(get(ENV, "WORKERS", ""))
    ws = [parse(Int, w) for w in split(isempty(wenv) ? (SMOKE ? "1,2" : "1,4,16") : wenv, ',')]
    all(<=(Threads.nthreads()), ws) || error("WORKERS $ws exceed $(Threads.nthreads()) threads")
    Pd = seeded_pools(P, J, Val(J_COLS))
    pg1 = pool_gradient(bs, d, x, P)
    w1 = wide_pergene(bs, x, Pd)
    # The per-gene width-10 sum against the whole factor's.
    ww = wide_whole(whole_factors(d), bs, d, x, Pd)
    gw1, gww = partials_vec(w1), partials_vec(ww)
    prel = maximum(abs.(gw1 .- gww)) / maximum(abs.(gww))
    pvrel = abs(ForwardDiff.value(w1) - ForwardDiff.value(ww)) / abs(ForwardDiff.value(ww))
    say(@sprintf("per-gene width-%d sum against the whole factor: partials %.2e, value %.2e", J_COLS, prel, pvrel))
    prel < 1e-12 && pvrel < 1e-13 || error("the per-gene width-$(J_COLS) pass is not the whole factor's")
    rows = map(ws) do w
        pool_gradient(bs, d, x, P; workers = w, order); wide_pergene(bs, x, Pd; workers = w, order)
        pgw = pool_gradient(bs, d, x, P; workers = w, order)
        ww_ = wide_pergene(bs, x, Pd; workers = w, order)
        (pgw.value == pg1.value && pgw.gP == pg1.gP && pgw.Gk == pg1.Gk && same_dual(ww_, w1)) ||
            error("$w workers do not give one worker's results bit for bit")
        cb = contraction_check(pgw, J, ww_)   # check (b) on this W's results
        say(@sprintf("%d workers: check (c) bit for bit (value, ∂ℓ/∂k, ∂ℓ/∂P, width-%d value and partials); check (b) %.2e, worst column %.2e, value %.2e: %s",
                     w, J_COLS, cb.rel, cb.col, cb.vrel, cb.pass ? "PASS" : "FAIL"))
        tp = reps(() -> pool_gradient(bs, d, x, P; workers = w, order), NREP)
        tw = reps(() -> wide_pergene(bs, x, Pd; workers = w, order), NREP_WIDE)
        say(@sprintf("%d workers: pool gradient %s s (median %.2f); width-%d pass %s s (median %.2f)", w, fmt(tp), med(tp), J_COLS, fmt(tw), med(tw)))
        (; workers = w, pool = strip_(tp), wide = strip_(tw), check_b = Base.structdiff(cb, (; gw = 0, gc = 0)))
    end
    cb = rows[end].check_b
    t = (; env, rows, G = length(bs), prel, pvrel, check_b = cb)
    save(out, "pg_threaded", t; stage = "threaded")
    write_pg_threaded_md(out, t)
    cb.pass || SMOKE || error("check (b) failed on the threaded pass")
end

function write_pg_threaded_md(out, t)
    io = IOBuffer()
    p(xs...) = println(io, xs...)
    e = t.env
    p("# KIM-228: the transcript factor's gradient through its pools, threaded over genes\n")
    p("Commit `", COMMIT, "`, job ", JOB, ", on ", e.host, " (", e.cpu, "), Julia ", e.julia, ", ForwardDiff ", e.forwarddiff, ", ",
      e.threads, " threads, GC threads ", e.gc.total, " (sweep ", e.gc.sweep, "), BLAS ", e.blas, " thread(s). SMOKE = ", SMOKE,
      ". W tasks pull genes off a shared counter, heaviest first (KIM-185's `over_genes`). At every W the pool gradient and the ",
      "width-", J_COLS, " pass equal one worker's bit for bit. A full GC ran before each call.\n")
    p(@sprintf("The width-%d pass runs gene by gene here; its sum equals the whole factor's pass to %.2e (partials, max |Δ| / max |g|) and %.2e (value).",
               J_COLS, t.prel, t.pvrel))
    c = t.check_b
    p(@sprintf("Check (b) on it at %d workers: %.2e, worst column %.2e, value %.2e: **%s**. ", t.rows[end].workers, c.rel, c.col, c.vrel,
               c.pass ? "PASS" : "FAIL"),
      "Check (c) compares the width-", J_COLS, " pass's value and partials, not only the value (ForwardDiff's `==` compares values).\n")
    b = t.rows[1]
    p("| workers | pool gradient, each s | median s | speed-up | width-", J_COLS, " pass, each s | median s | speed-up | ratio wide / pool | GC s pool (median) |")
    p("|---|---|---|---|---|---|---|---|---|")
    for r in t.rows
        p(@sprintf("| %d | %s | %.2f | %.2f | %s | %.2f | %.2f | %.1f | %.2f |", r.workers, fmt(r.pool), med(r.pool), med(b.pool) / med(r.pool),
                   fmt(r.wide), med(r.wide), med(b.wide) / med(r.wide), med(r.wide) / med(r.pool), med(r.pool, :gc)))
    end
    p("\nSpeed-up is against the first row, on the same node in the same job.")
    write(joinpath(out, "pg_threaded.md"), String(take!(io)))
    print(read(joinpath(out, "pg_threaded.md"), String))
end

function pg_main()
    length(ARGS) == 2 || error("usage: julia --project $(PROGRAM_FILE) <data|serial|threaded> <out>")
    stage, out = ARGS[1], abspath(ARGS[2])
    stage == "data" ? run_pg_data(out) :
    stage == "serial" ? run_pg_serial(out) :
    stage == "threaded" ? run_pg_threaded(out) : error("unknown stage $stage")
end

if abspath(PROGRAM_FILE) == @__FILE__
    pg_main()
end

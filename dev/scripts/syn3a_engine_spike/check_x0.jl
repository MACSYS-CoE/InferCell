# KIM-259 item 2: the spike's first-minute rates and ODE right-hand side at x0 against
# KIM-195's mean field, dev/scripts/fullcell_route_cost/model.jl, included read-only and
# unmodified (spec/prereg/kim-259.md §8). x0 is procid 1's initial counts.
#
#   julia --project=dev/scripts/syn3a_engine_spike dev/scripts/syn3a_engine_spike/check_x0.jl [out]
#
# The check passes if every compared entry agrees to 1e-12 relative: |a − b| / |b| for
# the rate constants, fluxes, p and y0 (b = 0 needs a = 0 exactly), and for du_i
# |a − b| / Σ_j |S_ij V_j|, since the two codes sum each du_i's terms in different orders.
# Exits 1 if it fails.

using Printf, SHA, LinearAlgebra, SparseArrays

const SPIKE = @__DIR__
const REPO = normpath(joinpath(SPIKE, "..", "..", ".."))
const MODEL_JL = joinpath(REPO, "dev", "scripts", "fullcell_route_cost", "model.jl")
const TOL = 1e-12

include(joinpath(SPIKE, "engine.jl"))
const E = Syn3AEngine

module KIM195
include(Main.MODEL_JL)
end

rel(a, b) = b == 0 ? (a == 0 ? 0.0 : Inf) : abs(a - b) / abs(b)

function report(io, name, err)
    i = argmax(err)
    @printf(io, "%-28s n = %4d  max rel err = %.3e (entry %d)  exact = %d  %s\n", name, length(err), err[i], i,
            count(iszero, err), err[i] <= TOL ? "ok" : "FAIL")
    return err[i] <= TOL
end

function main(out)
    io = IOBuffer()
    println(io, "KIM-259 item 2: the spike at x0 (procid 1) against KIM-195's model.jl")
    println(io, "infercell_git ", readchomp(`git -C $REPO rev-parse HEAD`))
    println(io, "model.jl sha256 ", bytes2hex(open(sha256, MODEL_JL)), " (git: ",
            readchomp(`git -C $REPO log -1 --format=%h -- $MODEL_JL`), ", unmodified: ",
            isempty(readchomp(`git -C $REPO status --porcelain -- $MODEL_JL`)), ")")
    println(io, "slurm_job ", get(ENV, "SLURM_JOB_ID", "none"), " host ", gethostname(), " cpu ", Sys.cpu_info()[1].model)
    # model.jl reads syn3a-ensemble's data/model; the spike reads the vendored copy.
    same = true
    for (root, _, files) in walkdir(E.MODEL_DIR), f in files
        rp = relpath(joinpath(root, f), E.MODEL_DIR)
        endswith(rp, ".csv") || continue
        a = open(sha256, joinpath(E.MODEL_DIR, rp)); b = open(sha256, joinpath(KIM195.MODEL, rp))
        a == b || (println(io, "table differs: ", rp); same = false)
    end
    println(io, "every .csv under the vendored tables equals syn3a-ensemble's: ", same)

    # The reference.
    m = KIM195.load_model()
    blk = KIM195.Block(m)
    kode = KIM195.ode_constants(m, blk, Float64[])
    x = copy(m.x0)
    mn = KIM195.rebuild!(x, m, blk, Float64[], kode; first=true, smooth=false)
    println(io, "rebuild! changed x0: ", x != m.x0, " (it writes CellV = ", x[m.i_cellv], "; x0 has ", m.x0[m.i_cellv], ")")
    v = Vector{Float64}(undef, length(m.dag.op))
    KIM195.eval_dag!(v, m.dag, x, false)
    y0 = x[m.ode.cme] ./ mn.c
    Vref = zeros(size(m.ode.S, 2))
    Base.invokelatest(m.ode.flux!, Vref, y0, mn.p, kode)
    duref = m.ode.S * Vref
    scale = abs.(m.ode.S) * abs.(Vref)

    # The spike.
    em = E.Model()
    X0 = E.initial_counts(em, 1)
    println(io, "x0 equal: ", Float64.(X0) == m.x0, "; ODE species equal: ", E.ODE_IDS == m.ode.ids,
            "; CME species equal: ", em.cme.species == m.names)
    rp = E.run!(E.own(em.rates), X0)
    k = [E.root(rp, j) for j in 1:m.nr]
    hp = E.run!(E.own(em.hook), X0)
    ne = length(E.ENZYME_NODES)
    println(io, "enzyme nodes equal (as sets): ", sort(E.ENZYME_NODES) == sort(m.ode.enzyme_nodes))
    slot_ref = Dict(id => i for (i, id) in enumerate(m.ode.enzyme_nodes))
    p_mine = [E.root(hp, i) for i in 1:ne]
    p_ref = [mn.p[slot_ref[id]] for id in E.ENZYME_NODES]         # the reference's p, in the spike's order
    y0_mine = [E.root(hp, ne + i) for i in 1:E.NY]
    y0_dag_ref = v[m.ode.init_nodes]
    V = zeros(E.NV); du = zeros(E.NY)
    E.flux!(V, y0, p_ref)
    E.rhs!(du, y0, p_ref, 0.0)

    ok = true
    ok &= report(io, "rate constants", rel.(k, mn.k))
    ok &= report(io, "p (enzyme nodes)", rel.(p_mine, p_ref))
    ok &= report(io, "y0 (init nodes)", rel.(y0_mine, y0_dag_ref))
    ok &= report(io, "fluxes V at reference y0, p", rel.(V, Vref))
    ok &= report(io, "du / sum|S_ij V_j|", [scale[i] == 0 ? (du[i] == duref[i] ? 0.0 : Inf) : abs(du[i] - duref[i]) / scale[i]
                                           for i in eachindex(du)])
    plain = rel.(du, duref)
    i = argmax(plain)
    @printf(io, "%-28s n = %4d  max rel err = %.3e (entry %d, %s; |du| = %.3e, sum|terms| = %.3e)  reported, not gated\n",
            "du plain |a-b|/|b|", length(plain), plain[i], i, E.ODE_IDS[i], abs(duref[i]), scale[i])
    nz = count(!iszero, mn.k)
    println(io, "rate constants: $(m.nr), $(nz) nonzero; the rate column of cme/reactions.csv differs from the rebuilt rates in ",
            count(j -> m.k_rate_col[j] != mn.k[j], 1:m.nr), " reactions")
    println(io, ok ? "PASS: every entry within 1e-12 relative" : "FAIL")
    s = String(take!(io))
    print(s)
    out === nothing || write(out, s)
    return ok
end

ok = main(isempty(ARGS) ? nothing : ARGS[1])
ok || exit(1)

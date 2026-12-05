# KIM-259: one full syn3A cell on InferCell's own SSA kernel (a spike, outside src/).
#
# The published hybrid CME–ODE model of the full cell, read from the vendored tables
# (src/organisms/syn3a/data/model/, KIM-232), with the CME on `InferCell.SSA` (KIM-237).
# The design follows SpeedyCell (syn3a-ensemble code/SpeedyCell at 2075809): its event
# loop (`advance!` in CME/segment.jl), its minute loop and hook (`run_cell!` in
# Cell/cell.jl, `ode_span` in Cell/hook.jl) and its writeback (Cell/writeback.jl). The
# code here is this spike's own; the hook's constants are copied from writeback.jl.
#
# One cell, minute by minute, as the reference records it (its first minute is
# discarded, so simulated minute k here is the reference's restart minute k):
#   1. the CME rate constants are rebuilt from the counts, through nodes.csv's DAG from
#      cme/rate_rules.csv (never from the `rate` column of cme/reactions.csv, which is the
#      discarded first minute's);
#   2. exact SSA runs on a clock from 0 to 60 s; the hook fires at the first event at or
#      after each whole second (LM's 1e-9 slack), so 59 hooks in a healthy minute;
#   3. at each hook, the enzyme concentrations p and the initial state y0 are rebuilt
#      from the counts through the DAG, the 146-species ODE is integrated over
#      `ode_span(t_hook, t_previous_hook)` by FBDF with KLU (rtol 1e-8, atol 1e-12), and
#      the result is written back into the counts;
#   4. at 60 s the minute ends, and the next one restarts the clock at 0.

module Syn3AEngine

import InferCell
using ADTypes: AutoForwardDiff, AutoSparse
using DifferentiationInterface: Constant, prepare_jacobian, jacobian!
using LinearSolve: KLUFactorization
using OrdinaryDiffEqBDF: FBDF, solve
using Printf: @sprintf
using SciMLBase: ODEFunction, ODEProblem, successful_retcode
using SparseArrays: SparseMatrixCSC, sparse, nonzeros, rowvals, nzrange
using SparseConnectivityTracer: TracerSparsityDetector
using SparseMatrixColorings: GreedyColoringAlgorithm, sparsity_pattern
import ForwardDiff

const SSA = InferCell.SSA

const MODEL_DIR = normpath(joinpath(@__DIR__, "..", "..", "..", "src", "organisms", "syn3a", "data", "model"))

# Rows of a headed, unquoted CSV, split into at most `ncol` fields (a free-text last
# column may hold commas).
function rows(path)
    lines = filter(!isempty, readlines(path))
    ncol = length(split(lines[1], ','))
    return [split(l, ','; limit=ncol) for l in lines[2:end]]
end

# ======================================================================================
# The DAG of nodes.csv, compiled to a straight-line program with Python's semantics
# (data/model/README.md): int op int stays an exact integer (overflow throws, as Python's
# unbounded ints would not silently wrap); every other combination is Float64. A slot's
# type can depend on values (min, max and select_gt keep the chosen argument's type), so
# each slot carries a flag and both an Int and a Float64 register.

@enum DOp::UInt8 D_CONST D_COUNT D_ADD D_SUB D_MUL D_DIV D_POW D_NEG D_ABS D_ROUND D_TRUNC D_FLOOR D_FLOORDIV D_MOD D_MIN D_MAX D_SELECT_GT
const DOPS = Dict("const" => D_CONST, "count" => D_COUNT, "add" => D_ADD, "sub" => D_SUB, "mul" => D_MUL,
                  "div" => D_DIV, "pow" => D_POW, "neg" => D_NEG, "abs" => D_ABS, "round" => D_ROUND,
                  "trunc" => D_TRUNC, "floor" => D_FLOOR, "floordiv" => D_FLOORDIV, "mod" => D_MOD,
                  "min" => D_MIN, "max" => D_MAX, "select_gt" => D_SELECT_GT)

"""The node table: op, argument ids and the literal or species of each node, by id."""
struct NodeTable
    op::Vector{DOp}
    args::Vector{Vector{Int}}
    text::Vector{String}          # const: the literal; count: the species name
end

function NodeTable(dir::AbstractString)
    op, args, text = DOp[], Vector{Int}[], String[]
    for (k, r) in enumerate(rows(joinpath(dir, "nodes.csv")))
        parse(Int, r[1]) == k || error("nodes.csv: id $(r[1]) at row $k")
        o = DOPS[r[2]]
        push!(op, o)
        if o == D_CONST || o == D_COUNT
            push!(args, Int[]); push!(text, String(r[3]))
        else
            a = parse.(Int, split(r[3], ';'))
            all(<(k), a) || error("nodes.csv: node $k is not after its arguments")
            push!(args, a); push!(text, "")
        end
    end
    return NodeTable(op, args, text)
end

"""
    Program

The nodes reachable from some roots, in id order (which is topological), renumbered to
slots 1…n. Instruction k's arguments are `arg[aptr[k]:aptr[k+1]-1]`, all earlier slots.
`ilit`/`flit`/`litf` hold a const's literal (or a count's species index in `ilit`).
Registers `iv`, `fv`, `isf` are the workspace: one Program per cell, never shared.
"""
struct Program
    op::Vector{DOp}
    aptr::Vector{Int32}
    arg::Vector{Int32}
    ilit::Vector{Int}
    flit::Vector{Float64}
    litf::Vector{Bool}
    roots::Vector{Int32}         # the slot of each requested root, in request order
    iv::Vector{Int}
    fv::Vector{Float64}
    isf::Vector{Bool}
end

# A literal is a float if it has '.', 'e', "inf" or "nan" (README); otherwise an integer.
is_float_literal(s) = (t = lowercase(s); any(c -> occursin(c, t), (".", "e", "inf", "nan")))

function Program(nt::NodeTable, roots::AbstractVector{<:Integer}, species_index::Dict{String,Int})
    n = length(nt.op)
    keep = falses(n)
    keep[roots] .= true
    for i in n:-1:1
        keep[i] && (keep[nt.args[i]] .= true)
    end
    slot = cumsum(keep)
    ids = findall(keep)
    op = nt.op[ids]
    ilit = zeros(Int, length(ids)); flit = zeros(length(ids)); litf = falses(length(ids))
    argl = Vector{Int}[]
    for (k, i) in enumerate(ids)
        if op[k] == D_CONST
            s = nt.text[i]
            if is_float_literal(s)
                flit[k] = parse(Float64, s); litf[k] = true
            else
                ilit[k] = parse(Int, s)
            end
        elseif op[k] == D_COUNT
            ilit[k] = species_index[nt.text[i]]
        end
        push!(argl, slot[nt.args[i]])
    end
    m = length(ids)
    return Program(op, Int32.(cumsum([1; length.(argl)])), Int32.(reduce(vcat, argl; init=Int[])), ilit, flit,
                   collect(litf), Int32.(slot[roots]), zeros(Int, m), zeros(m), falses(m) |> collect)
end

"""A copy of `p` with workspace registers of its own (the program is shared)."""
own(p::Program) = Program(p.op, p.aptr, p.arg, p.ilit, p.flit, p.litf, p.roots,
                          similar(p.iv), similar(p.fv), similar(p.isf))

# The C library's pow, as CPython's float ** float calls it (Julia's own ^ can differ
# from it in the last bit).
const LIBM = Sys.islinux() ? "libm.so.6" : "libm"
c_pow(a::Float64, b::Float64) = ccall((:pow, LIBM), Float64, (Float64, Float64), a, b)

function py_fpow(a::Float64, b::Float64)
    a == 0 && b < 0 && throw(DivideError())
    a < 0 && !isinteger(b) && throw(DomainError((a, b), "negative base to a fractional power"))
    return c_pow(a, b)
end

function py_ipow(a::Int, b::Int)
    r = 1
    for _ in 1:b
        r = Base.checked_mul(r, a)
    end
    return r
end

# CPython's float_divmod (Objects/floatobject.c).
function py_fdivmod(a::Float64, b::Float64)
    b == 0 && throw(DivideError())
    m = rem(a, b)
    d = (a - m) / b
    if m != 0
        if (b < 0) != (m < 0)
            m += b
            d -= 1.0
        end
    else
        m = copysign(0.0, b)
    end
    if d != 0
        f = floor(d)
        d - f > 0.5 && (f += 1.0)
    else
        f = copysign(0.0, a / b)
    end
    return f, m
end

@inline fval(p::Program, s) = p.isf[s] ? p.fv[s] : Float64(p.iv[s])
@inline setint!(p::Program, k, x::Int) = (p.iv[k] = x; p.isf[k] = false; nothing)
@inline setflt!(p::Program, k, x::Float64) = (p.fv[k] = x; p.isf[k] = true; nothing)
# Python's a > b for int/float operands is exact; so is Julia's mixed comparison.
@inline greater(p::Program, a, b) = p.isf[a] ? (p.isf[b] ? p.fv[a] > p.fv[b] : p.fv[a] > p.iv[b]) :
                                                (p.isf[b] ? p.iv[a] > p.fv[b] : p.iv[a] > p.iv[b])
@inline function copyslot!(p::Program, k, s)
    p.isf[k] = p.isf[s]; p.iv[k] = p.iv[s]; p.fv[k] = p.fv[s]
    nothing
end

"""
    run!(prog, counts) -> prog

Evaluate every instruction of `prog` at `counts` (all CME species, in LM order).
"""
function run!(p::Program, X::AbstractVector{<:Integer})
    @inbounds for k in eachindex(p.op)
        o = p.op[k]
        q = p.aptr[k]
        if o == D_CONST
            p.litf[k] ? setflt!(p, k, p.flit[k]) : setint!(p, k, p.ilit[k])
        elseif o == D_COUNT
            setint!(p, k, Int(X[p.ilit[k]]))
        elseif o == D_MIN || o == D_MAX
            best = Int(p.arg[q])
            for r in (q + 1):(p.aptr[k + 1] - 1)
                s = Int(p.arg[r])
                (o == D_MAX ? greater(p, s, best) : greater(p, best, s)) && (best = s)
            end
            copyslot!(p, k, best)
        elseif o == D_SELECT_GT
            a, b, x, y = p.arg[q], p.arg[q + 1], p.arg[q + 2], p.arg[q + 3]
            copyslot!(p, k, greater(p, a, b) ? x : y)
        elseif p.aptr[k + 1] - q == 1          # unary
            a = p.arg[q]
            if p.isf[a]
                v = p.fv[a]
                o == D_NEG ? setflt!(p, k, -v) :
                o == D_ABS ? setflt!(p, k, abs(v)) :
                o == D_ROUND ? setint!(p, k, round(Int, v)) :          # half to even
                o == D_TRUNC ? setint!(p, k, trunc(Int, v)) :
                o == D_FLOOR ? setint!(p, k, floor(Int, v)) : error("node op $o is not unary")
            else
                v = p.iv[a]
                o == D_NEG ? setint!(p, k, Base.checked_neg(v)) :
                o == D_ABS ? setint!(p, k, Base.checked_abs(v)) :
                o in (D_ROUND, D_TRUNC, D_FLOOR) ? setint!(p, k, v) : error("node op $o is not unary")
            end
        else                                   # binary
            a, b = p.arg[q], p.arg[q + 1]
            if !p.isf[a] && !p.isf[b]
                x, y = p.iv[a], p.iv[b]
                if o == D_ADD
                    setint!(p, k, Base.checked_add(x, y))
                elseif o == D_SUB
                    setint!(p, k, Base.checked_sub(x, y))
                elseif o == D_MUL
                    setint!(p, k, Base.checked_mul(x, y))
                elseif o == D_DIV
                    y == 0 && throw(DivideError())
                    max(abs(x), abs(y)) <= maxintfloat(Float64) || error("int / int beyond 2^53")
                    setflt!(p, k, Float64(x) / Float64(y))
                elseif o == D_POW
                    y >= 0 ? setint!(p, k, py_ipow(x, y)) : setflt!(p, k, py_fpow(Float64(x), Float64(y)))
                elseif o == D_FLOORDIV
                    setint!(p, k, fld(x, y))
                elseif o == D_MOD
                    setint!(p, k, mod(x, y))
                else
                    error("node op $o is not binary")
                end
            else
                x, y = fval(p, a), fval(p, b)
                if o == D_ADD
                    setflt!(p, k, x + y)
                elseif o == D_SUB
                    setflt!(p, k, x - y)
                elseif o == D_MUL
                    setflt!(p, k, x * y)
                elseif o == D_DIV
                    y == 0 && throw(DivideError())
                    setflt!(p, k, x / y)
                elseif o == D_POW
                    setflt!(p, k, py_fpow(x, y))
                elseif o == D_FLOORDIV
                    setflt!(p, k, py_fdivmod(x, y)[1])
                elseif o == D_MOD
                    setflt!(p, k, py_fdivmod(x, y)[2])
                else
                    error("node op $o is not binary")
                end
            end
        end
    end
    return p
end

"""Root `i`'s value as Float64."""
@inline root(p::Program, i) = fval(p, p.roots[i])

# ======================================================================================
# The metabolism ODE, generated from ode/: dy/dt = S V(y; p), y in mM

const ODE_SPECIES = sort(rows(joinpath(MODEL_DIR, "ode", "species.csv")); by=r -> parse(Int, r[1]))
const ODE_REACTIONS = sort(rows(joinpath(MODEL_DIR, "ode", "reactions.csv")); by=r -> parse(Int, r[1]))
const ODE_STOICH = rows(joinpath(MODEL_DIR, "ode", "stoichiometry.csv"))          # file order is the sum order
const ODE_PARAMS = Dict(String(r[1]) => parse(Float64, r[2]) for r in rows(joinpath(MODEL_DIR, "ode", "parameters.csv")))
const NY = length(ODE_SPECIES)
const NV = length(ODE_REACTIONS)
const ODE_IDS = [String(r[2]) for r in ODE_SPECIES]
const ODE_CME = [parse(Int, r[3]) for r in ODE_SPECIES]          # 1-based CME index of each ODE species
const INIT_NODES = [parse(Int, r[4]) for r in ODE_SPECIES]
const Y_SLOT = Dict(s => i for (i, s) in enumerate(ODE_IDS))
@assert [parse(Int, r[1]) for r in ODE_SPECIES] == 1:NY
@assert [parse(Int, r[1]) for r in ODE_REACTIONS] == 1:NV

"Enzyme nodes the rates read, ascending: p[k] is node ENZYME_NODES[k]."
const ENZYME_NODES = sort(unique(parse(Int, m.captures[1]) for r in ODE_REACTIONS for m in eachmatch(r"N__(\d+)", r[4])))
const P_SLOT = Dict(id => k for (k, id) in enumerate(ENZYME_NODES))

# A rate string to a Julia expression in u (mM) and p: species to u[i], parameters to
# their value, N__id to p[k]. Python's a*b*c is (a*b)*c, so n-ary calls nest left.
function bind_rate(ex)
    if ex isa Symbol
        s = String(ex)
        haskey(Y_SLOT, s) && return :(u[$(Y_SLOT[s])])
        haskey(ODE_PARAMS, s) && return ODE_PARAMS[s]
        m = match(r"^N__(\d+)$", s)
        m === nothing || return :(p[$(P_SLOT[parse(Int, m.captures[1])])])
        error("unknown identifier $s in an ODE rate")
    elseif ex isa Expr
        ex.head == :call && ex.args[1] in (:+, :-, :*, :/) || error("unexpected $(ex) in an ODE rate")
        f, a = ex.args[1], map(bind_rate, ex.args[2:end])
        out = Expr(:call, f, a[1], a[2:min(2, end)]...)
        for x in a[3:end]
            out = Expr(:call, f, out, x)
        end
        return out
    else
        ex isa Real || error("unexpected literal $(ex) in an ODE rate")
        return Float64(ex)
    end
end

const FLUX = [bind_rate(Meta.parse(r[4])) for r in ODE_REACTIONS]

# flux!(V, u, p): the fluxes V (mM/s) at state u (mM) and enzyme concentrations p.
@eval function flux!(V, u, p)
    @inbounds begin
        $([:(V[$j] = $(FLUX[j])) for j in 1:NV]...)
    end
    return nothing
end

# rhs!(du, u, p, t): dy/dt = S V, each du[i] summed in stoichiometry.csv's order.
@eval function rhs!(du, u, p, t)
    @inbounds begin
        $([:($(Symbol(:V, j)) = $(FLUX[j])) for j in 1:NV]...)
        $(let terms = [Any[] for _ in 1:NY]
              for r in ODE_STOICH
                  push!(terms[Y_SLOT[r[1]]], :($(parse(Float64, r[3])) * $(Symbol(:V, parse(Int, r[2])))))
              end
              [:(du[$i] = $(isempty(terms[i]) ? 0.0 : foldl((a, b) -> :($a + $b), terms[i]))) for i in 1:NY]
          end...)
    end
    return nothing
end

"The stoichiometry matrix (ODE species × fluxes)."
const STOICH = sparse([Y_SLOT[r[1]] for r in ODE_STOICH], [parse(Int, r[2]) for r in ODE_STOICH],
                      [parse(Float64, r[3]) for r in ODE_STOICH], NY, NV)

# The Jacobian J = S · ∂V/∂u. ∂V/∂u is sparse (each flux reads a few species), so it is
# computed by coloured forward-mode AD on the fluxes; the pattern is detected once, from
# the generated code, independent of u and p.
const AD = AutoSparse(AutoForwardDiff(); sparsity_detector=TracerSparsityDetector(),
                      coloring_algorithm=GreedyColoringAlgorithm())
const FLUX_PREP = prepare_jacobian(flux!, zeros(NV), AD, ones(NY), Constant(ones(length(ENZYME_NODES))))
const DVDU = let J = similar(sparsity_pattern(FLUX_PREP), Float64)
    fill!(nonzeros(J), 0.0)
    J
end

# J's pattern: that of S·∂V/∂u, plus the diagonal (W = I − γJ needs it, and KLU wants the
# pattern fixed). Term t of the product adds COEF[t] · (stored entry SRC[t] of ∂V/∂u) to
# stored entry DEST[t] of J.
const JAC_PATTERN, JAC_DEST, JAC_SRC, JAC_COEF = let
    I, J, src, coef = Int[], Int[], Int[], Float64[]
    for c in 1:NY, e in nzrange(DVDU, c)
        j = rowvals(DVDU)[e]
        for q in nzrange(STOICH, j)
            push!(I, rowvals(STOICH)[q]); push!(J, c); push!(src, e); push!(coef, nonzeros(STOICH)[q])
        end
    end
    P = sparse(vcat(I, 1:NY), vcat(J, 1:NY), zeros(length(I) + NY), NY, NY)
    dest = [(r = nzrange(P, c); r[findfirst(==(i), view(rowvals(P), r))]) for (i, c) in zip(I, J)]
    P, dest, src, coef
end

"""Per-cell Jacobian work: its own AD preparation and buffers (jacobian! writes into them)."""
struct JacWork{P}
    prep::P
    dvdu::SparseMatrixCSC{Float64,Int}
    v::Vector{Float64}
end
JacWork() = JacWork(deepcopy(FLUX_PREP), copy(DVDU), zeros(NV))

"""The ODE's parameters at one hook: the enzyme concentrations, and the cell's Jacobian work."""
struct HookParams{P}
    p::Vector{Float64}
    w::JacWork{P}
end

function jac!(J, u, hp::HookParams, t)
    w = hp.w
    jacobian!(flux!, w.v, w.dvdu, w.prep, AD, u, Constant(hp.p))
    nz, src = nonzeros(J), nonzeros(w.dvdu)
    fill!(nz, 0.0)
    @inbounds for t in eachindex(JAC_DEST)
        nz[JAC_DEST[t]] += JAC_COEF[t] * src[JAC_SRC[t]]
    end
    return nothing
end
rhs_hook!(du, u, hp::HookParams, t) = rhs!(du, u, hp.p, t)
tgrad!(dT, u, p, t) = fill!(dT, 0.0)

const ODE_ALG = FBDF(linsolve=KLUFactorization())
const ODE_RTOL = 1e-8
const ODE_ATOL = 1e-12

# ======================================================================================
# The hook's exchange (Cell/hook.jl and Cell/writeback.jl at the pin)

const MINUTE_S = 60.0
const HOOK_S = 1.0
const HOOK_SLACK = 1e-9                   # LM fires the hook once an event is within this of it
const ODE_OUTPUT_STEP = 0.1               # the reference's lsoda output step

# Python's round(x, 2), and np.isclose at its defaults.
py_round2(x::Float64) = parse(Float64, @sprintf("%.2f", x))
np_isclose(a, b) = abs(a - b) <= 1e-8 + 1e-5 * abs(b)

"""
The span the reference integrates at a hook at `t` after one at `t_prev`: the target
max(round(t − t_prev, 2), 0.1) s, reached in 0.1 s output steps (np.isclose counts).
"""
function ode_span(t::Float64, t_prev::Float64)
    target = max(py_round2(t - t_prev), ODE_OUTPUT_STEP)
    s = 0.0
    while s < target && !np_isclose(s, target)
        s += ODE_OUTPUT_STEP
    end
    return s
end

# writeback.jl's constants (in_out of Minimal_Cell CME_ODE/program at db048ac).
const NA = 6.022e23
const PI = Float64(π)
const V_CAP = 6.70e-17
const CELLV_CAP = 670
const FRAC_OUT_MEM = 0.513
const AVG_PROT_SA = 28.0
const SA_DICT = [("M_clpn_c", 0.4), ("M_chsterol_c", 0.35), ("M_sm_c", 0.45), ("M_pc_c", 0.55),
                 ("M_pg_c", 0.6), ("M_galfur12dgr_c", 0.6), ("M_12dgr_c", 0.5), ("M_pa_c", 0.5),
                 ("M_cdpdag_c", 0.5)]
const MEM_PROT_IDS = [
    "0005", "0008", "0009", "0010", "0011", "0030", "0034", "0060", "0095", "0113", "0114",
    "0116", "0117", "0132", "0143", "0146", "0164", "0165", "0166", "0167", "0168", "0169",
    "0195", "0196", "0197", "0235", "0239", "0248", "0249", "0296", "0304", "0314", "0317",
    "0326", "0332", "0338", "0345", "0346", "0371", "0372", "0379", "0388", "0398", "0399",
    "0411", "0425", "0426", "0427", "0428", "0439", "0440", "0478", "0481", "0505", "0516",
    "0601", "0639", "0641", "0642", "0643", "0652", "0685", "0686", "0691", "0696", "0706",
    "0707", "0708", "0774", "0777", "0778", "0779", "0787", "0789", "0790", "0791", "0792",
    "0795", "0797", "0822", "0827", "0830", "0835", "0836", "0839", "0852", "0870", "0872",
    "0876", "0878", "0879", "0881", "0908"]
mem_prot_species(id) = id == "0779" ? ["ptsg", "ptsg_P"] : ["M_PTN_JCVISYN3A_$(id)_c"]
const ATP_HYDRO_COUNTERS = ["ATP_translat", "ATP_trsc", "ATP_mRNAdeg", "ATP_DNArep", "ATP_transloc"]
const NTP_COUNTERS = [("ATP_mRNA", "M_atp_c"), ("CTP_mRNA", "M_ctp_c"), ("UTP_mRNA", "M_utp_c"),
                      ("GTP_mRNA", "M_gtp_c"), ("ATP_tRNA", "M_atp_c"), ("CTP_tRNA", "M_ctp_c"),
                      ("UTP_tRNA", "M_utp_c"), ("GTP_tRNA", "M_gtp_c"), ("ATP_rRNA", "M_atp_c"),
                      ("CTP_rRNA", "M_ctp_c"), ("UTP_rRNA", "M_utp_c"), ("GTP_rRNA", "M_gtp_c")]
const NMP_COUNTERS = [("AMP_mRNAdeg", "M_amp_c"), ("UMP_mRNAdeg", "M_ump_c"),
                      ("CMP_mRNAdeg", "M_cmp_c"), ("GMP_mRNAdeg", "M_gmp_c")]
const DNTP_COUNTERS = [("dATP_DNArep", "M_datp_c"), ("dTTP_DNArep", "M_dttp_c"),
                       ("dCTP_DNArep", "M_dctp_c"), ("dGTP_DNArep", "M_dgtp_c")]
const AATRNA_COUNTERS = [("FMET_cost", "M_fmettrna_c", "M_trnamet_c")]

"""The writeback's species, as CME indices."""
struct Exchange
    ode_cme::Vector{Int}
    cellsa::Int
    cellsa_lip::Int
    cellsa_prot::Int
    cellv::Int
    lipids::Vector{Tuple{Int,Float64}}
    memprot::Vector{Int}
    hydro::Vector{NTuple{3,Int}}          # (counter, pool, product): pool → product + Pi
    pyro::Vector{NTuple{2,Int}}           # (counter, pool): pool → PPi (the NTP then dNTP counters)
    nmp::Vector{NTuple{2,Int}}            # (counter, product): paid without a clamp
    trna::Vector{NTuple{3,Int}}           # (counter, charged, uncharged)
    pi::Int
    ppi::Int
end

function Exchange(ix::Dict{String,Int})
    hydro = [occursin("translat", c) ? (ix[c], ix["M_gtp_c"], ix["M_gdp_c"]) : (ix[c], ix["M_atp_c"], ix["M_adp_c"])
             for c in ATP_HYDRO_COUNTERS]
    return Exchange([ix[s] for s in ODE_IDS], ix["CellSA"], ix["CellSA_Lip"], ix["CellSA_Prot"], ix["CellV"],
                    [(ix[s], a) for (s, a) in SA_DICT], [ix[s] for id in MEM_PROT_IDS for s in mem_prot_species(id)],
                    hydro, [(ix[c], ix[m]) for (c, m) in vcat(NTP_COUNTERS, DNTP_COUNTERS)],
                    [(ix[c], ix[m]) for (c, m) in NMP_COUNTERS], [(ix[c], ix[a], ix[b]) for (c, a, b) in AATRNA_COUNTERS],
                    ix["M_pi_c"], ix["M_ppi_c"])
end

"""calcCellVolume: the volume (L) of a sphere of surface area `sa` nm², capped; and CellV."""
function cell_volume(sa::Integer)
    r = c_pow(Float64(sa) / 4 / PI, 1 / 2) * 1e-9
    V = ((4 / 3) * PI * c_pow(r, 3.0)) * 1000
    return V > V_CAP ? (V_CAP, CELLV_CAP) : (V, round(Int, V * 1e19))
end

"""
    writeback!(X, ex, y) -> X

writeResults: each ODE species' count becomes round(y/1000 · N_A · V) at the volume of the
current CellSA (CellV rewritten); the cost counters are paid from their pools, in order,
at most what the pool holds, the rest carried; then calcLipidToSA.
"""
function writeback!(X::AbstractVector{Int32}, ex::Exchange, y::AbstractVector{Float64})
    V, cellv = cell_volume(X[ex.cellsa])
    @inbounds for (k, i) in enumerate(ex.ode_cme)
        X[i] = round(Int, (y[k] / 1000) * NA * V)
    end
    X[ex.cellv] = cellv
    @inbounds for (c, pool, made) in ex.hydro
        pay = min(Int(X[c]), Int(X[pool]))     # at most what the pool holds
        X[c] -= pay; X[made] += pay; X[ex.pi] += pay; X[pool] -= pay
    end
    @inbounds for (c, pool) in ex.pyro
        pay = min(Int(X[c]), Int(X[pool]))
        X[c] -= pay; X[pool] -= pay; X[ex.ppi] += pay
    end
    @inbounds for (c, made) in ex.nmp
        X[made] += Int(X[c]); X[c] = 0
    end
    @inbounds for (c, ch, un) in ex.trna
        pay = min(Int(X[c]), Int(X[ch]))
        X[c] -= pay; X[ch] -= pay; X[un] += pay
    end
    return surface!(X, ex)
end

"""calcLipidToSA: CellSA_Lip, CellSA_Prot and CellSA from the lipids and membrane proteins."""
function surface!(X::AbstractVector{Int32}, ex::Exchange)
    sa = 0.0
    @inbounds for (i, a) in ex.lipids
        sa += X[i] * a
    end
    lip = round(Int, sa * FRAC_OUT_MEM)
    np = 0
    @inbounds for i in ex.memprot
        np += X[i]
    end
    prot = trunc(Int, np * AVG_PROT_SA)
    X[ex.cellsa_lip] = lip; X[ex.cellsa] = lip + prot; X[ex.cellsa_prot] = prot
    return X
end

# ======================================================================================
# The shared model, and one cell's CME on InferCell.SSA

const BLOCKSIZE = 48                      # LowPrecSSA's CPU block size for syn3A (≈ √M)

"""
    Model(dir=MODEL_DIR)

The shared, read-only model: the CME network (`InferCell.SSA.Model`), the affected-block
lists, the rate and hook programs (each cell takes its own registers), the exchange's
species, and every procid's initial-count overrides.
"""
struct Model{M}
    cme::M
    bptr::Vector{Int32}
    blist::Vector{Int32}
    rates::Program               # roots: the rate node of each reaction (cme/rate_rules.csv)
    hook::Program                # roots: ENZYME_NODES, then INIT_NODES
    ex::Exchange
    overrides::Dict{Int,Vector{Tuple{Int,Int32}}}
end

function Model(dir::AbstractString=MODEL_DIR)
    cme = SSA.load_lm_export(joinpath(dir, "cme"))
    ix = Dict(s => i for (i, s) in enumerate(cme.species))
    nt = NodeTable(dir)
    rr = rows(joinpath(dir, "cme", "rate_rules.csv"))
    all(parse(Int, r[1]) == j for (j, r) in enumerate(rr)) && length(rr) == length(cme.net.kind) ||
        error("rate_rules.csv does not list every reaction in order")
    @assert ODE_CME == [ix[s] for s in ODE_IDS] "ode/species.csv cme_index is not the CME order"
    bptr, blist = SSA.affected_blocks(cme.net, BLOCKSIZE)
    overrides = Dict{Int,Vector{Tuple{Int,Int32}}}()
    for r in rows(joinpath(dir, "cme", "initial_counts.csv"))
        p, i, c = parse.(Int, r)
        push!(get!(overrides, p, Tuple{Int,Int32}[]), (i, Int32(c)))
    end
    return Model(cme, bptr, blist, Program(nt, [parse(Int, r[2]) for r in rr], ix),
                 Program(nt, vcat(ENZYME_NODES, INIT_NODES), ix), Exchange(ix), overrides)
end

"""The procid's initial counts: procid 1's, with its rows of cme/initial_counts.csv in place."""
function initial_counts(m::Model, procid::Integer)
    procid == 1 || haskey(m.overrides, procid) || error("no initial counts for procid $procid")
    x = copy(m.cme.x0)
    for (i, c) in get(m.overrides, procid, Tuple{Int,Int32}[])
        x[i] = c
    end
    return x
end

"""
    CME{N}

One cell's CME state on `InferCell.SSA`: its own network copy (so its own rate
constants), counts, propensities and block sums as 1-row matrices (the SSA helpers'
layout), its Philox key, and the restart state: the time and Philox counter of the next
draw, and the counts and rates at the end of the last segment.
"""
mutable struct CME{N}
    const net::N
    const X::SSA.OneRow{Int32,Vector{Int32}}
    const A::SSA.OneRow{Float64,Vector{Float64}}
    const S::SSA.OneRow{Float64,Vector{Float64}}
    const bptr::Vector{Int32}
    const blist::Vector{Int32}
    const key::NTuple{2,UInt32}
    t::Float64
    ctr::UInt64
    nevents::UInt64
    t_end::Float64
    const X_end::Vector{Int32}
    const rate_end::Vector{Float64}
end

function CME(m::Model, x0::Vector{Int32}, key::NTuple{2,UInt32})
    net = SSA.with_precision(Float64, m.cme.net)           # its own rate vector
    M = length(net.kind)
    return CME(net, SSA.OneRow(copy(x0)), SSA.OneRow(zeros(M)), SSA.OneRow(zeros(cld(M, BLOCKSIZE))),
               m.bptr, m.blist, key, 0.0, UInt64(0), UInt64(0), 0.0, copy(x0), copy(net.rate))
end

"""
    advance!(c, t_end, t_stop) -> Bool

Exact SSA from the cell's state: fire every event at or before `t_end`, stopping just
after firing the first event at or after `t_stop` (then returning true). Restarts: event
k draws Philox counter k under the cell's key. A segment that ends at `t_end` keeps the
counter of its undrawn event; if the counts or rates have changed since (a hook's
writeback, a rate rebuild), that pending draw is discarded and the next is drawn afresh
from the segment boundary (exact by memorylessness).
"""
function advance!(c::CME, t_end::Float64, t_stop::Float64)
    t_end >= c.t_end || throw(ArgumentError("segment end $t_end is before the last, $(c.t_end)"))
    X, A, S, net = c.X, c.A, c.S, c.net
    if X.v != c.X_end || net.rate != c.rate_end
        c.ctr += 1
        c.t = c.t_end
    end
    t, ev, nev = c.t, c.ctr, c.nevents
    stopped = false
    B = BLOCKSIZE
    @inbounds begin
        M = length(net.kind)
        nb = length(S.v)
        for j in 1:M
            A[1, j] = SSA.propensity(net, X, 1, j)
        end
        for b in 1:nb
            S[1, b] = SSA.block_sum(A, 1, b, B, M, Float64)
        end
        while true
            a0 = 0.0
            for b in 1:nb
                a0 += S[1, b]
            end
            isfinite(a0) || error("non-finite total propensity at t = $t")
            t_next, u2 = SSA.next_time(t, a0, c.key, ev, 1.0)
            t_next > t_end && break
            # Two-level selection: the block, then the reaction in it. The last positive
            # entry is taken if rounding leaves the scan short of the threshold.
            thr = u2 * a0
            cum, base, bsel = 0.0, 0.0, 0
            for b in 1:nb
                s = S[1, b]
                if s > 0.0
                    bsel = b; base = cum; cum += s
                    cum > thr && break
                end
            end
            cum, jsel = base, 0
            for j in ((bsel - 1) * B + 1):min(bsel * B, M)
                a = A[1, j]
                if a > 0.0
                    jsel = j; cum += a
                    cum > thr && break
                end
            end
            SSA.fire!(X, A, net, 1, jsel)
            for q in c.bptr[jsel]:(c.bptr[jsel + 1] - Int32(1))
                b = c.blist[q]
                S[1, b] = SSA.block_sum(A, 1, b, B, M, Float64)
            end
            t = t_next; ev += 1; nev += 1
            if t >= t_stop
                stopped = true
                break
            end
        end
    end
    c.t, c.ctr, c.nevents, c.t_end = t, ev, nev, stopped ? t : t_end
    copyto!(c.X_end, X.v)
    copyto!(c.rate_end, net.rate)
    return stopped
end

"""A new minute's clock at 0; the pending draw is discarded."""
function restart_clock!(c::CME)
    c.ctr += 1
    c.t = c.t_end = 0.0
    copyto!(c.X_end, c.X.v)
    copyto!(c.rate_end, c.net.rate)
    return c
end

"""Rebuild every rate constant from the counts (cme/rate_rules.csv through the DAG)."""
function rebuild_rates!(c::CME, prog::Program)
    run!(prog, c.X.v)
    r = c.net.rate
    @inbounds for j in eachindex(r)
        r[j] = root(prog, j)
    end
    return c
end

# ======================================================================================
# One cell

"""Wall time (s) per component of a run, and the run's total."""
Base.@kwdef mutable struct Timings
    cme::Float64 = 0.0           # the SSA event loop
    ode::Float64 = 0.0           # the hook's ODE integration
    ode_setup::Float64 = 0.0     # p and y0 through the DAG, and the ODE problem
    hook_other::Float64 = 0.0    # the span and the writeback
    rebuild::Float64 = 0.0       # the minute's clock and rates, and the cell's setup
    io::Float64 = 0.0            # recording the minute's counts
    total::Float64 = 0.0
end

lap(tic::UInt64) = (time_ns() - tic) / 1e9

"""
    Run

One cell's run: `record[:, k+1]` holds the counts after simulated minute k; per
simulated minute, its wall time, CME events and hooks; the timings; and `failure`, the
(minute, retcode) of a failed ODE step, which ends the run.
"""
struct Run
    procid::Int
    seed::Int
    record::Matrix{Int32}
    minute_wall_s::Vector{Float64}
    minute_events::Vector{UInt64}
    hooks::Vector{Int}
    nevents::UInt64
    timings::Timings
    failure::Union{Nothing,Tuple{Int,String}}
end

"""
    run_cell(m, procid; seed, minutes) -> Run

Simulate one cell from `procid`'s initial counts for `minutes` recorded minutes (blocks
0 … minutes−1, so minutes−1 simulated minutes), with Philox key
`InferCell.SSA.rng_key(seed, procid)`. A failed ODE step ends the run and is recorded.
"""
function run_cell(m::Model, procid::Integer; seed::Integer, minutes::Integer)
    start = time_ns()
    c = CME(m, initial_counts(m, procid), SSA.rng_key(seed, procid))
    return run_cell!(c, m, procid, seed, minutes, start)       # a function barrier
end

function run_cell!(c::CME, m::Model, procid, seed, minutes, start::UInt64)
    tm = Timings()
    rates, hook = own(m.rates), own(m.hook)
    w = JacWork()
    ne = length(ENZYME_NODES)
    p, y0 = zeros(ne), zeros(NY)
    X = c.X.v
    record = Matrix{Int32}(undef, length(X), minutes)
    record[:, 1] = X
    walls, events, hooks = Float64[], UInt64[], Int[]
    failure = nothing
    tm.rebuild += lap(start)
    for k in 1:(minutes - 1)
        t_min, ev0 = time_ns(), c.nevents
        tic = time_ns()
        k > 1 && restart_clock!(c)
        rebuild_rates!(c, rates)
        tm.rebuild += lap(tic)
        t_prev, t_next_hook, n = 0.0, HOOK_S, 0
        while true
            tic = time_ns()
            stopped = advance!(c, MINUTE_S, t_next_hook - HOOK_SLACK)
            tm.cme += lap(tic)
            stopped || break
            t_hook = c.t
            tic = time_ns()
            span = ode_span(t_hook, t_prev)
            run!(hook, X)
            @inbounds for i in 1:ne
                p[i] = root(hook, i)
            end
            @inbounds for i in 1:NY
                y0[i] = root(hook, ne + i)
            end
            f = ODEFunction(rhs_hook!; jac=jac!, jac_prototype=copy(JAC_PATTERN), tgrad=tgrad!)
            prob = ODEProblem(f, copy(y0), (0.0, span), HookParams(copy(p), w))
            tm.ode_setup += lap(tic)
            tic = time_ns()
            sol = solve(prob, ODE_ALG; reltol=ODE_RTOL, abstol=ODE_ATOL, save_everystep=false, save_start=false)
            tm.ode += lap(tic)
            if !successful_retcode(sol)
                failure = (k, string(sol.retcode))
                break
            end
            tic = time_ns()
            writeback!(X, m.ex, sol.u[end])
            t_prev = t_hook
            t_next_hook += HOOK_S
            n += 1
            tm.hook_other += lap(tic)
        end
        failure === nothing || break
        tic = time_ns()
        advance!(c, MINUTE_S, Inf)                # the rest of the minute, to 60 s
        tm.cme += lap(tic)
        tic = time_ns()
        record[:, k + 1] = X
        tm.io += lap(tic)
        push!(hooks, n)
        push!(walls, lap(t_min))
        push!(events, c.nevents - ev0)
    end
    tm.total = lap(start)
    done = length(walls)
    done < minutes - 1 && (record = record[:, 1:(done + 1)])
    return Run(procid, seed, record, walls, events, hooks, c.nevents, tm, failure)
end

end # module

# The native engine's DAG evaluator (KIM-261): a model-definition DAG (`Syn3ADAG`, from
# `../model/model.jl`) compiled to a straight-line program with Python's semantics
# (`data/model/README.md`), as SpeedyCell evaluates `nodes.csv`. An int op int stays an
# exact integer (overflow throws, where Python's unbounded ints would not wrap); every
# other combination is Float64; `**` on floats is the C library's `pow`, as CPython's.
# A slot's type can depend on values (min, max and select_gt keep the chosen argument's
# type), so each slot carries a flag and both an Int and a Float64 register.
#
# Ported from KIM-259's spike (`dev/scripts/syn3a_engine_spike/engine.jl`), with the
# `param` leaf added: a named CME constant, always a float, set per θ.

@enum _Syn3AOp::UInt8 P_CONST P_COUNT P_PARAM P_ADD P_SUB P_MUL P_DIV P_POW P_NEG P_ABS P_ROUND P_MIN P_MAX P_SELECT_GT

const _SYN3A_PROGRAM_OPS = Dict(:const => P_CONST, :count => P_COUNT, :param => P_PARAM, :add => P_ADD,
                                :sub => P_SUB, :mul => P_MUL, :div => P_DIV, :pow => P_POW, :neg => P_NEG,
                                :abs => P_ABS, :round => P_ROUND, :min => P_MIN, :max => P_MAX,
                                :select_gt => P_SELECT_GT)

"""
    Syn3AProgram

A DAG's nodes reachable from some roots, in id order (topological), renumbered to slots.
Instruction k's arguments are `arg[aptr[k]:aptr[k+1]-1]`, all earlier slots. `ilit`
holds an integer literal or a count's species index; `flit` a float literal, or a
param's value (`set_params!`); `litf` whether a literal is a float. `pidx[k]` is a
param slot's constant (an index into the CME constants). The registers `iv`, `fv`,
`isf` are workspace: each cell has its own copy (`_syn3a_own`); the rest is shared.
"""
struct Syn3AProgram
    op::Vector{_Syn3AOp}
    aptr::Vector{Int32}
    arg::Vector{Int32}
    ilit::Vector{Int}
    flit::Vector{Float64}
    litf::Vector{Bool}
    pidx::Vector{Int}
    roots::Vector{Int32}
    iv::Vector{Int}
    fv::Vector{Float64}
    isf::Vector{Bool}
end

function Syn3AProgram(d::Syn3ADAG, roots::AbstractVector{<:Integer})
    n = length(d.op)
    keep = falses(n)
    keep[roots] .= true
    for i in n:-1:1
        keep[i] && (keep[d.args[i]] .= true)
    end
    slot = cumsum(keep)
    ids = findall(keep)
    m = length(ids)
    op = [_SYN3A_PROGRAM_OPS[d.op[i]] for i in ids]
    ilit = zeros(Int, m)
    flit = zeros(m)
    litf = falses(m)
    pidx = zeros(Int, m)
    argl = Vector{Int}[]
    for (k, i) in enumerate(ids)
        if op[k] == P_CONST
            if d.litf[i]
                flit[k] = d.lit[i]
                litf[k] = true
            else
                ilit[k] = Int(d.lit[i])
                Float64(ilit[k]) == d.lit[i] || error("integer literal at node $i is not exact in Float64")
            end
        elseif op[k] == P_COUNT
            ilit[k] = d.cnt[i]
        elseif op[k] == P_PARAM
            pidx[k] = d.par[i]
            litf[k] = true
        end
        push!(argl, slot[d.args[i]])
    end
    return Syn3AProgram(op, Int32.(cumsum([1; length.(argl)])), Int32.(reduce(vcat, argl; init = Int[])),
                        ilit, flit, collect(litf), pidx, Int32.(slot[roots]), zeros(Int, m), zeros(m),
                        collect(falses(m)))
end

"A copy of `p` with its own registers and param values (the program is shared)."
_syn3a_own(p::Syn3AProgram) = Syn3AProgram(p.op, p.aptr, p.arg, p.ilit, copy(p.flit), p.litf, p.pidx, p.roots,
                                          similar(p.iv), similar(p.fv), similar(p.isf))

"""
    _syn3a_set_params!(p, cme) -> p

Write the named CME constants' values `cme` (in `cme_names` order) into `p`'s param
slots. A param is a float, as every named constant is (`params/README.md`).
"""
function _syn3a_set_params!(p::Syn3AProgram, cme::AbstractVector{Float64})
    @inbounds for k in eachindex(p.op)
        p.op[k] == P_PARAM && (p.flit[k] = cme[p.pidx[k]])
    end
    return p
end

# The C library's pow, as CPython's float ** float calls it (Julia's ^ can differ from it
# in the last bit).
const _SYN3A_LIBM = Sys.islinux() ? "libm.so.6" : "libm"
_syn3a_c_pow(a::Float64, b::Float64) = ccall((:pow, _SYN3A_LIBM), Float64, (Float64, Float64), a, b)

function _syn3a_py_fpow(a::Float64, b::Float64)
    a == 0 && b < 0 && throw(DivideError())
    a < 0 && !isinteger(b) && throw(DomainError((a, b), "negative base to a fractional power"))
    return _syn3a_c_pow(a, b)
end

function _syn3a_py_ipow(a::Int, b::Int)
    r = 1
    for _ in 1:b
        r = Base.checked_mul(r, a)
    end
    return r
end

@inline _pfval(p::Syn3AProgram, s) = p.isf[s] ? p.fv[s] : Float64(p.iv[s])
@inline _pint!(p::Syn3AProgram, k, x::Int) = (p.iv[k] = x; p.isf[k] = false; nothing)
@inline _pflt!(p::Syn3AProgram, k, x::Float64) = (p.fv[k] = x; p.isf[k] = true; nothing)
# Python's a > b for int/float operands is exact; so is Julia's mixed comparison.
@inline _pgreater(p::Syn3AProgram, a, b) = p.isf[a] ? (p.isf[b] ? p.fv[a] > p.fv[b] : p.fv[a] > p.iv[b]) :
                                                     (p.isf[b] ? p.iv[a] > p.fv[b] : p.iv[a] > p.iv[b])
@inline function _pcopy!(p::Syn3AProgram, k, s)
    p.isf[k] = p.isf[s]
    p.iv[k] = p.iv[s]
    p.fv[k] = p.fv[s]
    return nothing
end

"""
    _syn3a_run!(p, counts) -> p

Evaluate every instruction of `p` at `counts` (all CME species, in table order).
"""
function _syn3a_run!(p::Syn3AProgram, X::AbstractVector{<:Integer})
    @inbounds for k in eachindex(p.op)
        o = p.op[k]
        q = p.aptr[k]
        if o == P_CONST || o == P_PARAM
            p.litf[k] ? _pflt!(p, k, p.flit[k]) : _pint!(p, k, p.ilit[k])
        elseif o == P_COUNT
            _pint!(p, k, Int(X[p.ilit[k]]))
        elseif o == P_MIN || o == P_MAX
            best = Int(p.arg[q])
            for r in (q + 1):(p.aptr[k + 1] - 1)
                s = Int(p.arg[r])
                (o == P_MAX ? _pgreater(p, s, best) : _pgreater(p, best, s)) && (best = s)
            end
            _pcopy!(p, k, best)
        elseif o == P_SELECT_GT
            a, b, x, y = p.arg[q], p.arg[q + 1], p.arg[q + 2], p.arg[q + 3]
            _pcopy!(p, k, _pgreater(p, a, b) ? x : y)
        elseif o == P_NEG || o == P_ABS || o == P_ROUND
            a = p.arg[q]
            if p.isf[a]
                v = p.fv[a]
                o == P_NEG ? _pflt!(p, k, -v) : o == P_ABS ? _pflt!(p, k, abs(v)) :
                _pint!(p, k, round(Int, v))                                  # half to even
            else
                v = p.iv[a]
                o == P_NEG ? _pint!(p, k, Base.checked_neg(v)) : o == P_ABS ? _pint!(p, k, Base.checked_abs(v)) :
                _pint!(p, k, v)
            end
        else                                       # binary
            a, b = p.arg[q], p.arg[q + 1]
            if !p.isf[a] && !p.isf[b]
                x, y = p.iv[a], p.iv[b]
                if o == P_ADD
                    _pint!(p, k, Base.checked_add(x, y))
                elseif o == P_SUB
                    _pint!(p, k, Base.checked_sub(x, y))
                elseif o == P_MUL
                    _pint!(p, k, Base.checked_mul(x, y))
                elseif o == P_DIV
                    y == 0 && throw(DivideError())
                    max(abs(x), abs(y)) <= maxintfloat(Float64) || error("int / int beyond 2^53")
                    _pflt!(p, k, Float64(x) / Float64(y))
                else # P_POW
                    y >= 0 ? _pint!(p, k, _syn3a_py_ipow(x, y)) : _pflt!(p, k, _syn3a_py_fpow(Float64(x), Float64(y)))
                end
            else
                x, y = _pfval(p, a), _pfval(p, b)
                if o == P_ADD
                    _pflt!(p, k, x + y)
                elseif o == P_SUB
                    _pflt!(p, k, x - y)
                elseif o == P_MUL
                    _pflt!(p, k, x * y)
                elseif o == P_DIV
                    y == 0 && throw(DivideError())
                    _pflt!(p, k, x / y)
                else # P_POW
                    _pflt!(p, k, _syn3a_py_fpow(x, y))
                end
            end
        end
    end
    return p
end

"Root `i`'s value as Float64."
@inline _syn3a_root(p::Syn3AProgram, i) = _pfval(p, p.roots[i])

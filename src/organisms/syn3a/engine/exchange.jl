# The native engine's exchange (KIM-261): the hook's ODE span and its writeback of the
# ODE result into the counts, with the cost payments and the growth rule, in Python's
# and numpy's semantics, as SpeedyCell's `Cell/hook.jl` and `Cell/writeback.jl` at the
# pin (which copy Minimal_Cell's `in_out` and `integrate.runODE` at db048ac). The
# constants and lists are the model definition's (`../model/hook.jl`), so they have one
# home.

const SYN3A_MINUTE_S = 60.0              # each restart's simulated time
const SYN3A_HOOK_S = 1.0                 # the hook's interval
const SYN3A_HOOK_SLACK = 1e-9            # LM calls the hook once an event is within this of it
const _SYN3A_ODE_OUTPUT_STEP = 0.1       # runODE's lsoda output step

# Python's round(x, 2): the double nearest the correctly rounded 2-decimal value. It is
# the round-to-nearest-even of x·100 to an integer, divided by 100, unless the product
# rounds; so it is computed as CPython does, from the decimal string (`%.2f` rounds the
# exact binary value correctly). Base.Ryu gives that string without Printf.
_syn3a_py_round2(x::Float64) = parse(Float64, Base.Ryu.writefixed(x, 2))

# np.isclose(a, b) at its defaults.
_syn3a_np_isclose(a, b) = abs(a - b) <= 1e-8 + 1e-5 * abs(b)

"""
    syn3a_ode_span(t, t_prev) -> Float64

The ODE time the reference integrates at a hook at `t` after one at `t_prev`: the target
max(round(t − t_prev, 2), 0.1), reached in 0.1 s lsoda outputs, so the first accumulated
multiple of 0.1 s at or past the target (np.isclose counts as reached).
"""
function syn3a_ode_span(t::Float64, t_prev::Float64)
    target = max(_syn3a_py_round2(t - t_prev), _SYN3A_ODE_OUTPUT_STEP)
    s = 0.0
    while s < target && !_syn3a_np_isclose(s, target)
        s += _SYN3A_ODE_OUTPUT_STEP
    end
    return s
end

"""
    _syn3a_hook_volume(sa) -> (V, CellV)

`calcCellVolume` on an integer surface area (nm²): the volume in L, capped at
`SYN3A_V_CAP`, and the `CellV` count (V·10¹⁹ rounded half to even, or the cap's).
Through the C library's `pow`, as numpy's `**`.
"""
function _syn3a_hook_volume(sa::Integer)
    r = _syn3a_c_pow(Float64(sa) / 4 / Float64(π), 1 / 2) * 1e-9
    V = ((4 / 3) * Float64(π) * _syn3a_c_pow(r, 3.0)) * 1000
    V > SYN3A_V_CAP && return SYN3A_V_CAP, round(Int, SYN3A_CELLV_CAP)
    return V, round(Int, V * 1e19)
end

"""
    _syn3a_lipid_sa!(X, m) -> X

`calcLipidToSA`: `CellSA_Lip` (rounded), `CellSA_Prot` (truncated) and `CellSA` from the
lipid and membrane-protein counts.
"""
function _syn3a_lipid_sa!(X::AbstractVector{<:Integer}, m::Syn3AModel)
    sa = 0.0
    @inbounds for (i, a) in m.lipids
        sa += X[i] * a
    end
    lip = round(Int, sa * SYN3A_FRAC_OUT_MEM)
    np = 0
    @inbounds for i in m.memprot
        np += X[i]
    end
    prot = trunc(Int, np * SYN3A_AVG_PROT_SA)
    X[m.i_cellsa_lip] = lip
    X[m.i_cellsa] = lip + prot
    X[m.i_cellsa_prot] = prot
    return X
end

"""
    syn3a_writeback!(X, m, y) -> X

`writeResults` with the ODE's final state `y` (mM, ODE order): each ODE species' count
becomes round(y/1000 · N_A · V) at the volume of the current `CellSA` (which rewrites
`CellV`); the cost counters are paid from their pools in `writeResults`' order, each at
most what its pool holds, the rest carried (the NMP counters without a cap); then
`calcLipidToSA`. The payments are `m.pay`'s (`syn3a_payments`), in that order.
"""
function syn3a_writeback!(X::AbstractVector{<:Integer}, m::Syn3AModel, y::AbstractVector{Float64})
    V, cellv = _syn3a_hook_volume(X[m.i_cellsa])
    @inbounds for (k, i) in enumerate(m.ode_cme)
        X[i] = round(Int, (y[k] / 1000) * SYN3A_NA * V)
    end
    X[m.i_cellv] = cellv
    @inbounds for (c, pool, ch) in m.pay
        pay = pool == 0 ? Int(X[c]) : min(Int(X[c]), Int(X[pool]))
        for (r, d) in ch
            X[r] += Int(d) * pay
        end
    end
    return _syn3a_lipid_sa!(X, m)
end

# The native engine's metabolism block (KIM-261): the 146-species ODE the hook integrates
# each second, dy/dt = S·V(y; p, k), with the fluxes of `../mean_field/fluxes.jl`
# (`params/ode_reactions.csv`, each named ODE constant a runtime `k[i]`), as SpeedyCell's
# `rhs_params!` (ODE/params.jl at the pin):
#   - each du[i] is summed in `ode/stoichiometry.csv`'s file order, as SpeedyCell sums it;
#   - the Jacobian is S·∂V/∂y, with ∂V/∂y by forward-mode AD over a column colouring of
#     its pattern, which is read off the flux expressions (`SYN3A_FLUX_READS`). SpeedyCell
#     gets the same pattern from SparseConnectivityTracer and colours it with
#     SparseMatrixColorings; here the colouring is a greedy one over ForwardDiff duals, so
#     InferCell needs no new dependency. Each stored entry is the same dual partial either
#     way;
#   - FBDF with KLU at rtol 1e-8, atol 1e-12, SpeedyCell's solver and tolerances.
# Generated at precompile time, as fluxes.jl is.

const _SYN3A_STOICH_FILE = joinpath(SYN3A_MODEL_DIR, "ode", "stoichiometry.csv")
include_dependency(_SYN3A_STOICH_FILE)

"`ode/stoichiometry.csv`'s rows, in file order (the order SpeedyCell sums each du[i] in): (species slot, flux, coefficient)."
const _SYN3A_STOICH_ROWS = let slot = Dict(s => i for (i, s) in enumerate(SYN3A_FLUX_ODE_IDS))
    [(slot[r[1]], parse(Int, r[2]), parse(Float64, r[3])) for r in _syn3a_csvrows(_SYN3A_STOICH_FILE)]
end
const _SYN3A_NY = length(SYN3A_FLUX_ODE_IDS)

# The right-hand side: each flux V_j once, then du[i] = Σ coef·V_j in file order.
@eval function _syn3a_engine_rhs!(du, y, P, t)
    p = P.p
    k = P.k
    @inbounds begin
        $([:($(Symbol(:V, j)) = $(e)) for (j, e) in enumerate(_SYN3A_FLUX[1])]...)
        $(let terms = [Any[] for _ in 1:_SYN3A_NY]
              for (i, j, c) in _SYN3A_STOICH_ROWS
                  push!(terms[i], :($c * $(Symbol(:V, j))))
              end
              [:(du[$i] = $(isempty(terms[i]) ? 0.0 : foldl((a, b) -> :($a + $b), terms[i]))) for i in 1:_SYN3A_NY]
          end...)
    end
    return nothing
end

"The stoichiometry matrix (ODE species × fluxes)."
const _SYN3A_STOICH = sparse([r[1] for r in _SYN3A_STOICH_ROWS], [r[2] for r in _SYN3A_STOICH_ROWS],
                             [r[3] for r in _SYN3A_STOICH_ROWS], _SYN3A_NY, SYN3A_NFLUX)

"∂V/∂y's pattern (fluxes × ODE species), from the species each flux expression reads."
const _SYN3A_DVDY = sparse([j for j in 1:SYN3A_NFLUX for _ in SYN3A_FLUX_READS[j]],
                           [r for j in 1:SYN3A_NFLUX for r in SYN3A_FLUX_READS[j]],
                           zeros(sum(length, SYN3A_FLUX_READS)), SYN3A_NFLUX, _SYN3A_NY)

# A greedy colouring of ∂V/∂y's columns, in natural order: two species share a colour
# only if no flux reads both, so each colour's directional derivative holds every
# entry of its columns unmixed.
const _SYN3A_COLOR = let color = zeros(Int, _SYN3A_NY)
    rows_of = [rowvals(_SYN3A_DVDY)[nzrange(_SYN3A_DVDY, c)] for c in 1:_SYN3A_NY]
    used = [Set{Int}() for _ in 1:0]
    for c in 1:_SYN3A_NY
        col = findfirst(u -> isdisjoint(u, rows_of[c]), used)
        if col === nothing
            push!(used, Set(rows_of[c]))
            col = length(used)
        else
            union!(used[col], rows_of[c])
        end
        color[c] = col
    end
    color
end
const _SYN3A_NCOLOR = maximum(_SYN3A_COLOR)

# J's pattern: that of S·∂V/∂y, plus the diagonal (W = I − γJ needs it, and KLU wants a
# fixed pattern). Term t adds COEF[t] · (stored entry SRC[t] of ∂V/∂y) to stored entry
# DEST[t] of J. Built as SpeedyCell builds its JAC_PROTOTYPE, in the same order.
const _SYN3A_JAC_PATTERN, _SYN3A_JAC_DEST, _SYN3A_JAC_SRC, _SYN3A_JAC_COEF = let
    I, J, src, coef = Int[], Int[], Int[], Float64[]
    D, S = _SYN3A_DVDY, _SYN3A_STOICH
    for c in 1:_SYN3A_NY, e in nzrange(D, c)
        j = rowvals(D)[e]
        for q in nzrange(S, j)
            push!(I, rowvals(S)[q]); push!(J, c); push!(src, e); push!(coef, nonzeros(S)[q])
        end
    end
    P = sparse(vcat(I, 1:_SYN3A_NY), vcat(J, 1:_SYN3A_NY), zeros(length(I) + _SYN3A_NY), _SYN3A_NY, _SYN3A_NY)
    dest = [(r = nzrange(P, c); r[findfirst(==(i), view(rowvals(P), r))]) for (i, c) in zip(I, J)]
    P, dest, src, coef
end

struct _Syn3AJacTag end
const _Syn3ADual = ForwardDiff.Dual{_Syn3AJacTag, Float64, _SYN3A_NCOLOR}

"""One cell's Jacobian work: its dual state and fluxes, and ∂V/∂y (∂V/∂y's pattern)."""
struct _Syn3AJacWork
    yd::Vector{_Syn3ADual}
    vd::Vector{_Syn3ADual}
    dvdy::SparseMatrixCSC{Float64, Int}
end
_Syn3AJacWork() = _Syn3AJacWork(Vector{_Syn3ADual}(undef, _SYN3A_NY), Vector{_Syn3ADual}(undef, SYN3A_NFLUX),
                                copy(_SYN3A_DVDY))

"""The ODE's parameters at one hook: the enzyme levels `p`, the named ODE constants `k`, and the cell's Jacobian work."""
struct _Syn3AHookParams
    p::Vector{Float64}
    k::Vector{Float64}
    w::_Syn3AJacWork
end

"∂V/∂y at (y, p, k) into `w.dvdy`: one dual pass, one partial per colour."
function _syn3a_dvdy!(w::_Syn3AJacWork, y, p, k)
    @inbounds for r in 1:_SYN3A_NY
        w.yd[r] = _Syn3ADual(y[r], ForwardDiff.Partials(ntuple(c -> c == _SYN3A_COLOR[r] ? 1.0 : 0.0, Val(_SYN3A_NCOLOR))))
    end
    syn3a_flux!(w.vd, w.yd, p, k)
    nz = nonzeros(w.dvdy)
    rv = rowvals(w.dvdy)
    @inbounds for r in 1:_SYN3A_NY, e in nzrange(w.dvdy, r)
        nz[e] = ForwardDiff.partials(w.vd[rv[e]], _SYN3A_COLOR[r])
    end
    return w.dvdy
end

function _syn3a_engine_jac!(J, y, P::_Syn3AHookParams, t)
    src = nonzeros(_syn3a_dvdy!(P.w, y, P.p, P.k))
    nz = nonzeros(J)
    fill!(nz, 0.0)
    @inbounds for q in eachindex(_SYN3A_JAC_DEST)
        nz[_SYN3A_JAC_DEST[q]] += _SYN3A_JAC_COEF[q] * src[_SYN3A_JAC_SRC[q]]
    end
    return nothing
end
_syn3a_engine_tgrad!(dT, u, p, t) = fill!(dT, 0.0)

const SYN3A_ODE_RTOL = 1e-8
const SYN3A_ODE_ATOL = 1e-12            # mM: the reference lsoda's (scipy's default)
_syn3a_ode_alg() = FBDF(linsolve = KLUFactorization())

"""
    _syn3a_ode_step(y0, span, hp) -> solution

The hook's ODE step: integrate from `y0` (mM) for `span` s with the hook's parameters.
"""
function _syn3a_ode_step(y0::Vector{Float64}, span::Float64, hp::_Syn3AHookParams)
    f = ODEFunction(_syn3a_engine_rhs!; jac = _syn3a_engine_jac!, jac_prototype = copy(_SYN3A_JAC_PATTERN),
                    tgrad = _syn3a_engine_tgrad!)
    prob = ODEProblem(f, y0, (0.0, span), hp)
    return solve(prob, _syn3a_ode_alg(); reltol = SYN3A_ODE_RTOL, abstol = SYN3A_ODE_ATOL,
                 save_everystep = false, save_start = false)
end

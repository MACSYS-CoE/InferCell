# KIM-58: one cell of the prior predictive, and its readouts. run_draw.jl and check.jl
# include it after design.jl.
#
# The cell runs syn3a-ensemble's SpeedyCell (pinned in ../fullcell_params_kim56/SYN3A_PIN)
# through KIM-56's adapter, reused unchanged. It runs with minutes = 181 and
# ode_failure = :record, and stops after its own t_SA2, the first minute at which CellSA
# is at least twice its minute-0 value (Decision log 2026-11-29). `run_cell`'s stop keeps
# the record a prefix of the full run's, bit for bit, and check.jl tests that here.
#
# The readouts are syn3a-ensemble's code/cell_cycle/events.py definitions, as in KIM-183's
# timing_cycle.jl:
#   t_SA2   the first minute with CellSA >= 2 × its minute-0 value, or -1
#   t_Vcap  the first minute with CellV >= 670, or -1
#   t_short the first minute with fewer than 59 hooks (collapse), or -1
# Health (prereg §1) is judged from these in aggregate.py, not here.

import SpeedyCell
using SpeedyCell.Cell
using Printf
include(joinpath(HERE, "..", "fullcell_params_kim56", "adapter.jl"))   # check_pin, check_names, params_from_vector

const CELLV_CAP = 670
const HEALTHY_HOOKS = 59
HEALTHY_HOOKS == SpeedyCell.Cell.MIN_HEALTHY_HOOKS ||
    error("SpeedyCell's MIN_HEALTHY_HOOKS is $(SpeedyCell.Cell.MIN_HEALTHY_HOOKS), not $HEALTHY_HOOKS")

"""Stops a run after the first minute k whose CellSA is at least `target` (2 × minute 0)."""
struct SA2Stop
    sa::Int
    target::Int
end
(s::SA2Stop)(k, X, n) = X[s.sa] >= s.target

species(m) = (sa=findfirst(==("CellSA"), m.cme.species), v=findfirst(==("CellV"), m.cme.species))

sa2_stop(m, procid) = SA2Stop(species(m).sa, 2 * Int(initial_counts(m, procid)[species(m).sa]))

"""One cell, never throwing: (run or nothing, outer wall seconds, error string)."""
function one_cell(m, procid, seed, P; stop=sa2_stop(m, procid), minutes=MINUTES)
    t0 = time()
    try
        r = run_cell(m, procid; seed=seed, minutes=minutes, params=P, ode_failure=:record, stop=stop)
        return r, time() - t0, ""
    catch e
        return nothing, time() - t0, first(split(sprint(showerror, e), '\n'))
    end
end

first_minute(f, n) = (k = findfirst(f, 0:(n - 1)); k === nothing ? -1 : k - 1)

"""
The readouts of one run, with two consistency flags.
- `sa0_ok`: the record's minute-0 CellSA is the initial count the stop was built from.
- `stop_ok`: the run stopped exactly at its t_SA2, or did not reach t_SA2 and did not stop.
"""
function readouts(m, r, procid)
    ix = species(m)
    n = size(r.record, 2)
    x0 = Int(r.record[ix.sa, 1])
    tsa = first_minute(k -> r.record[ix.sa, k + 1] >= 2 * x0, n)
    tv = first_minute(k -> r.record[ix.v, k + 1] >= CELLV_CAP, n)
    k = findfirst(<(HEALTHY_HOOKS), r.hooks_per_minute)
    tsh = k === nothing ? -1 : k
    sa0_ok = x0 == Int(initial_counts(m, procid)[ix.sa])
    stop_ok = (tsa >= 0) == (r.stopped > 0) && (r.stopped == 0 || r.stopped == tsa)
    return (; minutes_run=n - 1, t_SA2=tsa, t_Vcap=tv, t_short=tsh, sa0_ok, stop_ok)
end

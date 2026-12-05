"""KIM-259: the tables of the note from the timing job's outputs.

    python3 -I summarise.py TIMING_DIR SYN3A_RESULTS

TIMING_DIR is the timing job's OUT (it holds infercell/ and speedycell/); SYN3A_RESULTS
is syn3a-ensemble's results/ (port_minutes_cycle.csv and port_minutes_cycle_seed2.csv,
SpeedyCell's published-path runs of procids 1-200 at seeds 1 and 2). Prints:
  1. each frozen cell's time to minute 105 in both engines, the median and the verdict
     (prereg/kim-259 section 5);
  2. bytes allocated, GC and the time split per InferCell cell;
  3. the five summaries at minute 105 beside SpeedyCell's same cells (from
     port_minutes_cycle.csv) and its spread, and both engines checked against that file;
  4. the minute-by-minute comparison with SpeedyCell's same cells in the same job.
"""
import csv
import os
import statistics
import sys

import numpy as np

T = 105
LINE = 120.0
FROZEN = [1, 3, 5]
SUMMARIES = ["CellV", "CellSA", "M_pep_c", "genes_total", "agg_ATP"]


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def main(timing, syn3a):
    ic_cells = {int(r["procid"]): r for r in read(os.path.join(timing, "infercell", "infercell_cells.csv"))}
    sc_cells = {int(r["procid"]): r for r in read(os.path.join(timing, "speedycell", "speedycell_cells.csv"))}
    ic_min = {(int(r["procid"]), int(r["minute"])): r for r in read(os.path.join(timing, "infercell", "infercell_minutes.csv"))}
    sc_min = {(int(r["procid"]), int(r["minute"])): r for r in read(os.path.join(timing, "speedycell", "speedycell_minutes.csv"))}

    print("## 1. Time to minute %d, one core (s)" % T)
    print("| procid | InferCell | SpeedyCell (same job) | ratio | InferCell status | t_SA2 IC / SC | t_short IC / SC |")
    print("|---|---|---|---|---|---|---|")
    ic_t, sc_t = [], []
    for p in FROZEN:
        a, b = ic_cells[p], sc_cells[p]
        ta, tb = float(a["wall_to_105_s"]), float(b["wall_to_105_s"])
        ic_t.append(ta); sc_t.append(tb)
        print("| %d | %.2f | %.2f | %.2f | %s | %s / %s | %s / %s |" % (p, ta, tb, ta / tb, a["status"], a["t_SA2"], b["t_SA2"],
                                                                        a["t_short"], b["t_short"]))
    med = statistics.median(ic_t)
    print("median: InferCell %.2f s, SpeedyCell %.2f s (ratio of medians %.2f); line %.0f s: %s" %
          (med, statistics.median(sc_t), med / statistics.median(sc_t), LINE, "PASS" if med <= LINE else "FAIL"))
    print("SpeedyCell, the other procids of its run (not read):",
          ", ".join("%d: %.2f s" % (p, float(r["wall_to_105_s"])) for p, r in sorted(sc_cells.items()) if p not in FROZEN))

    print("\n## 2. InferCell per cell: allocation, GC and time split (s)")
    print("| procid | GiB allocated | GC | CME loop | ODE solve | ODE setup | rest of hook | rate rebuild | record |")
    print("|---|---|---|---|---|---|---|---|---|")
    for p in FROZEN:
        a = ic_cells[p]
        print("| %d | %.2f | %.2f | %s | %s | %s | %s | %s | %s |" % (p, int(a["bytes"]) / 2**30, float(a["gc_s"]), a["cme_s"],
                                                                     a["ode_s"], a["ode_setup_s"], a["hook_other_s"],
                                                                     a["rebuild_s"], a["io_s"]))
    for p in FROZEN:
        b = sc_cells[p]
        print("SpeedyCell procid %d split (to minute 105): CME %s, ODE %s, ODE setup %s, rest of hook %s, rebuild %s" %
              (p, b["cme_s"], b["ode_s"], b["ode_setup_s"], b["hook_other_s"], b["rebuild_s"]))

    print("\n## 3. The five summaries at minute %d" % T)
    ref = {}
    for seed, name in ((1, "port_minutes_cycle.csv"), (2, "port_minutes_cycle_seed2.csv")):
        rows = [r for r in read(os.path.join(syn3a, name)) if int(r["minute"]) == T]
        assert len(rows) == 200 and all(int(r["seed"]) == seed for r in rows), name
        ref[seed] = rows
    print("| summary | InferCell 1 / 3 / 5 | SpeedyCell 1 / 3 / 5 (port_minutes_cycle.csv) | SpeedyCell seed 1: median [5%, 95%] (range) | seed 2 | both (400 cells) |")
    print("|---|---|---|---|---|---|")
    by1 = {int(r["procid"]): r for r in ref[1]}
    for s in SUMMARIES:
        ic = " / ".join(ic_min[(p, T)][s] for p in FROZEN)
        sc = " / ".join(by1[p][s] for p in FROZEN)
        cols = []
        for rows in (ref[1], ref[2], ref[1] + ref[2]):
            v = np.array([float(r[s]) for r in rows])
            q5, q50, q95 = np.percentile(v, [5, 50, 95])
            cols.append("%.0f [%.0f, %.0f] (%.0f–%.0f)" % (q50, q5, q95, v.min(), v.max()))
        print("| %s | %s | %s | %s | %s | %s |" % (s, ic, sc, *cols))
    # The job's SpeedyCell cells should equal syn3a-ensemble's file in the columns both hold.
    same = True
    for p in FROZEN:
        for k in range(T + 1):
            r = next(r for r in read_cache(syn3a, k) if int(r["procid"]) == p)
            same &= all(sc_min[(p, k)][c] == r[c] for c in ("CellSA", "CellV", "hooks", "events"))
    print("SpeedyCell in this job equals port_minutes_cycle.csv (CellSA, CellV, hooks, events; procids 1, 3, 5; minutes 0-%d): %s" % (T, same))
    # The job's SpeedyCell run records no species beyond CellSA and CellV, so the spike's
    # summaries are checked against the same file, in every column both hold.
    cols = ("CellSA", "CellV", "hooks", "events", "M_pep_c", "genes_total", "agg_ATP")
    same_ic = True
    for p in FROZEN:
        for k in range(T + 1):
            r = next(r for r in read_cache(syn3a, k) if int(r["procid"]) == p)
            same_ic &= all(ic_min[(p, k)][c] == r[c] for c in cols)
    print("InferCell equals port_minutes_cycle.csv (%s; procids 1, 3, 5; minutes 0-%d): %s" % (", ".join(cols), T, same_ic))

    print("\n## 4. Minute by minute against SpeedyCell's same cells (same job)")
    for p in FROZEN:
        first = None
        ev_ic = ev_sc = 0
        maxrel = {"CellSA": 0.0, "events": 0.0}
        for k in range(1, T + 1):
            a, b = ic_min[(p, k)], sc_min[(p, k)]
            if first is None and any(a[c] != b[c] for c in ("CellSA", "CellV", "hooks", "events")):
                first = k
            ev_ic += int(a["events"]); ev_sc += int(b["events"])
            for c in maxrel:
                maxrel[c] = max(maxrel[c], abs(float(a[c]) - float(b[c])) / float(b[c]))
        hooks_ic = sum(int(ic_min[(p, k)]["hooks"]) for k in range(1, T + 1))
        hooks_sc = sum(int(sc_min[(p, k)]["hooks"]) for k in range(1, T + 1))
        print("procid %d: identical through minute %s; events to minute %d IC %d vs SC %d (ratio %.4f); hooks %d vs %d; "
              "max |rel diff| per minute: CellSA %.4f, events %.4f" %
              (p, "%d" % (first - 1) if first else "%d (all)" % T, T, ev_ic, ev_sc, ev_ic / ev_sc, hooks_ic, hooks_sc,
               maxrel["CellSA"], maxrel["events"]))


_cache = {}


def read_cache(syn3a, minute):
    if not _cache:
        for r in read(os.path.join(syn3a, "port_minutes_cycle.csv")):
            _cache.setdefault(int(r["minute"]), []).append(r)
    return _cache[minute]


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

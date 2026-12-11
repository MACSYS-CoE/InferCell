"""KIM-239 (gate 4): reading the cell and minute files. Used by compare.py, f2a.py and fallback.py."""
import csv
import glob
import gzip
import os

HERE = os.path.dirname(os.path.abspath(__file__))
KIM58 = "/fred/oz022/tkimpson/infercell-kim58-2026-11-29"
N_DRAWS, N_CELLS = 50, 100


def read_csv(path):
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as f:
        return list(csv.DictReader(f))


def cells(outdir, engine, arm):
    """Every cell row of an arm, in task and cell order."""
    rows = []
    for p in sorted(glob.glob(os.path.join(outdir, "cells", engine, arm, "cells_t*.csv"))):
        rows += read_csv(p)
    return rows


def minutes(outdir, engine, arm):
    """{(task, j): [per-minute rows]}, with every value an int."""
    out = {}
    for p in sorted(glob.glob(os.path.join(outdir, "cells", engine, arm, "minutes_t*.csv.gz"))):
        task = int(os.path.basename(p)[len("minutes_t"):].split(".")[0])
        for r in read_csv(p):
            r = {k: int(v) for k, v in r.items()}
            out.setdefault((task, r["j"]), []).append(r)
    return out


def outcome(r):
    """(completes, collapses, t_SA2) by prereg/kim-180 section 1.

    A cell collapses if it has a t_short at or before its t_SA2, or anywhere if it has no
    t_SA2. It completes if it reaches t_SA2 and has not collapsed by then. So an ODE failure
    before t_SA2, or a throw, does not complete; it counts as a collapse only if it also has
    a t_short."""
    if r["status"] == "error":
        return False, False, None
    sa2, short = int(r["t_SA2"]), int(r["t_short"])
    collapse = short >= 0 and (sa2 < 0 or short <= sa2)
    done = sa2 >= 0 and not collapse
    return done, collapse, sa2 if done else None

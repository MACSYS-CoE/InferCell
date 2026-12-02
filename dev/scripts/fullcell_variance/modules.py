#!/usr/bin/env python3
"""KIM-186: the map from the full cell's 838 named constants to 6 modules.

    python3 -I dev/scripts/fullcell_variance/modules.py

Tom's call of 2026-11-30 (Decision log): the modules are built mechanically from the
prior table (src/organisms/syn3a/data/prior_table.tsv, KIM-57), with no judgement per
reaction. It reads the table only, so it relates no constant to any outcome.

- ODE constants, by the SBtab file their prior row came from:
  Central_AA_* -> ode_central_aa, Nucleotide_* -> ode_nucleotide, lipid_* -> ode_lipid,
  and no SBtab row (mostly transport) -> ode_transport_other.
- CME constants, by the SpeedyCell source file in their ID:
  rep_restart.py -> cme_replication; MinCell_restart.py and translation_rate_restart.py
  -> cme_gene_expression.

Writes results/modules.tsv (ID, module), in the table's order, which is u.csv's column
order (checked by rule.jl).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
TABLE = os.path.join(ROOT, "src", "organisms", "syn3a", "data", "prior_table.tsv")


def module_of(row):
    kind, sbtab, cid = row["Module"], row["SBtabFile"], row["ID"]
    if kind == "ODE":
        for prefix, name in (("Central_AA", "ode_central_aa"), ("Nucleotide", "ode_nucleotide"),
                             ("lipid", "ode_lipid")):
            if sbtab.startswith(prefix):
                return name
        if sbtab == "":
            return "ode_transport_other"
    elif kind == "CME":
        if cid.startswith("rep_restart.py"):
            return "cme_replication"
        if cid.startswith(("MinCell_restart.py", "translation_rate_restart.py")):
            return "cme_gene_expression"
    raise ValueError(f"no module for {cid} ({kind}, SBtab {sbtab!r})")


def main():
    lines = [l.rstrip("\n") for l in open(TABLE)]
    header = next(l for l in lines if l.startswith("!ID")).split("\t")
    cols = [h.lstrip("!") for h in header]
    rows = [dict(zip(cols, l.split("\t"))) for l in lines if l and not l.startswith(("!", "%"))]
    out = os.path.join(HERE, "results", "modules.tsv")
    counts = {}
    with open(out, "w") as f:
        f.write("ID\tmodule\n")
        for r in rows:
            m = module_of(r)
            counts[m] = counts.get(m, 0) + 1
            f.write(f"{r['ID']}\t{m}\n")
    for m, n in sorted(counts.items()):
        print(f"{m}\t{n}")
    print("total", sum(counts.values()), "->", os.path.relpath(out, ROOT))
    if sum(counts.values()) != 838:
        sys.exit("expected 838 constants")


if __name__ == "__main__":
    main()

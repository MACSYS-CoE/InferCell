#!/usr/bin/env python3
"""KIM-239, gate 4(b): the paired digest check (spec/prereg/kim-239.md, section 3).

  python3 compare.py <outdir>            the gate: PASS, NOT MET or NOT READ
  python3 compare.py <outdir> --smoke    the smoke: both engines against KIM-56's digests

Writes <outdir>/summary/paired.md and paired_by_theta.csv (or smoke.md). Exit status: 0 for
a pass, 1 if a digest differs or a control does not, 2 if the gate cannot be read (a cell
is missing, or an input or a task's provenance is not what the prereg names)."""
import collections
import csv
import glob
import hashlib
import os
import sys

from common import HERE, KIM58, N_CELLS, N_DRAWS, cells, outcome, read_csv

PIN = open(os.path.join(HERE, "..", "fullcell_params_kim56", "SYN3A_PIN")).read().strip()


def check_kim58():
    """The archive's inputs are the files its SHA256SUMS lists."""
    want = ["draws/default/u.csv", "draws/default/cells.csv"] + ["cells/default/cells_d%04d.csv" % d for d in range(N_DRAWS)]
    sums = {}
    for l in open(os.path.join(KIM58, "SHA256SUMS")):
        h, p = l.split(None, 1)
        p = p.strip().lstrip("*")
        sums[p[2:] if p.startswith("./") else p] = h
    bad = [p for p in want if hashlib.sha256(open(os.path.join(KIM58, p), "rb").read()).hexdigest() != sums.get(p)]
    return ["KIM-58's %s is not the archived file" % p for p in bad]


def check_meta(outdir, engine, arms):
    commit = open(os.path.join(outdir, "COMMIT")).readline().strip()
    bad = []
    for arm in arms:
        for c in sorted(glob.glob(os.path.join(outdir, "cells", engine, arm, "cells_t*.csv"))):
            p = c.replace("cells_t", "meta_t").replace(".csv", ".txt")
            m = open(p).read() if os.path.exists(p) else ""
            need = ["infercell_git " + commit, "AMD EPYC 7543", "julia 1.11.9 threads 1 check_bounds 0"]
            need += ["engine InferCell"] if engine == "infercell" else ["engine SpeedyCell, syn3a_ensemble_git " + PIN]
            bad += ["%s: no '%s'" % (os.path.relpath(p, outdir), n) for n in need if n not in m]
    return bad


def pair(ours, ref):
    """Compare {key: row} with {key: row}: (equal, differing keys, keys on one side only)."""
    both = ours.keys() & ref.keys()
    diff = sorted(k for k in both if ours[k]["digest"] != ref[k]["digest"] or not ours[k]["digest"])
    return len(both) - len(diff), diff, sorted(ours.keys() ^ ref.keys())


def index(rows, *keys):
    out = {}
    for r in rows:
        k = tuple(int(r[c]) for c in keys)
        if k in out:
            raise SystemExit("cell %s is there twice" % (k,))
        out[k] = r
    return out


def smoke(outdir):
    ref = {(int(r["procid"]), int(r["seed"])): {"digest": r["digest_published"]}
           for r in read_csv(os.path.join(HERE, "..", "fullcell_params_kim56", "results", "check.csv"))}
    ok, lines = True, ["# KIM-239 smoke: KIM-56's six cells, already matched in KIM-261", ""]
    for e in ("infercell", "speedycell"):
        n, diff, odd = pair(index(cells(outdir, e, "smoke"), "procid", "seed"), ref)
        ok &= n == 6 and not diff and not odd
        lines.append("- %s: %d of 6 digests equal KIM-56's; differing %s, unmatched %s" % (e, n, diff, odd))
    return (0 if ok else 1), lines, "smoke.md"


def gate(outdir):
    unread = check_kim58() + check_meta(outdir, "infercell", ["draws", "defaults", "controls"]) + \
        check_meta(outdir, "speedycell", ["defaults"])
    ref = []
    for d in range(N_DRAWS):
        ref += read_csv(os.path.join(KIM58, "cells", "default", "cells_d%04d.csv" % d))
    ref = index(ref, "draw", "procid", "seed")
    ours = index(cells(outdir, "infercell", "draws"), "task", "procid", "seed")
    n1, diff1, odd1 = pair(ours, ref)
    sc = index(cells(outdir, "speedycell", "defaults"), "procid", "seed")
    ic = index(cells(outdir, "infercell", "defaults"), "procid", "seed")
    n2, diff2, odd2 = pair(ic, sc)
    design = {(p, s) for p in range(1, 201) for s in (1, 2)}
    if len(ref) != N_DRAWS * N_CELLS or odd1:
        unread.append("draws: %d archived cells, %d on one side only, e.g. %s" % (len(ref), len(odd1), odd1[:3]))
    if odd2 or ic.keys() != design:
        unread.append("defaults: %d InferCell and %d SpeedyCell cells of %d" % (len(ic), len(sc), len(design)))

    ctrl = cells(outdir, "infercell", "controls")
    c1 = ref[min((k for k in ref if k[0] == 0), key=lambda k: int(ref[k]["j"]))]
    # The digest hashes the seed, so the seed control must also differ in its event count.
    ctrl_ok = len(ctrl) == 2 and all(r["digest"] and r["digest"] != c1["digest"] for r in ctrl) and \
        ctrl[0]["nevents"] != c1["nevents"]
    p, s = int(c1["procid"]), int(c1["seed"])
    if [(int(r["procid"]), int(r["seed"])) for r in ctrl] != [(p, s + 1), (p, s)]:
        unread.append("controls: not draw 0's first cell at seed + 1 and at its own seed")

    # What the paired cells covered, and the equality of the separate readouts.
    fields = ["status", "minutes_run", "stopped", "failure_minute", "failure_retcode", "t_SA2", "t_Vcap", "t_short", "nevents"]
    read_diff = sum(any(ours[k][f] != ref[k][f] for f in fields) for k in ours.keys() & ref.keys())
    rows, tot = [], collections.Counter()
    for d in range(N_DRAWS):
        ks = [k for k in ref if k[0] == d]
        o = [outcome(ref[k]) for k in ks]
        c = dict(draw=d, cells=len(ks), equal=sum(k in ours and ours[k]["digest"] == ref[k]["digest"] for k in ks),
                 completing=sum(x[0] for x in o), collapsing=sum(x[1] for x in o),
                 ode_failure=sum(ref[k]["status"] == "ode_failure" for k in ks))
        rows.append(c)
        tot.update({k: v for k, v in c.items() if k != "draw"})
    with open(os.path.join(outdir, "summary", "paired_by_theta.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    total = N_DRAWS * N_CELLS + len(design)
    if unread:
        code, verdict = 2, "NOT READ"
    elif diff1 or diff2:
        code, verdict = 1, "NOT MET: diagnose, then the fallback (prereg section 4)"
    elif not ctrl_ok:
        code, verdict = 1, "A CONTROL DID NOT DIFFER: the check cannot fail, so it is not a pass"
    else:
        code, verdict = 0, "PASS"
    lines = ["# KIM-239, gate 4(b): the paired digest check", "", "**%s.** %d of %d digests equal." % (verdict, n1 + n2, total), ""]
    lines += ["- Not read because: " + u for u in unread]
    lines += ["- Prior draws: %d of %d equal (InferCell against KIM-58's archive). Differing: %s" % (n1, N_DRAWS * N_CELLS, diff1[:10]),
              "  - In those cells, on SpeedyCell's side: %(completing)d complete a cycle, %(collapsing)d collapse, and %(ode_failure)d end in an ODE failure (a cell can do both)." % tot,
              "  - Cells whose status, minutes, readouts or event count differ: %d." % read_diff,
              "- Published defaults: %d of %d equal (both engines run here). Differing: %s" % (n2, len(design), diff2[:10]),
              "- Controls (seed + 1; PGI.kcatF x 2): %s KIM-58's digest of the same cell." % ("both differ from" if ctrl_ok else "NOT both different from")]
    return code, lines, "paired.md"


def main():
    outdir = sys.argv[1]
    os.makedirs(os.path.join(outdir, "summary"), exist_ok=True)
    code, lines, name = smoke(outdir) if "--smoke" in sys.argv[2:] else gate(outdir)
    text = "\n".join(lines) + "\n"
    open(os.path.join(outdir, "summary", name), "w").write(text)
    print(text, end="")
    sys.exit(code)


if __name__ == "__main__":
    main()

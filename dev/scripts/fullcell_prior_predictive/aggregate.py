#!/usr/bin/env python3
"""KIM-58: draw-level summaries of a prior-predictive run, its cost, and SHA256SUMS.

    python3 -I dev/scripts/fullcell_prior_predictive/aggregate.py <outdir> [--sums]

It runs on the login node and uses the standard library only. It reads the cell rows
(<outdir>/cells/<width>/cells_d*.csv) and the draws' cell lists, and it applies
spec/prereg/kim-180.md §1 and §3, with Amendment 1 items 3 and 4:

- a cell is unhealthy if it threw, or if it collapsed (hooks < 59) or ended in a recorded
  ODE failure at or before its t_SA2 (anywhere in the window if it never reaches t_SA2);
- T is the ceil(n/2)-th smallest t_SA2 over the draw's n healthy cells, with +inf for a
  healthy cell censored at the window's end; a draw with T = +inf is censored, and T is set
  to the window's end (180, or 120 at the cut);
- a draw with fewer than 90% of its cells returned (90 of 100) is dropped, and so is a
  draw with no healthy cell;
- the collapse share is the unhealthy fraction of the returned cells, and the completion
  fraction is the share of returned cells that are healthy and reach t_SA2.

T and the completion fraction are also given at the 120-minute cut (§6). Every cell stops
at its own t_SA2 (Decision log 2026-11-29), which leaves all of these unchanged.

It computes nothing per constant. Ranking the constants is KIM-186's, after its synthetic
check (prereg §5). Outputs, in <outdir>/summary/: draws_<width>.csv, cost.tsv and
summary.md. With --sums it then writes <outdir>/SHA256SUMS over everything except logs/
and the depot.
"""
import csv
import glob
import hashlib
import math
import os
import subprocess
import sys

INF = math.inf


def cell_outcome(r, window):
    """(healthy, t) for one cell row in a window of `window` minutes; t is +inf if censored."""
    if r["status"] == "error":
        return False, None
    tsa, tsh = int(r["t_SA2"]), int(r["t_short"])
    t = tsa if 0 <= tsa <= window else INF
    limit = t if t < INF else window
    collapsed = 1 <= tsh <= limit
    failed = r["failure_minute"] != "" and int(r["failure_minute"]) <= limit
    return (not (collapsed or failed)), t


def draw_summary(rows, ncells, window):
    returned = len(rows)
    outcomes = [cell_outcome(r, window) for r in rows]
    ts = sorted(t for h, t in outcomes if h)
    n_h = len(ts)
    completing = sum(1 for t in ts if t < INF)
    s = dict(returned=returned, healthy=n_h, completing=completing,
             completion=completing / returned if returned else float("nan"),
             collapse_share=(returned - n_h) / returned if returned else float("nan"))
    if returned < math.ceil(0.9 * ncells):
        s.update(dropped="fewer than 90% returned", T="", censored="")
    elif n_h == 0:
        s.update(dropped="no healthy cell", T="", censored="")
    else:
        T = ts[math.ceil(n_h / 2) - 1]
        s.update(dropped="", T=window if T == INF else T, censored=T == INF)
    return s


def quantiles(xs, qs=(0.0, 0.05, 0.5, 0.95, 1.0)):
    xs = sorted(xs)
    if not xs:
        return ["" for _ in qs]
    out = []
    for q in qs:
        h = (len(xs) - 1) * q
        lo, hi = math.floor(h), math.ceil(h)
        out.append(xs[lo] + (h - lo) * (xs[hi] - xs[lo]))
    return out


def fmt(x, nd=3):
    return f"{x:.{nd}f}" if isinstance(x, float) else str(x)


def read_meta(outdir):
    with open(os.path.join(outdir, "draws", "meta.txt")) as f:
        first = f.readline().split()
    return dict(set=first[1], ndraws=int(first[3]), ncells=int(first[5]),
                widths=first[first.index("widths") + 1:])


def sacct_rows(jobid):
    out = subprocess.run(["sacct", "-n", "-P", "-j", jobid, "-o",
                          "JobID,State,ElapsedRaw,CPUTimeRAW,MaxRSS,NodeList"],
                         capture_output=True, text=True, check=True).stdout
    return [line.split("|") for line in out.splitlines() if line]


def rss_gb(s):
    if not s:
        return 0.0
    mult = {"K": 1 / 2**20, "M": 1 / 2**10, "G": 1.0, "T": 2**10}
    return float(s[:-1]) * mult[s[-1]] if s[-1] in mult else float(s) / 2**30


def cost(outdir):
    """Per job in jobs.tsv: allocated CPU-h (CPUTimeRAW of the allocations), states and peak MaxRSS."""
    rows = []
    with open(os.path.join(outdir, "jobs.tsv")) as f:
        jobs = [line.rstrip("\n").split("\t") for line in f if line.strip()]
    for name, jid in jobs:
        recs = sacct_rows(jid)
        alloc = [r for r in recs if "." not in r[0]]
        cpu_h = sum(int(r[3] or 0) for r in alloc) / 3600
        states = {}
        for r in alloc:
            states[r[1].split()[0]] = states.get(r[1].split()[0], 0) + 1
        maxrss = max((rss_gb(r[4]) for r in recs), default=0.0)
        rows.append((name, jid, len(alloc), cpu_h, maxrss,
                     " ".join(f"{k}:{v}" for k, v in sorted(states.items()))))
    return rows


def check_commits(outdir):
    """Every task's meta must name the run's commit (the first line of COMMIT) and the
    syn3a-ensemble pin. A task resubmitted at another commit would otherwise mix silently.
    Returns (tasks checked, list of mismatches)."""
    with open(os.path.join(outdir, "COMMIT")) as f:
        commit = f.readline().strip()
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "fullcell_params_kim56", "SYN3A_PIN")) as f:
        pin = f.read().strip()
    want = {"infercell_git": commit, "syn3a_ensemble_git": pin}
    paths = sorted(glob.glob(os.path.join(outdir, "cells", "*", "meta_d*.txt")))
    bad = []
    for p in paths:
        seen = set()
        with open(p) as f:
            for line in f:
                key, _, val = line.partition(" ")
                if key in want:
                    seen.add(key)
                    if val.strip() != want[key]:
                        bad.append(f"{os.path.relpath(p, outdir)}: {key} {val.strip()}")
        bad += [f"{os.path.relpath(p, outdir)}: no {k}" for k in want if k not in seen]
    return len(paths), bad


def main():
    outdir = os.path.realpath(sys.argv[1])
    meta = read_meta(outdir)
    ntasks, bad_commits = check_commits(outdir)
    sumdir = os.path.join(outdir, "summary")
    os.makedirs(sumdir, exist_ok=True)
    md = [f"# KIM-58 prior predictive: {meta['set']} set, {meta['ndraws']} draws × {meta['ncells']} cells",
          "", f"Outdir `{outdir}`. Draw-level only; nothing per constant (prereg §5).", "",
          f"Task metas checked against COMMIT and the syn3a-ensemble pin: {ntasks}, mismatches "
          f"{len(bad_commits)}." + ("".join(f"\n- {b}" for b in bad_commits[:20])), ""]
    ladder = []
    for w in meta["widths"]:
        cdir = os.path.join(outdir, "cells", w)
        if not os.path.isdir(cdir):
            continue
        expected = {}
        with open(os.path.join(outdir, "draws", w, "cells.csv")) as f:
            for r in csv.DictReader(f):
                expected.setdefault(int(r["draw"]), set()).add(int(r["j"]))
        rows_by_draw, flags = {}, dict(rows=0, error=0, ode_failure=0, sa0_bad=0, stop_bad=0, dup=0)
        nevents, walls = [], []
        for path in sorted(glob.glob(os.path.join(cdir, "cells_d*.csv"))):
            with open(path) as f:
                for r in csv.DictReader(f):
                    d, j = int(r["draw"]), int(r["j"])
                    seen = rows_by_draw.setdefault(d, {})
                    if j in seen:
                        flags["dup"] += 1
                        continue
                    seen[j] = r
                    flags["rows"] += 1
                    if r["status"] == "error":
                        flags["error"] += 1
                        continue
                    flags["ode_failure"] += r["status"] == "ode_failure"
                    flags["sa0_bad"] += r["sa0_ok"] != "true"
                    flags["stop_bad"] += r["stop_ok"] != "true"
                    nevents.append(int(r["nevents"]))
                    walls.append(float(r["wall_s"]))
        out_rows = []
        for d in sorted(expected):
            rows = list(rows_by_draw.get(d, {}).values())
            s180 = draw_summary(rows, len(expected[d]), 180)
            s120 = draw_summary(rows, len(expected[d]), 120)
            out_rows.append(dict(draw=d, expected=len(expected[d]), **s180,
                                 ranked_healthy_le3=not s180["dropped"] and s180["healthy"] <= 3,
                                 T120=s120["T"], censored120=s120["censored"],
                                 completion120=s120["completion"]))
        with open(os.path.join(sumdir, f"draws_{w}.csv"), "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
            wr.writeheader()
            for r in out_rows:
                wr.writerow({k: fmt(v, 4) for k, v in r.items()})
        ranked = [r for r in out_rows if not r["dropped"]]
        cens = sum(1 for r in ranked if r["censored"])
        drop = {}
        for r in out_rows:
            if r["dropped"]:
                drop[r["dropped"]] = drop.get(r["dropped"], 0) + 1
        tq = quantiles([r["T"] for r in ranked])
        cq = quantiles([r["completion"] for r in out_rows if r["returned"]])
        t120 = quantiles([r["T120"] for r in out_rows if r["T120"] != ""])
        kept = sum(1 for r in out_rows if r["healthy"] >= 1)
        cells_h = sum(r["healthy"] for r in out_rows)
        cells_n = sum(r["expected"] for r in out_rows)
        passed = kept >= 0.8 * len(out_rows) and cells_h >= 0.5 * cells_n
        ladder.append((w, kept, len(out_rows), cells_h, cells_n, passed))
        md += [f"## Width {w}", "",
               f"- Cell rows {flags['rows']} of {sum(map(len, expected.values()))}; errors {flags['error']}, "
               f"ODE failures {flags['ode_failure']}, sa0_ok false {flags['sa0_bad']}, stop_ok false "
               f"{flags['stop_bad']}, duplicate rows {flags['dup']}.",
               f"- Draws {len(out_rows)}: ranked {len(ranked)}, dropped {drop or 0}; censored {cens} "
               f"({cens / len(ranked):.1%} of ranked; more than 10% at the default width sends §4 to ranks)."
               if ranked else f"- Draws {len(out_rows)}: none ranked; dropped {drop}.",
               f"- Ranked draws with 3 or fewer healthy cells (prereg Amendment 1, item 1): "
               f"{sum(1 for r in out_rows if r['ranked_healthy_le3'])}.",
               "- T (min, 5%, median, 95%, max) over ranked draws: " + ", ".join(fmt(x, 1) for x in tq),
               "- T at the 120-min cut, over the draws ranked in that window (a censored draw is 120): "
               + ", ".join(fmt(x, 1) for x in t120),
               "- Completion fraction per draw: " + ", ".join(fmt(x, 3) for x in cq),
               "- Wall s per cell (min, 5%, median, 95%, max): " + ", ".join(fmt(x, 1) for x in quantiles(walls)),
               "- CME events per cell: " + ", ".join(fmt(x, 0) for x in quantiles([float(x) for x in nevents])),
               f"- Sum of cell wall times: {sum(walls) / 3600:.2f} h.", ""]
    if meta["set"] == "pilot":
        md += ["## The width rule (Decision log 2026-11-29, \"gSD 2 kills most cells…\")", "",
               "A step passes if at least 80% of its draws keep a healthy cell and at least half of its cells "
               "are healthy. The default width is the largest gSD on the ladder that passes. ode2 and cme2 are "
               "the module split, a diagnostic only.", "",
               "| width | draws with a healthy cell | healthy cells | passes |", "|---|---|---|---|"]
        md += [f"| {w} | {k} of {n} | {h} of {c} | {'yes' if p else 'no'} |" for w, k, n, h, c, p in ladder]
        steps = [(float(w[1:]), w) for w, *_, p in ladder if w.startswith("g") and p]
        md.append("\nDefault width by the rule: " + (f"gSD {max(steps)[0]}" if steps else
                  "none passes; the work stops and goes back to Tom") + ".\n")
    rows = cost(outdir)
    with open(os.path.join(sumdir, "cost.tsv"), "w") as f:
        f.write("name\tjob\tallocations\tcpu_h\tmax_rss_gb\tstates\n")
        for r in rows:
            f.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.3f}\t{r[4]:.2f}\t{r[5]}\n")
    md += ["## Cost (sacct, allocated CPU-h)", "", "| job | id | allocations | CPU-h | peak MaxRSS (GB) | states |",
           "|---|---|---|---|---|---|"]
    md += [f"| {r[0]} | {r[1]} | {r[2]} | {r[3]:.2f} | {r[4]:.2f} | {r[5]} |" for r in rows]
    md.append(f"\nTotal: {sum(r[3] for r in rows):.2f} CPU-h.")
    with open(os.path.join(sumdir, "summary.md"), "w") as f:
        f.write("\n".join(md) + "\n")
    print("\n".join(md))
    if "--sums" in sys.argv[2:]:
        paths = []
        for root, dirs, files in os.walk(outdir):
            rel = os.path.relpath(root, outdir)
            dirs[:] = sorted(x for x in dirs if not (rel == "." and x in ("logs", "depot")))
            paths += [os.path.relpath(os.path.join(root, f), outdir) for f in sorted(files) if f != "SHA256SUMS"]
        with open(os.path.join(outdir, "SHA256SUMS"), "w") as f:
            for p in sorted(paths):
                h = hashlib.sha256()
                with open(os.path.join(outdir, p), "rb") as g:
                    for chunk in iter(lambda: g.read(1 << 20), b""):
                        h.update(chunk)
                f.write(f"{h.hexdigest()}  {p}\n")
        print(f"SHA256SUMS: {len(paths)} files")
    if bad_commits:
        sys.exit(f"{len(bad_commits)} task metas disagree with COMMIT or the pin")


if __name__ == "__main__":
    main()

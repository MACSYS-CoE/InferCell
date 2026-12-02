#!/usr/bin/env python3
"""KIM-231: which constants separate the draws that keep a healthy cell from those that do not.

    python3 -I dev/scripts/fullcell_viability_ranking/ranking.py <KIM-58 outdir> <results dir> [workers]

The design is frozen in design.md (Decision log 2026-12-01), before any fit. In short:

- groups: KIM-59's viable draws (at least one healthy cell) against the rest, per width,
  read from KIM-59's committed results/draws_viability.csv; y = 1 for viable;
- features: the 838 log-multipliers u from KIM-58's draws/<width>/u.csv, each divided by
  the width's prior s (ln 1.3 times 1/2, 1, 2), so every feature has unit prior variance;
- classifier: L1 logistic regression (liblinear, balanced class weights), its C chosen
  from 20 log-spaced values in [1e-3, 1e1] by a stratified 5-fold inner CV on log loss,
  on the training draws only;
- score: out-of-fold AUC over stratified 5-fold CV repeated 5 times (seed 231), pooled over
  draws within a repeat; the ranking itself is scored by refitting an L2 logistic (C = 1,
  balanced) on each training fold's top k constants, for k in TOPK;
- noise floor: 200 label permutations, each through the whole nested pipeline at one
  repeat of 5-fold;
- the reported ranking: |beta| of one fit on all draws, with its sign, the selection
  frequency over the 25 outer fits, and the sign agreement among the fits that select it;
- the comparison with KIM-186's collapse-share ranking (default width only).

Every task seeds itself, so the output does not depend on the number of workers.
"""
import csv
import hashlib
import math
import os
import platform
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import scipy
import sklearn
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression, LogisticRegressionCV
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.dirname(HERE)
SEED = 231
WIDTHS = ("half", "default", "double")
S_DEFAULT = math.log(1.3)  # KIM-58's default width, gSD 1.3 (Decision log 2026-11-29)
S = {"half": S_DEFAULT / 2, "default": S_DEFAULT, "double": 2 * S_DEFAULT}
GSD = {w: math.exp(s) for w, s in S.items()}
# KIM-59's counts (job 21999193): viable / non-viable draws per width.
COUNTS = {"half": (989, 11), "default": (836, 164), "double": (417, 583)}
CS = np.logspace(-3, 1, 20)
NSPLIT, NREP, NPERM = 5, 5, 200
TOPK = (1, 5, 10, 25, 50)
COMPARE_K = (4, 10, 50)
READ = {"half": False, "default": True, "double": True}  # half: reported, not read (design.md)


# ---------------------------------------------------------------- inputs

def load_sums(outdir):
    sums = {}
    with open(os.path.join(outdir, "SHA256SUMS")) as f:
        for line in f:
            h, p = line.rstrip("\n").split("  ", 1)
            sums[p] = h
    return sums


def read_checked(outdir, sums, rel):
    if rel not in sums:
        sys.exit(f"not in SHA256SUMS: {rel}")
    with open(os.path.join(outdir, rel), "rb") as g:
        data = g.read()
    if hashlib.sha256(data).hexdigest() != sums[rel]:
        sys.exit(f"SHA-256 mismatch: {rel}")
    return data.decode().splitlines()


def read_modules():
    with open(os.path.join(SCRIPTS, "fullcell_variance", "results", "modules.tsv")) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    return [r["ID"] for r in rows], [r["module"] for r in rows]


def read_u(outdir, sums, width, ids):
    """draw ids and X = u / s_w, from KIM-58's checksummed u.csv."""
    lines = read_checked(outdir, sums, f"draws/{width}/u.csv")
    rows = list(csv.reader(lines))
    if rows[0][0] != "draw" or rows[0][1:] != ids:
        sys.exit(f"{width}: u.csv's columns are not modules.tsv's constants in order")
    draws = np.array([int(r[0]) for r in rows[1:]])
    U = np.array([[float(v) for v in r[1:]] for r in rows[1:]])
    sd = U.std()
    if abs(sd / S[width] - 1) > 0.01:
        sys.exit(f"{width}: u's SD {sd:.6f} is not the width's s {S[width]:.6f}")
    return draws, U / S[width]


def read_labels(width):
    """KIM-59's viable flag per draw; y = 1 for viable."""
    path = os.path.join(SCRIPTS, "fullcell_viability", "results", "draws_viability.csv")
    with open(path) as f:
        rows = [r for r in csv.DictReader(f) if r["width"] == width]
    return {int(r["draw"]): int(r["viable"] == "True") for r in rows}


def load(outdir, sums, width, ids):
    draws, X = read_u(outdir, sums, width, ids)
    lab = read_labels(width)
    if set(lab) != set(draws.tolist()) or len(draws) != 1000:
        sys.exit(f"{width}: KIM-59's draws are not u.csv's")
    y = np.array([lab[d] for d in draws])
    if (int(y.sum()), int((1 - y).sum())) != COUNTS[width]:
        sys.exit(f"{width}: viable counts {(int(y.sum()), int((1 - y).sum()))} != {COUNTS[width]}")
    return X, y


def read_collapse_top50():
    """KIM-186's collapse-share ranking (default width), from results/rule.md."""
    path = os.path.join(SCRIPTS, "fullcell_variance", "results", "rule.md")
    with open(path) as f:
        lines = f.read().splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith("### The collapse share's own ranking"))
    out = []
    for l in lines[i + 1:]:
        if l.startswith("### "):
            break
        p = [c.strip() for c in l.strip().strip("|").split("|")]
        if len(p) == 5 and p[0].isdigit():
            out.append(p[1])
    if len(out) != 50:
        sys.exit(f"collapse ranking: {len(out)} rows, expected 50")
    return out


def read_T_block():
    path = os.path.join(SCRIPTS, "fullcell_variance", "results", "indices.tsv")
    with open(path) as f:
        return [r["ID"] for r in csv.DictReader(f, delimiter="\t") if r["in_block"] == "true"]


# ---------------------------------------------------------------- the classifier

def l1cv(seed):
    return LogisticRegressionCV(
        Cs=CS, cv=StratifiedKFold(NSPLIT, shuffle=True, random_state=seed), penalty="l1",
        solver="liblinear", scoring="neg_log_loss", class_weight="balanced",
        intercept_scaling=10.0, max_iter=1000, random_state=seed, refit=True)


def topk_ranking(beta, k):
    """Indices of the k largest |beta|, nonzero only (fewer than k if fewer are nonzero)."""
    nz = np.flatnonzero(beta)
    order = nz[np.argsort(-np.abs(beta[nz]), kind="stable")]
    return order[:k]


_X = {}


def init_worker(xs):
    _X.update(xs)


def fit_fold(task):
    """One outer fold: the L1 fit on the training draws, its held-out probabilities, and
    the top-k refits' held-out probabilities. X comes from the worker's copy (init_worker)."""
    width, y, train, test, seed, topk = task
    X = _X[width]
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always", ConvergenceWarning)
        m = l1cv(seed).fit(X[train], y[train])
        beta = m.coef_[0].copy()
        p = m.predict_proba(X[test])[:, 1]
        pk = {}
        for k in topk:
            idx = topk_ranking(beta, k)
            if len(idx) == 0:
                pk[k] = (np.full(len(test), 0.5), 0)
                continue
            r = LogisticRegression(penalty="l2", C=1.0, class_weight="balanced",
                                   solver="lbfgs", max_iter=1000).fit(X[train][:, idx], y[train])
            pk[k] = (r.predict_proba(X[test][:, idx])[:, 1], len(idx))
        nconv = sum(issubclass(x.category, ConvergenceWarning) for x in w)
    C = float(m.C_[0])
    return dict(test=test, p=p, beta=beta, C=C, edge=C in (CS[0], CS[-1]), pk=pk, nconv=nconv)


def outer_splits(y, seed):
    return list(StratifiedKFold(NSPLIT, shuffle=True, random_state=seed).split(np.zeros(len(y)), y))


def rep_seed(r):
    return SEED + 1000 * (r + 1)


def observed_tasks(width, y):
    tasks = []
    for r in range(NREP):
        for f, (tr, te) in enumerate(outer_splits(y, rep_seed(r))):
            tasks.append(((r, f), (width, y, tr, te, rep_seed(r) + f, TOPK)))
    return tasks


def null_tasks(width, y):
    tasks = []
    for p in range(1, NPERM + 1):
        yp = np.random.default_rng(SEED + p).permutation(y)
        for f, (tr, te) in enumerate(outer_splits(yp, SEED + p)):
            tasks.append(((p, f), (width, yp, tr, te, SEED + p + 10_000 * (f + 1), ())))
    return tasks


def pooled_auc(y, folds):
    """AUC over draws of the out-of-fold probabilities from one repeat's folds."""
    p = np.empty(len(y))
    for fo in folds:
        p[fo["test"]] = fo["p"]
    return roc_auc_score(y, p)


def pooled_auc_k(y, folds, k):
    p = np.empty(len(y))
    for fo in folds:
        p[fo["test"]] = fo["pk"][k][0]
    return roc_auc_score(y, p), float(np.mean([fo["pk"][k][1] for fo in folds]))


# ---------------------------------------------------------------- the analysis

def analyse(width, X, y, pool, nperm=NPERM):
    obs = observed_tasks(width, y)
    res = dict(zip([k for k, _ in obs], pool.map(fit_fold, [t for _, t in obs])))
    nul = [t for t in null_tasks(width, y) if t[0][0] <= nperm]
    nres = dict(zip([k for k, _ in nul], pool.map(fit_fold, [t for _, t in nul])))
    reps = [[res[(r, f)] for f in range(NSPLIT)] for r in range(NREP)]
    auc = np.array([pooled_auc(y, reps[r]) for r in range(NREP)])
    perms = []
    for p in range(1, nperm + 1):
        yp = np.random.default_rng(SEED + p).permutation(y)
        perms.append(pooled_auc(yp, [nres[(p, f)] for f in range(NSPLIT)]))
    perms = np.array(perms)
    topk = {k: [pooled_auc_k(y, reps[r], k) for r in range(NREP)] for k in TOPK}
    allfolds = [fo for rr in reps for fo in rr]
    B = np.array([fo["beta"] for fo in allfolds])
    full = l1cv(SEED)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always", ConvergenceWarning)
        full.fit(X, y)
        fconv = sum(issubclass(x.category, ConvergenceWarning) for x in w)
    beta = full.coef_[0]
    sel = (B != 0).mean(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        agree = np.where((B != 0).sum(axis=0) > 0,
                         ((np.sign(B) == np.sign(beta)) & (B != 0)).sum(axis=0) / (B != 0).sum(axis=0),
                         np.nan)
    return dict(
        auc=auc, perms=perms, q95=float(np.quantile(perms, 0.95)),
        pval=(1 + int((perms >= auc.mean()).sum())) / (1 + nperm),
        topk=topk, beta=beta, C=float(full.C_[0]), sel=sel, agree=agree,
        fold_C=[fo["C"] for fo in allfolds], fold_edge=sum(fo["edge"] for fo in allfolds),
        fold_nnz=[int((fo["beta"] != 0).sum()) for fo in allfolds],
        nconv=sum(fo["nconv"] for fo in allfolds) + fconv,
        null_edge=sum(fo["edge"] for fo in nres.values()),
        null_nconv=sum(fo["nconv"] for fo in nres.values()))


def ranking_order(beta, sel):
    """Constants by |beta| (nonzero first), then by selection frequency, then by index."""
    return sorted(range(len(beta)), key=lambda i: (-abs(beta[i]), -sel[i], i))


def write_ranking(path, ids, mods, a):
    order = ranking_order(a["beta"], a["sel"])
    with open(path, "w") as f:
        f.write("rank\tID\tmodule\tbeta\tabs_beta\tsign\tselected_full\tselection_freq\tsign_agreement\n")
        for r, i in enumerate(order, 1):
            b = a["beta"][i]
            ag = "" if math.isnan(a["agree"][i]) else f"{a['agree'][i]:.3f}"
            f.write(f"{r}\t{ids[i]}\t{mods[i]}\t{b:.6f}\t{abs(b):.6f}\t{int(np.sign(b))}\t"
                    f"{str(b != 0).lower()}\t{a['sel'][i]:.3f}\t{ag}\n")
    return order


def fmt_scores(res, nfolds):
    out = ["# KIM-231: held-out scores\n",
           "AUC is pooled over draws within a repeat, from out-of-fold probabilities "
           f"({NSPLIT}-fold stratified CV, {NREP} repeats, seed {SEED}). The null runs the whole "
           f"nested pipeline on {NPERM} label permutations at one repeat each. "
           "\"Separates\" means the mean AUC over repeats exceeds the null's 95th percentile. "
           "The half width is reported, not read (design.md).\n",
           "| width | gSD | viable / non-viable | mean AUC | AUC by repeat | null mean | null 95th pct | p | read | separates |",
           "|---|---|---|---|---|---|---|---|---|---|"]
    for w in WIDTHS:
        a = res[w]
        v, n = COUNTS[w]
        reps = ", ".join(f"{x:.3f}" for x in a["auc"])
        sep = ("yes" if a["auc"].mean() > a["q95"] else "no") if READ[w] else "(not read)"
        out.append(f"| {w} | {GSD[w]:.3f} | {v} / {n} | **{a['auc'].mean():.3f}** | {reps} | "
                   f"{a['perms'].mean():.3f} | {a['q95']:.3f} | {a['pval']:.3f} | "
                   f"{'yes' if READ[w] else 'no'} | {sep} |")
    out += ["", "## The ranking scored on held-out draws (top k of each training fold, L2 refit)\n",
            "| width | " + " | ".join(f"k = {k}" for k in TOPK) + " |",
            "|---|" + "---|" * len(TOPK)]
    for w in WIDTHS:
        cells = []
        for k in TOPK:
            m = np.mean([x[0] for x in res[w]["topk"][k]])
            ke = np.mean([x[1] for x in res[w]["topk"][k]])
            cells.append(f"{m:.3f}" + ("" if abs(ke - k) < 1e-9 else f" (k_eff {ke:.1f})"))
        out.append(f"| {w} | " + " | ".join(cells) + " |")
    out += ["", "k_eff is the mean number of constants used when a training fit selects fewer than k.",
            "", "## The fits\n",
            "| width | C, all draws | nonzero, all draws | C over outer fits (min, median, max) | outer fits at a C edge | nonzero over outer fits (min, median, max) | convergence warnings (observed; null) | null fits at a C edge |",
            "|---|---|---|---|---|---|---|---|"]
    for w in WIDTHS:
        a = res[w]
        fc, nz = np.array(a["fold_C"]), np.array(a["fold_nnz"])
        out.append(f"| {w} | {a['C']:.4g} | {int((a['beta'] != 0).sum())} | "
                   f"{fc.min():.4g}, {np.median(fc):.4g}, {fc.max():.4g} | {a['fold_edge']} of {nfolds} | "
                   f"{nz.min()}, {int(np.median(nz))}, {nz.max()} | {a['nconv']}; {a['null_nconv']} | "
                   f"{a['null_edge']} of {NPERM * NSPLIT} |")
    return "\n".join(out) + "\n"


def fmt_top(ids, mods, a, order, n=25):
    out = ["| rank | constant | module | beta | selection freq | sign agreement |", "|---|---|---|---|---|---|"]
    for r, i in enumerate(order[:n], 1):
        b = a["beta"][i]
        if b == 0:
            break
        ag = "" if math.isnan(a["agree"][i]) else f"{a['agree'][i]:.2f}"
        out.append(f"| {r} | {ids[i]} | {mods[i]} | {b:+.3f} | {a['sel'][i]:.2f} | {ag} |")
    return out


def fmt_comparison(ids, a, order, collapse, tblock):
    nz = [ids[i] for i in order if a["beta"][i] != 0]
    out = ["# KIM-231 against KIM-186's collapse-share ranking (default width)\n",
           "KIM-186's ranking is binned first-order S of the collapse share over all 1,000 draws "
           "(`fullcell_variance/results/rule.md`); this one is |beta| of an L1 logistic on the "
           "viable flag. The estimators differ, so an overlap does not separate a different "
           "outcome from a different estimator. Chance overlap of two random top-k lists of 838 "
           "is k²/838.\n",
           "| k | L1 top k (nonzero) | overlap | chance | shared constants |", "|---|---|---|---|---|"]
    for k in COMPARE_K:
        mine = nz[:k]
        shared = [c for c in collapse[:k] if c in mine]
        out.append(f"| {k} | {len(mine)} | {len(shared)} | {k * k / 838:.2f} | {', '.join(shared) or '—'} |")
    sh = [c for c in tblock if c in nz]
    out += ["", f"Doubling time's block ({len(tblock)} constants, KIM-186): "
            f"{len(sh)} selected in the all-draws fit at the default width"
            + (": " + ", ".join(f"{c} (rank {nz.index(c) + 1})" for c in sh) if sh else ".")]
    return "\n".join(out) + "\n"


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    outdir, resdir = sys.argv[1], sys.argv[2]
    workers = int(sys.argv[3]) if len(sys.argv) == 4 else 1
    os.makedirs(resdir, exist_ok=True)
    sums = load_sums(outdir)
    ids, mods = read_modules()
    collapse, tblock = read_collapse_top50(), read_T_block()
    data = {w: load(outdir, sums, w, ids) for w in WIDTHS}
    res = {}
    with ProcessPoolExecutor(workers, initializer=init_worker,
                             initargs=({w: data[w][0] for w in WIDTHS},)) as pool:
        for w in WIDTHS:
            X, y = data[w]
            res[w] = analyse(w, X, y, pool)
            print(f"{w}: mean AUC {res[w]['auc'].mean():.3f}, null q95 {res[w]['q95']:.3f}, "
                  f"p {res[w]['pval']:.3f}", flush=True)
    orders = {w: write_ranking(os.path.join(resdir, f"ranking_{w}.tsv"), ids, mods, res[w]) for w in WIDTHS}
    with open(os.path.join(resdir, "scores.md"), "w") as f:
        f.write(fmt_scores(res, NSPLIT * NREP))
        for w in WIDTHS:
            f.write(f"\n## Top of the ranking, {w} (all-draws fit; nonzero only, at most 25)\n\n")
            f.write("\n".join(fmt_top(ids, mods, res[w], orders[w])) + "\n")
    with open(os.path.join(resdir, "comparison.md"), "w") as f:
        f.write(fmt_comparison(ids, res["default"], orders["default"], collapse, tblock))
    with open(os.path.join(resdir, "versions.txt"), "w") as f:
        f.write(f"python {platform.python_version()}\nnumpy {np.__version__}\n"
                f"scipy {scipy.__version__}\nsklearn {sklearn.__version__}\nworkers {workers}\n")


if __name__ == "__main__":
    main()

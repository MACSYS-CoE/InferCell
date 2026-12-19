#!/usr/bin/env python3
"""
Check cell-to-cell NTP spread and implied full-cell Jensen transcription rate gap
in existing full-cell trajectories (KIM-58 / KIM-239).

- KIM-58 (/fred/oz022/tkimpson/infercell-kim58-2026-11-29/) recorded only
  CellSA, CellV, hooks per minute (no NTPs).
- KIM-239 (/fred/oz022/tkimpson/infercell-kim239-archive-2026-12-11/) reproduced
  KIM-58's first 50 default-width prior draws (50 x 100 = 5,000 cells) bit-for-bit
  AND ran 400 published-default cells (200 procids x 2 seeds, 0..120 min), saving
  per-minute CellV, CellSA, M_atp_c, M_gtp_c, M_ctp_c, M_utp_c, ...

This script:
1. Extracts the exact transcription-rate denominator parameters for all 455 mRNA
   genes from src/organisms/syn3a/data/model/params/nodes.csv and verifies them
   against direct DAG evaluation to < 1e-13 relative error.
2. Quantifies cell-to-cell NTP spread (counts and mM concentrations) across:
   - KIM-239 published defaults (all 400 cells, 337 completing cells, 63 non-completing)
   - KIM-239 / KIM-58 50 prior draws x 100 cells (all active cells and completing-only)
3. Evaluates the exact pure Jensen transcription rate-ratio gap
     log( mean_c [1 / D_g(cell c)] / [1 / D_g(mean_c pools)] )
   across all 455 mRNA genes (and the 17 CoreA loci), plus single-NTP decompositions
   (ATP, GTP, CTP, UTP), for direct comparison with KIM-225 / KIM-178.
"""

import csv
import gzip
import json
import math
import os
import sys
from pathlib import Path
import numpy as np

REPO = Path(__file__).resolve().parents[3]
MODEL_DIR = REPO / "src/organisms/syn3a/data/model"
KIM239 = Path("/fred/oz022/tkimpson/infercell-kim239-archive-2026-12-11")
KIM58 = Path("/fred/oz022/tkimpson/infercell-kim58-2026-11-29")

NA = 6.022e23
NTPS = ("M_atp_c", "M_ctp_c", "M_utp_c", "M_gtp_c")
NTP_IDX = {k: i for i, k in enumerate(NTPS)}

COREA_LOCI = {
    "0207", "0213", "0233", "0235", "0314", "0352", "0449", "0546", "0589",
    "0607", "0684", "0685", "0689", "0779", "0830", "0873", "0910",
}


def load_syn3a_tx_genes():
    """Extract exact denominator parameters for all 455 mRNA transcription reactions
    and verify against direct DAG evaluation."""
    with open(MODEL_DIR / "cme/species.csv") as f:
        sp_rows = list(csv.reader(f))[1:]
    sp_name = {int(r[0]): r[1] for r in sp_rows}
    x0 = {r[1]: float(r[2]) for r in sp_rows}
    with open(MODEL_DIR / "params/cme_constants.csv") as f:
        cme0 = {r[0]: float(r[1]) for r in list(csv.reader(f))[1:]}
    with open(MODEL_DIR / "cme/reactions.csv") as f:
        rxns = list(csv.reader(f))[1:]
    with open(MODEL_DIR / "params/rate_rules.csv") as f:
        rr = {int(r[0]): int(r[1]) for r in list(csv.reader(f))[1:]}
    with open(MODEL_DIR / "params/nodes.csv") as f:
        nodes = {int(r[0]): (r[1], r[2]) for r in list(csv.reader(f))[1:]}

    def trace(nid, seen=None):
        if seen is None:
            seen = set()
        if nid in seen:
            return set()
        seen.add(nid)
        op, arg = nodes[nid]
        if op == "count":
            return {arg}
        if op in ("const", "param"):
            return set()
        out = set()
        for a in arg.split(";"):
            out |= trace(int(a), seen)
        return out

    def eval_node(nid, counts, cme, cache):
        if nid in cache:
            return cache[nid]
        op, arg = nodes[nid]
        if op == "const":
            v = float(arg)
        elif op == "count":
            v = float(counts[arg])
        elif op == "param":
            v = float(cme[arg])
        else:
            args = [eval_node(int(a), counts, cme, cache) for a in arg.split(";")]
            if op == "add": v = args[0] + args[1]
            elif op == "sub": v = args[0] - args[1]
            elif op == "mul": v = args[0] * args[1]
            elif op == "div": v = args[0] / args[1]
            elif op == "pow": v = args[0] ** args[1]
            elif op == "neg": v = -args[0]
            elif op == "abs": v = abs(args[0])
            elif op == "round": v = float(round(args[0]))
            elif op == "min": v = min(args)
            elif op == "max": v = max(args)
            elif op == "select_gt": v = args[2] if args[0] > args[1] else args[3]
            else: raise ValueError(op)
        cache[nid] = v
        return v

    # Extract coefficients (a0, c1_idx, c2_idx, nA, nC, nU, nG, L_minus_1) by algebraic probing
    # of each denominator node, then verify against direct DAG eval on random test points!
    genes = []
    for r in rxns:
        rid = int(r[0])
        rna_name = None
        for pr in r[4].split(";"):
            sid = int(pr.split(":")[0])
            if sp_name[sid].startswith("M_RNA_JCVISYN3A_"):
                rna_name = sp_name[sid]
                break
        if rna_name is None:
            continue
        cs = trace(rr[rid])
        if not cs:
            continue
        op, arg = nodes[rr[rid]]
        assert op == "div"
        _, den_id = [int(a) for a in arg.split(";")]
        # Structure of den_id:
        # sub(add(add(init_term, nmono_sum), L), 1)
        # where init_term = div(mul(add(1, div(rnaPolK0, rnap_conc)), pow(rnaPolKd, 2)), mul(c1, c2))
        op_sub, arg_sub = nodes[den_id]
        assert op_sub == "sub"
        add1_id, one_id = [int(a) for a in arg_sub.split(";")]
        assert nodes[one_id] == ("const", "1")
        op_a1, arg_a1 = nodes[add1_id]
        assert op_a1 == "add"
        add2_id, len_id = [int(a) for a in arg_a1.split(";")]
        L = float(nodes[len_id][1])
        op_a2, arg_a2 = nodes[add2_id]
        assert op_a2 == "add"
        init_id, nmono_id = [int(a) for a in arg_a2.split(";")]

        # Parse init_id: div(mul(add(1, div(K0, rnap_conc)), pow(Kd, 2)), mul(c1, c2))
        op_id, arg_id = nodes[init_id]
        assert op_id == "div"
        init_num_id, init_den_id = [int(a) for a in arg_id.split(";")]
        op_in, arg_in = nodes[init_num_id]
        k0_part_id, _ = [int(a) for a in arg_in.split(";")]
        _, arg_kp = nodes[k0_part_id]
        _, div_rnap_id = [int(a) for a in arg_kp.split(";")]
        _, arg_dr = nodes[div_rnap_id]
        _, rnap_const_id = [int(a) for a in arg_dr.split(";")]
        rnap_conc = float(nodes[rnap_const_id][1])

        _, arg_c12 = nodes[init_den_id]
        c1_id, c2_id = [int(a) for a in arg_c12.split(";")]
        c1_ntp = next(iter(trace(c1_id) - {"CellV"}))
        c2_ntp = next(iter(trace(c2_id) - {"CellV"}))

        # Parse nmono_id: sum of 4 div(mul(const(N_x), param(Kd)), conc_x)
        counts_vec = [0.0, 0.0, 0.0, 0.0]
        def collect_nmono(nid):
            o, a = nodes[nid]
            if o == "add":
                for ch in a.split(";"):
                    collect_nmono(int(ch))
            elif o == "div":
                mn, md = [int(ch) for ch in a.split(";")]
                ntp = next(iter(trace(md) - {"CellV"}))
                om, am = nodes[mn]
                assert om == "mul"
                n_id, _ = [int(ch) for ch in am.split(";")]
                counts_vec[NTP_IDX[ntp]] += float(nodes[n_id][1])
            else:
                raise ValueError(f"Unexpected nmono op {o}")
        collect_nmono(nmono_id)

        locus = rna_name.replace("M_RNA_JCVISYN3A_", "").replace("_c", "")
        genes.append({
            "rid": rid,
            "locus": locus,
            "unregulated": len(cs) == 5,
            "is_corea": locus in COREA_LOCI,
            "den_id": den_id,
            "rnap_conc": rnap_conc,
            "c1": NTP_IDX[c1_ntp],
            "c2": NTP_IDX[c2_ntp],
            "nA": counts_vec[0],
            "nC": counts_vec[1],
            "nU": counts_vec[2],
            "nG": counts_vec[3],
            "L": L,
        })

    # Verify vectorized formula matches direct DAG evaluation on random test point!
    rng = np.random.default_rng(42)
    test_counts = dict(x0)
    test_counts["CellV"] = 412.0
    for ntp in NTPS:
        test_counts[ntp] = float(rng.integers(500, 120000))
    test_cme = dict(cme0)
    test_cme["MinCell_restart.py:rnaPolK0"] *= 1.37
    test_cme["MinCell_restart.py:rnaPolKd"] *= 0.81
    cache = {}
    max_rel = 0.0
    factor = NA * (test_counts["CellV"] * 1e-19) / 1000.0
    conc = np.array([max(1.0, test_counts[k]) / factor for k in NTPS])
    K0 = test_cme["MinCell_restart.py:rnaPolK0"]
    Kd = test_cme["MinCell_restart.py:rnaPolKd"]
    for g in genes:
        d_dag = eval_node(g["den_id"], test_counts, test_cme, cache)
        d_vec = ((1.0 + K0 / g["rnap_conc"]) * Kd**2 / (conc[g["c1"]] * conc[g["c2"]])
                 + Kd * (g["nA"]/conc[0] + g["nC"]/conc[1] + g["nU"]/conc[2] + g["nG"]/conc[3])
                 + g["L"] - 1.0)
        rel = abs(d_vec - d_dag) / abs(d_dag)
        if rel > max_rel:
            max_rel = rel
    assert max_rel < 1e-13, f"DAG verification failed: max_rel={max_rel}"
    print(f"Verified all {len(genes)} mRNA gene denominators against syn3A DAG: max_rel = {max_rel:.2e}", flush=True)

    arrays = {
        "rnap_conc": np.array([g["rnap_conc"] for g in genes]),
        "c1": np.array([g["c1"] for g in genes], dtype=np.int32),
        "c2": np.array([g["c2"] for g in genes], dtype=np.int32),
        "N": np.array([[g["nA"], g["nC"], g["nU"], g["nG"]] for g in genes]), # (G, 4)
        "Lm1": np.array([g["L"] - 1.0 for g in genes]),
        "unregulated": np.array([g["unregulated"] for g in genes], dtype=bool),
        "is_corea": np.array([g["is_corea"] for g in genes], dtype=bool),
        "K0_default": cme0["MinCell_restart.py:rnaPolK0"],
        "Kd_default": cme0["MinCell_restart.py:rnaPolKd"],
    }
    return arrays


def inv_denom(conc, g, K0, Kd):
    """
    conc: (C, 4) array of [ATP, CTP, UTP, GTP] in mM (or (1, 4)).
    Returns (C, G) array of 1 / D_g.
    """
    inv_c = 1.0 / conc  # (C, 4)
    # init term: (1 + K0 / rnap) * Kd^2 * inv_c[:, c1] * inv_c[:, c2]
    a0 = (1.0 + K0 / g["rnap_conc"]) * (Kd * Kd)  # (G,)
    init = a0[None, :] * inv_c[:, g["c1"]] * inv_c[:, g["c2"]]  # (C, G)
    nmono = Kd * (inv_c @ g["N"].T)  # (C, G)
    return 1.0 / (init + nmono + g["Lm1"][None, :])


def counts_to_conc(counts, cellv):
    """counts: (..., 4), cellv: (...) -> mM matching syn3a DAG exactly."""
    factor = NA * (cellv * 1e-19) / 1000.0
    return np.maximum(1.0, counts) / factor[..., None]


def jensen_stats_at_minute(counts, cellv, g, K0, Kd):
    """
    counts: (C, 4) particle counts [ATP, CTP, UTP, GTP], cellv: (C,) CellV.
    Computes pure Jensen log-rate ratio:
      log( mean_c [1/D_g(cell c)] / [1/D_g(mean_c counts, mean_c CellV)] )
    and also against mean_c [NTP]_c (concentration mean), plus single-NTP Jensen gaps.
    """
    conc = counts_to_conc(counts, cellv)  # (C, 4)
    k_cells = inv_denom(conc, g, K0, Kd)  # (C, G)
    k_mean = k_cells.mean(axis=0)  # (G,)

    # Mean-field-style pool mean: mean counts / (NA * mean CellV * 1e-19 / 1000)
    mean_counts = counts.mean(axis=0, keepdims=True)
    mean_cellv = np.array([cellv.mean()])
    conc_mf = counts_to_conc(mean_counts, mean_cellv)  # (1, 4)
    k_at_mf = inv_denom(conc_mf, g, K0, Kd)[0]  # (G,)

    # Concentration-mean reference: mean_c [NTP]_c
    conc_mean = conc.mean(axis=0, keepdims=True)  # (1, 4)
    k_at_cm = inv_denom(conc_mean, g, K0, Kd)[0]  # (G,)

    logR_mf = np.log(k_mean / k_at_mf)  # (G,)
    logR_cm = np.log(k_mean / k_at_cm)  # (G,)

    # Single-NTP pure Jensen gaps (vary only NTP i across cells, hold others at conc_mean)
    single = np.zeros(4)
    for i in range(4):
        c_one = np.repeat(conc_mean, conc.shape[0], axis=0)
        c_one[:, i] = conc[:, i]
        k_one = inv_denom(c_one, g, K0, Kd).mean(axis=0)
        single[i] = float(np.mean(np.log(k_one / k_at_cm)))

    return {
        "logR_mf_all": float(np.mean(logR_mf)),
        "logR_mf_unreg": float(np.mean(logR_mf[g["unregulated"]])),
        "logR_mf_corea": float(np.mean(logR_mf[g["is_corea"]])),
        "logR_cm_all": float(np.mean(logR_cm)),
        "single_ntp": single,  # [ATP, CTP, UTP, GTP]
    }


def load_kim239_arm(arm_dir, tasks, max_minute=120):
    """Load cells_t*.csv and minutes_t*.csv.gz for a KIM-239 arm."""
    # Map (task, j) -> cell metadata
    cells_meta = {}
    for t in tasks:
        tag = f"t{t:04d}"
        with open(arm_dir / f"cells_{tag}.csv") as f:
            for row in csv.DictReader(f):
                j = int(row["j"])
                cells_meta[(t, j)] = {
                    "task": t, "j": j,
                    "procid": int(row["procid"]), "seed": int(row["seed"]),
                    "status": row["status"],
                    "minutes_run": int(row["minutes_run"]),
                    "t_SA2": int(row["t_SA2"]),
                    "t_short": int(row["t_short"]),
                    "complete": int(row["t_SA2"]) > 0 and row["status"] == "ok",
                }
    # Collect per-minute arrays per task (or pooled)
    # Columns in minutes: j,minute,hooks,CellV,CellSA,M_atp_c,M_adp_c,M_gtp_c,M_ctp_c,M_utp_c,...
    records = {}  # task -> dict(minute -> list of (j, cellv, atp, ctp, utp, gtp))
    for t in tasks:
        tag = f"t{t:04d}"
        by_min = {}
        with gzip.open(arm_dir / f"minutes_{tag}.csv.gz", "rt") as f:
            rdr = csv.reader(f)
            hdr = next(rdr)
            ij = hdr.index("j")
            im = hdr.index("minute")
            iv = hdr.index("CellV")
            ia = hdr.index("M_atp_c")
            ic = hdr.index("M_ctp_c")
            iu = hdr.index("M_utp_c")
            ig = hdr.index("M_gtp_c")
            for row in rdr:
                m = int(row[im])
                if m > max_minute:
                    continue
                by_min.setdefault(m, []).append((
                    int(row[ij]), float(row[iv]),
                    float(row[ia]), float(row[ic]), float(row[iu]), float(row[ig])
                ))
        records[t] = by_min
    return cells_meta, records


def analyze_defaults(g):
    arm_dir = KIM239 / "cells/infercell/defaults"
    meta, recs = load_kim239_arm(arm_dir, range(20), max_minute=120)
    # Pool all 400 cells across tasks 0..19 (each task has 20 cells, 0..120 min, no early stop)
    by_min_all = {m: [] for m in range(121)}
    by_min_comp = {m: [] for m in range(121)}
    by_min_fail = {m: [] for m in range(121)}
    for t in range(20):
        for m, rows in recs[t].items():
            for (j, v, a, c, u, gtp) in rows:
                tup = (v, a, c, u, gtp)
                by_min_all[m].append(tup)
                if meta[(t, j)]["complete"]:
                    by_min_comp[m].append(tup)
                else:
                    by_min_fail[m].append(tup)

    K0, Kd = g["K0_default"], g["Kd_default"]
    out = {}
    for label, bucket in (("all_400", by_min_all), ("completing_337", by_min_comp), ("noncompleting_63", by_min_fail)):
        per_min = {}
        for m in range(1, 121):
            arr = np.array(bucket[m])  # (C, 5): CellV, ATP, CTP, UTP, GTP
            if len(arr) < 2:
                continue
            cellv = arr[:, 0]
            counts = arr[:, 1:5]
            conc = counts_to_conc(counts, cellv)
            cvs_conc = conc.std(axis=0, ddof=1) / conc.mean(axis=0)
            cvs_cnt = counts.std(axis=0, ddof=1) / counts.mean(axis=0)
            means_conc = conc.mean(axis=0)
            q05 = np.quantile(conc, 0.05, axis=0)
            q50 = np.quantile(conc, 0.50, axis=0)
            q95 = np.quantile(conc, 0.95, axis=0)
            below_kd = (conc < Kd).mean(axis=0)
            below_01kd = (conc < 0.1 * Kd).mean(axis=0)
            js = jensen_stats_at_minute(counts, cellv, g, K0, Kd)
            per_min[m] = {
                "n": len(arr),
                "mean_mM": means_conc.tolist(),
                "cv_conc": cvs_conc.tolist(),
                "cv_cnt": cvs_cnt.tolist(),
                "q05_mM": q05.tolist(),
                "q50_mM": q50.tolist(),
                "q95_mM": q95.tolist(),
                "below_kd": below_kd.tolist(),
                "below_01kd": below_01kd.tolist(),
                **{k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in js.items()},
            }
        out[label] = per_min
    return out, meta


def load_draw_k0_kd():
    """Load rnaPolK0 and rnaPolKd multipliers for draws 0..49 from KIM-58 u.csv."""
    u_path = KIM58 / "draws/default/u.csv"
    with open(u_path) as f:
        rdr = csv.reader(f)
        hdr = next(rdr)
        ik0 = hdr.index("MinCell_restart.py:rnaPolK0")
        ikd = hdr.index("MinCell_restart.py:rnaPolKd")
        mult = {}
        for row in rdr:
            d = int(row[0])
            if 0 <= d < 50:
                mult[d] = (math.exp(float(row[ik0])), math.exp(float(row[ikd])))
    assert len(mult) == 50
    return mult


def analyze_draws(g):
    arm_dir = KIM239 / "cells/infercell/draws"
    meta, recs = load_kim239_arm(arm_dir, range(50), max_minute=120)
    mult = load_draw_k0_kd()

    draw_summaries = []
    for d in range(50):
        m_k0, m_kd = mult[d]
        K0 = g["K0_default"] * m_k0
        Kd = g["Kd_default"] * m_kd
        d_cells = [meta[(d, j)] for j in range(1, 101)]
        n_comp = sum(1 for c in d_cells if c["complete"])
        n_odefail = sum(1 for c in d_cells if c["status"] != "ok")

        # Summarize over minutes 1..60 (R1 fit horizon) for all active cells AND completing-only cells
        def summarize_subset(only_comp):
            cvs_list, below_list, logR_mf_list, logR_cm_list, corea_list, single_list = [], [], [], [], [], []
            n_min_list = []
            for m in range(1, 61):
                rows = recs[d].get(m, [])
                if only_comp:
                    rows = [r for r in rows if meta[(d, r[0])]["complete"]]
                if len(rows) < 2:
                    continue
                arr = np.array([(r[1], r[2], r[3], r[4], r[5]) for r in rows])
                cellv = arr[:, 0]
                counts = arr[:, 1:5]
                conc = counts_to_conc(counts, cellv)
                cvs_list.append(conc.std(axis=0, ddof=1) / conc.mean(axis=0))
                below_list.append((conc < Kd).mean(axis=0))
                js = jensen_stats_at_minute(counts, cellv, g, K0, Kd)
                logR_mf_list.append(js["logR_mf_all"])
                logR_cm_list.append(js["logR_cm_all"])
                corea_list.append(js["logR_mf_corea"])
                single_list.append(js["single_ntp"])
                n_min_list.append(len(rows))
            if not cvs_list:
                return None
            cvs_arr = np.array(cvs_list)
            below_arr = np.array(below_list)
            single_arr = np.array(single_list)
            return {
                "n_minutes": len(cvs_list),
                "min_cells": int(min(n_min_list)),
                "mean_cv": cvs_arr.mean(axis=0).tolist(),
                "max_cv": cvs_arr.max(axis=0).tolist(),
                "mean_below_kd": below_arr.mean(axis=0).tolist(),
                "mean_logR_mf": float(np.mean(logR_mf_list)),
                "min_logR_mf": float(np.min(logR_mf_list)),
                "mean_logR_cm": float(np.mean(logR_cm_list)),
                "mean_logR_corea": float(np.mean(corea_list)),
                "mean_single_ntp": single_arr.mean(axis=0).tolist(),
            }

        draw_summaries.append({
            "draw": d,
            "n_complete": n_comp,
            "n_ode_fail": n_odefail,
            "Kd_mM": Kd,
            "K0_mM": K0,
            "all_active_1_60": summarize_subset(False),
            "completing_1_60": summarize_subset(True),
        })
    return draw_summaries


def format_report(defaults_out, draws_out):
    lines = []
    pr = lines.append
    pr("# Cell-to-cell NTP spread and implied Jensen transcription rate gap in full-cell syn3A trajectories (KIM-58 / KIM-239)\n")

    # Note on KIM-58 vs KIM-239
    with gzip.open(KIM58 / "cells/default/minutes_d0000.csv.gz", "rt") as f:
        k58_hdr = f.readline().strip()
    pr("## 1. Data sources checked\n")
    pr(f"- **KIM-58** (`/fred/oz022/tkimpson/infercell-kim58-2026-11-29/`): per-minute trajectory files (`minutes_d*.csv.gz`) record `{k58_hdr}` only — **no NTP species are stored**.")
    pr("- **KIM-239** (`/fred/oz022/tkimpson/infercell-kim239-archive-2026-12-11/`): reproduced KIM-58's first 50 default-width prior draws (draws `0..49`, 100 cells each = 5,000 cells, `gSD = 1.3`) **bit for bit** (5,000/5,000 matching digests) AND ran 400 cells at published defaults (200 procids × 2 seeds, minutes 0–120), recording per-minute `CellV`, `CellSA`, `M_atp_c`, `M_gtp_c`, `M_ctp_c`, `M_utp_c`, and 21 other metabolites/aggregates.")
    pr("- **Exact full-cell transcription rate law:** all 455 mRNA transcription reactions in `src/organisms/syn3a/data/model/params/nodes.csv` have top-level form `rate = num / denom`, where `denom` depends exclusively on `(CellV, M_atp_c, M_ctp_c, M_utp_c, M_gtp_c)` plus `rnaPolK0` and `rnaPolKd` (426 unregulated genes have constant numerator; 29 regulated genes add a protein factor in the numerator). The vectorized denominator matches direct DAG evaluation to `< 1e-13` relative error.")
    pr("- **Pure Jensen gap definition:** at each minute `m`, `Δ_J = log( mean_c [1 / D_g(cell c)] / [1 / D_g(mean_c counts, mean_c CellV)] )` averaged over all 455 mRNA genes (and checked separately for the 426 unregulated genes and the 17 CoreA loci). For comparison, KIM-178's bad reduced-model replicates had mean `log R` of **−0.038 to −0.097**.\n")

    # Section 2: Published defaults (400 cells)
    pr("## 2. Published defaults (KIM-239 `defaults`: 400 cells, 0–120 min)\n")
    pr("Of 400 cells, **337 complete** a cell cycle by minute 120 (`t_SA2 > 0`, median doubling time 98–99 min) and **63 do not** (60 collapse, 3 neither complete nor collapse by minute 120).\n")

    pr("### Summary over minutes 1–60 (R1 fit horizon) and 1–100 (cycle)\n")
    pr("| subset | window | [ATP] mean mM (CV) | [GTP] mean mM (CV) | [CTP] mean mM (CV) | [UTP] mean mM (CV) | frac < Kd (A/G/C/U) | pure Jensen Δ_J (455 genes) | worst min Δ_J | CoreA-17 Δ_J | single-NTP Δ_J (A / G / C / U) |")
    pr("|---|---|---|---|---|---|---|---|---|---|---|")
    for label in ("all_400", "completing_337", "noncompleting_63"):
        pm = defaults_out[label]
        for wname, m_hi in (("1–60 min", 60), ("1–100 min", 100)):
            ms = [m for m in range(1, m_hi + 1) if m in pm]
            mm = np.mean([pm[m]["mean_mM"] for m in ms], axis=0)
            cv = np.mean([pm[m]["cv_conc"] for m in ms], axis=0)
            bk = np.mean([pm[m]["below_kd"] for m in ms], axis=0)
            dj = [pm[m]["logR_mf_all"] for m in ms]
            dc = [pm[m]["logR_mf_corea"] for m in ms]
            sn = np.mean([pm[m]["single_ntp"] for m in ms], axis=0)
            # order in arrays: [ATP(0), CTP(1), UTP(2), GTP(3)]
            pr(f"| {label} | {wname} "
               f"| {mm[0]:.2f} ({cv[0]:.3f}) | {mm[3]:.2f} ({cv[3]:.3f}) "
               f"| {mm[1]:.2f} ({cv[1]:.3f}) | {mm[2]:.2f} ({cv[2]:.3f}) "
               f"| {100*bk[0]:.1f}%/{100*bk[3]:.1f}%/{100*bk[1]:.1f}%/{100*bk[2]:.1f}% "
               f"| **{np.mean(dj):+.4f}** | {np.min(dj):+.4f} | {np.mean(dc):+.4f} "
               f"| {sn[0]:+.4f} / {sn[3]:+.4f} / {sn[1]:+.4f} / {sn[2]:+.4f} |")

    pr("\n### Time profile at selected minutes (published defaults: all 400 vs 337 completing)\n")
    pr("| min | subset | [ATP] mM (q05–q95, CV) | [GTP] mM (q05–q95, CV) | [CTP] mM (CV) | [UTP] mM (CV) | Δ_J (455) | Δ_J (conc-mean) |")
    pr("|---|---|---|---|---|---|---|---|")
    for m in (1, 10, 20, 30, 45, 60, 75, 90, 100, 120):
        for label in ("all_400", "completing_337"):
            r = defaults_out[label][m]
            pr(f"| {m} | {label} "
               f"| {r['mean_mM'][0]:.2f} ({r['q05_mM'][0]:.2f}–{r['q95_mM'][0]:.2f}, {r['cv_conc'][0]:.3f}) "
               f"| {r['mean_mM'][3]:.2f} ({r['q05_mM'][3]:.2f}–{r['q95_mM'][3]:.2f}, {r['cv_conc'][3]:.3f}) "
               f"| {r['mean_mM'][1]:.2f} ({r['cv_conc'][1]:.3f}) "
               f"| {r['mean_mM'][2]:.2f} ({r['cv_conc'][2]:.3f}) "
               f"| {r['logR_mf_all']:+.4f} | {r['logR_cm_all']:+.4f} |")

    # Section 3: 50 prior draws (KIM-58 draws 0..49)
    pr("\n## 3. Fifty prior draws (KIM-58 default width gSD 1.3, via KIM-239 `draws`: 50 × 100 = 5,000 cells, minutes 1–60)\n")
    strata = [
        ("All 50 draws", lambda d: True),
        ("High viability (≥80% complete)", lambda d: d["n_complete"] >= 80),
        ("Moderate viability (50–79%)", lambda d: 50 <= d["n_complete"] < 80),
        ("Low viability (1–49%)", lambda d: 1 <= d["n_complete"] < 50),
        ("Zero viability (0% complete)", lambda d: d["n_complete"] == 0),
    ]
    pr("| stratum | n draws | median/mean completing % | ATP CV (med / max) | GTP CV (med / max) | CTP CV (med / max) | UTP CV (med / max) | all-active Δ_J (med / p10 / min) | completing-only Δ_J (med / min) |")
    pr("|---|---|---|---|---|---|---|---|---|")
    for sname, pred in strata:
        sub = [d for d in draws_out if pred(d)]
        if not sub:
            continue
        comps = [d["n_complete"] for d in sub]
        act = [d["all_active_1_60"] for d in sub if d["all_active_1_60"] is not None]
        cmp_only = [d["completing_1_60"] for d in sub if d["completing_1_60"] is not None]
        cvs = np.array([a["mean_cv"] for a in act])
        dj_all = np.array([a["mean_logR_mf"] for a in act])
        dj_cmp = np.array([c["mean_logR_mf"] for c in cmp_only]) if cmp_only else np.array([np.nan])
        cmp_str = f"{np.median(dj_cmp):+.4f} / {np.min(dj_cmp):+.4f}" if cmp_only else "—"
        pr(f"| {sname} | {len(sub)} | {np.median(comps):.0f}% / {np.mean(comps):.1f}% "
           f"| {np.median(cvs[:,0]):.3f} / {np.max(cvs[:,0]):.3f} "
           f"| {np.median(cvs[:,3]):.3f} / {np.max(cvs[:,3]):.3f} "
           f"| {np.median(cvs[:,1]):.3f} / {np.max(cvs[:,1]):.3f} "
           f"| {np.median(cvs[:,2]):.3f} / {np.max(cvs[:,2]):.3f} "
           f"| {np.median(dj_all):+.4f} / {np.quantile(dj_all, 0.10):+.4f} / {np.min(dj_all):+.4f} "
           f"| {cmp_str} |")

    # Count how many draws exceed thresholds
    act_all = [d["all_active_1_60"]["mean_logR_mf"] for d in draws_out if d["all_active_1_60"]]
    act_viable = [d["all_active_1_60"]["mean_logR_mf"] for d in draws_out if d["n_complete"] >= 50]
    cmp_viable = [d["completing_1_60"]["mean_logR_mf"] for d in draws_out if d["n_complete"] >= 50 and d["completing_1_60"]]
    pr("\n### Threshold counts across the 50 prior draws (minutes 1–60)\n")
    for thresh in (0.01, 0.02, 0.04, 0.08):
        pr(f"- `|Δ_J| > {thresh:.2f}`: "
           f"**{sum(abs(x) > thresh for x in act_all)} / {len(act_all)}** all draws (all active cells); "
           f"**{sum(abs(x) > thresh for x in act_viable)} / {len(act_viable)}** draws with ≥50% viability (all active); "
           f"**{sum(abs(x) > thresh for x in cmp_viable)} / {len(cmp_viable)}** draws with ≥50% viability (completing cells only).")

    pr("\n### Top 10 largest-gap draws (and top 10 among ≥50%-viable draws)\n")
    pr("| draw | complete/100 | Kd (mM) | ATP CV | GTP CV | CTP CV | UTP CV | all-active Δ_J | worst min Δ_J | completing Δ_J | single-NTP Δ_J (A/G/C/U) |")
    pr("|---|---|---|---|---|---|---|---|---|---|---|")
    ranked = sorted(draws_out, key=lambda d: d["all_active_1_60"]["mean_logR_mf"])
    shown = []
    for d in ranked[:10]:
        shown.append(d)
    for d in sorted([x for x in draws_out if x["n_complete"] >= 50],
                    key=lambda d: d["all_active_1_60"]["mean_logR_mf"])[:5]:
        if d not in shown:
            shown.append(d)
    for d in shown:
        a = d["all_active_1_60"]
        c = d["completing_1_60"]
        cstr = f"{c['mean_logR_mf']:+.4f}" if c else "—"
        sn = a["mean_single_ntp"]
        pr(f"| {d['draw']:02d} | {d['n_complete']} | {d['Kd_mM']:.3f} "
           f"| {a['mean_cv'][0]:.3f} | {a['mean_cv'][3]:.3f} | {a['mean_cv'][1]:.3f} | {a['mean_cv'][2]:.3f} "
           f"| {a['mean_logR_mf']:+.4f} | {a['min_logR_mf']:+.4f} | {cstr} "
           f"| {sn[0]:+.4f}/{sn[3]:+.4f}/{sn[1]:+.4f}/{sn[2]:+.4f} |")

    return "\n".join(lines) + "\n"


def main():
    outdir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("/tmp/fullcell_ntp_spread")
    outdir.mkdir(parents=True, exist_ok=True)
    g = load_syn3a_tx_genes()
    print("Analyzing KIM-239 published defaults (400 cells)...", flush=True)
    defaults_out, _ = analyze_defaults(g)
    print("Analyzing KIM-239 / KIM-58 50 prior draws (5,000 cells)...", flush=True)
    draws_out = analyze_draws(g)

    with open(outdir / "fullcell_ntp_spread.json", "w") as f:
        json.dump({"defaults": defaults_out, "draws": draws_out}, f, indent=2)

    report = format_report(defaults_out, draws_out)
    (outdir / "fullcell_ntp_spread.md").write_text(report)
    print(report)


if __name__ == "__main__":
    main()

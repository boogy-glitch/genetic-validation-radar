#!/usr/bin/env python3
"""Evaluate the radar's Genetic Conviction against a public clinical-outcomes benchmark
(TOP / HINT — Fu et al., Cell Patterns 2022; https://github.com/futianfan/clinical-trial-outcome-prediction).

For each labelled trial we resolve its drug(s) -> target gene, grade that gene FOR THE
TRIAL'S INDICATION (not a gene-wide maximum), take the strongest conviction across the
trial's drugs, then report success-rate-by-tier + AUC vs the trial's success/fail label —
stratified germline vs somatic and oncology vs non-oncology (a therapeutic-area de-confound
in the spirit of Minikel & Nelson 2024).

Deterministic. Hardened: a global socket timeout and a wall-clock watchdog guarantee the run
cannot hang. Paths are passed as arguments — nothing hardcoded.

Usage:
  python benchmark_validation.py --benchmark-dir /path/to/TOP/data [--sample 3000] [--cache-dir ./cache]

The benchmark CSVs (phase_II_{train,valid,test}.csv, phase_III_*) come from the TOP repo's
`data/` directory; each row has: nctid, label (1=success/0=failure), diseases, drugs.
"""
import argparse
import ast
import csv
import json
import os
import random
import re
import socket
import sys
import time

socket.setdefaulttimeout(15)  # no external call can block the run forever
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import server  # noqa: E402

ORD = server._CONVICTION_ORD
SKIP = {"placebo", "saline", "vehicle", "dexamethasone", "prednisone", "prednisolone",
        "methylprednisolone", "folic acid", "leucovorin", "ondansetron", "granisetron",
        "aprepitant", "filgrastim"}
_STOP = {"disease", "syndrome", "disorder", "cancer", "carcinoma", "adenocarcinoma", "adenoma",
         "tumor", "tumour", "neoplasm", "type", "chronic", "acute", "advanced", "metastatic",
         "refractory", "relapsed", "adult", "pediatric", "severe", "the", "of", "and", "with",
         "primary", "malignant", "solid", "unresectable", "positive", "negative", "recurrent",
         "cell", "stage", "high", "low", "grade", "deficiency", "mutation", "disorders"}
_CANCER = re.compile(r"cancer|carcinoma|tumor|tumour|neoplasm|leukem|lymphoma|melanoma|"
                     r"sarcoma|myeloma|glioma|glioblastoma|malignan|metasta", re.I)

_dg, _opp = {}, {}


def _toks(s):
    return {w for w in server._norm_disease(s).split() if w not in _STOP and len(w) > 2}


def _match(it, dname):
    td = _toks(dname)
    return bool(td and it and (it & td) and len(it & td) / min(len(it), len(td)) >= 0.5)


def _parse(s):
    try:
        v = ast.literal_eval(s)
        return v if isinstance(v, list) else [str(v)]
    except Exception:
        return []


def _drug_gene(drug):
    d = drug.strip().lower()
    if d not in _dg:
        try:
            res = server.drug_search(drug)
            _dg[d] = (res.get("target_pipeline") or {}).get("gene") if "error" not in res else None
        except Exception:
            _dg[d] = None
    return _dg[d]


def _gene_opps(gene):
    if gene not in _opp:
        rows = []
        try:
            ensg = server._resolve_gene(gene)
            if ensg:
                rows = [[o.get("disease_name", ""), o.get("grade"), o.get("somatic_grade")]
                        for o in server._gene_disease_opps(ensg)]
        except Exception:
            rows = []
        _opp[gene] = rows
    return _opp[gene]


def trial_conviction(drugs, diseases):
    """Indication-specific: strongest germline/somatic grade of the trial's drug targets FOR
    the trial's diseases. Returns (tier:int, axis:str|None)."""
    dis_tok = [_toks(d) for d in diseases if d]
    best = None
    for dr in drugs[:4]:
        if (dr or "").strip().lower() in SKIP:
            continue
        g = _drug_gene(dr)
        if not g:
            continue
        for dname, grade, sgrade in _gene_opps(g):
            if not any(_match(it, dname) for it in dis_tok):
                continue
            for cand in (grade if grade in ("A", "B", "C") else None, sgrade):
                if cand and (best is None or ORD[cand] > ORD[best]):
                    best = cand
    if not best:
        return 0, None
    return ORD[best], ("germline" if best in ("A", "B", "C") else "somatic")


def _auc(scores, labels):
    pairs = sorted(zip(scores, labels))
    n = len(pairs)
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and pairs[j + 1][0] == pairs[i][0]:
            j += 1
        a = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            ranks[k] = a
        i = j + 1
    npos = sum(labels)
    nneg = n - npos
    if not npos or not nneg:
        return None
    sp = sum(r for r, (_, l) in zip(ranks, pairs) if l == 1)
    return round((sp - npos * (npos + 1) / 2) / (npos * nneg), 3)


def _report(res):
    def sr(rows):
        return (len(rows), round(100 * sum(r["label"] for r in rows) / len(rows), 1)) if rows else (0, 0)
    print(f"\n=== Genetic-Conviction vs TOP/HINT outcomes (n={len(res)}) ===")
    for scope in ("ALL", "non-onco", "onco"):
        rs = res if scope == "ALL" else [r for r in res if r["onco"] == (scope == "onco")]
        if len(rs) < 15:
            continue
        buckets = [("germline A", [r for r in rs if r["tier"] == 6]),
                   ("germline B/C", [r for r in rs if r["tier"] in (4, 2)]),
                   ("somatic", [r for r in rs if r["tier"] in (5, 3, 1)]),
                   ("NONE (no ind-match)", [r for r in rs if r["tier"] == 0])]
        print(f"\n--- {scope} (n={len(rs)}, baseline {sr(rs)[1]}% success) ---")
        for nm, g in buckets:
            n, s = sr(g)
            if n:
                print(f"  {nm:22s} n={n:4d}  success={s:5.1f}%")
        _, gh = sr(buckets[0][1])
        _, nn = sr(buckets[3][1])
        print(f"  AUC(conviction->success) = {_auc([r['tier'] for r in rs], [r['label'] for r in rs])}"
              f"   germline-A vs NONE: {gh - nn:+.1f}pp")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--benchmark-dir", required=True, help="TOP repo data/ dir with phase_*_*.csv")
    ap.add_argument("--cache-dir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "benchmark_cache"))
    ap.add_argument("--sample", type=int, default=1000, help="trials sampled per phase")
    ap.add_argument("--watchdog", type=int, default=1500, help="wall-clock cap (seconds)")
    a = ap.parse_args()
    os.makedirs(a.cache_dir, exist_ok=True)
    dg_f = os.path.join(a.cache_dir, "drug_gene.json")
    opp_f = os.path.join(a.cache_dir, "gene_opps.json")
    if os.path.exists(dg_f):
        _dg.update(json.load(open(dg_f)))
    if os.path.exists(opp_f):
        _opp.update(json.load(open(opp_f)))

    start = time.time()
    random.seed(42)
    res, stopped = [], False
    for phase in ("phase_II", "phase_III"):
        if stopped:
            break
        rows = []
        for sp in ("train", "valid", "test"):
            p = os.path.join(a.benchmark_dir, f"{phase}_{sp}.csv")
            if os.path.exists(p):
                rows += [r for r in csv.DictReader(open(p))
                         if r.get("label") in ("0", "1") and r.get("drugs")]
        random.shuffle(rows)
        for i, r in enumerate(rows[:a.sample]):
            if time.time() - start > a.watchdog:
                print(f"[watchdog] stopping at {phase} {i}; writing partial.", flush=True)
                stopped = True
                break
            diseases = _parse(r.get("diseases", ""))
            tier, axis = trial_conviction(_parse(r["drugs"]), diseases)
            res.append({"phase": phase, "nctid": r["nctid"], "label": int(r["label"]),
                        "tier": tier, "axis": axis, "onco": bool(_CANCER.search(" ".join(diseases)))})
            if (i + 1) % 50 == 0:
                json.dump(_dg, open(dg_f, "w"))
                json.dump(_opp, open(opp_f, "w"))
                print(f"  {phase} {i+1}  ({int(time.time()-start)}s)", flush=True)
    json.dump(_dg, open(dg_f, "w"))
    json.dump(_opp, open(opp_f, "w"))
    _report(res)


if __name__ == "__main__":
    main()

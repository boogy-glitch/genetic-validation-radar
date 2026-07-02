#!/usr/bin/env python3
"""Genetic Validation Radar — daily data engine (MVP).

Operationalizes the validated edge thesis: the strongest early-observable, underpriced
signal for drug success is human GENETIC evidence (~85% of the early edge; Minikel/Nelson
2024), NOT publication/patent/funding momentum (which fails — graveyards score high, real
winners score zero). So this engine, for each high-unmet-need disease, surfaces the
genetically-validated, UNDRUGGED targets ranked by:

    opportunity = genetic_score x tier_RS x need_index

It pulls only FREE public sources (Open Targets GraphQL, ClinicalTrials.gov v2, openFDA),
grades each opportunity A/B/C by genetic-evidence tier, attaches click-through provenance to
every row, and writes a dated JSON feed the report (and the dashboard) read. Deterministic,
stdlib-only, self-contained.
"""

from __future__ import annotations

import datetime as dt
import json
import math
import os
import sys
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OT = "https://api.platform.opentargets.org/api/v4/graphql"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# Genetic tiering + Relative-Success multipliers (Minikel/Nelson 2024).
MENDELIAN = {"eva", "clingen", "gene2phenotype", "orphanet", "genomics_england",
             "uniprot_variants", "uniprot_literature"}
BURDEN = {"gene_burden"}
GWAS = {"ot_genetics_portal", "gwas_credible_sets"}
TIER_RS = {"Mendelian": 3.5, "burden": 3.3, "GWAS": 2.3, "weak": 1.5}
CLINICAL = ("Approved Drug", "Advanced Clinical", "Phase 1 Clinical", "Clinical Precedence")
MIN_GENETIC = 0.05
# A genetic datasource must contribute at least this score before it can set the tier.
# Prevents a near-zero eva/orphanet contribution from mislabeling a GWAS gene as Mendelian.
TIER_MIN_DS_SCORE = 0.10


# --------------------------------------------------------------------------- #
# HTTP
# --------------------------------------------------------------------------- #

def _get(url: str) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": "GeneticRadar/1.0",
                                               "Connection": "close"})
    with urllib.request.urlopen(req, timeout=40) as r:
        return json.loads(r.read().decode("utf-8", errors="ignore"))


def gql(query: str, variables: dict) -> dict:
    body = json.dumps({"query": query, "variables": variables}).encode()
    req = urllib.request.Request(OT, data=body, headers={"Content-Type": "application/json",
                                                         "User-Agent": "GeneticRadar/1.0",
                                                         "Connection": "close"})
    with urllib.request.urlopen(req, timeout=40) as r:
        return json.loads(r.read().decode("utf-8", errors="ignore"))


# --------------------------------------------------------------------------- #
# Demand (unmet need) — ClinicalTrials.gov failures + openFDA FAERS
# --------------------------------------------------------------------------- #

def ct_count(condition: str, statuses: str) -> int:
    url = ("https://clinicaltrials.gov/api/v2/studies?query.cond="
           + urllib.parse.quote(condition)
           + "&filter.overallStatus=" + statuses + "&countTotal=true&pageSize=1")
    try:
        return int(_get(url).get("totalCount", 0))
    except Exception:
        return 0


def faers_reports(condition: str) -> int:
    url = ('https://api.fda.gov/drug/event.json?search=patient.drug.drugindication:"'
           + urllib.parse.quote(condition) + '"&limit=1')
    try:
        return int(_get(url).get("meta", {}).get("results", {}).get("total", 0))
    except Exception:
        return 0


def demand_signal(condition: str) -> dict:
    terminated = ct_count(condition, "TERMINATED,WITHDRAWN,SUSPENDED")
    completed = ct_count(condition, "COMPLETED")
    recruiting = ct_count(condition, "RECRUITING")
    ae = faers_reports(condition)
    failure_ratio = terminated / (terminated + completed + 1)
    demand = recruiting + terminated + ae / 1000.0
    raw = failure_ratio * math.log10(demand + 10)
    return {"terminated": terminated, "completed": completed, "recruiting": recruiting,
            "ae_reports": ae, "failure_ratio": round(failure_ratio, 3), "raw_need": round(raw, 4)}


# --------------------------------------------------------------------------- #
# Genetics + tractability — Open Targets
# --------------------------------------------------------------------------- #

RESOLVE_Q = ('query($s:String!){search(queryString:$s,entityNames:["disease"],'
             'page:{index:0,size:1}){hits{id name}}}')

ASSOC_Q = """
query($efoId:String!,$size:Int!){
  disease(efoId:$efoId){ name
    associatedTargets(page:{index:0,size:$size}){
      rows{ score
        datatypeScores{ id score }
        datasourceScores{ id score }
        target{ id approvedSymbol approvedName tractability{ modality value label } }
      }
    }
  }
}
"""


def resolve(name: str) -> tuple[str, str] | None:
    hits = gql(RESOLVE_Q, {"s": name}).get("data", {}).get("search", {}).get("hits", [])
    return (hits[0]["id"], hits[0]["name"]) if hits else None


def _datatype(scores: list, key: str) -> float:
    return next((s["score"] for s in scores or [] if s.get("id") == key), 0.0)


def _tier(dss: list) -> str:
    best = "weak"
    for s in dss or []:
        if s.get("score", 0) < TIER_MIN_DS_SCORE:
            continue  # ignore spuriously-attached near-zero datasource contributions
        sid = s.get("id")
        t = ("Mendelian" if sid in MENDELIAN else "burden" if sid in BURDEN
             else "GWAS" if sid in GWAS else None)
        if t and TIER_RS[t] > TIER_RS[best]:
            best = t
    return best


def _clinically_drugged(tract: list) -> bool:
    return any(t.get("value") and (t.get("label") in CLINICAL) for t in tract or [])


def _grade(tier: str, gen: float) -> str:
    if tier == "Mendelian" and gen >= 0.70:
        return "A"
    if (tier == "Mendelian" and gen >= 0.40) or (tier in ("GWAS", "burden") and gen >= 0.70):
        return "B"
    return "C"


def genetic_targets(efo: str, disease_name: str, need_index: float, size: int = 60) -> list:
    # Null-safe: Open Targets can return {"data": {"disease": null}} (key present,
    # value None) for an EFO id that resolves but has no association payload, so a
    # `{}` default would not apply and the chained .get() would raise on None.
    data = (gql(ASSOC_Q, {"efoId": efo, "size": size}) or {}).get("data") or {}
    dis = data.get("disease") or {}
    rows = (dis.get("associatedTargets") or {}).get("rows") or []
    out = []
    for r in rows:
        gen = _datatype(r.get("datatypeScores"), "genetic_association")
        if gen < MIN_GENETIC:
            continue
        tgt = r.get("target", {})
        if _clinically_drugged(tgt.get("tractability", [])):
            continue  # undrugged only = the open opportunity
        tier = _tier(r.get("datasourceScores"))
        unlock = sorted({t.get("modality") for t in tgt.get("tractability", []) if t.get("value")})
        tid = tgt.get("id", "")
        out.append({
            "symbol": tgt.get("approvedSymbol"), "name": (tgt.get("approvedName") or "")[:80],
            "ensembl_id": tid,
            "genetic_score": round(gen, 3), "genetic_tier": tier,
            "association_score": round(r.get("score", 0), 3),
            "grade": _grade(tier, gen),
            "unlock_modalities": unlock or ["SM-undruggable"],
            "opportunity": round(gen * TIER_RS[tier] * max(need_index, 0.1), 3),
            "sources": {
                "opentargets_evidence": f"https://platform.opentargets.org/evidence/{tid}/{efo}" if tid else "",
                "opentargets_target": f"https://platform.opentargets.org/target/{tid}" if tid else "",
            },
        })
    out.sort(key=lambda x: x["opportunity"], reverse=True)
    return out


# --------------------------------------------------------------------------- #
# Orchestration
# --------------------------------------------------------------------------- #

def run() -> dict:
    cfg = json.loads((ROOT / "diseases.json").read_text())
    diseases_cfg = cfg["diseases"]
    today = os.environ.get("RADAR_DATE") or dt.date.today().isoformat()

    # Pass 1: demand for every disease (parallel; to normalize need into [0,1]).
    def _stage(d: dict):
        name = d["name"]
        res = resolve(name)
        if not res:
            print(f"  ! unresolved: {name}", file=sys.stderr)
            return None
        efo, dname = res
        dem = demand_signal(name)
        print(f"  demand {name:34s} fail={dem['failure_ratio']} AE={dem['ae_reports']}", file=sys.stderr)
        return {"cfg": d, "name": name, "efo": efo, "dname": dname, "demand": dem}

    with ThreadPoolExecutor(max_workers=8) as ex:
        staged = [s for s in ex.map(_stage, diseases_cfg) if s]
    max_raw = max([s["demand"]["raw_need"] for s in staged] or [1.0]) or 1.0

    # Pass 2: genetics per disease (parallel), weighted by normalized need.
    def _genetics(s: dict):
        override = s["cfg"].get("need_weight")
        need_index = float(override) if override is not None else round(s["demand"]["raw_need"] / max_raw, 3)
        try:
            opps = genetic_targets(s["efo"], s["dname"], need_index)
            for o in opps:  # attach disease-level provenance
                o["sources"]["clinicaltrials"] = ("https://clinicaltrials.gov/search?cond="
                                                  + urllib.parse.quote(s["name"]))
                o["sources"]["fda_faers"] = ("https://api.fda.gov/drug/event.json?search="
                                             "patient.drug.drugindication:%22" + urllib.parse.quote(s["name"]) + "%22")
        except Exception as e:
            # Isolate per-disease failures so one bad OT response can't abort the
            # whole daily refresh (latest.json would otherwise never be rewritten).
            print(f"  ! genetics failed: {s['name']}: {e}", file=sys.stderr)
            opps = []
        grades = {g: sum(1 for o in opps if o["grade"] == g) for g in ("A", "B", "C")}
        print(f"  genetics {s['name']:32s} need={need_index} -> {len(opps)} undrugged "
              f"(A={grades['A']} B={grades['B']})", file=sys.stderr)
        return {
            "name": s["dname"], "query": s["name"], "efo_id": s["efo"],
            "opentargets_disease": f"https://platform.opentargets.org/disease/{s['efo']}",
            "need_index": need_index, "demand": s["demand"],
            "grade_counts": grades, "opportunities": opps,
        }

    with ThreadPoolExecutor(max_workers=8) as ex:
        diseases_out = list(ex.map(_genetics, staged))

    # Cross-disease executive list: best graded opportunities overall.
    flat = [{**o, "disease": d["name"], "disease_query": d["query"]}
            for d in diseases_out for o in d["opportunities"]]
    flat.sort(key=lambda x: ({"A": 0, "B": 1, "C": 2}[x["grade"]], -x["opportunity"]))
    top = flat[:15]

    payload = {
        "product": "Genetic Validation Radar",
        "thesis": "Genetically-validated, undrugged targets in high-unmet-need diseases. "
                  "Genetic evidence is ~85% of the early edge in drug success (Minikel/Nelson 2024); "
                  "momentum signals fail. Ranked by genetic_score x tier_RS x unmet_need.",
        "run_date": today,
        "generated_at": dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat(),
        "data_sources": {
            "genetics_tractability": "Open Targets Platform (platform.opentargets.org)",
            "demand_trials": "ClinicalTrials.gov API v2",
            "demand_adverse_events": "openFDA FAERS",
        },
        "grade_legend": {"A": "Strong Mendelian genetic evidence (RS ~3.5x)",
                         "B": "Strong GWAS/burden or moderate Mendelian (RS ~2.3-3.3x)",
                         "C": "weaker genetic support"},
        "disease_count": len(diseases_out),
        "opportunity_count": len(flat),
        "top_opportunities": top,
        "diseases": diseases_out,
    }
    return payload


def main() -> int:
    DATA.mkdir(parents=True, exist_ok=True)
    print("Genetic Validation Radar — daily run", file=sys.stderr)
    payload = run()
    dated = DATA / f"{payload['run_date']}.json"
    latest = DATA / "latest.json"
    body = json.dumps(payload, indent=2)
    dated.write_text(body)
    # Atomic publish: write to a sibling tmp then os.replace so readers (e.g.
    # /api/latest) never observe a half-written latest.json mid-refresh.
    tmp = DATA / "latest.json.tmp"
    tmp.write_text(body)
    os.replace(tmp, latest)
    print(f"\nWrote {dated.name} + latest.json: {payload['disease_count']} diseases, "
          f"{payload['opportunity_count']} undrugged genetically-validated opportunities.")
    a = sum(d['grade_counts']['A'] for d in payload['diseases'])
    print(f"Grade-A opportunities (Mendelian, strong): {a}")
    if os.environ.get("RADAR_WARM", "1") != "0":
        warm_caches(payload)
    return 0


def warm_caches(payload: dict) -> None:
    """Best-effort, time-boxed pre-warm of the shared DISK cache so the first interactive
    drug/gene search after a daily run hits cache instead of a cold 7.9s fan-out. Populates
    data/cache via server.drug_search/gene_search for watchlisted molecules + the radar's
    strongest genes. Never raises (warming is non-critical)."""
    import time as _t
    deadline = _t.monotonic() + float(os.environ.get("RADAR_WARM_BUDGET", "90"))
    try:
        import server  # lazy: avoids any import cycle at module load
    except Exception as e:
        print(f"  warm: server import skipped: {e}", file=sys.stderr)
        return
    drugs, genes = [], []
    try:
        wl = json.loads((DATA / "watchlist.json").read_text())
        for it in wl:
            if it.get("type") == "molecule" and it.get("title"):
                drugs.append(it["title"])
            elif it.get("gene"):
                genes.append(it["gene"])
    except Exception:
        pass
    # top genes from today's feed (grade-A first) if nothing watchlisted
    for d in payload.get("diseases", []):
        for o in d.get("opportunities", [])[:3]:
            if o.get("symbol"):
                genes.append(o["symbol"])
    seen, warmed = set(), 0
    for kind, items in (("drug", drugs), ("gene", genes)):
        for it in items:
            if _t.monotonic() > deadline:
                print(f"  warm: budget reached after {warmed} items", file=sys.stderr)
                return
            k = (kind, it.lower())
            if k in seen:
                continue
            seen.add(k)
            try:
                (server.drug_search if kind == "drug" else server.gene_search)(it)
                warmed += 1
            except Exception:
                pass
    print(f"  warm: pre-warmed {warmed} item(s) into the disk cache", file=sys.stderr)


if __name__ == "__main__":
    raise SystemExit(main())

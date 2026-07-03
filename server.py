#!/usr/bin/env python3
"""Genetic Validation Radar — interactive web server.

Serves a live dashboard at http://localhost:8788/
  GET  /              → SPA dashboard
  GET  /api/latest    → latest.json feed
  GET  /api/drug?q=X  → ChEMBL molecule → target gene symbols → OT genetic evidence
  GET  /api/status    → refresh job status
  GET  /report        → static report-latest.html
  POST /api/refresh   → trigger radar.py + report.py run in background
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
import re
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

ROOT    = Path(__file__).resolve().parent
DATA    = ROOT / "data"
CACHE   = DATA / "cache"
OT_GQL  = "https://api.platform.opentargets.org/api/v4/graphql"
CHEMBL  = "https://www.ebi.ac.uk/chembl/api/data"
PORT    = int(os.environ.get("RADAR_PORT", "8788"))
PY      = os.environ.get("RADAR_PY", sys.executable)
OPENFDA_KEY = os.environ.get("OPENFDA_API_KEY", "").strip()
CACHE_TTL   = int(os.environ.get("RADAR_CACHE_TTL", "86400"))   # 24h disk cache for OT/ChEMBL
HTTP_RETRIES = 3

# Shared worker pool for fan-out of independent API calls (drug_search, pipeline batch).
_POOL = ThreadPoolExecutor(max_workers=8)


# ── HTTP layer: disk cache (TTL) + retry/backoff + openFDA key ────────────────

_cache_lock = threading.Lock()


def _cache_path(key: str) -> Path:
    return CACHE / (hashlib.sha256(key.encode()).hexdigest()[:32] + ".json")


def _cache_get(key: str):
    p = _cache_path(key)
    try:
        if p.exists() and (time.time() - p.stat().st_mtime) < CACHE_TTL:
            return json.loads(p.read_text())
    except Exception:
        pass
    return None


def _cache_put(key: str, value: dict) -> None:
    try:
        with _cache_lock:
            CACHE.mkdir(parents=True, exist_ok=True)
            _cache_path(key).write_text(json.dumps(value))
    except Exception:
        pass


def _with_fda_key(url: str) -> str:
    if OPENFDA_KEY and "api.fda.gov" in url:
        sep = "&" if "?" in url else "?"
        return f"{url}{sep}api_key={OPENFDA_KEY}"
    return url


def _request(req: urllib.request.Request, timeout: int = 30) -> dict:
    """Fire a request with retry + exponential backoff on 429/5xx/transient errors."""
    last = None
    for attempt in range(HTTP_RETRIES):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8", "ignore"))
        except urllib.error.HTTPError as e:
            last = e
            if e.code in (429, 500, 502, 503, 504) and attempt < HTTP_RETRIES - 1:
                time.sleep(0.5 * (2 ** attempt))
                continue
            raise
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            last = e
            if attempt < HTTP_RETRIES - 1:
                time.sleep(0.5 * (2 ** attempt))
                continue
            raise
    if last:
        raise last
    return {}


def _get_json(url: str, cache: bool = True, timeout: int = 30) -> dict:
    if cache:
        hit = _cache_get("GET:" + url)
        if hit is not None:
            return hit
    req = urllib.request.Request(_with_fda_key(url),
                                 headers={"Accept": "application/json",
                                          "User-Agent": "GeneticRadar/1.0",
                                          "Connection": "close"})
    out = _request(req, timeout=timeout)
    if cache:
        _cache_put("GET:" + url, out)
    return out


def _gql(query: str, variables: dict, cache: bool = True) -> dict:
    key = "GQL:" + hashlib.sha256((query + json.dumps(variables, sort_keys=True)).encode()).hexdigest()
    if cache:
        hit = _cache_get(key)
        if hit is not None:
            return hit
    body = json.dumps({"query": query, "variables": variables}).encode()
    req  = urllib.request.Request(OT_GQL, data=body,
                                  headers={"Content-Type": "application/json",
                                           "User-Agent": "GeneticRadar/1.0",
                                           "Connection": "close"})
    out = _request(req, timeout=30)
    if cache and "errors" not in out:
        _cache_put(key, out)
    return out


# ── Drug search (ChEMBL → Open Targets) ──────────────────────────────────────

_GENE_LOOKUP_Q = """
query($sym: String!) {
  search(queryString: $sym, entityNames: ["target"], page: {index: 0, size: 5}) {
    hits { id name object { __typename ... on Target { approvedSymbol symbolSynonyms { label } } } }
  }
}"""

_GENE_DISEASES_Q = """
query($id: String!, $size: Int!) {
  target(ensemblId: $id) {
    approvedSymbol approvedName
    associatedDiseases(page: {index: 0, size: $size}) {
      rows {
        score
        datatypeScores { id score }
        datasourceScores { id score }
        disease { id name therapeuticAreas { id name } }
      }
    }
  }
}"""

# Genetic tiering (mirrors radar.py; Minikel/Nelson 2024 relative-success).
_MENDELIAN = {"eva", "clingen", "gene2phenotype", "orphanet", "genomics_england",
              "uniprot_variants", "uniprot_literature"}
_BURDEN = {"gene_burden"}
_GWAS = {"ot_genetics_portal", "gwas_credible_sets"}
_TIER_RS = {"Mendelian": 3.5, "burden": 3.3, "GWAS": 2.3, "weak": 1.5}

# Human labels for Open Targets genetic datasources (for the per-opportunity deep-dive).
_DS_LABELS = {
    "eva": "ClinVar / EVA (curated clinical variants)",
    "eva_somatic": "ClinVar somatic",
    "clingen": "ClinGen (gene–disease validity)",
    "gene2phenotype": "Gene2Phenotype",
    "orphanet": "Orphanet (rare disease)",
    "genomics_england": "Genomics England PanelApp",
    "uniprot_variants": "UniProt variants",
    "uniprot_literature": "UniProt literature",
    "gene_burden": "Gene burden (rare-variant collapsing)",
    "ot_genetics_portal": "OT Genetics portal (GWAS/L2G)",
    "gwas_credible_sets": "GWAS credible sets",
    "intogen": "IntOGen (cancer driver genes)",
    "cancer_gene_census": "COSMIC Cancer Gene Census",
    "cancer_biomarkers": "Cancer Biomarkers (clinical)",
}


def _ds_tier(sid: str) -> str:
    return ("Mendelian" if sid in _MENDELIAN else "burden" if sid in _BURDEN
            else "GWAS" if sid in _GWAS else "other")
# A genetic datasource must contribute at least this score before it can set the tier.
# Prevents a near-zero eva/orphanet contribution from mislabeling a GWAS gene as Mendelian.
TIER_MIN_DS_SCORE = 0.10

# Therapeutic-area / disease umbrellas that are not actionable BD indications.
_JUNK_TAS = {"injury, poisoning or other complication", "measurement",
             "biological_process", "phenotype", "general symptom"}
_JUNK_NAMES = {"adverse effect", "disease", "cancer", "neoplasm", "carcinoma",
               "measurement", "body mass index", "death",
               # GWAS pleiotropy noise that leaks onto Mendelian genes (grade-C),
               # embarrassing for a BD reader (e.g. tofersen/SOD1 surfacing these):
               "tonsillitis", "placental abruption", "skull disorder",
               "androgenetic alopecia", "male pattern baldness",
               "balding measurement", "hair loss"}
_GEN_MIN = 0.30  # BD relevance floor for expansion candidates

# Curated canonical efficacy targets for well-known polypharmacology drugs where
# ChEMBL v34's mechanism coverage/ordering does NOT surface the gene a BD reader
# expects as "primary" (e.g. ozanimod's efficacy target is S1PR1, but ChEMBL
# only curates an S1PR5 modulator row). Keyed by parent INN (upper). Deterministic,
# additive override applied ONLY when the curated gene is absent from the
# mechanism-derived targets — never overrides a target ChEMBL actually lists.
_CANONICAL_PRIMARY = {
    "OZANIMOD": "S1PR1",
}

# Synthetic-lethality / "biology already exploited" tags (GAP D): targets that
# are formally "undrugged" as a protein but whose disease biology is already
# addressed clinically by an approved drug class acting on the same pathway.
# Keyed by gene symbol (upper). Deterministic, curated, additive.
_EXPLOITED_BIOLOGY = {
    "BRCA1": "PARP inhibitors (e.g. olaparib) already exploit this synthetic-lethality biology clinically",
    "BRCA2": "PARP inhibitors (e.g. olaparib) already exploit this synthetic-lethality biology clinically",
    "ATM":   "PARP / ATR inhibitors already exploit this DNA-damage-response biology clinically",
    "PALB2": "PARP inhibitors already exploit this homologous-recombination biology clinically",
}


def _tier_of(datasource_scores: list) -> str:
    best = "weak"
    for s in datasource_scores or []:
        if s.get("score", 0) < TIER_MIN_DS_SCORE:
            continue  # ignore spuriously-attached near-zero datasource contributions
        sid = s.get("id")
        t = ("Mendelian" if sid in _MENDELIAN else "burden" if sid in _BURDEN
             else "GWAS" if sid in _GWAS else None)
        if t and _TIER_RS[t] > _TIER_RS[best]:
            best = t
    return best


# ── L2G causal-gene gate (GWAS tier) ──────────────────────────────────────────
# Open Targets exposes the Locus-to-Gene (L2G) causal-gene confidence as the
# `gwas_credible_sets` datasource score (aggregated from the max L2G posterior over fine-mapped
# credible sets). Validated on the TOP/HINT benchmark (2026): a GWAS association whose causal-gene
# confidence is LOW (weak L2G) predicts trial success WORSE than having no genetic evidence at all
# — only high-L2G (confident causal-gene) assignments beat baseline. So we GATE the GWAS germline
# tier: a GWAS-driven grade is only credited when L2G ≥ the threshold; weak-L2G GWAS associations
# are dropped as pleiotropy/wrong-gene noise (this removes junk like SOD1→male-pattern-baldness).
# Mendelian/burden grades are unaffected — they don't rest on locus-to-gene inference.
_L2G_DS = {"gwas_credible_sets", "ot_genetics_portal"}
_L2G_GATE = 0.50
# L2G-POSITIVE: a CONFIDENT causal-gene GWAS hit (high L2G) is credited a germline B even when the
# aggregate genetic_association score is below the GWAS-B threshold — causal-gene confidence is the
# signal Minikel shows matters, and our aggregate can under-score a clean single-locus assignment.
_L2G_STRONG = 0.70
_L2G_POSITIVE = True     # toggled off only in validation to isolate the feature's contribution


def _l2g_of(datasource_scores: list) -> float:
    """L2G causal-gene confidence for a target-disease row (max over the GWAS credible-set /
    genetics-portal datasource scores)."""
    return max((s.get("score", 0.0) for s in datasource_scores or []
                if s.get("id") in _L2G_DS), default=0.0)


def _grade_of(tier: str, gen: float) -> str:
    if tier == "Mendelian" and gen >= 0.70:
        return "A"
    if (tier == "Mendelian" and gen >= 0.40) or (tier in ("GWAS", "burden") and gen >= 0.70):
        return "B"
    return "C"


# ── Somatic (oncology-driver) axis ────────────────────────────────────────────
# Parallel to the germline genetic tier. Open Targets exposes cancer-driver evidence
# under the `somatic_mutation` datatype via intogen / cancer_gene_census (authoritative
# driver catalogs) plus eva_somatic / cancer_biomarkers (supporting). These score ~0 on
# `genetic_association`, so the germline grader (_GEN_MIN floor) drops them and oncology
# drivers read weak. Somatic grades are prefixed 'S-' and kept on a SEPARATE axis so they
# never mix with the germline A/B/C (Minikel/Nelson relative-success) signal — a somatic
# driver is real target validation for an oncology program, but it is NOT the germline
# human-genetics edge and must not be counted as such.
_SOMATIC_DRIVER_DS = {"intogen", "cancer_gene_census"}
_SOMATIC_SUPPORT_DS = {"eva_somatic", "cancer_biomarkers"}
_SOMATIC_DS = _SOMATIC_DRIVER_DS | _SOMATIC_SUPPORT_DS
_SOMATIC_MIN = 0.30  # BD relevance floor on the somatic axis (mirrors _GEN_MIN)


def _somatic_of(datatype_scores: list, datasource_scores: list) -> tuple:
    """(somatic_score, has_driver_catalog) from an OT association row's scores."""
    som = next((s["score"] for s in datatype_scores or []
                if s.get("id") == "somatic_mutation"), 0.0)
    has_driver = any(s.get("id") in _SOMATIC_DRIVER_DS and s.get("score", 0) >= TIER_MIN_DS_SCORE
                     for s in datasource_scores or [])
    return som, has_driver


def _somatic_grade_of(som: float, has_driver: bool) -> str | None:
    """Somatic-axis grade (S-A strongest). S-A requires an authoritative driver catalog
    (IntOGen / Cancer Gene Census); returns None below the relevance floor."""
    if som >= 0.70 and has_driver:
        return "S-A"
    if som >= 0.45:
        return "S-B"
    if som >= _SOMATIC_MIN:
        return "S-C"
    return None


# Unified "target-validation conviction" combining the germline (A/B/C) and somatic
# (S-A/S-B/S-C) axes into one BD-facing tier. Germline outranks somatic at the same level
# because the germline human-genetics signal is the Minikel/Nelson approval-probability edge;
# the axis is always reported so a reader knows which mechanism drives the conviction.
_CONVICTION_ORD = {"A": 6, "S-A": 5, "B": 4, "S-B": 3, "C": 2, "S-C": 1}


def genetic_conviction(germline_grade: str = None, somatic_grade: str = None) -> dict:
    """{label HIGH/MODERATE/LOW/NONE, tier 0-6, axis germline|somatic|None, grade} from the
    strongest of the two axes."""
    cands = [g for g in (germline_grade, somatic_grade) if g in _CONVICTION_ORD]
    if not cands:
        return {"label": "NONE", "tier": 0, "axis": None, "grade": None}
    top = max(cands, key=lambda g: _CONVICTION_ORD[g])
    axis = "germline" if top in ("A", "B", "C") else "somatic"
    label = ("HIGH" if top in ("A", "S-A") else
             "MODERATE" if top in ("B", "S-B") else "LOW")
    return {"label": label, "tier": _CONVICTION_ORD[top], "axis": axis, "grade": top}


# Curated common gene aliases that are NOT the approvedSymbol but are unambiguous
# (input symbol -> approvedSymbol it should resolve to). Kept tiny and deliberate;
# OT's own synonym list is too collision-prone to trust for exact resolution.
_GENE_ALIASES = {
    "MYCN": "MYCN", "P53": "TP53", "HER2": "ERBB2", "PD1": "PDCD1",
    "PDL1": "CD274", "C-MYC": "MYC",
}


def _norm_disease(s: str) -> str:
    """Normalize a disease string for robust on-label substring matching.

    OT disease names and FDA label wording diverge by punctuation, possessive
    's, and trailing numeric/qualifier suffixes ("Alzheimer disease" vs
    "alzheimer's disease"; "amyloidosis, hereditary systemic 1" vs the label's
    "hereditary transthyretin-mediated amyloidosis"; "spinal muscular atrophy,
    type II" vs "spinal muscular atrophy"). Lowercase, strip possessive 's and
    apostrophes, drop trailing ", type ...", ", hereditary ...", trailing digits,
    and collapse whitespace so a stem comparison is punctuation-insensitive.
    """
    n = (s or "").lower()
    n = n.replace("’", "'").replace("‘", "'")          # curly -> straight apostrophe
    n = re.sub(r"'s\b", "", n)                                   # possessive 's (alzheimer's)
    n = n.replace("'", "")
    n = re.sub(r",?\s*(type|stage|subtype|class)\b.*$", "", n)   # drop "type II" / ", type II"
    n = re.sub(r",\s*hereditary.*$", "", n)                      # ", hereditary systemic 1"
    n = re.sub(r"[\-,/]", " ", n)
    n = re.sub(r"\b\d+\b", " ", n)                               # trailing numeric qualifiers
    n = re.sub(r"\s+", " ", n).strip()
    return n


def _resolve_gene_detail(symbol: str) -> dict:
    """Resolve a gene token to an Ensembl id with an EXACT-match guard.

    Open Targets' search endpoint is fuzzy: 'CELL' -> CEL, 'CAN' -> NUP214,
    'THE' -> THEMIS, 'T' -> TBXT. Blindly trusting hits[0] silently answers the
    WRONG gene and violates the "never confidently wrong" constraint. We accept a
    hit ONLY when its approvedSymbol (or a curated synonym) equals the input
    (case-insensitive). Otherwise return the closest hit as an APPROXIMATE flag so
    callers can surface "did not resolve to an exact gene symbol (closest: X)".

    Returns {"ensembl": id|None, "exact": bool, "closest_symbol": str|None}.
    """
    tok = (symbol or "").strip()
    hits = (_gql(_GENE_LOOKUP_Q, {"sym": tok})
            .get("data", {}).get("search", {}).get("hits", []))
    up = tok.upper()
    # Exact-match threshold: accept ONLY when the resolved target's approvedSymbol
    # equals the input (case-insensitive), or the input is a curated alias for it.
    # We deliberately do NOT trust OT's symbolSynonyms here — that list is far too
    # permissive (it maps the dictionary word 'CELL' onto CEL, 'CAN' onto NUP214,
    # 'T' onto TBXT), which is exactly the silent-wrong-answer failure mode.
    alias_target = _GENE_ALIASES.get(up)
    closest_id = closest_sym = None
    for h in hits:
        obj = h.get("object") or {}
        if obj.get("__typename") != "Target":
            continue
        approved = (obj.get("approvedSymbol") or "").upper()
        if closest_id is None:                     # remember the top target hit
            closest_id, closest_sym = h.get("id"), obj.get("approvedSymbol") or h.get("name")
        if approved == up or (alias_target and approved == alias_target):
            return {"ensembl": h.get("id"), "exact": True,
                    "closest_symbol": obj.get("approvedSymbol") or h.get("name")}
    return {"ensembl": None, "exact": False, "closest_symbol": closest_sym}


def _resolve_gene(symbol: str) -> str | None:
    """Backward-compatible exact-only resolver (returns id only on exact match)."""
    d = _resolve_gene_detail(symbol)
    return d["ensembl"] if d["exact"] else None


_DISEASE_LOOKUP_Q = """
query($q: String!) {
  search(queryString: $q, entityNames: ["disease"], page: {index: 0, size: 3}) {
    hits { id name object { __typename } }
  }
}"""


def _resolve_disease(name: str) -> tuple:
    """Disease name → (efo_id, disease_name) via OT search; first Disease hit. Best-effort."""
    try:
        hits = (_gql(_DISEASE_LOOKUP_Q, {"q": (name or "").strip()})
                .get("data", {}).get("search", {}).get("hits", []))
    except Exception:
        return None, None
    for h in hits:
        if (h.get("object") or {}).get("__typename") == "Disease":
            return h.get("id"), h.get("name")
    return None, None


def _disease_to_gene(indication: str) -> tuple:
    """Coverage fallback: indication text → the disease's top genetically/somatically
    associated target gene symbol (whichever axis is stronger). Replaces the frozen
    disease→gene map with a live Open Targets lookup so monogenic indications missing from
    the curated map (Friedreich→FXN, α1-antitrypsin→SERPINA1, …) still resolve. Returns
    (gene_symbol, efo_id) or (None, None). For monogenic disease the top genetic target IS
    the causal gene; for complex disease it is a genetic proxy (flagged by the caller)."""
    for cand in ([c.strip() for c in (indication or "").split(",") if c.strip()] or [indication]):
        efo, _ = _resolve_disease(cand)
        if not efo:
            continue
        try:
            dd = _gql(_DISEASE_TARGETS_Q, {"efo": efo, "n": 60})
        except Exception:
            continue
        rows = (((dd.get("data") or {}).get("disease") or {})
                .get("associatedTargets", {}) or {}).get("rows", [])
        best_sym, best_score = None, 0.0
        for r in rows:
            dt = {s["id"]: s["score"] for s in r.get("datatypeScores", [])}
            sc = max(dt.get("genetic_association", 0.0), dt.get("somatic_mutation", 0.0))
            if sc > best_score:
                best_score, best_sym = sc, (r.get("target") or {}).get("approvedSymbol")
        if best_sym and best_score >= _GEN_MIN:
            return best_sym, efo
    return None, None


def _is_junk_disease(name: str, tas: list) -> bool:
    n = (name or "").strip().lower()
    if n in _JUNK_NAMES:
        return True
    ta_names = {a.get("name", "").lower() for a in tas or []}
    if ta_names and ta_names <= _JUNK_TAS:   # ALL therapeutic areas are junk umbrellas
        return True
    if not tas:                              # phenotype/measurement with no real TA
        return True
    return False


def _gene_disease_opps(ensg: str, label: str = "") -> list[dict]:
    """Return graded, BD-filtered genetic expansion candidates for an Ensembl gene.

    Tiers each disease (Mendelian/burden/GWAS) from datasourceScores, grades A/B/C,
    drops umbrella/phenotype noise (e.g. "adverse effect") and sub-threshold scores.
    """
    res  = _gql(_GENE_DISEASES_Q, {"id": ensg, "size": 40})
    tdata = res.get("data", {}).get("target", {})
    sym  = tdata.get("approvedSymbol") or label or ensg
    rows = tdata.get("associatedDiseases", {}).get("rows", [])
    out  = []
    for r in rows:
        gen = next((s["score"] for s in r.get("datatypeScores", [])
                    if s["id"] == "genetic_association"), 0.0)
        som, has_driver = _somatic_of(r.get("datatypeScores"), r.get("datasourceScores"))
        som_grade = _somatic_grade_of(som, has_driver)
        tier  = _tier_of(r.get("datasourceScores"))
        l2g = _l2g_of(r.get("datasourceScores"))
        # L2G causal-gene gate: a GWAS-driven germline signal with low L2G is worse than no
        # evidence (TOP/HINT-validated) → do not let it count as germline. Mendelian/burden pass.
        germline_ok = gen >= _GEN_MIN and not (tier == "GWAS" and l2g < _L2G_GATE)
        # Keep a row if it clears EITHER the (gated) germline floor or the somatic floor.
        if not germline_ok and som_grade is None:
            continue
        dis = r.get("disease", {})
        tas = dis.get("therapeuticAreas", [])
        if _is_junk_disease(dis.get("name", ""), tas):
            continue
        grade = _grade_of(tier, gen)
        # L2G-positive: upgrade a gate-passing GWAS-C to B when L2G is strong (confident causal gene).
        if _L2G_POSITIVE and germline_ok and tier == "GWAS" and grade == "C" and l2g >= _L2G_STRONG:
            grade = "B"
        # Axis: germline (genetic_association drives, L2G-gated), somatic-driver, or both.
        if germline_ok and som_grade:
            axis = "both"
        elif germline_ok:
            axis = "germline"
        else:
            # Pure somatic-driver row: present the somatic grade/tier/score as primary so it
            # no longer reads as a weak germline 'C'. Germline consumers key off grade in
            # {A,B,C}, which 'S-*' never matches, so this cannot spoof the Mendelian path.
            axis = "somatic"
            grade = som_grade
            tier = "Somatic-driver" if has_driver else "Somatic"
            gen = som
        n_sources = sum(1 for s in r.get("datasourceScores", []) if s.get("score", 0) > 0)
        ta_disp = next((a["name"] for a in tas if a.get("name", "").lower() not in _JUNK_TAS),
                       tas[0]["name"] if tas else "")
        opp = {
            "symbol":        sym,
            "ensembl_id":    ensg,
            "disease_id":    dis.get("id", ""),
            "disease_name":  dis.get("name", ""),
            "therapeutic_area": ta_disp,
            "genetic_score": round(gen, 3),
            "genetic_tier":  tier,
            "grade":         grade,
            "axis":          axis,
            "somatic_score": round(som, 3),
            "somatic_grade": som_grade,
            "l2g_score":     round(l2g, 3),
            "evidence_count": n_sources,
            "total_score":   round(r.get("score", 0), 3),
            "ot_evidence":   f"https://platform.opentargets.org/evidence/{ensg}/{dis.get('id','')}",
            # GAP A: weakest-tier rows (germline grade-C or somatic S-C) are the source of
            # pleiotropy/low-confidence noise; flag them so the SPA can collapse them behind
            # a toggle (nothing dropped) while stronger grades stay prominent.
            "weak":          (grade in ("C", "S-C")),
        }
        # GAP D: distinguish "target undrugged" from "biology already exploited"
        # for curated synthetic-lethality genes (e.g. BRCA1 -> PARP inhibitors).
        _exploited = _EXPLOITED_BIOLOGY.get((sym or "").strip().upper())
        if _exploited:
            opp["exploited_biology"] = _exploited
        out.append(opp)
    return out


def _fda_generic_name(brand: str) -> str | None:
    """Resolve brand name → generic name via openFDA drug label search."""
    enc = urllib.parse.quote(f'openfda.brand_name:"{brand}"')
    try:
        data = _get_json(f"https://api.fda.gov/drug/label.json?search={enc}&limit=1")
        results = data.get("results", [])
        if results:
            generics = results[0].get("openfda", {}).get("generic_name", [])
            if generics:
                return generics[0].split(" ")[0].lower()  # first word of generic
    except Exception:
        pass
    return None


def _originator(results: list) -> dict | None:
    """Pick the developer/originator from openFDA label results (deterministic).

    FDA application types disambiguate developer vs generic copier:
      NDA / BLA = innovator (the developer)   ANDA = generic copy.
    Prefer NDA/BLA over ANDA; among innovators prefer the EARLIEST application
    number (the original approval = originator, e.g. Gleevec/Novartis over a
    later reformulation). manufacturer_name on that label is the developer.
    """
    cands = []
    for r in results:
        of   = r.get("openfda", {})
        app  = (of.get("application_number") or [""])[0]
        mfr  = (of.get("manufacturer_name") or [""])[0]
        if not (app or mfr):
            continue
        typ  = app[:3].upper()
        prio = 0 if typ in ("NDA", "BLA") else 1   # innovator first
        try:
            num = int("".join(ch for ch in app if ch.isdigit()) or "999999999")
        except ValueError:
            num = 999999999
        ind = (r.get("indications_and_usage") or [""])[0]
        # Confidence in "this company = the developer": high only for an innovator
        # (NDA/BLA) label; an ANDA-only match is a generic filer, so on obscure or
        # recently-transacted assets the true originator may simply be absent from openFDA.
        confidence = "high" if typ in ("NDA", "BLA") else "low"
        cands.append((prio, num, {
            "company": mfr,
            "brands":  sorted(set(of.get("brand_name", [])))[:4],
            "route":   (of.get("route") or [""])[0],
            "app_type": typ or "—",
            "confidence": confidence,
            "indication": " ".join(ind.split())[:2000] if ind else "",
        }))
    if not cands:
        return None
    cands.sort(key=lambda x: (x[0], x[1]))
    return cands[0][2]


_FDA_EMPTY = {"company": "", "brands": [], "route": "", "app_type": "—",
              "confidence": "none", "indication": ""}


def _nice_co(s: str) -> str:
    """Tidy an UPPERCASE Drugs@FDA sponsor/brand for display."""
    s = " ".join((s or "").split())
    if s.isupper():
        s = s.title().replace(" And ", " and ").replace("Llc", "LLC").replace("Inc", "Inc")
    return s


def _drugsfda_originator(term: str) -> dict | None:
    """Authoritative originator from the Drugs@FDA application database: the sponsor on
    the EARLIEST NDA/BLA for an active ingredient (e.g. atorvastatin -> Upjohn/Lipitor,
    not a Prasco authorized-generic; mavacamten -> Bristol/Camzyos post-acquisition).
    More reliable than label manufacturer_name, which surfaces repackagers/generics."""
    if not term:
        return None
    try:
        enc = urllib.parse.quote(f'products.active_ingredients.name:"{term.upper()}"')
        data = _get_json(f"https://api.fda.gov/drug/drugsfda.json?search={enc}&limit=100")
    except Exception:
        return None
    cands = []
    for r in data.get("results", []):
        app = r.get("application_number", "")
        typ = app[:3].upper()
        if typ not in ("NDA", "BLA"):
            continue
        try:
            num = int("".join(c for c in app if c.isdigit()) or "999999999")
        except ValueError:
            num = 999999999
        brands = sorted({p.get("brand_name", "") for p in r.get("products", []) if p.get("brand_name")})
        cands.append((num, r.get("sponsor_name", ""), brands[:4], typ))
    if not cands:
        return None
    cands.sort(key=lambda x: x[0])
    _, sponsor, brands, typ = cands[0]
    return {"company": _nice_co(sponsor), "brands": [_nice_co(b) for b in brands],
            "app_type": typ, "confidence": "high"}


def _fda_company(name: str, generic: str | None) -> dict:
    """Developer/originator + brands + approved-use for a drug.

    Company/brand/type come from Drugs@FDA (authoritative sponsor on the earliest
    NDA/BLA); approved-use text (and a fallback company) come from the drug label.
    """
    # Approved-use / route (and a label-based fallback company) from drug labels.
    tried: list[str] = []
    acc: list = []
    for q in (f'openfda.brand_name:"{name}"',
              f'openfda.generic_name:"{generic}"' if generic else "",
              f'openfda.generic_name:"{name}"'):
        if not q or q in tried:
            continue
        tried.append(q)
        try:
            enc  = urllib.parse.quote(q)
            data = _get_json(f"https://api.fda.gov/drug/label.json?search={enc}&limit=25")
            acc.extend(data.get("results", []))
        except Exception:
            pass
    out = _originator(acc) or dict(_FDA_EMPTY)
    label_co = out.get("company", "")

    # Authoritative originator (overrides the label-derived company/brand/type).
    orig = _drugsfda_originator(generic) or _drugsfda_originator(name)
    if orig and orig.get("company"):
        oc = orig["company"]
        # If the label names the same firm, keep its nicer/fuller casing
        # (e.g. Drugs@FDA "BRISTOL" → label "Bristol-Myers Squibb Company").
        if (label_co and oc and label_co.split()[0].lower() == oc.split()[0].lower()
                and len(label_co) >= len(oc)):
            oc = label_co
        out["company"]  = oc
        if orig["brands"]:
            out["brands"] = orig["brands"]
        out["app_type"]   = orig["app_type"]
        out["confidence"] = "high"
    return out


def _phase_label(max_phase) -> str:
    """Human label for ChEMBL max_phase (4 = approved)."""
    try:
        p = float(max_phase)
    except (TypeError, ValueError):
        return ""
    if p < 0:                       # ChEMBL v34: max_phase = -1 denotes WITHDRAWN
        return "Withdrawn"
    return {4.0: "Approved", 3.0: "Phase 3", 2.0: "Phase 2",
            1.0: "Phase 1", 0.5: "Early Phase"}.get(p, f"Phase {p:g}" if p > 0 else "Preclinical")


def _chembl_find(name: str) -> list:
    """Search ChEMBL for a molecule by name. Returns molecules list (may be empty)."""
    enc_upper = urllib.parse.quote(name.upper())
    enc       = urllib.parse.quote(name)
    for url in [
        f"{CHEMBL}/molecule?pref_name__iexact={enc_upper}&format=json&limit=1",
        f"{CHEMBL}/molecule?pref_name__icontains={enc}&format=json&limit=10",
        # molecule_synonym (not synonym) is the correct ChEMBL REST field name
        f"{CHEMBL}/molecule?molecule_synonyms__molecule_synonym__icontains={enc}&format=json&limit=10",
    ]:
        try:
            mols = _get_json(url).get("molecules", [])
            if mols:
                return mols
        except Exception:
            pass  # skip failed variants (e.g. 400 on unsupported filter)
    return []


def _best_match(mols: list, query: str) -> dict:
    """Deterministically pick the most relevant molecule from ChEMBL matches.

    Prefer (1) exact pref_name match, then (2) highest max_phase (approved > earlier),
    then (3) shortest pref_name (the base drug, not a combo/derivative label).
    """
    q = query.strip().upper()
    def key(m: dict):
        pn = (m.get("pref_name") or "").upper()
        exact = 0 if pn == q else 1
        phase = m.get("max_phase")
        phase = float(phase) if phase is not None else -1.0
        return (exact, -phase, len(pn))
    return sorted(mols, key=key)[0]


def _canonical_parent(mol: dict) -> dict:
    """Resolve a ChEMBL molecule to its parent active moiety (deterministic).

    ChEMBL maps every salt / hydrate / ester / stereo-form to a parent_chembl_id
    via molecule_hierarchy. The parent is the active moiety we want for target /
    genetics mapping (e.g. TREPROSTINIL SODIUM -> TREPROSTINIL). Returns the
    parent molecule dict, or the input unchanged if it is already the parent or
    the hierarchy is absent / unresolvable.
    """
    hier      = mol.get("molecule_hierarchy") or {}
    own_id    = mol.get("molecule_chembl_id")
    parent_id = hier.get("parent_chembl_id")
    if not parent_id or parent_id == own_id:
        return mol
    try:
        p = _get_json(f"{CHEMBL}/molecule/{parent_id}?format=json")
        if p.get("molecule_chembl_id"):
            return p
    except Exception:
        pass
    return mol


def _chembl_mechanisms(chembl_id: str) -> list:
    """Fetch mechanism-of-action rows for a ChEMBL molecule (empty on error)."""
    try:
        return (_get_json(f"{CHEMBL}/mechanism?molecule_chembl_id={chembl_id}"
                          "&format=json&limit=50").get("mechanisms", []))
    except Exception:
        return []


def _mechanisms_from_salt_forms(parent_id: str, exclude: set) -> list:
    """Pull MoA rows from salt/child forms when the parent moiety has none.

    ChEMBL often curates mechanism-of-action on the SALT form (e.g. IMATINIB
    MESYLATE CHEMBL1642) rather than the parent active moiety (IMATINIB
    CHEMBL941, 0 mechanisms). This finds child molecules sharing the parent and
    returns the first non-empty mechanism set. Capped at 5 forms to bound calls.
    """
    try:
        mols = (_get_json(f"{CHEMBL}/molecule?molecule_hierarchy__parent_chembl_id="
                          f"{parent_id}&format=json&limit=20").get("molecules", []))
    except Exception:
        return []
    checked = 0
    for m in mols:
        cid = m.get("molecule_chembl_id")
        if not cid or cid in exclude:
            continue
        mechs = _chembl_mechanisms(cid)
        if mechs:
            return mechs
        checked += 1
        if checked >= 5:
            break
    return []


def _bd_verdict(drug: str, gene: str, pipeline: dict, opps: list, developer: str = "",
                withdrawn: bool = False) -> dict:
    """Deterministic BD read: combine target druggability + genetic-expansion strength.

    Returns {tag, color, headline, rationale, recommendation, action} — the one-glance
    "so what" plus an explicit next action for a BD analyst.
    """
    # Only genuinely-NEW indications count toward the "expansion beyond label"
    # claim — a drug's own approved indication must never lead the verdict.
    new_opps  = [o for o in opps if not o.get("on_label")]
    on_label_opps = [o for o in opps if o.get("on_label")]
    n         = len(new_opps)
    grades    = {o["grade"] for o in new_opps}
    best      = next((o for o in new_opps if o["grade"] == "A"),
                     next((o for o in new_opps if o["grade"] == "B"), new_opps[0] if new_opps else None))
    druggable = pipeline.get("drugs_count", 0) > 0
    has_tgt   = pipeline.get("has_target")
    lead      = best["disease_name"] if best else "the lead indication"
    owner     = developer or pipeline.get("company", "")
    # The headline/recommendation gene must be the gene of the LEAD candidate
    # itself (best['symbol']) — not the molecule's first/primary target, which
    # may rank below another target for the lead disease (e.g. imatinib: KIT
    # drives cutaneous mastocytosis, not the primary ABL1). The `pipeline`
    # target context stays on the primary target as-is.
    lead_gene = (best.get("symbol") if best else None) or gene

    if druggable:
        tctx = (f"clinically-validated target — {pipeline['drugs_count']} drug(s) with a known "
                f"mechanism, most advanced {pipeline.get('phase_label','')}"
                + (f" ({pipeline['company']})" if pipeline.get("company") else ""))
    elif has_tgt:
        tctx = "druggable target with no approved-MoA drug in ChEMBL — competitively open"
    else:
        tctx = "no small-molecule target record in ChEMBL (e.g. biologic / nucleic-acid target)"

    def _cand(o):
        return (f"{o['disease_name']} (grade {o['grade']}, {o['genetic_tier']}, "
                f"score {o['genetic_score']:.2f})") if o else "—"

    if "A" in grades:
        tag, color, action = "HIGH-INTEREST", "#1d7f50", "Prioritise diligence"
        head = f"Strong human-genetic expansion signal for {lead_gene} beyond {drug}'s label."
        why  = (f"Top candidate: {_cand(best)}. Target is a {tctx}. Mendelian-grade evidence is the "
                f"single strongest early predictor of approval (Minikel/Nelson 2024) — prioritise diligence.")
        rec  = (f"Commission a {lead_gene} × {lead} diligence pack (tractability, competitive trials, IP)"
                + (f"; scope an approach to {owner}" if owner else "")
                + ". Add to watchlist and track.")
    elif "B" in grades:
        tag, color, action = "WORTH A LOOK", "#2563eb", "Validate then decide"
        head = f"Moderate genetic expansion signal for {lead_gene}."
        why  = (f"Top candidate: {_cand(best)}. Target is a {tctx}. Credible but not Mendelian-grade — "
                f"validate the lead indication's genetics before committing.")
        rec  = (f"Add to watchlist. Validate the {lead} genetics (replication, effect direction) "
                f"before any outreach; revisit if a Mendelian line emerges.")
    elif druggable and n:
        tag, color, action = "PHARMACOLOGY-LED", "#a36500", "Monitor only"
        head = f"{lead_gene} is a proven drug target, but genetic support for NEW indications is limited."
        why  = (f"All {n} expansion candidate(s) are GWAS-grade / modest (best {best['genetic_score']:.2f} "
                f"in {best['disease_name']}). Target is a {tctx}. Any expansion thesis here is "
                f"pharmacology-driven, not genetics-validated — lower confidence on the genetics edge.")
        rec  = (f"No genetics-led expansion case. Pursue only on a strong pharmacology / clinical fit; "
                f"otherwise monitor. Watchlist if a clinical readout could change the picture.")
    elif not druggable and n:
        tag, color, action = "FRONTIER", "#7c3aed", "Early science first"
        head = f"Undrugged target with genetic signal — higher risk / higher reward."
        why  = f"Top candidate: {_cand(best)}. {tctx.capitalize()}."
        rec  = (f"Run early scientific diligence on {lead_gene} (tractability, tool compounds, modality fit) "
                f"before any BD move. Watchlist as a frontier bet.")
    else:
        tag, color, action = "LIMITED SIGNAL", "#8a93a3", "Pass"
        head = f"No credible genetic expansion indications for {lead_gene} past the noise floor."
        why  = (f"Target is a {tctx}. No disease clears the BD relevance bar "
                f"(genetic score ≥ {_GEN_MIN:.2f}, real therapeutic area). Value, if any, is in the "
                f"approved pharmacology — not a genetics-led expansion story.")
        rec  = "Pass on a genetics-led thesis. No watchlist action unless the pharmacology itself is of interest."
    # If the drug's OWN approved indication carries a strong (grade-A) genetic
    # association, say so explicitly — the genetics CONFIRM the label; the
    # candidates above are genuinely-NEW expansion, not the existing indication.
    _ol_best = next((o for o in on_label_opps if o["grade"] == "A"), None)
    if _ol_best:
        why += (f" (Genetics also CONFIRM {drug}'s approved indication "
                f"{_ol_best['disease_name']} — that row is on-label, not a new expansion.)")
    # Honesty about thin corroboration is a feature: flag a lead resting on a
    # single genetic datasource regardless of grade.
    if best and best.get("evidence_count", 0) <= 1:
        why += (" Caveat: the lead candidate rests on a single genetic datasource — "
                "corroborate before acting.")
    # Honest scoping for polypharmacological molecules: disclose that the drug
    # acts on multiple targets and name which target the lead candidate is on,
    # so a reader does not assume a single-target thesis.
    _genes = [g for g in dict.fromkeys(o.get("symbol") for o in opps) if g]
    if len(_genes) > 1:
        why += (f" (Note: {drug} acts on {len(_genes)} targets — {', '.join(_genes)}; "
                f"the lead candidate above is on {lead_gene}.)")
    # Safety withdrawal is disqualifying context for a "prioritise diligence"
    # call: a molecule pulled from the market for safety cannot carry an
    # unqualified HIGH-INTEREST. Cap the tag and force the liability into the
    # headline/rationale so the recommendation is honest.
    if withdrawn:
        why = (f"NOTE: {drug} was WITHDRAWN from market (safety) — any expansion thesis must "
               f"clear that liability first. " + why)
        rec = (f"Caution: {drug} is market-withdrawn (safety). " + rec)
        if tag == "HIGH-INTEREST":
            tag, color, action = "WORTH A LOOK · WITHDRAWN", "#a36500", "Clear the safety liability first"
            head = f"Genetic expansion signal for {lead_gene}, but {drug} was withdrawn for safety."
    return {"tag": tag, "color": color, "headline": head, "rationale": why,
            "recommendation": rec, "action": action, "target_context": tctx}


_drug_cache: dict = {}
_drug_cache_lock = threading.Lock()
_DRUG_TTL = 3600  # 1h in-memory cache for full drug_search payloads
_CACHE_CAP = 256  # bound in-memory caches (FIFO eviction) so a long session can't grow unbounded


def _cap_cache(d: dict) -> None:
    """Evict oldest entries (insertion order) when an in-memory cache exceeds the cap."""
    while len(d) > _CACHE_CAP:
        d.pop(next(iter(d)))


def drug_search(name: str) -> dict:
    ck = (name or "").strip().lower()
    # 1. In-memory (fast, 1h) — hot path within a running process.
    with _drug_cache_lock:
        hit = _drug_cache.get(ck)
        if hit and (time.time() - hit[0]) < _DRUG_TTL:
            return hit[1]
    # 2. Disk (survives a server restart; shared with the daily warmer) — the full
    #    payload, so a previously-searched drug returns instantly without re-assembly.
    disk = _cache_get("DRUG:" + ck)
    if disk is not None:
        with _drug_cache_lock:
            _drug_cache[ck] = (time.time(), disk)
            _cap_cache(_drug_cache)
        return disk
    out = _drug_search_uncached(name)
    if "error" not in out:
        with _drug_cache_lock:
            _drug_cache[ck] = (time.time(), out)
            _cap_cache(_drug_cache)
        _cache_put("DRUG:" + ck, out)
    return out


def _drug_search_uncached(name: str) -> dict:
    # 1. Find molecule in ChEMBL (try as-given first)
    mols = _chembl_find(name)

    # 2. If not found, try brand→generic resolution via openFDA, then re-search
    resolved_generic: str | None = None
    if not mols:
        resolved_generic = _fda_generic_name(name)
        if resolved_generic and resolved_generic.lower() != name.lower():
            mols = _chembl_find(resolved_generic)

    if not mols:
        hint = f" (resolved to '{resolved_generic}')" if resolved_generic else ""
        return {"error": f"No drug found for '{name}'{hint}. "
                         "Try the generic/INN name (e.g. treprostinil for Yutrepia, "
                         "venetoclax, ozanimod, tofersen)."}

    # 3. Pick best match, then canonicalize to the parent active moiety (deterministic)
    matched    = _best_match(mols, resolved_generic or name)
    matched_id = matched["molecule_chembl_id"]
    mol        = _canonical_parent(matched)
    chembl_id  = mol["molecule_chembl_id"]
    pref_name  = mol.get("pref_name") or resolved_generic or name

    notes = []
    if resolved_generic:
        notes.append(f"brand: {name}")
    matched_pref = (matched.get("pref_name") or "").upper()
    if chembl_id != matched_id and matched_pref != pref_name.upper():
        notes.append(f"matched as {matched.get('pref_name')}")
    brand_note = f"  ({'; '.join(notes)})" if notes else ""
    chembl_url = f"https://www.ebi.ac.uk/chembl/compound_report_card/{chembl_id}/"

    # 4. Developer / company (openFDA) + development status (ChEMBL).
    #    Pass the clean INN (parent pref_name) as the generic so the originator's
    #    NDA/BLA label is reachable even when the user typed a salt form.
    #    Runs concurrently with the target/genetics work below (independent).
    fda_generic = (resolved_generic or pref_name or name).lower()
    dev_future = _POOL.submit(_fda_company, name, fda_generic)

    # 5. Mechanisms → targets (prefer the parent; fall back to the matched form).
    mechs = _chembl_mechanisms(chembl_id)
    if not mechs and matched_id != chembl_id:
        mechs = _chembl_mechanisms(matched_id)
    # Multi-target / salt-form drugs (e.g. imatinib) often have MoA curated only
    # on a salt/child form, not the parent moiety. Pull from sibling forms.
    if not mechs:
        mechs = _mechanisms_from_salt_forms(chembl_id, {chembl_id, matched_id})

    def _build_target(m: dict) -> dict | None:
        tcid = m.get("target_chembl_id")
        if not tcid:
            return None
        t = _get_json(f"{CHEMBL}/target/{tcid}?format=json")
        syms: list[str] = []
        ensg_ids: list[str] = []
        for comp in t.get("target_components", []):
            acc = comp.get("accession", "")
            if acc.startswith("ENSG"):           # NUCLEIC-ACID/RNA targets
                ensg_ids.append(acc)
            for syn in comp.get("target_component_synonyms", []):
                if syn.get("syn_type") in ("GENE_SYMBOL", "GENE_NAME"):
                    s = syn.get("component_synonym", "")
                    if s and s not in syms:
                        syms.append(s)
        # max_phase may live on the mechanism row; coerce to float for ranking.
        try:
            _mph = float(m.get("max_phase")) if m.get("max_phase") is not None else -1.0
        except (TypeError, ValueError):
            _mph = -1.0
        return {
            "target_name":         m.get("target_name") or t.get("pref_name", ""),
            "target_type":         t.get("target_type", ""),
            "action_type":         m.get("action_type", ""),
            "mechanism_of_action": m.get("mechanism_of_action", ""),
            "gene_symbols":        syms,
            "ensembl_ids":         ensg_ids,
            "chembl_target":       tcid,
            "direct_interaction":  bool(m.get("direct_interaction")),
            "disease_efficacy":    bool(m.get("disease_efficacy")),
            "max_phase":           _mph,
        }

    targets = [t for t in _POOL.map(_build_target, mechs) if t]

    # 6. OT genetic associations — parallel per gene (direct ENSG or symbol→resolve).
    # Skip MT-* (mtDNA-encoded) subunits and the individual subunit genes of large
    # multi-subunit complexes (>=4 gene symbols, e.g. "Mitochondrial complex I").
    # Mapping each subunit to its Mendelian mitochondrial-disease association would
    # flood the opportunity list with MELAS/Leigh/complex-I-deficiency rows that are
    # NOT a tractable expansion for the parent drug (e.g. metformin, a biguanide,
    # is not a mitochondrial-disease asset). The chosen primary gene still drives
    # the competitive pipeline.
    tasks = []   # (kind, value, target)
    for tgt in targets:
        _syms = tgt.get("gene_symbols") or []
        _is_complex = len(_syms) >= 4
        for ensg in tgt["ensembl_ids"][:3]:
            tasks.append(("ensg", ensg, tgt))
        for sym in _syms[:3]:
            if sym.upper().startswith("MT-") or _is_complex:
                continue
            tasks.append(("sym", sym, tgt))

    def _opps_for(task):
        kind, val, tgt = task
        ensg = val if kind == "ensg" else _resolve_gene(val)
        return (tgt, _gene_disease_opps(ensg) if ensg else [])

    all_opps: list[dict] = []
    seen: set = set()
    for tgt, opps in _POOL.map(_opps_for, tasks) if tasks else []:
        for opp in opps:
            key = (opp["symbol"], opp["disease_id"])
            if key in seen:
                continue
            seen.add(key)
            opp["drug_connection"] = {
                "drug":        pref_name,
                "action_type": tgt["action_type"],
                "mechanism":   tgt["mechanism_of_action"],
            }
            all_opps.append(opp)

    try:
        # Cap the wait: a slow openFDA/Drugs@FDA must not stall the whole brief —
        # degrade to "developer unavailable" rather than block (the future finishes
        # in the pool and warms the cache for next time).
        company = dev_future.result(timeout=6)
    except Exception:
        company = dict(_FDA_EMPTY)
    # ChEMBL v34 signals a market withdrawal via withdrawn_flag on the parent
    # molecule (NOT a negative max_phase), so plumb it through explicitly. A
    # safety withdrawal (Vioxx/rofecoxib, Baycol/cerivastatin) is the single most
    # material fact about a molecule and must never hide behind "Approved".
    _withdrawn = bool(mol.get("withdrawn_flag"))
    _status = _phase_label(mol.get("max_phase"))
    if _withdrawn:
        _status = "Withdrawn" if _status in ("Approved", "", "Withdrawn") else f"{_status} (withdrawn from market)"
    dev = {
        "company":        company.get("company", ""),
        "brands":         company.get("brands", []),
        "route":          company.get("route", ""),
        "app_type":       company.get("app_type", ""),
        "confidence":     company.get("confidence", "none"),
        "status":         _status,
        "withdrawn":      _withdrawn,
        "first_approval": mol.get("first_approval"),
        "approved_use":   company.get("indication", ""),
    }

    # Tag opportunities that overlap the drug's OWN approved indication so the
    # verdict's "expansion BEYOND label" claim and lead candidate only reflect
    # genuinely-new indications (e.g. don't surface QALSODY's ALS as the #1
    # expansion for tofersen). On-label rows are still shown, just flagged.
    # Done over ALL candidates BEFORE ranking so the coherence signal (below)
    # can use the drug's own approved therapeutic area(s).
    _approved_lc = (dev.get("approved_use") or "").lower()
    if _approved_lc:
        # Normalized label text (punctuation/possessive/qualifier-insensitive) so a
        # drug's OWN approved indication is never surfaced as an off-label expansion
        # even when OT/FDA wording diverges ("Alzheimer disease" vs "alzheimer's
        # disease"; "spinal muscular atrophy, type II" vs "spinal muscular atrophy").
        _approved_n = _norm_disease(_approved_lc)
        # Strong disease stems that may appear in slightly different wording in
        # the FDA label vs. the Open Targets disease name.
        _ON_LABEL_STEMS = (
            "amyotrophic lateral sclerosis", "gastrointestinal stromal",
            "myelogenous leukemia", "myeloid leukemia", "lymphoblastic leukemia",
            "transthyretin", "amyloidosis", "spinal muscular atrophy", "alzheimer disease",
        )
        # OT disease names and FDA label wording diverge for some canonical
        # oncology indications (OT: "chronic myelogenous leukemia"; FDA label:
        # "chronic myeloid leukemia"). For these well-known stems, treat a row
        # as on-label if the stem appears in EITHER the OT disease name or the
        # FDA label text — not requiring both — so a drug's own core approved
        # indication is never surfaced as an off-label expansion candidate.
        _LEUKEMIA_STEMS = ("myelogenous leukemia", "myeloid leukemia")
        _leuk_on_label  = any(s in _approved_lc for s in _LEUKEMIA_STEMS)
        for o in all_opps:
            dn = _norm_disease(o.get("disease_name") or "")
            on = False
            # Robust normalized substring test in EITHER direction: the OT disease
            # stem may be a substring of the label (label is more specific) or the
            # label disease may be a substring of the OT name.
            if dn and (dn in _approved_n or (len(dn) >= 6 and _approved_n and _approved_n in dn)):
                on = True
            else:
                for stem in _ON_LABEL_STEMS:
                    either = stem in _LEUKEMIA_STEMS and _leuk_on_label and stem in dn
                    if (stem in dn and stem in _approved_n) or either:
                        on = True
                        break
            if on:
                o["on_label"] = True

    # GAP C — therapeutic-area coherence signal. The drug's "approved-use area(s)"
    # are the therapeutic areas of its OWN on-label associations. Off-label
    # candidates whose area is outside that set get an `off_target_area` marker
    # (subtle UI flag), and — only as a within-grade TIE-BREAKER — coherent
    # candidates rank ahead of off-area ones. Score stays the PRIMARY sort key,
    # so a BD reader still sees the real top score (e.g. venetoclax's GWAS-0.77
    # T2D is NOT suppressed, just marked off-area vs. the CLL/lymphoma biology).
    _coherent_tas = {(o.get("therapeutic_area") or "").strip().lower()
                     for o in all_opps if o.get("on_label")}
    _coherent_tas.discard("")
    # Seed coherence from approved-use text too, so a drug whose own indication
    # didn't match an on_label row (OT disease wording differs from the FDA
    # label) still gets a coherent area (e.g. venetoclax: label says "chronic
    # lymphocytic leukemia" -> hematologic disorder, marking its GWAS-0.77 T2D
    # row as off-area). Curated, conservative keyword -> therapeutic-area map.
    _USE_TA_HINTS = {
        "leukemia": "hematologic disorder", "lymphoma": "hematologic disorder",
        "lymphocytic": "hematologic disorder", "myeloma": "hematologic disorder",
        "myelodysplastic": "hematologic disorder",
    }
    for _kw, _ta in _USE_TA_HINTS.items():
        if _kw in _approved_lc:
            _coherent_tas.add(_ta)
    for o in all_opps:
        if o.get("on_label"):
            continue
        ta = (o.get("therapeutic_area") or "").strip().lower()
        # Only mark when we actually know the drug's approved area(s); otherwise
        # stay silent rather than guess.
        if _coherent_tas and ta and ta not in _coherent_tas:
            o["off_target_area"] = True

    # Germline developmental-syndrome down-rank. A mutation-specific covalent
    # oncology inhibitor or a cytotoxic ADC cannot treat a germline gain/loss-of-
    # function developmental syndrome (RASopathy/Noonan/CFC, hyperphosphatasia-ID):
    # the Open Targets Mendelian association is real but the mechanism is
    # incompatible, so such rows must NEVER lead the verdict. We flag them
    # `germline_syndrome` (kept visible) and sink them below tractable candidates
    # in the sort. Only applied to small-molecule INHIBITOR / ADC oncology assets;
    # antisense/oligonucleotide (e.g. tofersen) leads are unaffected.
    _SYNDROME_STEMS = ("rasopathy", "noonan", "cardiofaciocutaneous", "costello",
                       "leopard syndrome", "legius", "intellectual disability syndrome",
                       "hyperphosphatasia", "developmental and epileptic")
    _action_types = {(t.get("action_type") or "").upper() for t in targets}
    _targeted_class = bool(_action_types & {"INHIBITOR"}) or any(
        "antibody" in (t.get("target_name") or "").lower() or "adc" in (t.get("mechanism_of_action") or "").lower()
        for t in targets)
    if _targeted_class:
        for o in all_opps:
            dn = (o.get("disease_name") or "").lower()
            if any(stem in dn for stem in _SYNDROME_STEMS):
                o["germline_syndrome"] = True

    # Rank by genetic grade (A>B>C), then SCORE (primary), then coherence as a
    # conservative tie-breaker among rows with the same grade+score. Germline
    # syndromes (mechanism-incompatible) are sunk hardest so they never lead.
    _grank = {"A": 0, "B": 1, "C": 2, "S-A": 3, "S-B": 4, "S-C": 5}
    all_opps.sort(key=lambda x: (1 if x.get("germline_syndrome") else 0,
                                 _grank.get(x["grade"], 3),
                                 -x["genetic_score"],
                                 1 if x.get("off_target_area") else 0))
    opps = all_opps[:15]

    # Primary gene + competitive pipeline (one call) for the BD verdict.
    # Polypharmacology: the first ChEMBL mechanism row is NOT necessarily the
    # canonical efficacy target (e.g. ozanimod lists S1PR5 before its efficacy
    # target S1PR1). Among targets that actually carry a gene symbol, prefer the
    # one with a direct interaction AND disease_efficacy True, then higher
    # max_phase, falling back to the original first-listed order (stable sort).
    primary_gene = ""
    named = [t for t in targets if t.get("gene_symbols")]
    if named:
        def _first_gene(t):
            # Prefer a single-protein, non-MT gene symbol within a target. MT-*
            # genes are mitochondrially-encoded subunits of huge multi-subunit
            # complexes (e.g. MT-ND6 is 1 of 45 in complex I) and are never the
            # actionable "primary target" a BD reader expects.
            syms = t.get("gene_symbols") or []
            return next((s for s in syms if not s.upper().startswith("MT-")), syms[0])
        def _tgt_rank(t):
            efficacy = t.get("direct_interaction") and t.get("disease_efficacy")
            syms = t.get("gene_symbols") or []
            # Down-rank big multi-subunit complexes (>=4 gene symbols, e.g.
            # "Mitochondrial complex I" carries 40+ subunit genes) and any target
            # whose lead gene is an MT-* mtDNA subunit, so a single-protein,
            # disease-relevant gene wins the tie (metformin: GPD2 over complex I).
            is_complex = len(syms) >= 4
            mt_lead = bool(syms) and _first_gene(t).upper().startswith("MT-")
            return (0 if efficacy else 1,
                    1 if (is_complex or mt_lead) else 0,
                    -t.get("max_phase", -1.0))
        primary_gene = _first_gene(min(named, key=_tgt_rank))
    # Curated canonical-efficacy override for polypharmacology drugs where
    # ChEMBL's mechanism coverage misses the gene a BD reader expects as primary
    # (e.g. ozanimod -> S1PR1, not the curated S1PR5 modulator row). Applied only
    # when the curated gene differs from the mechanism-derived pick.
    _canon = _CANONICAL_PRIMARY.get((pref_name or "").strip().upper())
    if _canon and _canon != primary_gene:
        primary_gene = _canon
    if not primary_gene and opps:
        primary_gene = opps[0]["symbol"]
    pipeline = target_pipeline(primary_gene) if primary_gene else {
        "gene": "", "has_target": False, "drugs_count": 0, "max_phase": None,
        "phase_label": "", "top_drug": "", "company": "", "app_type": "", "target_url": ""}

    verdict = _bd_verdict(pref_name, primary_gene or "the target", pipeline, opps,
                          developer=dev.get("company", ""), withdrawn=_withdrawn)
    # Grade counts reflect genuinely-NEW (off-label) expansion candidates only,
    # so the headline pills don't inflate with the drug's own approved indication.
    grade_counts = {g: sum(1 for o in opps if o["grade"] == g and not o.get("on_label"))
                    for g in ("A", "B", "C")}

    return {
        "drug":          pref_name,
        "as_of":         dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat(),
        "drug_note":     brand_note.strip(" ()") if brand_note else "",
        "chembl_id":     chembl_id,
        "chembl_url":    chembl_url,
        "developer":     dev,
        "target_pipeline": pipeline,
        "verdict":       verdict,
        "grade_counts":  grade_counts,
        "targets":       targets,
        "opportunities": opps,
    }


# ── Gene / variant search (target-first, the genetics axis) ───────────────────

def gene_search(symbol: str) -> dict:
    """Gene-level profile: the diseases a gene is genetically validated for (graded),
    its druggability, and a BD framing. A specific variant/mutation (e.g. POLG p.A467T
    or an rsID) maps to its gene here — the genetic-evidence edge is captured at gene
    level. Mirrors drug_search but target-first."""
    raw = (symbol or "").strip()
    # tolerate "POLG mutation" / "POLG variant" / "POLG gene" → take the gene token
    token = raw.split()[0] if raw else ""
    det = _resolve_gene_detail(token)
    if not det["exact"] and token != raw:
        det = _resolve_gene_detail(raw)
    ensg = det["ensembl"] if det["exact"] else None
    if not ensg:
        closest = det.get("closest_symbol")
        hint = f" (closest match: {closest})" if closest and closest.upper() != token.upper() else ""
        return {"error": f"'{raw}' did not resolve to an exact gene symbol in Open Targets{hint}. "
                         "Enter an approved HGNC gene symbol (e.g. SOD1, BCL2, POLG)."}

    data = _gql(_GENE_DISEASES_Q, {"id": ensg, "size": 40})
    tgt = (data.get("data") or {}).get("target") or {}
    sym = tgt.get("approvedSymbol") or token.upper()
    name = tgt.get("approvedName") or ""

    opps = _gene_disease_opps(ensg)
    _grank = {"A": 0, "B": 1, "C": 2, "S-A": 3, "S-B": 4, "S-C": 5}
    opps.sort(key=lambda x: (_grank.get(x["grade"], 3), -x["genetic_score"]))
    primary = opps[:15]
    # Guarantee the strongest somatic-driver rows survive the germline-dominated display cap
    # (genes with many germline syndromes — KRAS RASopathy, TP53 Li-Fraumeni — would otherwise
    # hide their oncology axis). Adds ≤3 somatic rows; germline grade_counts are unaffected.
    for o in [o for o in opps if o.get("somatic_grade")][:3]:
        if o not in primary:
            primary.append(o)
    opps = primary
    grade_counts = {g: sum(1 for o in opps if o["grade"] == g) for g in ("A", "B", "C")}
    somatic_counts = {g: sum(1 for o in opps if o.get("somatic_grade") == g)
                      for g in ("S-A", "S-B", "S-C")}

    pipeline = target_pipeline(sym)
    druggable = pipeline.get("drugs_count", 0) > 0
    # Cross-check ClinicalTrials.gov: ChEMBL only knows drugs with a curated MoA against
    # the protein, so "undrugged" must be corroborated against clinical-stage programs in
    # the indication (which may target the pathway/disease, not the protein directly).
    # Clinical cross-check is GENE-anchored (searching broad disease names floods for
    # ubiquitous-biomarker genes like MYC/TP53 — thousands of trials that merely mention
    # the gene). Per-drug program enrichment then recovers extension/expanded-access trials
    # registered under the disease. Skip entirely when the protein is already drugged.
    if not druggable:
        assets = _ctgov_clinical_assets(sym)
    else:
        assets = {"count": 0, "items": [], "n_active": 0, "n_completed": 0, "n_discontinued": 0}
    live_or_done = assets.get("n_active", 0) + assets.get("n_completed", 0)
    n_disc = assets.get("n_discontinued", 0)
    has_clinical = live_or_done > 0

    def _pick_fail(items):
        # prefer an informative reason (efficacy/futility/safety) over generic "sponsor decision"
        fails = [a for a in items if a["failed"] and a.get("why_stopped")]
        kw = ("effica", "futil", "safety", "toler", "adverse", "endpoint", "enroll")
        fails.sort(key=lambda a: 0 if any(k in a["why_stopped"].lower() for k in kw) else 1)
        return fails[0] if fails else None

    grave = ""
    if n_disc:
        fail = _pick_fail(assets["items"])
        grave = (f" {n_disc} prior program(s) discontinued"
                 + (f" (e.g. {fail['drug']}: \"{fail['why_stopped'][:90]}\")" if fail else "") + ".")
    best = next((o for o in opps if o["grade"] == "A"),
               next((o for o in opps if o["grade"] == "B"), opps[0] if opps else None))
    lead = best["disease_name"] if best else "—"
    # Strongest somatic-axis (oncology-driver) opportunity, if any — parallel to germline `best`.
    somatic_best = next((o for o in opps if str(o.get("grade", "")).startswith("S")), None)
    _germline_lead = bool(best and best["grade"] in ("A", "B"))
    # Unified conviction across both axes (germline best grade ⊕ strongest somatic grade,
    # incl. 'both'-axis rows whose display grade is germline but carry a somatic_grade).
    _germ_best = best["grade"] if best and best["grade"] in ("A", "B", "C") else None
    _som_best = None
    for _o in opps:
        _sg = _o.get("somatic_grade")
        if _sg and _CONVICTION_ORD.get(_sg, 0) > _CONVICTION_ORD.get(_som_best, 0):
            _som_best = _sg
    conviction = genetic_conviction(_germ_best, _som_best)

    # ── Undrugged-gene-with-trials classifier (modality-honest) ────────────────
    # gene_search cross-checks CT.gov by GENE SYMBOL. When ChEMBL shows NO direct
    # modulator (drugs_count==0) yet trials exist, those trials fall into three
    # honest states we must NOT conflate. The previous version separated them with
    # a fragile drug-name token match (did any trial drug contain the gene token?),
    # which mislabelled F8 — Factor VIII replacement drugs (ADVATE, VONVENDI,
    # "Recombinant Factor VIII") never contain "F8", so the real hemophilia-A
    # disease gene was wrongly called a biomarker; HTT only escaped by the luck of
    # ALN-HTT02 carrying "htt". We replace the token match with two robust,
    # deterministic signals derived from the gene's biology and the trial drug mix:
    #
    #   (a) BIOMARKER MENTION — the gene is a common eligibility/biomarker term and
    #       its trials are a broad multi-disease flood of generic oncology agents
    #       (MYC, TP53: chemo/immuno/-mab/-nib drugs that merely stratify patients,
    #       not directed at the protein). Signal: high distinct-drug count AND the
    #       shown trial drugs are DOMINATED by generic oncology agents, OR the gene
    #       has no dominant Mendelian disease at all (top association is GWAS-grade,
    #       so the flood cannot be a single monogenic-disease program — MYC).
    #   (b) DISEASE-GENE / non-small-molecule modality — the gene maps to a dominant
    #       monogenic (grade-A Mendelian) disease and its trials are NOT an oncology
    #       biomarker flood, so they are real disease-directed programs that work by
    #       GENE-THERAPY / REPLACEMENT / ASO, not small-molecule inhibition (F8, HTT,
    #       DMD-class). Honest: "no small-molecule modulator; addressed by gene-
    #       therapy/replacement/ASO — review modality." This is NOT biomarker mention.
    #   (c) NARROW CONTESTED — a small number of genuine programs in a narrow
    #       indication (POLG=4); stays VALIDATED · CONTESTED INDICATION (below).
    #
    # Collision-noise (short symbols like OPA1 colliding with vaccine/OTC trial
    # labels) still reframes as biomarker mention regardless of count.
    _FLOOD_COUNT = 20            # distinct-drug count above which a mention-flood is possible
    _items = assets.get("items", [])
    # A drug NAMED with the gene symbol/stem (ALN-SOD, AMT-162→SOD1) is a genuine
    # gene-directed program and marks a real competitive field rather than noise;
    # such a gene is target-directed and must NOT be reframed as a biomarker.
    _sym_lc = sym.lower()
    _sym_tokens = set(re.split(r"[^a-z0-9]+", _sym_lc)) - {""}
    _stem = re.sub(r"\d+$", "", _sym_lc)
    if len(_stem) >= 3:
        _sym_tokens.add(_stem)
    def _shares_token(drug_name):
        dl = (drug_name or "").lower()
        toks = set(re.split(r"[^a-z0-9]+", dl)) - {""}
        return bool(toks & _sym_tokens) or any(t and t in dl for t in _sym_tokens if len(t) >= 3)
    _gene_named_program = any(_shares_token(i.get("drug")) for i in _items)
    # Non-directed-agent fingerprint: a trial list DOMINATED by drugs that are not
    # aimed at the gene's protein is a biomarker/eligibility flood, NOT a target-
    # directed field. Two recurring patterns:
    #   - generic oncology cyto/immuno/targeted agents (MYC, TP53 cancer trials);
    #   - repurposed cardiometabolic generics + imaging given to a genetically
    #     stratified population (APOE: statins, metformin, ARBs, tau-PET — none
    #     APOE-directed). Substring match on the displayed drug names.
    _ONC_KW = (
        "mab", "nib", "platin", "cisplatin", "carboplatin", "oxaliplatin",
        "cyclophosphamide", "gemcitabine", "fluorouracil", "capecitabine",
        "folfox", "folfiri", "doxorubicin", "etoposide", "vincristine",
        "paclitaxel", "docetaxel", "pemetrexed", "fludarabine", "bendamustine",
        "cytarabine", "azacitidine", "decitabine", "selinexor", "venetoclax",
        "lenalidomide", "pomalidomide", "tipiracil", "irinotecan", "temozolomide",
        "dexamethasone", "rituximab", "bevacizumab", "nivolumab", "pembrolizumab",
    )
    _REPURPOSED_KW = (
        "statin", "metformin", "angiotensin", " arb", "(arb", "ace inhibitor",
        "ramipril", "losartan", "valsartan", "aspirin", "pet scan", "pet imaging",
        "tracer", " diet", "fenofibrate", "ezetimibe", "amlodipine",
    )
    _nondirected_hits = sum(
        1 for i in _items
        if any(k in (i.get("drug") or "").lower() for k in _ONC_KW + _REPURPOSED_KW)
    )
    _nondirected_share = (_nondirected_hits / len(_items)) if _items else 0.0
    _nondirected_flood = _nondirected_share >= 0.5
    # Does the gene have a dominant monogenic disease? (grade-A Mendelian top hit)
    _has_mendelian_lead = bool(best and best["grade"] == "A"
                               and "mendelian" in (best.get("genetic_tier") or "").lower())
    _NOISE_KW = ("vaccine", "pneumococcal", "infanrix", "paracetamol", "acetaminophen",
                 "ibuprofen", "zoster", "pneumovax", "synflorix", "hexa", "conjugate")
    _noise_hits = sum(1 for i in _items if any(k in (i.get("drug") or "").lower() for k in _NOISE_KW))
    collision_noise = (not druggable) and _items and (_noise_hits / max(len(_items), 1)) >= 0.3

    # BIOMARKER MENTION (a): high count, undrugged, no gene-named program, and EITHER
    # the trials are an oncology biomarker flood OR there is no dominant monogenic
    # disease to anchor the flood (purely GWAS-grade lead). Either way the gene is
    # not target-directed. A gene-named program (SOD1) suppresses this.
    biomarker_flood = (
        assets.get("count", 0) >= _FLOOD_COUNT
        and not druggable
        and not _gene_named_program
        and (_nondirected_flood or not _has_mendelian_lead)
    )
    # DISEASE-GENE (b): a dominant monogenic disease gene, undrugged in ChEMBL, with
    # many trials that are NOT an oncology biomarker flood — real disease-directed
    # programs by gene-therapy/replacement/ASO modality (F8, HTT). Distinguished from
    # (c) POLG only by scale: a flood-sized non-oncology trial set on a Mendelian gene.
    disease_gene_modality = (
        not druggable
        and _has_mendelian_lead
        and not biomarker_flood
        and not collision_noise
        and assets.get("count", 0) >= _FLOOD_COUNT
    )

    if biomarker_flood or collision_noise:
        tag, color, action = "BIOMARKER MENTION (not target-directed)", "#8a93a3", "Do not read as competitors"
        head = f"{sym} appears in trials as a biomarker/eligibility marker, not necessarily {sym}-targeted."
        rec = (f"{sym} appears in {assets.get('count',0)} interventional trials as a biomarker/eligibility "
               f"marker, not necessarily {sym}-targeted; ChEMBL shows no direct modulator. Treat the trial "
               f"list as mention/collision noise, not {sym}-directed competitor programs — verify any "
               f"apparent program is actually aimed at {sym} before drawing a competitive conclusion.")
    elif disease_gene_modality:
        tag, color, action = "DISEASE GENE · NON-SMALL-MOLECULE MODALITY", "#0f766e", "Review modality"
        head = f"{sym} is a monogenic disease gene with no small-molecule modulator in ChEMBL."
        rec = (f"No small-molecule modulator in ChEMBL; {lead} is a monogenic disease addressed by "
               f"gene-therapy / replacement / ASO programs — {assets.get('count',0)} interventional trials "
               f"(e.g. {assets['items'][0]['drug']}). These restore/replace/lower {sym} rather than inhibit "
               f"it, so a small-molecule thesis is the wrong frame — review the modality before any move.")
    elif best and best["grade"] == "A" and not druggable and has_clinical:
        tag, color, action = "VALIDATED · CONTESTED INDICATION", "#a36500", "Assess differentiation"
        top = assets["items"][0]
        head = f"{sym} protein is undrugged, but its indication already has clinical-stage programs."
        rec = (f"{live_or_done} active/completed program(s) (e.g. {top['drug']} — "
               f"{top['sponsor']}, {top['phase_label']}).{grave} A direct {sym} modulator would still be "
               f"differentiated, but assess vs incumbents (and why prior programs failed) before committing.")
    elif best and best["grade"] == "A" and not druggable and n_disc:
        tag, color, action = "FRONTIER · PRIOR FAILURES", "#993f3f", "De-risk the biology first"
        fail = _pick_fail(assets["items"])
        head = f"{sym} is genetically validated and undrugged — but others have tried this indication and failed."
        rec = (f"No active competitor, yet {n_disc} discontinued program(s)"
               + (f" (e.g. {fail['drug']}: \"{fail['why_stopped'][:90]}\")" if fail else "")
               + f". Treat as high-biological-risk frontier on {sym} — understand WHY they failed before any move.")
    elif best and best["grade"] == "A" and not druggable:
        tag, color, action = "FRONTIER TARGET", "#7c3aed", "Early science first"
        head = f"{sym} is genetically validated (Mendelian) and still undrugged."
        rec = (f"Strongest genetics-led whitespace — no ChEMBL drug, no clinical program (active or failed) found. "
               f"Run tractability / modality diligence on {sym} (lead: {lead}); watchlist as a frontier bet.")
    elif best and best["grade"] == "A":
        tag, color, action = "VALIDATED TARGET", "#1d7f50", "Map the competition"
        head = f"{sym} is genetically validated (Mendelian) and already drugged."
        rec = (f"Proven, contested target — load the competitive landscape to see who is developing "
               f"against {sym} and at what stage before committing.")
    elif best and best["grade"] == "B":
        tag, color, action = "CREDIBLE TARGET", "#2563eb", "Validate genetics"
        head = f"{sym} has credible (GWAS-grade) genetic support."
        rec = f"Validate the {lead} genetics (replication, direction) before building a thesis."
    elif somatic_best and not _germline_lead:
        # Oncology-driver validation (somatic mutation catalogs) with no germline A/B lead.
        # Distinct axis from the germline genetics edge — labelled as such so a BD reader
        # does not read it as the Minikel/Nelson relative-success signal.
        sg = somatic_best["grade"]
        slead = somatic_best["disease_name"]
        strong = sg == "S-A"
        tag = "SOMATIC DRIVER" + (" · VALIDATED" if strong else "")
        color, action = "#b45309", ("Map oncology competition" if druggable else "Assess tractability")
        head = (f"{sym} is a somatic cancer-driver ({sg}) in {slead} — oncology-mutation validation, "
                f"not a germline/Mendelian target.")
        rec = (f"{sym} is validated as an oncology driver (Open Targets somatic evidence: IntOGen / "
               f"Cancer Gene Census) for {slead}. This is somatic-tumour target validation — a different "
               f"axis from the germline human-genetics edge, so do not score it as Mendelian. "
               + ("Map the competitive landscape and stage." if druggable
                  else "Run tractability / modality diligence before any move."))
        lead = slead
    else:
        tag, color, action = "LIMITED SIGNAL", "#8a93a3", "Pass"
        head = f"{sym} has no disease association past the genetics relevance bar."
        rec = "No genetics-led case at gene level. Pass unless other evidence pulls."

    tctx = (f"clinically-validated target — {pipeline['drugs_count']} drug(s), most advanced "
            f"{pipeline.get('phase_label','')}") if druggable else (
            "druggable target, no approved-mechanism drug in ChEMBL — competitively open"
            if pipeline.get("has_target") else "no small-molecule target record in ChEMBL")

    return {
        "type": "gene",
        "gene": sym, "name": name, "ensembl": ensg, "query": raw,
        "as_of": dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat(),
        "ot_target_url": f"https://platform.opentargets.org/target/{ensg}",
        "verdict": {"tag": tag, "color": color, "headline": head,
                    "rationale": f"Top association: {lead}"
                                 + (f" (grade {best['grade']}, {best['genetic_tier']}, score {best['genetic_score']:.2f})." if best else ".")
                                 + f" Target is a {tctx}.",
                    "recommendation": rec, "action": action},
        "target_pipeline": pipeline,
        "clinical_assets": assets,
        "grade_counts": grade_counts,
        "somatic_counts": somatic_counts,
        "genetic_conviction": conviction,
        "opportunities": opps,
    }


# ── Single-opportunity deep-dive (one gene × one disease) ─────────────────────

_DISEASE_TARGETS_Q = """
query($efo: String!, $n: Int!) {
  disease(efoId: $efo) {
    name therapeuticAreas { id name }
    associatedTargets(page: {index: 0, size: $n}) {
      rows { score datatypeScores { id score } datasourceScores { id score }
        target { id approvedSymbol approvedName } }
    }
  }
}"""


def _row_breakdown(row: dict) -> tuple:
    """From an OT association row → (genetic_score, tier, grade, datasources, datatypes)."""
    gen = next((s["score"] for s in row.get("datatypeScores", [])
                if s.get("id") == "genetic_association"), 0.0)
    if gen <= 0.0:  # OT can omit genetic_association even when genetic-tier sources contribute
        gen = max([s.get("score", 0.0) for s in row.get("datasourceScores", [])
                   if _ds_tier(s.get("id", "")) in ("Mendelian", "burden", "GWAS")] or [0.0])
    tier = _tier_of(row.get("datasourceScores"))
    grade = _grade_of(tier, gen)
    sources = [{"id": s.get("id", ""), "label": _DS_LABELS.get(s.get("id", ""), s.get("id", "")),
                "tier": _ds_tier(s.get("id", "")), "score": round(s["score"], 3)}
               for s in sorted(row.get("datasourceScores", []), key=lambda x: -x.get("score", 0))
               if s.get("score", 0) > 0]
    datatypes = [{"id": s.get("id"), "score": round(s.get("score", 0), 3)}
                 for s in sorted(row.get("datatypeScores", []), key=lambda x: -x.get("score", 0))
                 if s.get("score", 0) > 0]
    return round(gen, 3), tier, grade, sources, datatypes


def opportunity_detail(gene: str, efo: str) -> dict:
    """Focused brief for ONE target × disease opportunity. Robust to OT's asymmetric
    association directions: a radar opportunity is found via disease→targets, while a
    gene/drug expansion is found via target→diseases. We try the disease side first
    (matches the radar), fall back to the target side, and NEVER hard-error — if the
    exact pair is below OT's paging depth we still return the brief (druggability, disease
    programs, provenance), and the clicked-row grade/score (passed by the SPA) stands."""
    gene = (gene or "").strip()
    efo = (efo or "").strip()
    if not gene or not efo:
        return {"error": "Need both ?gene= and ?efo="}
    ensg = _resolve_gene(gene)
    sym, tname, dname, tas, row = gene.upper(), "", "", [], None

    # 1. Disease side (where radar opportunities live) — also yields the disease name/areas.
    dd = _gql(_DISEASE_TARGETS_Q, {"efo": efo, "n": 500})
    disease = (dd.get("data") or {}).get("disease") or {}
    if disease:
        dname = disease.get("name", "")
        tas = disease.get("therapeuticAreas", [])
        for r in (disease.get("associatedTargets") or {}).get("rows", []):
            t = r.get("target") or {}
            if t.get("approvedSymbol", "").upper() == gene.upper() or (ensg and t.get("id") == ensg):
                row = r
                sym = t.get("approvedSymbol") or sym
                tname = t.get("approvedName") or tname
                ensg = ensg or t.get("id")
                break

    # 2. Target side fallback (gene/drug expansion opportunities).
    if not row and ensg:
        td = _gql(_GENE_DISEASES_Q, {"id": ensg, "size": 1000})
        tdata = (td.get("data") or {}).get("target") or {}
        sym = tdata.get("approvedSymbol") or sym
        tname = tdata.get("approvedName") or tname
        for r in (tdata.get("associatedDiseases") or {}).get("rows", []):
            if (r.get("disease") or {}).get("id") == efo:
                row = r
                dname = dname or (r.get("disease") or {}).get("name", "")
                tas = tas or (r.get("disease") or {}).get("therapeuticAreas", [])
                break

    som, som_grade, axis = 0.0, None, ""
    if row:
        gen, tier, grade, sources, datatypes = _row_breakdown(row)
        som, has_driver = _somatic_of(row.get("datatypeScores"), row.get("datasourceScores"))
        som_grade = _somatic_grade_of(som, has_driver)
        if gen >= _GEN_MIN and som_grade:
            axis = "both"
        elif gen >= _GEN_MIN:
            axis = "germline"
        elif som_grade:
            # Somatic-dominant pair: present the somatic grade so the drill-down of an
            # oncology target×tumour reads as a driver, not a weak germline 'C'.
            axis = "somatic"
            grade = som_grade
            tier = "Somatic-driver" if has_driver else "Somatic"
            gen = round(som, 3)
        overall = round(row.get("score", 0), 3)
    else:
        gen, tier, grade, sources, datatypes, overall = 0.0, "", "", [], [], 0.0

    ta_disp = next((a["name"] for a in tas if a.get("name", "").lower() not in _JUNK_TAS),
                   tas[0]["name"] if tas else "")
    pipeline = target_pipeline(sym)
    disease_programs = _ctgov_disease_programs(dname)
    exploited = _EXPLOITED_BIOLOGY.get((sym or "").strip().upper(), "")
    return {
        "type": "opportunity",
        "gene": sym, "gene_name": tname, "ensembl": ensg or "",
        "disease": dname or efo, "efo": efo,
        "therapeutic_area": ta_disp,
        "genetic_score": gen, "genetic_tier": tier, "grade": grade,
        "axis": axis, "somatic_score": round(som, 3), "somatic_grade": som_grade,
        "overall_score": overall,
        "no_breakdown": row is None,
        "datasources": sources, "datatypes": datatypes,
        "target_pipeline": pipeline,
        "disease_programs": disease_programs,
        "exploited_biology": exploited,
        "sources": {
            "ot_evidence": f"https://platform.opentargets.org/evidence/{ensg}/{efo}" if ensg else "",
            "ot_target":   f"https://platform.opentargets.org/target/{ensg}" if ensg else "",
            "ot_disease":  f"https://platform.opentargets.org/disease/{efo}",
            "clinicaltrials": "https://clinicaltrials.gov/search?cond="
                              + urllib.parse.quote(dname or ""),
        },
    }


# ── Add a disease on-demand (UI self-serve) ───────────────────────────────────

_DISEASE_FILE = ROOT / "diseases.json"
_disease_lock = threading.Lock()


def _atomic_write(path, text: str) -> None:
    tmp = str(path) + ".tmp"
    with open(tmp, "w") as f:
        f.write(text)
    os.replace(tmp, str(path))


def _compute_disease(name: str) -> dict | None:
    """Run the radar pipeline for ONE disease (demand + genetics), reusing radar.py
    so an added disease is scored identically to the daily batch."""
    import radar
    res = radar.resolve(name)
    if not res:
        return None
    efo, dname = res
    dem = radar.demand_signal(name)

    # Normalise need against the existing feed's max raw_need (fallback to self).
    max_raw = dem["raw_need"] or 0.0001
    try:
        feed = json.loads((DATA / "latest.json").read_text())
        for d in feed.get("diseases", []):
            max_raw = max(max_raw, (d.get("demand") or {}).get("raw_need", 0.0))
    except Exception:
        pass
    need_index = round(dem["raw_need"] / max_raw, 3) if max_raw else 0.0

    opps = radar.genetic_targets(efo, dname, need_index)
    for o in opps:
        o["sources"]["clinicaltrials"] = ("https://clinicaltrials.gov/search?cond="
                                          + urllib.parse.quote(name))
        o["sources"]["fda_faers"] = ("https://api.fda.gov/drug/event.json?search="
                                     "patient.drug.drugindication:%22" + urllib.parse.quote(name) + "%22")
    grades = {g: sum(1 for o in opps if o["grade"] == g) for g in ("A", "B", "C")}
    return {
        "name": dname, "query": name, "efo_id": efo,
        "opentargets_disease": f"https://platform.opentargets.org/disease/{efo}",
        "need_index": need_index, "demand": dem,
        "grade_counts": grades, "opportunities": opps,
    }


def add_disease(name: str) -> dict:
    """Resolve + score a disease, persist it to diseases.json, and merge it into the
    live feed (latest.json) so it shows immediately and on the next daily run."""
    name = (name or "").strip()
    if not name:
        return {"error": "Empty disease name."}
    dz = _compute_disease(name)
    if not dz:
        return {"error": f"Could not resolve '{name}' to a disease in Open Targets. "
                         "Try a standard name (e.g. 'psoriasis', 'multiple sclerosis')."}

    with _disease_lock:
        # 1) Persist to diseases.json for future daily runs (dedup by name).
        added_to_config = False
        try:
            cfg = json.loads(_DISEASE_FILE.read_text())
            names = {d.get("name", "").strip().lower() for d in cfg.get("diseases", [])}
            if name.lower() not in names:
                cfg["diseases"].append({"name": name, "need_weight": None})
                _atomic_write(_DISEASE_FILE, json.dumps(cfg, indent=2))
                added_to_config = True
        except Exception:
            pass

        # 2) Merge into the live feed (replace same EFO if present).
        try:
            feed = json.loads((DATA / "latest.json").read_text())
        except Exception:
            feed = {"diseases": [], "top_opportunities": []}
        feed["diseases"] = [d for d in feed.get("diseases", []) if d.get("efo_id") != dz["efo_id"]]
        feed["diseases"].append(dz)
        flat = [{**o, "disease": d["name"], "disease_query": d.get("query", "")}
                for d in feed["diseases"] for o in d.get("opportunities", [])]
        flat.sort(key=lambda x: ({"A": 0, "B": 1, "C": 2}.get(x.get("grade"), 3),
                                 -x.get("opportunity", 0)))
        feed["top_opportunities"] = flat[:15]
        feed["disease_count"] = len(feed["diseases"])
        feed["opportunity_count"] = len(flat)
        _atomic_write(DATA / "latest.json", json.dumps(feed, indent=2))

    return {"disease": dz, "added_to_config": added_to_config}


# ── Watchlist (persistent JSON store) ─────────────────────────────────────────

_WATCH_FILE = DATA / "watchlist.json"
_watch_lock = threading.Lock()


def _watch_load() -> list:
    try:
        return json.loads(_WATCH_FILE.read_text())
    except Exception:
        return []


def _watch_save(items: list) -> None:
    DATA.mkdir(parents=True, exist_ok=True)
    _WATCH_FILE.write_text(json.dumps(items, ensure_ascii=False, indent=2))


def watchlist_add(item: dict) -> list:
    """Upsert a watchlist item by its 'id'. Stamps added_at (UTC). Returns full list."""
    iid = (item or {}).get("id")
    if not iid:
        return _watch_load()
    item["added_at"] = dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()
    with _watch_lock:
        items = _watch_load()
        items = [x for x in items if x.get("id") != iid]   # de-dup
        items.insert(0, item)
        _watch_save(items)
        return items


def watchlist_remove(iid: str) -> list:
    with _watch_lock:
        items = [x for x in _watch_load() if x.get("id") != iid]
        _watch_save(items)
        return items


# ── Competitive pipeline per target (ChEMBL drugs-vs-target + originator) ──────

_PHASE_NAME = {4: "Approved", 3: "Phase 3", 2: "Phase 2", 1: "Phase 1", 0: "Preclinical"}
_pipeline_cache: dict = {}
_pipeline_lock = threading.Lock()


def target_pipeline(gene: str) -> dict:
    """For a gene symbol, return clinical-pipeline activity against that target.

    Deterministic competitive / whitespace signal: ChEMBL target (human, single
    protein) → drugs with a curated mechanism of action → distinct molecule count
    + max clinical phase + the most-advanced drug, whose developer is resolved via
    openFDA (_fda_company). drugs_count == 0 means confirmed whitespace (no clinical
    drug with a known mechanism against the target) — the radar's core opportunity.
    Cached per gene for the server's lifetime.
    """
    g = (gene or "").strip().upper()
    if not g:
        return {"gene": gene, "has_target": False, "drugs_count": 0, "max_phase": None,
                "phase_label": "", "top_drug": "", "company": "", "app_type": "", "target_url": ""}
    with _pipeline_lock:
        if g in _pipeline_cache:
            return _pipeline_cache[g]

    out = {"gene": g, "has_target": False, "drugs_count": 0, "max_phase": None,
           "phase_label": "", "top_drug": "", "company": "", "app_type": "", "target_url": ""}
    try:
        ts = _get_json(f"{CHEMBL}/target/search?q={urllib.parse.quote(g)}"
                       "&format=json&limit=5").get("targets", [])
        human = [t for t in ts if t.get("organism") == "Homo sapiens"
                 and t.get("target_type") == "SINGLE PROTEIN"]
        pick = (human or ts or [{}])[0]
        tcid = pick.get("target_chembl_id")
        if tcid:
            out["has_target"] = True
            out["target_url"] = f"https://www.ebi.ac.uk/chembl/target_report_card/{tcid}/"
            mechs = _get_json(f"{CHEMBL}/mechanism?target_chembl_id={tcid}"
                              "&format=json&limit=200").get("mechanisms", [])
            mols: dict = {}
            for m in mechs:
                cid = m.get("molecule_chembl_id")
                if cid:
                    ph = m.get("max_phase")
                    mols[cid] = float(ph) if ph is not None else 0.0
            if mols:
                top_cid = max(mols, key=lambda c: mols[c])
                max_ph  = mols[top_cid]
                out["drugs_count"] = len(mols)
                out["max_phase"]   = max_ph
                # Use _phase_label so a withdrawn lead (max_ph=-1) renders
                # "Withdrawn" rather than the nonsensical "Phase -1".
                out["phase_label"] = (_phase_label(max_ph)
                                      or _PHASE_NAME.get(int(max_ph), f"Phase {max_ph:g}"))
                top_mol = _get_json(f"{CHEMBL}/molecule/{top_cid}?format=json")
                # Resolve salt/form to the parent active moiety so the developer
                # lookup matches the innovator label (e.g. NILOTINIB HYDROCHLORIDE
                # MONOHYDRATE -> NILOTINIB / Tasigna / Novartis). Without this the
                # openFDA lookup misses on the raw salt-form string.
                parent  = _canonical_parent(top_mol)
                top_drug = parent.get("pref_name") or top_mol.get("pref_name") or top_cid
                out["top_drug"] = top_drug
                # Originator of the most-advanced drug (only when clinical-grade)
                if max_ph >= 1 and top_drug and top_drug != top_cid:
                    # First-word generic mirrors _fda_generic_name's convention,
                    # stripping any residual salt/form suffix for the FDA lookup.
                    comp = _fda_company(top_drug, top_drug.split()[0].lower())
                    out["company"]  = comp.get("company", "")
                    out["app_type"] = comp.get("app_type", "")
    except Exception:
        pass

    with _pipeline_lock:
        _pipeline_cache[g] = out
        _cap_cache(_pipeline_cache)
    return out


# ── Full competitive landscape per target (ChEMBL + openFDA + ClinicalTrials.gov) ──

_CT_ACTIVE = "RECRUITING,ACTIVE_NOT_RECRUITING,NOT_YET_RECRUITING,ENROLLING_BY_INVITATION"
_PHASE_ORD = {"PHASE4": 4, "PHASE3": 3, "PHASE2": 2, "PHASE1": 1, "EARLY_PHASE1": 0.5}
# Industry-average remaining time-to-market by current phase (rough, labelled as estimate).
_PHASE_ETA = {4: "On market", 3: "~1–3 yr to filing", 2: "~3–6 yr",
              1: "~6–9 yr", 0.5: "~8–12 yr", 0: "preclinical"}
_landscape_cache: dict = {}
_landscape_lock = threading.Lock()


def _ctgov_dev_timing(drug: str) -> dict:
    """Best ongoing trial for a drug → lead sponsor (who develops it) + readout year
    (the time window). Prefers industry-sponsored, most-advanced, soonest-completing."""
    out = {"sponsor": "", "sponsor_class": "", "phase": 0.0, "readout_year": "", "n_active": 0}
    try:
        url = ("https://clinicaltrials.gov/api/v2/studies?query.intr=" + urllib.parse.quote(drug)
               + "&filter.overallStatus=" + _CT_ACTIVE + "&pageSize=20"
               + "&fields=protocolSection.sponsorCollaboratorsModule.leadSponsor,"
                 "protocolSection.designModule.phases,"
                 "protocolSection.statusModule.primaryCompletionDateStruct,"
                 "protocolSection.statusModule.completionDateStruct")
        studies = _get_json(url).get("studies", [])
    except Exception:
        studies = []
    out["n_active"] = len(studies)
    best = None
    for s in studies:
        ps = s.get("protocolSection", {})
        sp = ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {})
        phs = ps.get("designModule", {}).get("phases", []) or []
        ph = max((_PHASE_ORD.get(p, 0) for p in phs), default=0.0)
        st = ps.get("statusModule", {})
        date = (st.get("primaryCompletionDateStruct", {}).get("date")
                or st.get("completionDateStruct", {}).get("date") or "")
        year = date[:4] if len(date) >= 4 and date[:4].isdigit() else ""
        is_ind = 1 if sp.get("class") == "INDUSTRY" else 0
        # rank: industry first, then highest phase, then soonest readout
        key = (is_ind, ph, -(int(year) if year else 9999))
        if best is None or key > best[0]:
            best = (key, sp.get("name", ""), sp.get("class", ""), ph, year)
    if best:
        _, name, cls, ph, year = best
        out.update(sponsor=name, sponsor_class=cls, phase=ph, readout_year=year)
    return out


_THERAPEUTIC = {"DRUG", "BIOLOGICAL", "GENETIC", "COMBINATION_PRODUCT", "DIETARY_SUPPLEMENT"}
_CT_LIVE = {"RECRUITING", "ACTIVE_NOT_RECRUITING", "NOT_YET_RECRUITING", "ENROLLING_BY_INVITATION"}
_CT_STOP = {"TERMINATED", "WITHDRAWN", "SUSPENDED"}


def _ctgov_disease_programs(disease: str, max_n: int = 12) -> dict:
    """Who is developing drugs FOR a disease (condition-anchored, not gene-anchored).
    Answers 'which companies have programs in this indication' — deduped per drug,
    industry-first, with active/completed/discontinued state and total trial count."""
    out = {"count": 0, "total": 0, "items": []}
    if not disease:
        return out
    try:
        url = ("https://clinicaltrials.gov/api/v2/studies?query.cond=" + urllib.parse.quote(disease)
               + "&filter.advanced=" + urllib.parse.quote("AREA[StudyType]INTERVENTIONAL")
               + "&pageSize=80&countTotal=true&sort=LastUpdatePostDate:desc"
               + "&fields=protocolSection.armsInterventionsModule.interventions,"
                 "protocolSection.sponsorCollaboratorsModule.leadSponsor,"
                 "protocolSection.designModule.phases,"
                 "protocolSection.statusModule.overallStatus")
        data = _get_json(url)
        out["total"] = data.get("totalCount", 0)
        studies = data.get("studies", [])
    except Exception:
        return out
    agg: dict = {}
    for s in studies:
        ps = s.get("protocolSection", {})
        sp = ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {})
        cls = sp.get("class", "")
        phs = ps.get("designModule", {}).get("phases", []) or []
        ph = max((_PHASE_ORD.get(p, 0) for p in phs), default=0.0)
        status = ps.get("statusModule", {}).get("overallStatus", "")
        for iv in ps.get("armsInterventionsModule", {}).get("interventions", []):
            if iv.get("type") not in _THERAPEUTIC:
                continue
            dn = (iv.get("name") or "").strip()
            low = dn.lower()
            if not dn or low in ("placebo", "saline", "standard of care", "normal saline"):
                continue
            r = agg.setdefault(low, {"drug": dn, "sponsor": "", "sponsor_class": "",
                                     "phase": 0.0, "live": False})
            r["phase"] = max(r["phase"], ph)
            if cls == "INDUSTRY" or not r["sponsor"]:
                r["sponsor"], r["sponsor_class"] = sp.get("name", r["sponsor"]), cls or r["sponsor_class"]
            if status in _CT_LIVE:
                r["live"] = True
    items = sorted(agg.values(), key=lambda r: (0 if r["sponsor_class"] == "INDUSTRY" else 1,
                                                0 if r["live"] else 1, -r["phase"]))
    for r in items:
        r["phase_label"] = _phase_label(r["phase"]) if r["phase"] else "—"
    out["count"] = len(items)
    out["items"] = [{"drug": r["drug"], "sponsor": r["sponsor"], "sponsor_class": r["sponsor_class"],
                     "phase_label": r["phase_label"], "live": r["live"]} for r in items[:max_n]]
    return out


def _drug_program(drug: str) -> dict:
    """A drug's full trial program: total trials, whether it has an open-label EXTENSION,
    and whether an EXPANDED-ACCESS / compassionate-use protocol exists (pre-approval
    commercial-intent signal). Catches extension/OLE trials registered under the disease
    umbrella that a gene-only search misses (e.g. Stealth's elamipretide POLG extension)."""
    out = {"total_trials": 0, "has_extension": False, "expanded_access": False}
    try:
        url = ("https://clinicaltrials.gov/api/v2/studies?query.intr=" + urllib.parse.quote(drug)
               + "&pageSize=60&countTotal=true"
               + "&fields=protocolSection.identificationModule.briefTitle,"
                 "protocolSection.statusModule.overallStatus,protocolSection.designModule.studyType")
        d = _get_json(url)
        out["total_trials"] = d.get("totalCount", 0) or len(d.get("studies", []))
        for s in d.get("studies", []):
            ps = s.get("protocolSection", {})
            title = (ps.get("identificationModule", {}).get("briefTitle") or "").lower()
            stype = ps.get("designModule", {}).get("studyType", "")
            status = ps.get("statusModule", {}).get("overallStatus", "")
            if "extension" in title or "open-label extension" in title or "open label extension" in title:
                out["has_extension"] = True
            if stype == "EXPANDED_ACCESS" or status == "AVAILABLE":
                out["expanded_access"] = True
    except Exception:
        pass
    return out


def _ctgov_clinical_assets(terms, max_n: int = 10) -> dict:
    """Interventional therapeutic trials for one or more gene/disease terms, AGGREGATED
    PER DRUG across ALL of them.

    Searching the gene symbol alone misses trials registered under the DISEASE (e.g.
    elamipretide's POLG programs are tagged 'Primary Mitochondrial Myopathy', not 'POLG'),
    so callers pass the gene + its lead disease names. Surfaces the graveyard too: a drug
    is 'discontinued' (with the CT.gov whyStopped reason) when it has a terminated trial
    and nothing live — so 'lack of efficacy' failures aren't hidden by a sibling completed trial."""
    out = {"count": 0, "items": [], "n_active": 0, "n_completed": 0, "n_discontinued": 0}
    if isinstance(terms, str):
        terms = [terms]
    studies, seen_nct = [], set()
    for term in [t for t in terms if t][:4]:
        try:
            url = ("https://clinicaltrials.gov/api/v2/studies?query.term=" + urllib.parse.quote(term)
                   + "&filter.advanced=" + urllib.parse.quote("AREA[StudyType]INTERVENTIONAL")
                   + "&pageSize=60&sort=LastUpdatePostDate:desc"
                   + "&fields=protocolSection.identificationModule.nctId,"
                     "protocolSection.armsInterventionsModule.interventions,"
                     "protocolSection.sponsorCollaboratorsModule.leadSponsor,"
                     "protocolSection.designModule.phases,"
                     "protocolSection.statusModule.overallStatus,"
                     "protocolSection.statusModule.whyStopped")
            for s in _get_json(url).get("studies", []):
                nct = s.get("protocolSection", {}).get("identificationModule", {}).get("nctId", "")
                if nct and nct not in seen_nct:
                    seen_nct.add(nct); studies.append(s)
        except Exception:
            pass
    if not studies:
        return out

    agg: dict = {}   # drug -> aggregated record across its trials
    for s in studies:
        ps = s.get("protocolSection", {})
        sp = ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {})
        cls = sp.get("class", "")
        phs = ps.get("designModule", {}).get("phases", []) or []
        ph = max((_PHASE_ORD.get(p, 0) for p in phs), default=0.0)
        st = ps.get("statusModule", {})
        status = st.get("overallStatus", "")
        why = " ".join((st.get("whyStopped") or "").split())
        nct = ps.get("identificationModule", {}).get("nctId", "")
        for iv in ps.get("armsInterventionsModule", {}).get("interventions", []):
            if iv.get("type") not in _THERAPEUTIC:
                continue
            dn = (iv.get("name") or "").strip()
            low = dn.lower()
            if not dn or low in ("placebo", "saline", "standard of care", "normal saline"):
                continue
            r = agg.setdefault(low, {"drug": dn, "sponsor": "", "sponsor_class": "",
                                     "phase": 0.0, "has_live": False, "has_stop": False,
                                     "has_completed": False, "why_stopped": "", "nct": "", "stop_nct": ""})
            if ph > r["phase"]:
                r["phase"] = ph
            if cls == "INDUSTRY" or not r["sponsor"]:
                r["sponsor"], r["sponsor_class"] = sp.get("name", r["sponsor"]), cls or r["sponsor_class"]
            if status in _CT_LIVE:
                r["has_live"] = True; r["nct"] = r["nct"] or nct
            elif status == "COMPLETED":
                r["has_completed"] = True; r["nct"] = r["nct"] or nct
            elif status in _CT_STOP:
                r["has_stop"] = True; r["stop_nct"] = r["stop_nct"] or nct
                if why and not r["why_stopped"]:
                    r["why_stopped"] = why

    items = []
    for r in agg.values():
        if r["has_live"]:
            state = "active"
        elif r["has_stop"] and not r["has_completed"]:
            state = "discontinued"
        elif r["has_stop"] and r["has_completed"]:
            # ran a trial to completion AND stopped another — the stop (often efficacy) is the BD signal
            state = "discontinued" if r["why_stopped"] else "completed"
        elif r["has_completed"]:
            state = "completed"
        else:
            state = "other"
        items.append({
            "drug": r["drug"], "sponsor": r["sponsor"], "sponsor_class": r["sponsor_class"],
            "phase": r["phase"], "phase_label": _phase_label(r["phase"]) if r["phase"] else "—",
            "state": state, "failed": state == "discontinued",
            "why_stopped": r["why_stopped"],
            "nct": r["stop_nct"] if state == "discontinued" else r["nct"],
        })

    rank = {"active": 0, "completed": 1, "discontinued": 2, "other": 3}
    items.sort(key=lambda x: (0 if x["sponsor_class"] == "INDUSTRY" else 1,
                              rank[x["state"]], -x["phase"]))
    out["n_active"] = sum(1 for i in items if i["state"] == "active")
    out["n_completed"] = sum(1 for i in items if i["state"] == "completed")
    out["n_discontinued"] = sum(1 for i in items if i["state"] == "discontinued")
    out["count"] = len(items)
    shown = items[:max_n]
    # Enrich each shown drug with its full program (extension / expanded access) — catches
    # OLE / compassionate-use trials registered under the disease, not the gene.
    progs = list(_POOL.map(lambda it: _drug_program(it["drug"]), shown))
    for it, pg in zip(shown, progs):
        it["total_trials"] = pg["total_trials"]
        it["has_extension"] = pg["has_extension"]
        it["expanded_access"] = pg["expanded_access"]
    out["items"] = shown
    return out


def _competitor(cid: str, max_phase: float) -> dict:
    """One competitor molecule against the target: name, phase, developer, time window."""
    mol = _get_json(f"{CHEMBL}/molecule/{cid}?format=json")
    parent = _canonical_parent(mol)
    name = parent.get("pref_name") or mol.get("pref_name") or cid
    phase_label = _phase_label(max_phase)
    row = {"drug": name, "chembl_id": parent.get("molecule_chembl_id", cid),
           "max_phase": max_phase, "phase_label": phase_label,
           "developer": "", "developer_src": "", "time_window": _PHASE_ETA.get(int(max_phase) if max_phase else 0, ""),
           "first_approval": parent.get("first_approval")}
    if max_phase >= 4:
        comp = _fda_company(name, name.split()[0].lower())
        row["developer"] = comp.get("company", "")
        row["developer_src"] = "openFDA originator" if comp.get("app_type") in ("NDA", "BLA") else "FDA label"
        row["time_window"] = ("On market" + (f" (since {parent.get('first_approval')})"
                              if parent.get("first_approval") else ""))
    else:
        ct = _ctgov_dev_timing(name)
        if ct["sponsor"]:
            row["developer"] = ct["sponsor"]
            row["developer_src"] = f"ClinicalTrials.gov ({ct['sponsor_class'].lower() or 'sponsor'})"
        if ct["readout_year"]:
            row["time_window"] = f"trial readout ~{ct['readout_year']}"
        row["active_trials"] = ct["n_active"]
    return row


def target_landscape(gene: str) -> dict:
    """Full competitor set hitting a target: every drug with a known mechanism,
    sorted by phase, each with developer (openFDA/CT.gov) and a time-to-launch window."""
    g = (gene or "").strip().upper()
    if not g:
        return {"gene": gene, "competitors": [], "count": 0}
    with _landscape_lock:
        if g in _landscape_cache:
            return _landscape_cache[g]
    out = {"gene": g, "target_url": "", "competitors": [], "count": 0}
    try:
        ts = _get_json(f"{CHEMBL}/target/search?q={urllib.parse.quote(g)}"
                       "&format=json&limit=5").get("targets", [])
        human = [t for t in ts if t.get("organism") == "Homo sapiens"
                 and t.get("target_type") == "SINGLE PROTEIN"]
        tcid = (human or ts or [{}])[0].get("target_chembl_id")
        if tcid:
            out["target_url"] = f"https://www.ebi.ac.uk/chembl/target_report_card/{tcid}/"
            mechs = _get_json(f"{CHEMBL}/mechanism?target_chembl_id={tcid}"
                              "&format=json&limit=200").get("mechanisms", [])
            mols: dict = {}
            for m in mechs:
                cid = m.get("molecule_chembl_id")
                if cid:
                    ph = m.get("max_phase")
                    mols[cid] = max(mols.get(cid, 0.0), float(ph) if ph is not None else 0.0)
            top = sorted(mols.items(), key=lambda kv: -kv[1])[:12]
            comps = list(_POOL.map(lambda kv: _competitor(kv[0], kv[1]), top))
            # Dedupe by drug name (salt + parent canonicalize to the same name);
            # keep the most-advanced phase entry.
            comps.sort(key=lambda c: -c["max_phase"])
            seen, uniq = set(), []
            for c in comps:
                k = (c["drug"] or "").strip().lower()
                if k and k not in seen:
                    seen.add(k); uniq.append(c)
            out["competitors"] = uniq[:10]
            out["count"] = len(seen)
    except Exception:
        pass
    with _landscape_lock:
        _landscape_cache[g] = out
        _cap_cache(_landscape_cache)
    return out


# ── Refresh (background thread) ───────────────────────────────────────────────

_refresh_lock   = threading.Lock()
_refresh_status = {"running": False, "last": None, "error": None}


def _run_refresh() -> None:
    with _refresh_lock:
        _refresh_status.update(running=True, error=None)
    try:
        r = subprocess.run([PY, str(ROOT / "radar.py")],
                           capture_output=True, text=True, timeout=360)
        if r.returncode != 0:
            _refresh_status["error"] = r.stderr[-600:] or "radar.py failed"
        else:
            subprocess.run([PY, str(ROOT / "report.py")],
                           capture_output=True, text=True, timeout=60)
            _refresh_status["last"] = "ok"
    except Exception as e:
        _refresh_status["error"] = str(e)
    finally:
        _refresh_status["running"] = False


# ── Embedded SPA ──────────────────────────────────────────────────────────────

DASHBOARD_HTML = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Genetic Validation Radar</title>
<style>
:root{
  --s1:4px;--s2:8px;--s3:16px;--s4:24px;
  --t-meta:11px;--t-body:13px;--t-sec:15px;--t-head:18px;
  --c-text:#1b2430;--c-muted:#5f6b7a;--c-line:#dde3ed;--c-bg:#f0f4f8;--c-surface:#fff;
  --c-genetic:#1d7f50;--c-genetic-bg:#e9f3ee;
  --c-clinical:#2563eb;--c-clinical-bg:#e8f0fd;
  --c-warn:#a05a00;--c-warn-bg:#fdf3e3;
  --c-fail:#b3261e;--c-fail-bg:#fceceb;
}
.num{font-variant-numeric:tabular-nums}
*{box-sizing:border-box;margin:0;padding:0}
body{font:14px/1.6 -apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,sans-serif;background:var(--c-bg);color:var(--c-text)}
.wrap{max-width:1100px;margin:0 auto;padding:0 20px}
header{background:#fff;border-bottom:1px solid #dde3ed;padding:16px 0 12px;position:sticky;top:0;z-index:100;box-shadow:0 1px 4px rgba(0,0,0,.06)}
h1{font-size:21px;letter-spacing:-.3px;color:#0f1a2b}
.tagline{color:#536175;font-size:12px;margin-top:1px}
.header-row{display:flex;align-items:flex-start;justify-content:space-between;gap:14px;flex-wrap:wrap}
.stats-row{display:flex;gap:8px;flex-wrap:wrap;padding-top:2px}
.stat{background:#eef3fb;border-radius:20px;padding:3px 12px;font-size:12px;color:#2a4060;font-weight:600;white-space:nowrap}
.stat span{color:#5a7090;font-weight:400}
.search-wrap{margin-top:11px;display:flex;gap:7px;flex-wrap:wrap;align-items:center}
#drug-input{flex:1;min-width:240px;border:1.5px solid #c8d5e8;border-radius:8px;padding:7px 13px;font-size:13.5px;outline:none;transition:border .15s;font-family:inherit}
#drug-input:focus{border-color:var(--c-clinical)}
.btn{padding:7px 15px;border-radius:8px;border:none;cursor:pointer;font-size:13px;font-weight:600;transition:all .15s;font-family:inherit}
.btn-p{background:var(--c-clinical);color:#fff}.btn-p:hover{background:#1f54cc}
.btn-s{background:#f0f4f8;color:#3a4a60;border:1.5px solid #c8d5e8}.btn-s:hover{background:#e3eaf5}
.btn:disabled{opacity:.55;cursor:default}
main{padding:22px 0 60px}
.hero-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(130px,1fr));gap:10px;margin-bottom:22px}
.hstat{background:#fff;border:1px solid #dde3ed;border-radius:10px;padding:13px 15px;text-align:center}
.hstat .num{font-size:27px;font-weight:700;line-height:1.1}
.hstat .lbl{font-size:11px;color:#6b7688;margin-top:2px;text-transform:uppercase;letter-spacing:.04em}
.hstat.a .num{color:#1d7f50}
.sec-title{font-size:var(--t-meta);text-transform:uppercase;letter-spacing:.07em;color:var(--c-muted);margin:20px 0 9px;font-weight:700}
.card{background:#fff;border:1px solid #dde3ed;border-radius:10px;padding:15px 17px;margin-bottom:13px;box-shadow:0 1px 2px rgba(0,0,0,.03)}
.card h3{font-size:var(--t-sec);margin-bottom:2px}
.card .meta{color:#6b7688;font-size:12px;margin-bottom:11px;line-height:1.5}
.ot-link{font-size:11px;font-weight:400;margin-left:7px;color:var(--c-clinical)}
table{width:100%;border-collapse:collapse}
table{font-variant-numeric:tabular-nums}
th{text-align:left;font-size:10.5px;text-transform:uppercase;letter-spacing:.04em;color:var(--c-muted);border-bottom:1px solid #eef1f6;padding:6px 7px;white-space:nowrap}
td{padding:7px 7px;border-bottom:1px solid #f0f4f8;vertical-align:top;font-size:12.5px}
:focus-visible{outline:2px solid var(--c-clinical);outline-offset:1px;border-radius:3px}
tr:last-child td{border-bottom:none}
tbody tr:hover{background:#f6f9fd}
td.score{font-weight:600;color:var(--c-text);font-variant-numeric:tabular-nums}
.gr{display:inline-block;border-radius:5px;padding:1px 6px;font-weight:700;font-size:11px;color:#fff}
.grA{background:var(--c-genetic)}.grB{background:var(--c-warn)}.grC{background:var(--c-muted)}
.gr{border:1px solid rgba(0,0,0,.14)}
.src a,.ot-ev a{color:var(--c-clinical);text-decoration:none;font-size:11.5px}
.src a:hover,.ot-ev a:hover{text-decoration:underline}
.sub{color:var(--c-muted);font-size:var(--t-meta);line-height:1.4}
.tag{display:inline-block;background:#eef3fb;border-radius:4px;padding:1px 7px;font-size:11px;color:#2a4060;margin:1px;font-family:monospace}
.drug-hdr{background:#fff;border:1px solid #dde3ed;border-radius:10px;padding:16px 18px;margin-bottom:14px}
.drug-name{font-size:var(--t-head);font-weight:700;color:var(--c-text)}
.drug-sub{color:#536175;font-size:12.5px;margin-top:4px}
.drug-dev{font-size:13px;color:#3a4a60;margin:7px 0 2px;padding:7px 11px;background:#f7f9fc;border:1px solid #e9eef6;border-radius:7px}
.dev-caveat{font-size:11.5px;color:var(--c-warn);background:var(--c-warn-bg);border:1px solid #f0e0c0;border-radius:6px;padding:5px 10px;margin:5px 0 2px;line-height:1.45}
.loading{color:var(--c-muted);padding:36px;text-align:center;font-size:14px}
.spinner{width:22px;height:22px;border:2.5px solid #dde3ed;border-top-color:var(--c-clinical);border-radius:50%;margin:0 auto 12px;animation:spin .8s linear infinite}
@keyframes spin{to{transform:rotate(360deg)}}
.step-title{font-size:14px;font-weight:600;color:var(--c-text);margin-bottom:10px}
.steps{list-style:none;max-width:340px;margin:0 auto;text-align:left}
.steps li{font-size:12.5px;color:var(--c-muted);padding:3px 0;transition:color .2s}
.steps li.done{color:var(--c-genetic)}
.steps li.now{color:var(--c-text);font-weight:500}
.step-ic{display:inline-block;width:16px}
.error{color:var(--c-fail);padding:18px;background:var(--c-fail-bg);border-radius:8px;margin:14px 0;font-size:13px}
.run-meta{color:var(--c-muted);font-size:11px;margin-top:14px}
.explain{font-size:12px;color:#536175;margin-bottom:11px;line-height:1.55}
.pill{display:inline-block;background:#eef3fb;border-radius:15px;padding:2px 9px;font-size:11.5px;color:#3a4a60;margin-right:5px}
.conn{font-size:11px;color:#6b7688}
.opp-link{color:var(--c-text);text-decoration:none;border-bottom:1px dotted #9aa9c0;cursor:pointer;padding:2px 0;display:inline-block}
.opp-link::after{content:" ›";color:#9aa9c0;font-weight:700}
.opp-link:hover{color:var(--c-clinical);border-bottom-color:var(--c-clinical)}
.opp-link:hover::after{color:var(--c-clinical)}
.ds-row{display:flex;align-items:center;gap:9px;padding:3px 0;font-size:12px}
.ds-label{flex:0 0 230px;color:#3a4a60}
.ds-bar{flex:1;height:7px;background:#eef1f6;border-radius:4px;overflow:hidden}
.ds-bar>span{display:block;height:100%;border-radius:4px}
.ds-score{flex:0 0 34px;text-align:right;color:#1b2430;font-weight:500}
.pipe-white{display:inline-block;background:var(--c-genetic-bg);color:var(--c-genetic);border-radius:5px;padding:1px 7px;font-weight:600;font-size:var(--t-meta)}
.pipe-active{display:inline-block;background:var(--c-clinical-bg);color:var(--c-clinical);border-radius:5px;padding:1px 7px;font-weight:600;font-size:var(--t-meta)}
td.pipe{white-space:nowrap}
.verdict{background:#fff;border:1px solid #dde3ed;border-radius:10px;padding:15px 18px;margin-bottom:14px;box-shadow:0 1px 3px rgba(20,30,50,.05)}
.verdict-top{display:flex;align-items:center;gap:11px;flex-wrap:wrap;margin-bottom:7px}
.verdict-tag{color:#fff;font-weight:700;font-size:12px;letter-spacing:.04em;border-radius:6px;padding:3px 10px;white-space:nowrap}
.verdict-head{font-size:var(--t-sec);font-weight:600;color:var(--c-text)}
.verdict-why{font-size:13px;color:#3a4a60;line-height:1.55}
.approved{font-size:12.5px;color:#3a4a60;margin:7px 0 2px;padding:7px 11px;background:#f4f7ec;border:1px solid #e6edd5;border-radius:7px;line-height:1.5}
.approved-lbl{display:inline-block;background:#5a7d1a;color:#fff;border-radius:4px;padding:0 7px;font-size:10.5px;font-weight:700;text-transform:uppercase;letter-spacing:.04em;margin-right:6px}
.grade-counts{margin-left:9px;text-transform:none;letter-spacing:0}
.drug-sub a{color:#2563eb;text-decoration:none}
.rec{margin-top:9px;padding:8px 11px;background:#f7f9fc;border:1px solid #e6edf6;border-radius:7px;font-size:12.5px;color:#3a4a60;line-height:1.5}
.rec-lbl{display:inline-block;background:#1f3a5f;color:#fff;border-radius:4px;padding:0 7px;font-size:10.5px;font-weight:700;text-transform:uppercase;letter-spacing:.04em;margin-right:6px}
.star{background:none;border:none;cursor:pointer;font-size:16px;line-height:1;color:#c0c8d4;padding:6px 8px;transition:color .12s}
.star:hover{color:#f0a500}
.star.on{color:#f0a500}
.star-inline{font-size:19px;margin-left:auto}
.wl-card{position:relative}
.wl-tag{display:inline-block;border-radius:5px;padding:1px 8px;font-weight:700;font-size:11px;margin-right:8px}
.wl-rec{margin-top:6px;font-size:12px;color:#3a4a60;background:#f7f9fc;border-radius:6px;padding:6px 9px}
.wl-card a{color:#2563eb;text-decoration:none}
tr.on-label{background:#f7f8fa;color:#8a93a3}
tr.on-label strong{color:#6b7688;font-weight:600}
.on-label-lbl{display:inline-block;background:#e3e7ee;color:#6b7688;border-radius:4px;padding:0 6px;font-size:9.5px;font-weight:700;text-transform:uppercase;letter-spacing:.03em;margin-left:6px;vertical-align:middle}
.off-area-lbl{display:inline-block;background:var(--c-warn-bg);color:var(--c-warn);border-radius:4px;padding:0 6px;font-size:9.5px;font-weight:700;text-transform:uppercase;letter-spacing:.03em;margin-left:6px;vertical-align:middle;cursor:help}
.exploit-note{color:var(--c-warn);margin-top:2px;font-size:11px}
tr.weak-row{display:none}
tr.weak-row.shown{display:table-row}
.need-caveat{font-size:11px;color:#8a93a3;margin-top:4px;line-height:1.4;cursor:help}
.verdict-legend{margin-top:9px}
.verdict-legend summary{cursor:pointer;font-size:12px;color:#536175;user-select:none}
.verdict-legend summary:hover{color:#2563eb}
.verdict-legend ul{list-style:none;margin:8px 0 2px;padding:0;display:flex;flex-direction:column;gap:5px}
.verdict-legend li{font-size:12px;color:#3a4a60;line-height:1.4}
.verdict-legend .vl-pill{display:inline-block;color:#fff;font-weight:700;font-size:10px;letter-spacing:.03em;border-radius:5px;padding:1px 7px;margin-right:7px;white-space:nowrap}
.validation{border-left:4px solid #1d7f50}
.val-tag{display:inline-block;background:#1d7f50;color:#fff;border-radius:5px;padding:2px 9px;font-weight:700;font-size:11px;margin-right:8px;letter-spacing:.03em}
.validation a{color:var(--c-clinical);text-decoration:none}
.crumbs{font-size:12px;color:var(--c-muted);margin-bottom:12px;display:flex;align-items:center;gap:6px;flex-wrap:wrap}
.crumbs a{color:var(--c-clinical);text-decoration:none}
.crumbs a:hover{text-decoration:underline}
.crumb-sep{color:#b8c2d0}
.crumb-cur{color:var(--c-text);font-weight:500}
</style>
</head>
<body>
<header>
<div class="wrap">
  <div class="header-row">
    <div>
      <h1>🧬 Genetic Validation Radar</h1>
      <p class="tagline">Genetically-validated, undrugged targets in high-unmet-need diseases</p>
    </div>
    <div id="stats" class="stats-row"></div>
  </div>
  <div class="search-wrap">
    <input id="drug-input" type="text"
      placeholder="Search a drug (venetoclax, tofersen…) or a gene / mutation (POLG, LRRK2, SOD1…)" />
    <button class="btn btn-p" onclick="searchDrug()">Search →</button>
    <button class="btn btn-s" onclick="showRadar()">← Radar</button>
    <button class="btn btn-s" id="watch-btn" onclick="showWatchlist()">⭐ Watchlist</button>
    <button class="btn btn-s" id="refresh-btn" onclick="triggerRefresh()">↺ Refresh data</button>
    <button class="btn btn-s" onclick="window.open('/report','_blank')">↗ Open report</button>
  </div>
</div>
</header>

<main><div class="wrap" id="content"><div class="loading">⏳ Loading radar data…</div></div></main>

<footer style="border-top:1px solid #dde3ed;padding:12px 0 24px;color:#9aa4b5;font-size:11px">
  <div class="wrap">
    Genetic evidence ≈ 85% of the early drug-success edge (Minikel/Nelson 2024).
    Sources: Open Targets Platform · ClinicalTrials.gov v2 · openFDA FAERS · ChEMBL.
    Not investment or medical advice.
  </div>
</footer>

<script>
"use strict";
let _radar = null;
let _watched = new Set();
let _lastDrug = null;

// Five-level BD verdict ladder (ranked). Mirrors _bd_verdict in server.py.
const VERDICT_LADDER = [
  ['HIGH-INTEREST',   '#1d7f50', 'Strong human-genetic expansion signal (Mendelian-grade)', 'Prioritise diligence'],
  ['WORTH A LOOK',    '#2563eb', 'Moderate genetic signal — credible but not Mendelian',     'Validate then decide'],
  ['PHARMACOLOGY-LED','#a36500', 'Proven target, but only modest/GWAS genetic support',      'Monitor only'],
  ['FRONTIER',        '#7c3aed', 'Undrugged target with genetic signal — higher risk/reward','Early science first'],
  ['LIMITED SIGNAL',  '#8a93a3', 'No credible genetic expansion past the noise floor',        'Pass'],
];

function verdictLegend(){
  const rows = VERDICT_LADDER.map(([tag,col,gloss,act]) =>
    `<li><span class="vl-pill" style="background:${col}">${esc(tag)}</span>${esc(gloss)} — <em>${esc(act)}</em></li>`
  ).join('');
  return `<details class="verdict-legend"><summary>What do these verdicts mean?</summary>
    <ul>${rows}</ul></details>`;
}

function copyBrief(btn){
  const d = _lastDrug; if (!d) return;
  const v = d.verdict||{}, dev = d.developer||{}, tp = d.target_pipeline||{};
  const L = [];
  L.push(`GENETIC VALIDATION RADAR — BD BRIEF`);
  L.push(`Drug: ${d.drug||''}${d.drug_note?' ('+d.drug_note+')':''}`);
  if (dev.company) L.push(`Developer/originator: ${dev.company}${dev.brands&&dev.brands.length?' (brand: '+dev.brands.join(', ')+')':''}`);
  if (dev.status)  L.push(`Status: ${dev.status}${dev.first_approval?' '+dev.first_approval:''}`);
  L.push('');
  L.push(`VERDICT: ${v.tag||'—'}`);
  if (v.headline) L.push(v.headline);
  if (v.rationale) L.push(v.rationale);
  if (v.recommendation) L.push(`${v.action||'Recommendation'}: ${v.recommendation}`);
  L.push('');
  L.push(`Primary target: ${tp.gene||'—'}`);
  if (tp.drugs_count) L.push(`Competitive pipeline: ${tp.drugs_count} drug(s) with known mechanism, most advanced ${tp.phase_label||''}${tp.top_drug?' ('+tp.top_drug+(tp.company?', '+tp.company:'')+')':''}`);
  else if (tp.has_target) L.push(`Competitive pipeline: competitively open (no approved-mechanism drug in ChEMBL)`);
  L.push('');
  L.push(`Top genetics-validated expansion candidates:`);
  (d.opportunities||[]).forEach(o => {
    L.push(`  - ${o.disease_name||''}${o.on_label?' (ON LABEL — drug’s own indication)':''} | grade ${o.grade||'?'} | ${o.genetic_tier||''} | score ${(o.genetic_score||0).toFixed(2)} | ${o.ot_evidence||''}`);
  });
  L.push('');
  L.push(`Sources: Open Targets, ChEMBL, openFDA${d.as_of?' · data as of '+d.as_of.substring(0,10):''}`);
  _copyText(L.join('\n'), btn, '📋 Copy brief');
}

function copyBriefJSON(btn){
  if (!_lastDrug) return;
  _copyText(JSON.stringify(_lastDrug, null, 2), btn, '{ } Copy JSON');
}

function _copyText(text, btn, label){
  const done = ok => { btn.textContent = ok ? '✓ Copied' : '⚠ Copy failed';
    setTimeout(() => { btn.textContent = label; }, 1600); };
  if (navigator.clipboard && navigator.clipboard.writeText){
    navigator.clipboard.writeText(text).then(() => done(true)).catch(() => done(false));
  } else {
    try { const ta = document.createElement('textarea'); ta.value = text;
      document.body.appendChild(ta); ta.select(); document.execCommand('copy');
      document.body.removeChild(ta); done(true);
    } catch(e){ done(false); }
  }
}

const esc = s => String(s??'').replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;');
const escAttr = s => String(s??'').replace(/&/g,'&amp;').replace(/'/g,'&#39;').replace(/"/g,'&quot;').replace(/</g,'&lt;');
const grade = g => `<span class="gr gr${g}">${g}</span>`;

// ── Opportunity drill-down ────────────────────────────────────────
let _restoreView = null;   // re-render the view we drilled in from
let _oppBack = null;
let _crumbs = [];          // breadcrumb stack: [{label, go}]
let _oppParent = [];       // crumb path of whatever opened an opportunity
function crumbBar(){
  if (!_crumbs || _crumbs.length < 2) return '';
  return '<nav class="crumbs">' + _crumbs.map((c,i) =>
    i < _crumbs.length-1
      ? `<a href="#" onclick="_crumbs[${i}].go();return false">${esc(c.label)}</a><span class="crumb-sep">›</span>`
      : `<span class="crumb-cur">${esc(c.label)}</span>`
  ).join('') + '</nav>';
}
function effoOf(o){
  if (o.disease_id) return o.disease_id;
  const u = o.ot_evidence || (o.sources && o.sources.opentargets_evidence) || '';
  const p = String(u).split('/'); return p[p.length-1] || '';
}
function oppLink(o, label){
  const efo = effoOf(o);
  if (!efo) return esc(label);
  // carry the row's grade/tier/score so the detail headline matches exactly what was clicked
  const ctx = escAttr(JSON.stringify({g:o.grade||'', t:o.genetic_tier||'', s:(o.genetic_score!=null?o.genetic_score:'')}));
  return `<a href="#" class="opp-link" data-ctx='${ctx}'
    onclick="openOpportunity('${esc(o.symbol||'')}','${esc(efo)}','${escAttr(label)}',this);return false">${esc(label)}</a>`;
}
function openOpportunity(gene, efo, name, el){
  _oppBack = _restoreView;
  _oppParent = _crumbs.slice();
  let ctx = {};
  try { ctx = el ? JSON.parse(el.dataset.ctx) : {}; } catch(e){}
  startStepLoader(gene + ' × ' + (name||efo),
    ['Genetic evidence by datasource (Open Targets)','Target druggability (ChEMBL)','Clinical development in the indication'], '');
  fetch(`/api/opportunity?gene=${encodeURIComponent(gene)}&efo=${encodeURIComponent(efo)}`)
    .then(r => r.json()).then(d => {
      stopStepLoader();
      if (d.error) { document.getElementById('content').innerHTML = `<div class="error">${esc(d.error)}</div>` + backBtn(); return; }
      // The clicked row is the source of truth for the headline score/tier/grade
      // (OT's two association directions can differ); the API supplies the breakdown.
      if (ctx.g) d.grade = ctx.g;
      if (ctx.t) d.genetic_tier = ctx.t;
      if (ctx.s !== '' && ctx.s != null) d.genetic_score = ctx.s;
      renderOpportunity(d);
    }).catch(e => { stopStepLoader(); document.getElementById('content').innerHTML = `<div class="error">Failed: ${esc(e.message)}</div>` + backBtn(); });
}
function backBtn(){
  return `<button class="btn btn-s" style="margin-top:10px" onclick="oppBack()">← Back</button>`;
}
function oppBack(){ if (_oppBack) _oppBack(); else showRadar(); }

// ── Watchlist ─────────────────────────────────────────────────────
function watchStar(item, mode){
  const on = _watched.has(item.id);
  const cls = 'star' + (on ? ' on' : '') + (mode === 'inline' ? ' star-inline' : '');
  return `<button class="${cls}" data-item='${escAttr(JSON.stringify(item))}'
    title="${on ? 'Remove from watchlist' : 'Add to watchlist'}"
    onclick="toggleWatch(this)">${on ? '★' : '☆'}</button>`;
}

function toggleWatch(btn){
  let item; try { item = JSON.parse(btn.dataset.item); } catch(e){ return; }
  const on = _watched.has(item.id);
  const url = on ? '/api/watchlist/remove' : '/api/watchlist';
  const body = on ? {id: item.id} : item;
  btn.disabled = true;
  fetch(url, {method:'POST', headers:{'Content-Type':'application/json'}, body: JSON.stringify(body)})
    .then(r => r.json()).then(d => {
      _watched = new Set((d.items||[]).map(x => x.id));
      btn.disabled = false;
      // update every star on the page with this id
      document.querySelectorAll('button.star').forEach(b => {
        try { const it = JSON.parse(b.dataset.item);
          const o = _watched.has(it.id);
          b.classList.toggle('on', o); b.textContent = o ? '★' : '☆';
          b.title = o ? 'Remove from watchlist' : 'Add to watchlist';
        } catch(e){}
      });
      refreshWatchCount();
    }).catch(() => { btn.disabled = false; });
}

function renderOpportunity(d){
  const tp = d.target_pipeline || {};
  const tierCol = {Mendelian:'#1d7f50', burden:'#2563eb', GWAS:'#a36500', other:'#8a93a3'};
  const gx = `${esc(d.gene)} × ${esc(d.disease)}`;
  _crumbs = (_oppParent||[]).concat([{label:`${d.gene} × ${d.disease}`, go:()=>renderOpportunity(d)}]);
  const watchItem = {id:'opp:'+(d.gene||'')+':'+(d.efo||''), type:'opportunity', title:d.disease||'',
    tag:d.grade||'', subtitle:`${d.gene} · ${d.genetic_tier} · score ${(d.genetic_score||0).toFixed(2)}`,
    gene:d.gene||'', disease_id:d.efo||'', ot_evidence:(d.sources||{}).ot_evidence||''};

  // genetic-evidence datasource breakdown
  const genSrc = (d.datasources||[]).filter(s => s.tier!=='other');
  const otherSrc = (d.datasources||[]).filter(s => s.tier==='other');
  const srcRows = (arr) => arr.map(s => {
    const c = tierCol[s.tier]||'#8a93a3';
    const w = Math.max(4, Math.round((s.score||0)*100));
    return `<div class="ds-row">
      <span class="pill" style="background:${c}1a;color:${c};min-width:74px;text-align:center">${esc(s.tier)}</span>
      <span class="ds-label">${esc(s.label)}</span>
      <span class="ds-bar"><span style="width:${w}%;background:${c}"></span></span>
      <span class="ds-score">${(s.score||0).toFixed(2)}</span>
    </div>`;
  }).join('');

  let compLine;
  if (tp.drugs_count){
    compLine = `<span class="pipe-active">🔵 Clinically-validated target</span> — ${tp.drugs_count} drug(s), most advanced ${esc(tp.phase_label||'')}${tp.top_drug?` (${esc(tp.top_drug)}${tp.company?', '+esc(tp.company):''})`:''}`;
  } else if (tp.has_target){
    compLine = `<span class="pipe-white">⚪ Competitively open</span> — druggable target, no approved-mechanism drug in ChEMBL.`;
  } else {
    compLine = `<span class="sub">No small-molecule target record in ChEMBL (biologic / nucleic-acid target).</span>`;
  }

  let h = crumbBar() + `<div class="drug-hdr">
    <div class="verdict-top" style="margin-bottom:4px">
      ${grade(d.grade)}
      <span class="drug-name" style="font-size:18px">${gx}</span>
      ${watchStar(watchItem,'inline')}
    </div>
    <div class="drug-sub">
      <strong>${esc(d.genetic_tier)}</strong> genetic evidence · score <strong>${(d.genetic_score||0).toFixed(2)}</strong>
      ${d.therapeutic_area?` · ${esc(d.therapeutic_area)}`:''}
      ${d.gene_name?`<div class="sub" style="margin-top:2px">${esc(d.gene)}: ${esc(d.gene_name)}</div>`:''}
    </div>
  </div>

  <div class="sec-title">Genetic evidence — what's behind the score</div>
  <div class="card">
    <p class="explain">Open Targets genetic_association for <strong>${gx}</strong>, broken down by datasource.
      Tier reflects the strongest contributing source (Mendelian &gt; gene-burden &gt; GWAS).
      <a href="${esc((d.sources||{}).ot_evidence||'')}" target="_blank">Open the full evidence on Open Targets ↗</a></p>
    ${genSrc.length?srcRows(genSrc):(d.no_breakdown?'<div class="sub">Open Targets does not expose a per-datasource breakdown for this exact pair at the queried depth — the grade and score shown are carried from the radar. Use the evidence link above to inspect it on Open Targets.</div>':'<div class="sub">No genetic datasource above threshold.</div>')}
    ${otherSrc.length?`<div class="sub" style="margin:9px 0 4px">Supporting (non-genetic) evidence</div>${srcRows(otherSrc)}`:''}
  </div>

  <div class="sec-title">Target ${esc(d.gene)} — druggability</div>
  <div class="card">
    <div style="font-size:12.5px;color:#3a4a60">${compLine}</div>
    ${d.exploited_biology?`<div class="dev-caveat" style="color:#1d7f50;background:#eef6f0;border-color:#cfe6d8">↳ The protein is undrugged, but its biology IS exploited clinically: <strong>${esc(d.exploited_biology)}</strong> (synthetic lethality).</div>`:''}
    <div style="margin-top:9px">
      <button class="btn btn-s" style="font-size:12px;padding:5px 11px" onclick="loadLandscape(this,'${esc(d.gene)}')">🏁 Drugs vs ${esc(d.gene)} (target landscape)</button>
    </div><div id="landscape"></div>
  </div>

  <div class="sec-title">Clinical development in ${esc(d.disease)}
    <span class="sub" style="text-transform:none;letter-spacing:0">— who's developing for this indication</span></div>
  ${diseaseProgramsCard(d)}

  <div class="sec-title">Verify &amp; provenance</div>
  <div class="card src" style="font-size:12.5px;line-height:1.9">
    <a href="${esc((d.sources||{}).ot_evidence||'')}" target="_blank">Open Targets — evidence (this pair)</a> ·
    <a href="${esc((d.sources||{}).ot_target||'')}" target="_blank">target ${esc(d.gene)}</a> ·
    <a href="${esc((d.sources||{}).ot_disease||'')}" target="_blank">disease</a> ·
    <a href="${esc((d.sources||{}).clinicaltrials||'')}" target="_blank">ClinicalTrials.gov</a>
  </div>
  ${backBtn()}`;

  document.getElementById('content').innerHTML = h;

  function diseaseProgramsCard(d){
    const dp = d.disease_programs || {count:0, items:[]};
    if (!dp.count) return `<div class="card sub">No interventional drug programs found in ClinicalTrials.gov for this exact indication term.</div>`;
    const rows = dp.items.map(a => `<tr>
      <td><strong>${esc(a.drug)}</strong></td>
      <td>${esc(a.sponsor||'—')}${a.sponsor_class?` <span class="sub">[${esc(a.sponsor_class.toLowerCase())}]</span>`:''}</td>
      <td>${esc(a.phase_label||'')}</td>
      <td>${a.live?'<span class="pill" style="background:#2563eb1a;color:#2563eb">active</span>':'<span class="sub">—</span>'}</td>
    </tr>`).join('');
    return `<div class="card">
        <p class="explain">${dp.total||dp.count} interventional trial(s) in <strong>${esc(d.disease)}</strong> on ClinicalTrials.gov; top programs by sponsor/phase (deduped per drug). These target the disease — not necessarily ${esc(d.gene)} directly.</p>
        <table><thead><tr><th>Drug / program</th><th>Lead sponsor</th><th>Phase</th><th>Status</th></tr></thead><tbody>${rows}</tbody></table>
        <div class="sub" style="margin-top:7px"><a href="${esc((d.sources||{}).clinicaltrials||'')}" target="_blank">All ${esc(d.disease)} trials on ClinicalTrials.gov ↗</a></div>
      </div>`;
  }
}

function refreshWatchCount(){
  const b = document.getElementById('watch-btn');
  if (b) b.textContent = `⭐ Watchlist${_watched.size ? ' ('+_watched.size+')' : ''}`;
}

function loadWatchState(){
  return fetch('/api/watchlist').then(r => r.json()).then(d => {
    _watched = new Set((d.items||[]).map(x => x.id));
    refreshWatchCount();
    return d.items || [];
  }).catch(() => []);
}

function showWatchlist(){
  document.getElementById('drug-input').value = '';
  document.getElementById('content').innerHTML = '<div class="loading">⏳ Loading watchlist…</div>';
  fetch('/api/watchlist').then(r => r.json()).then(d => {
    const items = d.items || [];
    _watched = new Set(items.map(x => x.id));
    refreshWatchCount();
    if (!items.length){
      document.getElementById('content').innerHTML =
        `<div class="card" style="color:#536175">⭐ Your watchlist is empty.
         Search a molecule and click ☆ on the verdict or on an expansion indication,
         or star opportunities in the radar tables.</div>
         <button class="btn btn-s" onclick="showRadar()">← Back to Radar</button>`;
      return;
    }
    const mols = items.filter(x => x.type === 'molecule');
    const opps = items.filter(x => x.type === 'opportunity');
    let h = `<div class="sec-title">⭐ Watchlist — ${items.length} item(s)</div>`;
    const card = (it) => {
      const col = it.color || (it.tag==='A'?'#1d7f50':it.tag==='B'?'#2563eb':'#8a93a3');
      const tagTxt = it.type==='molecule' ? (it.tag||'') : ('grade '+(it.tag||'?'));
      const ev = it.ot_evidence ? ` · <a href="${esc(it.ot_evidence)}" target="_blank">OT evidence ↗</a>` : '';
      const reopen = it.type==='molecule'
        ? `<a href="#" onclick="reopenDrug('${escAttr(it.title)}');return false">re-open brief →</a>` : '';
      const rec = it.recommendation ? `<div class="wl-rec">${esc(it.action||'Next')}: ${esc(it.recommendation)}</div>` : '';
      return `<div class="card wl-card">
        <button class="star on" data-item='${escAttr(JSON.stringify(it))}'
          onclick="toggleWatch(this); this.closest('.card').remove();"
          title="Remove from watchlist" style="float:right">★</button>
        <span class="wl-tag" style="background:${col}1a;color:${col}">${esc(tagTxt)}</span>
        <strong>${esc(it.title||'')}</strong>
        <div class="sub" style="margin-top:2px">${esc(it.subtitle||'')}${ev} ${reopen}</div>
        ${rec}
        <div class="sub" style="margin-top:3px;font-size:10.5px">added ${esc((it.added_at||'').substring(0,10))}</div>
      </div>`;
    };
    if (mols.length){ h += `<div class="sub" style="margin:6px 0">Molecules</div>` + mols.map(card).join(''); }
    if (opps.length){ h += `<div class="sub" style="margin:12px 0 6px">Indications / targets</div>` + opps.map(card).join(''); }
    h += `<button class="btn btn-s" style="margin-top:10px" onclick="showRadar()">← Back to Radar</button>`;
    document.getElementById('content').innerHTML = h;
  });
}

function reopenDrug(name){
  document.getElementById('drug-input').value = name;
  searchDrug();
}

function srcLinks(src){
  return [['genetics','opentargets_evidence'],['target','opentargets_target'],
          ['trials','clinicaltrials'],['FAERS','fda_faers']]
    .filter(([,k])=>src[k])
    .map(([l,k])=>`<a href="${esc(src[k])}" target="_blank">${l}</a>`)
    .join(' · ');
}

// GAP A: reveal/hide the collapsed weak (grade-C) expansion rows in place.
function toggleWeak(btn){
  const tbl = btn.closest('.card').querySelector('table');
  if (!tbl) return;
  const rows = tbl.querySelectorAll('tr.weak-row');
  const showing = btn.dataset.open === '1';
  rows.forEach(r => r.classList.toggle('shown', !showing));
  btn.dataset.open = showing ? '0' : '1';
  const n = rows.length;
  btn.textContent = showing
    ? `▸ Show ${n} more weak (grade C) signal${n>1?'s':''}`
    : `▾ Hide ${n} weak (grade C) signal${n>1?'s':''}`;
}

function oppRow(o, showDis, withPipe){
  const dis = showDis ? `<td>${esc(o.disease||'')}</td>` : '';
  const pipe = withPipe
    ? `<td class="pipe" data-gene="${esc(o.symbol)}"><span class="sub">—</span></td>` : '';
  const oi = {
    id: 'opp:' + esc(o.symbol) + ':' + (o.disease_id || o.efo_id || o.disease || ''),
    type: 'opportunity', title: o.disease || o.disease_name || '', tag: o.grade || '',
    subtitle: `${o.symbol} · ${o.genetic_tier||''} · score ${(o.genetic_score||0).toFixed(2)}`,
    gene: o.symbol||'', ot_evidence: (o.sources||{}).opentargets_evidence || ''
  };
  const mod = esc((o.unlock_modalities||[]).join(', '));
  return `<tr title="${mod?'Modality: '+mod:''}">
    <td>${grade(o.grade)}</td>
    <td><strong>${oppLink(o, o.disease || o.disease_name || o.symbol)}</strong><div class="sub">${esc((o.name||'').substring(0,60))}</div></td>
    ${dis}
    <td class="sub">${esc(o.genetic_tier)}</td>
    <td class="score">${(o.genetic_score||0).toFixed(2)}</td>
    <td class="src">${srcLinks(o.sources||{})}</td>
    ${pipe}
    <td>${watchStar(oi)}</td>
  </tr>`;
}

// Fill the "Pipeline / Developer" column for one disease card (lazy, on click).
function loadPipeline(btn){
  const card = btn.closest('.card');
  const cells = Array.from(card.querySelectorAll('td.pipe'));
  const genes = [...new Set(cells.map(c => c.dataset.gene).filter(Boolean))];
  if (!genes.length) return;
  btn.disabled = true; btn.textContent = '⏳ Querying ChEMBL…';
  cells.forEach(c => { c.innerHTML = '<span class="sub">…</span>'; });
  fetch('/api/pipeline', {
    method: 'POST', headers: {'Content-Type':'application/json'},
    body: JSON.stringify({genes})
  }).then(r => r.json()).then(d => {
    const pl = d.pipeline || {};
    cells.forEach(c => {
      const p = pl[(c.dataset.gene||'').toUpperCase()];
      c.innerHTML = pipeCell(p);
    });
    btn.textContent = '✓ Pipeline loaded';
  }).catch(e => {
    btn.disabled = false; btn.textContent = '🔍 Load competitive pipeline';
    cells.forEach(c => { c.innerHTML = '<span class="sub">err</span>'; });
  });
}

function pipeCell(p){
  if (!p) return '<span class="sub">—</span>';
  if (!p.drugs_count){
    return `<span class="pipe-white" title="No clinical drug with a known mechanism against this target in ChEMBL">⚪ Whitespace</span>`;
  }
  const who = p.company ? esc(p.company)
            : (p.top_drug ? esc(p.top_drug) : `${p.drugs_count} drugs`);
  const ph  = p.phase_label ? ` · ${esc(p.phase_label)}` : '';
  const link = p.target_url ? ` <a href="${esc(p.target_url)}" target="_blank" style="font-size:11px">↗</a>` : '';
  return `<span class="pipe-active" title="${p.drugs_count} drug(s) vs target; most advanced: ${esc(p.top_drug||'')}">`
       + `🔵 ${who}${ph}</span> <span class="sub">(${p.drugs_count})</span>${link}`;
}

function renderStats(d){
  const ga = d.diseases.reduce((s,dis) => s + (dis.grade_counts?.A||0), 0);
  document.getElementById('stats').innerHTML =
    `<div class="stat">${d.disease_count} <span>diseases</span></div>` +
    `<div class="stat">${d.opportunity_count} <span>targets</span></div>` +
    `<div class="stat" style="background:#e6f4ee;color:#1d7f50">${ga} <span style="color:#1d7f50">grade-A</span></div>` +
    freshnessChip(d.run_date);
}

function freshnessChip(runDate){
  const ds = (runDate||'').substring(0,10);
  if (!ds) return '';
  let rel = '', stale = false;
  const t = Date.parse(ds);
  if (!isNaN(t)){
    const days = Math.floor((Date.now() - t) / 86400000);
    rel = days <= 0 ? 'today' : (days === 1 ? '1 day ago' : days + ' days ago');
    stale = days > 14;
  }
  const style = stale ? 'background:#fef9ec;color:#a36500' : 'background:#f5f5f5;color:#666';
  const title = stale ? ' title="Data may be stale — click Refresh data to re-run"' : '';
  const suffix = rel ? ` <span style="${stale?'color:#a36500':'color:#999'}">(${rel})</span>` : '';
  return `<div class="stat" style="${style}"${title}>Updated ${esc(ds)}${suffix}</div>`;
}

function renderRadar(d){
  _radar = d;
  _restoreView = () => renderRadar(_radar);
  _crumbs = [{label:'Radar', go:showRadar}];
  renderStats(d);
  const ga = d.diseases.reduce((s,dis) => s + (dis.grade_counts?.A||0), 0);
  let h = `
    <div class="hero-grid">
      <div class="hstat"><div class="num">${d.disease_count}</div><div class="lbl">Diseases</div></div>
      <div class="hstat"><div class="num">${d.opportunity_count}</div><div class="lbl">Undrugged targets</div></div>
      <div class="hstat a"><div class="num">${ga}</div><div class="lbl">Grade-A (Mendelian)</div></div>
    </div>
    <div id="validation"></div>`;
  const gl = d.grade_legend || {A:'Strong Mendelian genetic evidence (RS ~3.5x)', B:'Strong GWAS/burden or moderate Mendelian (RS ~2.3-3.3x)', C:'weaker support'};
  h += `
    <div class="card" style="padding:11px 15px">
      <span class="gr grA">A</span> <span class="sub" style="font-size:11.5px">${esc(gl.A)}</span> &nbsp;
      <span class="gr grB">B</span> <span class="sub" style="font-size:11.5px">${esc(gl.B)}</span> &nbsp;
      <span class="gr grC">C</span> <span class="sub" style="font-size:11.5px">${esc(gl.C)}</span>
      <div class="sub" style="font-size:11px;margin-top:5px">
        Tier = genetic-evidence source class (Mendelian / gene-burden / GWAS) ·
        Score = Open Targets genetic_association (0–1).
      </div>
    </div>
    <div class="sec-title">Top opportunities — all diseases</div>
    <div class="card">
      <table><thead><tr>
        <th>Grade</th><th>Target</th><th>Disease</th><th>Tier</th><th>Score</th><th>Verify</th><th>Watch</th>
      </tr></thead><tbody>`;
  (d.top_opportunities||[]).forEach(o => { h += oppRow(o, true); });
  h += `</tbody></table></div>
    <div class="sec-title">By disease</div>
    <div class="card" style="padding:10px 14px">
      <div style="display:flex;gap:7px;flex-wrap:wrap;align-items:center">
        <input id="add-disease-input" type="text" placeholder="Add a disease to the radar (e.g. psoriasis, multiple sclerosis)…"
          style="flex:1;min-width:240px;border:1.5px solid #c8d5e8;border-radius:8px;padding:6px 12px;font-size:13px;outline:none;font-family:inherit"
          onkeydown="if(event.key==='Enter')addDisease()" />
        <button class="btn btn-p" style="font-size:13px;padding:6px 13px" onclick="addDisease()">+ Add disease</button>
      </div>
      <div id="add-disease-msg" class="sub" style="margin-top:6px"></div>
    </div>`;
  (d.diseases||[]).forEach(dis => {
    if (!dis.opportunities?.length) return;
    const dem = dis.demand||{};
    h += `<div class="card">
      <h3>${esc(dis.name)}
        <a class="ot-link" href="${esc(dis.opentargets_disease)}" target="_blank">Open Targets ↗</a>
      </h3>
      <div class="meta">
        Unmet-need index <strong title="Coarse demand proxy — see caveat below">${(dis.need_index||0).toFixed(2)}</strong> ·
        ${dem.terminated||0} failed / withdrawn vs ${dem.completed||0} completed
        (${((dem.failure_ratio||0)*100).toFixed(0)}% failure rate) ·
        ${(dem.ae_reports||0).toLocaleString()} FAERS reports ·
        <span class="pill" style="background:#e6f4ee;color:#1d7f50">A:${dis.grade_counts?.A||0}</span>
        <span class="pill" style="background:#fef9ec;color:#a36500">B:${dis.grade_counts?.B||0}</span>
        <span class="pill">C:${dis.grade_counts?.C||0}</span>
        <div class="need-caveat" title="need_index depends on string/EFO matching of trial & FAERS records and is noisier than the genetic tier">
          ⓘ The unmet-need index is a <strong>coarser</strong> signal than the genetic grade/tier —
          it relies on string/EFO matching of trial and adverse-event records. Weight it accordingly:
          let the genetic evidence lead, treat need as supporting context.
        </div>
      </div>
      <table><thead><tr>
        <th>Grade</th><th>Target</th><th>Tier</th><th>Score</th><th>Verify</th>
        <th>Pipeline / Developer</th><th>Watch</th>
      </tr></thead><tbody>`;
    (dis.opportunities||[]).slice(0,10).forEach(o => { h += oppRow(o, false, true); });
    h += `</tbody></table>
      <div style="margin-top:9px">
        <button class="btn btn-s" style="font-size:12px;padding:5px 11px" onclick="loadPipeline(this)">
          🔍 Load competitive pipeline</button>
        <span class="sub" style="margin-left:8px">Who is already developing against these targets? (ChEMBL + openFDA, on-demand)</span>
      </div></div>`;
  });
  h += `<p class="run-meta">Generated ${esc(d.generated_at||'')} · ${esc(d.thesis||'')}</p>`;
  document.getElementById('content').innerHTML = h;
  loadValidation();
}

// Held-out backtest badge: shows the signal is validated, not just cited.
function loadLandscape(btn, gene){
  const box = document.getElementById('landscape');
  btn.disabled = true; btn.textContent = '⏳ Querying ChEMBL + ClinicalTrials.gov…';
  box.innerHTML = '<div class="sub" style="margin-top:8px">Resolving competitors, developers and timelines…</div>';
  fetch('/api/landscape?gene=' + encodeURIComponent(gene)).then(r => r.json()).then(d => {
    btn.style.display = 'none';
    const cs = d.competitors || [];
    if (!cs.length){ box.innerHTML = '<div class="sub" style="margin-top:8px">No molecules with a known mechanism against this target in ChEMBL.</div>'; return; }
    const phCol = p => p>=4?'#1d7f50':p>=3?'#2563eb':p>=2?'#a36500':'#8a93a3';
    let t = `<div class="sub" style="margin:9px 0 4px">${d.count} molecule(s) vs <strong>${esc(gene)}</strong> in ChEMBL · showing ${cs.length} most advanced</div>
      <table><thead><tr><th>Drug</th><th>Stage</th><th>Est. time to launch</th><th>Developer</th></tr></thead><tbody>`;
    cs.forEach(c => {
      const dev = c.developer ? esc(c.developer) : '<span class="sub">— no active sponsor on record</span>';
      const src = c.developer_src ? ` <span class="sub" style="font-size:10.5px">(${esc(c.developer_src)})</span>` : '';
      t += `<tr>
        <td><strong>${esc(c.drug)}</strong></td>
        <td><span class="pill" style="background:${phCol(c.max_phase)}1a;color:${phCol(c.max_phase)}">${esc(c.phase_label||'')}</span></td>
        <td>${esc(c.time_window||'')}</td>
        <td>${dev}${src}</td>
      </tr>`;
    });
    t += `</tbody></table>
      <div class="sub" style="margin-top:7px;font-size:10.5px">Developer: openFDA originator (approved) or ClinicalTrials.gov lead sponsor (clinical). Time-to-launch: trial readout date when available, else industry-average estimate by phase — not a per-asset forecast.</div>`;
    box.innerHTML = t;
  }).catch(e => { btn.disabled = false; btn.textContent = '🏁 Show full competitive landscape';
                  box.innerHTML = '<div class="sub" style="color:#b91c1c;margin-top:8px">Failed: '+esc(e.message)+'</div>'; });
}

function loadValidation(){
  const el = document.getElementById('validation');
  if (!el) return;
  fetch('/api/backtest').then(r => r.json()).then(b => {
    if (!b || b.error || !b.summary) return;
    const s = b.summary;
    const mend = s.tier_win_rates?.Mendelian || {};
    const gw = s.tier_win_rates?.GWAS || {};
    el.innerHTML = `
      <div class="card validation" style="padding:11px 15px">
        <span class="val-tag">Signal validated</span>
        <span style="font-size:12.5px;color:#1b2430">On ${s.n_pairs} held-out cases (${s.n_win} approved drugs vs ${s.n_loss} clinical graveyards),
        the genetic signal separates winners at <strong>AUC ${s.auc_genetic_separates_win}</strong>
        (odds ratio <strong>${s.odds_ratio_support_to_win}×</strong>).</span>
        <a href="#" onclick="document.getElementById('val-more').style.display='block';this.style.display='none';return false"
           style="font-size:11.5px;margin-left:6px">details</a>
        <div id="val-more" style="display:none;margin-top:8px;font-size:11.5px;color:#536175;line-height:1.6">
          Mean genetic score: <strong>${s.mean_genetic_win}</strong> (winners) vs <strong>${s.mean_genetic_loss}</strong> (failures).
          Win-rate by tier — Mendelian <strong>${mend.win_rate!=null?(mend.win_rate*100).toFixed(0)+'%':'–'}</strong>,
          GWAS <strong>${gw.win_rate!=null?(gw.win_rate*100).toFixed(0)+'%':'–'}</strong>,
          no-genetics <strong>${(s.base_win_rate_no_genetics*100).toFixed(0)}%</strong>.
          Empirically recovered relative-success ≈ Mendelian ${mend.empirical_RS_vs_none}×, GWAS ${gw.empirical_RS_vs_none}×
          (literature Minikel/Nelson 2024: 3.5× / 2.3×) — using this tool's own engine.
          <a href="/api/backtest" target="_blank">raw JSON ↗</a>.
          <div style="margin-top:4px">Method: curated WIN/LOSS basket, labelled independently of the model; measures separation/enrichment, not unbiased phase-transition probability.</div>
        </div>
      </div>`;
  }).catch(() => {});
}

function renderDrug(d){
  const dev = d.developer || {};
  const v   = d.verdict || {};
  const tp  = d.target_pipeline || {};
  const gc  = d.grade_counts || {A:0,B:0,C:0};

  // ── Verdict banner + recommendation + watch ─────────────────────
  const vc = v.color || '#536175';
  _crumbs = [{label:'Radar', go:showRadar}, {label:d.drug||'drug', go:()=>renderDrug(d)}];
  const molItem = {
    id: 'mol:' + (d.drug||'').toUpperCase(),
    type: 'molecule', title: d.drug||'', tag: v.tag||'', color: vc,
    subtitle: [tp.gene ? 'target '+tp.gene : '', dev.company||''].filter(Boolean).join(' · '),
    action: v.action||'', recommendation: v.recommendation||''
  };
  let h = crumbBar() + `<div class="verdict" style="border-left:5px solid ${vc}">
    <div class="verdict-top">
      <span class="verdict-tag" style="background:${vc}">${esc(v.tag||'—')}</span>
      <span class="verdict-head">${esc(v.headline||'')}</span>
      ${watchStar(molItem, 'inline')}
    </div>
    <div class="verdict-why">${esc(v.rationale||'')}</div>
    ${v.recommendation ? `<div class="rec"><span class="rec-lbl">${esc(v.action||'Recommendation')}</span> ${esc(v.recommendation)}</div>` : ''}
    ${d.as_of ? `<div class="sub" style="margin-top:8px;font-size:11px">data as of ${esc(d.as_of.substring(0,10))} · sources: Open Targets, ChEMBL, openFDA</div>` : ''}
    ${verdictLegend()}
    <div style="margin-top:9px;display:flex;gap:7px;flex-wrap:wrap">
      <button class="btn btn-s" style="font-size:12px;padding:5px 11px" onclick="copyBrief(this)">📋 Copy brief</button>
      <button class="btn btn-s" style="font-size:12px;padding:5px 11px" onclick="copyBriefJSON(this)">{ } Copy JSON</button>
    </div>
  </div>`;
  _lastDrug = d;
  _restoreView = () => renderDrug(d);

  // ── Identity + developer ────────────────────────────────────────
  const devbits = [];
  if (dev.company) devbits.push(`<strong style="color:#0f1a2b">${esc(dev.company)}</strong>`);
  if (dev.brands && dev.brands.length) devbits.push(`brand: ${dev.brands.map(esc).join(', ')}`);
  if (dev.status){
    const col = dev.status==='Approved' ? '#1d7f50' : '#a36500';
    devbits.push(`<span class="pill" style="background:${col}1a;color:${col}">${esc(dev.status)}${dev.first_approval?' '+esc(dev.first_approval):''}</span>`);
  }
  if (dev.route) devbits.push(`<span class="sub">${esc(dev.route.toLowerCase())}</span>`);
  const lbl = dev.app_type==='NDA' ? 'originator · FDA NDA'
            : dev.app_type==='BLA' ? 'originator · FDA BLA'
            : dev.app_type==='ANDA' ? 'generic labeler on file (originator not in openFDA)'
            : 'company on FDA label';
  // openFDA brittleness on obscure / recently-transacted assets: be explicit when
  // the company is not a confirmed innovator, rather than implying it's the developer.
  const lowConf = dev.confidence === 'low';
  const noDev = !dev.company;
  const devCaveat = noDev
    ? `<div class="dev-caveat">⚠ Developer not identified in openFDA — likely an obscure, foreign, or recently-transacted asset. Verify ownership independently.</div>`
    : lowConf
    ? `<div class="dev-caveat">⚠ Shown company is a generic filer on the FDA label; the original developer is not in openFDA and may differ (common for off-patent or recently-transacted assets).</div>`
    : '';

  h += `<div class="drug-hdr">
    <div class="drug-name">${esc(d.drug||'')}${d.drug_note?` <span class="sub" style="font-weight:400">(${esc(d.drug_note)})</span>`:''}</div>
    ${devbits.length?`<div class="drug-dev">🏢 ${devbits.join(' &nbsp;·&nbsp; ')}
      <span class="sub" style="margin-left:6px">(${lbl})</span></div>`:''}
    ${devCaveat}
    ${dev.approved_use?`<div class="approved"><span class="approved-lbl">Approved use</span> ${esc(dev.approved_use.substring(0,400))}…
      <span class="sub">(FDA label)</span></div>`:''}
    <div class="drug-sub">
      <a href="${esc(d.chembl_url||'')}" target="_blank">${esc(d.chembl_id||'')} ↗</a>
      &nbsp;·&nbsp; primary target <strong>${esc(tp.gene||'—')}</strong>
      &nbsp;·&nbsp; ${gc.A+gc.B+gc.C} genetics-validated expansion candidate(s)
    </div>
  </div>`;

  // ── Target & competition ────────────────────────────────────────
  const mech = (d.targets||[]).map(t =>
    `${esc(t.target_name||'')}${t.action_type?` — <span class="sub">${esc(t.action_type.toLowerCase())}</span>`:''}`
  ).join(' · ');
  let compLine;
  if (tp.drugs_count){
    compLine = `<span class="pipe-active">🔵 Clinically validated</span>
      — <strong>${tp.drugs_count}</strong> drug(s) with known mechanism, most advanced
      <strong>${esc(tp.phase_label||'')}</strong>${tp.top_drug?` (${esc(tp.top_drug)}${tp.company?', '+esc(tp.company):''})`:''}
      ${tp.target_url?`<a href="${esc(tp.target_url)}" target="_blank" class="sub"> ChEMBL ↗</a>`:''}`;
  } else if (tp.has_target){
    compLine = `<span class="pipe-white">⚪ Competitively open</span>
      — druggable target, no approved-mechanism drug on record in ChEMBL.`;
  } else {
    compLine = `<span class="sub">No small-molecule target record in ChEMBL (biologic / nucleic-acid target).</span>`;
  }
  const lgene = esc(tp.gene||'');
  h += `<div class="sec-title">Target &amp; competition</div>
    <div class="card">
      <div style="margin-bottom:6px"><strong>${lgene}</strong>${mech?` &nbsp;·&nbsp; ${mech}`:''}</div>
      <div style="font-size:12.5px;color:#3a4a60">${compLine}</div>
      ${tp.gene ? `<div style="margin-top:9px">
        <button class="btn btn-s" style="font-size:12px;padding:5px 11px" onclick="loadLandscape(this,'${lgene}')">
          🏁 Show full competitive landscape</button>
        <span class="sub" style="margin-left:8px">All molecules vs ${lgene} — phase, est. time to launch, developer</span>
      </div><div id="landscape"></div>` : ''}
    </div>`;

  // ── Indication-expansion opportunities ──────────────────────────
  h += `<div class="sec-title">Indication-expansion opportunities — genetics-validated
    <span class="grade-counts">
      <span class="pill" style="background:#e6f4ee;color:#1d7f50">A ${gc.A}</span>
      <span class="pill" style="background:#eaf1fb;color:#2563eb">B ${gc.B}</span>
      <span class="pill">C ${gc.C}</span></span></div>`;

  if (d.opportunities?.length){
    h += `<div class="card">
      <p class="explain">
        Diseases where the same target (<strong>${esc(tp.gene||'')}</strong>) carries independent
        <strong>human-genetic</strong> evidence — the strongest early predictor of drug-approval success.
        Graded by evidence tier: <span class="gr grA">A</span> Mendelian/strong ·
        <span class="gr grB">B</span> strong GWAS / moderate Mendelian ·
        <span class="gr grC">C</span> weaker. Each row links to the Open Targets evidence to verify.
      </p>
      <table><thead><tr>
        <th>Grade</th><th>Disease</th><th>Therapeutic area</th><th>Genetic tier</th><th>Score</th><th>Sources</th><th>Verify</th><th>Watch</th>
      </tr></thead><tbody>`;
    // GAP A: split strong (grade A/B + on-label) from weak grade-C rows. Weak
    // rows are collapsed behind a toggle so embarrassing GWAS pleiotropy noise
    // doesn't lead, but NOTHING is silently dropped.
    const oppRowHtml = o => {
      const oi = {
        id: 'opp:' + esc(o.symbol) + ':' + (o.disease_id||''),
        type: 'opportunity', title: o.disease_name||'', tag: o.grade||'',
        subtitle: `${o.symbol} · ${o.genetic_tier||''} · score ${(o.genetic_score||0).toFixed(2)}`,
        gene: o.symbol||'', disease_id: o.disease_id||'', ot_evidence: o.ot_evidence||'',
        from_drug: d.drug||''
      };
      const onLabel = !!o.on_label;
      const olLbl = onLabel ? `<span class="on-label-lbl" title="This is the drug's own FDA-approved indication, not a new expansion opportunity">on label</span>` : '';
      // GAP C: subtle off-target-area marker (does not change the score shown).
      const offLbl = (!onLabel && o.off_target_area)
        ? `<span class="off-area-lbl" title="Therapeutic area differs from the drug's approved-use area — coherence flag only, the genetic score is unchanged">off-area</span>` : '';
      // GAP D: biology-already-exploited note for synthetic-lethality targets.
      const exploit = o.exploited_biology
        ? `<div class="sub exploit-note" title="The protein is formally undrugged, but the disease biology is already addressed clinically">⚠ biology exploited: ${esc(o.exploited_biology)}</div>` : '';
      const weakCls = (!onLabel && o.weak) ? ' weak-row' : '';
      return `<tr class="${onLabel?'on-label':''}${weakCls}">
        <td>${grade(o.grade)}</td>
        <td><strong>${oppLink(o, o.disease_name||'')}</strong>${olLbl}${offLbl}${exploit}</td>
        <td class="sub">${esc(o.therapeutic_area||'')}</td>
        <td>${esc(o.genetic_tier||'')}</td>
        <td><strong>${(o.genetic_score||0).toFixed(2)}</strong></td>
        <td class="sub" title="Independent genetic datasources supporting this association">${o.evidence_count!=null?esc(o.evidence_count):'—'}</td>
        <td class="ot-ev"><a href="${esc(o.ot_evidence||'')}" target="_blank">OT evidence ↗</a></td>
        <td>${watchStar(oi)}</td>
      </tr>`;
    };
    const strong = d.opportunities.filter(o => o.on_label || !o.weak);
    const weak   = d.opportunities.filter(o => !o.on_label && o.weak);
    strong.forEach(o => { h += oppRowHtml(o); });
    weak.forEach(o => { h += oppRowHtml(o); });
    h += `</tbody></table>`;
    if (weak.length){
      h += `<div style="margin-top:9px">
        <button class="btn btn-s" style="font-size:12px;padding:5px 11px" id="weak-toggle"
          onclick="toggleWeak(this)">▸ Show ${weak.length} more weak (grade C) signal${weak.length>1?'s':''}</button>
        <span class="sub" style="margin-left:8px">Low-tier GWAS associations — often pleiotropy noise; hidden by default so the lead signal stays clear.</span>
      </div>`;
    }
    h += `</div>`;
  } else {
    h += `<div class="card" style="color:#536175;font-size:13px">
      <strong>No genetics-validated expansion indications.</strong>
      No disease clears the BD relevance bar (genetic association ≥ 0.30 from a credible source,
      in a real therapeutic area). The value here is the approved pharmacology — not a genetics-led
      expansion thesis.
    </div>`;
  }

  h += `<button class="btn btn-s" style="margin-top:10px" onclick="showRadar()">← Back to Radar</button>`;
  document.getElementById('content').innerHTML = h;
}

function showRadar(){
  document.getElementById('drug-input').value = '';
  if (_radar) renderRadar(_radar);
  else loadRadar();
}

function addDisease(){
  const inp = document.getElementById('add-disease-input');
  const msg = document.getElementById('add-disease-msg');
  const name = (inp.value||'').trim();
  if (!name) return;
  msg.textContent = '⏳ Resolving + scoring "' + name + '" (Open Targets + ClinicalTrials.gov)…';
  fetch('/api/add-disease', {method:'POST', headers:{'Content-Type':'application/json'},
                            body: JSON.stringify({name})})
    .then(r => r.json()).then(d => {
      if (d.error){ msg.innerHTML = '<span style="color:#b91c1c">'+esc(d.error)+'</span>'; return; }
      const dz = d.disease, gc = dz.grade_counts||{};
      msg.innerHTML = `<span style="color:#1d7f50">✓ Added <strong>${esc(dz.name)}</strong> — `
        + `${(dz.opportunities||[]).length} undrugged targets (A:${gc.A||0} B:${gc.B||0})`
        + `${d.added_to_config?' · saved to daily radar':''}. Reloading…</span>`;
      _radar = null;
      setTimeout(() => loadRadar(), 700);
    }).catch(e => { msg.innerHTML = '<span style="color:#b91c1c">Failed: '+esc(e.message)+'</span>'; });
}

function loadRadar(){
  document.getElementById('content').innerHTML = '<div class="loading">⏳ Loading radar data…</div>';
  fetch('/api/latest').then(r => r.json()).then(d => {
    if (d.error) {
      document.getElementById('content').innerHTML =
        `<div class="error">${esc(d.error)}</div>
         <div style="padding:14px">
           <button class="btn btn-p" onclick="triggerRefresh()">↺ Run radar now</button>
           <span style="color:#536175;font-size:12px;margin-left:12px">First run takes ~2 min</span>
         </div>`;
    } else renderRadar(d);
  }).catch(e => {
    document.getElementById('content').innerHTML =
      `<div class="error">Failed to load: ${esc(e.message)}</div>`;
  });
}

let _loaderTimer = null;
function startStepLoader(title, steps, note){
  stopStepLoader();
  let i = 0;
  const render = () => {
    document.getElementById('content').innerHTML = `<div class="loading">
      <div class="spinner" aria-hidden="true"></div>
      <div class="step-title">${esc(title)}</div>
      <ul class="steps">${steps.map((s,j)=>`<li class="${j<i?'done':j===i?'now':''}"><span class="step-ic">${j<i?'✓':j===i?'●':'○'}</span>${esc(s)}</li>`).join('')}</ul>
      ${note?`<div class="sub" style="margin-top:8px">${esc(note)}</div>`:''}</div>`;
  };
  render();
  _loaderTimer = setInterval(() => { if (i < steps.length-1){ i++; render(); } }, 1400);
}
function stopStepLoader(){ if (_loaderTimer){ clearInterval(_loaderTimer); _loaderTimer = null; } }

function searchDrug(){
  const q = document.getElementById('drug-input').value.trim();
  if (!q) return;
  startStepLoader('Searching ' + q,
    ['Resolving molecule (ChEMBL)','Mapping targets & mechanisms','Open Targets genetics',
     'Developer & approvals (openFDA / Drugs@FDA)','Competitive pipeline'],
    '~8s on a cold cache · instant once cached');
  fetch(`/api/drug?q=${encodeURIComponent(q)}`)
    .then(r => r.json())
    .then(d => {
      if (!d.error) { stopStepLoader(); renderDrug(d); return; }
      // Not a drug? It may be a gene / mutation (e.g. POLG) — fall back to a gene profile.
      startStepLoader('"' + q + '" is not a drug — checking gene / target',
        ['Resolving gene (Open Targets)','Genetics-validated indications','Druggability & clinical programs'], '');
      fetch(`/api/gene?q=${encodeURIComponent(q)}`).then(r => r.json()).then(g => {
        stopStepLoader();
        if (!g.error) renderGene(g);
        else document.getElementById('content').innerHTML =
          `<div class="error">${esc(d.error)}<br><span class="sub">Also not a recognised gene: ${esc(g.error)}</span></div>`;
      });
    })
    .catch(e => {
      stopStepLoader();
      document.getElementById('content').innerHTML =
        `<div class="error">Search failed: ${esc(e.message)}</div>`;
    });
}

function renderGene(d){
  _restoreView = () => renderGene(d);
  _crumbs = [{label:'Radar', go:showRadar}, {label:d.gene||'gene', go:()=>renderGene(d)}];
  const v = d.verdict || {}, tp = d.target_pipeline || {}, gc = d.grade_counts || {A:0,B:0,C:0};
  const vc = v.color || '#536175';
  const geneItem = {id:'gene:'+(d.gene||'').toUpperCase(), type:'gene', title:d.gene||'',
    tag:v.tag||'', color:vc, subtitle:[d.name||'', tp.drugs_count?(tp.drugs_count+' drugs vs target'):'undrugged'].filter(Boolean).join(' · '),
    action:v.action||'', recommendation:v.recommendation||''};
  let h = crumbBar() + `<div class="verdict" style="border-left:5px solid ${vc}">
    <div class="verdict-top">
      <span class="verdict-tag" style="background:${vc}">${esc(v.tag||'—')}</span>
      <span class="verdict-head">${esc(v.headline||'')}</span>
      ${watchStar(geneItem,'inline')}
    </div>
    <div class="verdict-why">${esc(v.rationale||'')}</div>
    ${v.recommendation?`<div class="rec"><span class="rec-lbl">${esc(v.action||'Recommendation')}</span> ${esc(v.recommendation)}</div>`:''}
  </div>
  <div class="drug-hdr">
    <div class="drug-name">${esc(d.gene||'')} <span class="sub" style="font-weight:400">${esc(d.name||'')}</span></div>
    <div class="drug-sub">
      <a href="${esc(d.ot_target_url||'')}" target="_blank">${esc(d.ensembl||'')} · Open Targets ↗</a>
      &nbsp;·&nbsp; gene / target profile${d.query && d.query.toLowerCase()!==(d.gene||'').toLowerCase()?` for "${esc(d.query)}"`:''}
      &nbsp;·&nbsp; ${gc.A+gc.B+gc.C} genetics-validated indication(s)
    </div>
    <div class="need-caveat">A specific variant/mutation maps to its gene here — the genetic-evidence edge is captured at gene level (variant-level scoring not modelled).</div>
  </div>`;

  // Target & competition (reuse the same druggability framing + landscape)
  let compLine;
  if (tp.drugs_count){
    compLine = `<span class="pipe-active">🔵 Clinically validated</span> — <strong>${tp.drugs_count}</strong> drug(s) with known mechanism, most advanced <strong>${esc(tp.phase_label||'')}</strong>${tp.top_drug?` (${esc(tp.top_drug)}${tp.company?', '+esc(tp.company):''})`:''}`;
  } else if (tp.has_target){
    compLine = `<span class="pipe-white">⚪ Competitively open</span> — druggable target, no approved-mechanism drug in ChEMBL.`;
  } else {
    compLine = `<span class="sub">No small-molecule target record in ChEMBL (biologic / nucleic-acid target).</span>`;
  }
  const lgene = esc(d.gene||'');
  const ca = d.clinical_assets || {count:0, items:[]};
  let caBlock = '';
  if (ca.count){
    const stCol = {active:'#2563eb', completed:'#5f6b7a', discontinued:'#b3261e', other:'#8a93a3'};
    const stTxt = {active:'Active', completed:'Completed', discontinued:'Discontinued', other:'—'};
    const rows = ca.items.map(a => {
      const c = stCol[a.state]||'#8a93a3';
      const why = (a.failed && a.why_stopped)
        ? `<div class="exploit-note" style="color:#993f3f">✕ ${esc(a.why_stopped)}</div>` : '';
      const tags = [];
      if (a.has_extension) tags.push('open-label extension');
      if (a.expanded_access) tags.push('expanded access');
      const prog = tags.length ? `<div class="sub" style="font-size:10.5px;color:#2563eb">+ ${tags.join(' · ')}</div>` : '';
      return `<tr>
        <td><strong>${esc(a.drug)}</strong>${why}${prog}</td>
        <td>${esc(a.sponsor||'—')}${a.sponsor_class?` <span class="sub">[${esc(a.sponsor_class.toLowerCase())}]</span>`:''}</td>
        <td>${esc(a.phase_label||'')}</td>
        <td><span class="pill" style="background:${c}1a;color:${c}">${stTxt[a.state]||'—'}</span></td>
        <td>${a.nct?`<a href="https://clinicaltrials.gov/study/${esc(a.nct)}" target="_blank">${esc(a.nct)}</a>`:''}</td>
      </tr>`;
    }).join('');
    const sumBits = [];
    if (ca.n_active) sumBits.push(`${ca.n_active} active`);
    if (ca.n_completed) sumBits.push(`${ca.n_completed} completed`);
    if (ca.n_discontinued) sumBits.push(`<span style="color:#993f3f">${ca.n_discontinued} discontinued/failed</span>`);
    caBlock = `<div style="margin-top:10px;padding-top:9px;border-top:1px solid #eef1f6">
      <div style="font-size:12px;color:#a36500;margin-bottom:5px">⚠ ChEMBL shows no drug vs the ${lgene} protein, but the indication has
        <strong>${ca.count}</strong> clinical program(s) in ClinicalTrials.gov (${sumBits.join(' · ')}) — may target the pathway/disease, not ${lgene} directly:</div>
      <table><thead><tr><th>Asset</th><th>Sponsor</th><th>Phase</th><th>Status</th><th>Trial</th></tr></thead><tbody>${rows}</tbody></table>
    </div>`;
  }
  h += `<div class="sec-title">Target &amp; competition</div>
    <div class="card">
      <div style="font-size:12.5px;color:#3a4a60">${compLine}</div>
      ${caBlock}
      <div style="margin-top:9px">
        <button class="btn btn-s" style="font-size:12px;padding:5px 11px" onclick="loadLandscape(this,'${lgene}')">🏁 Show full competitive landscape</button>
        <span class="sub" style="margin-left:8px">All molecules vs ${lgene} — phase, est. time to launch, developer</span>
      </div><div id="landscape"></div>
    </div>`;

  // Genetics-validated indications for the gene
  h += `<div class="sec-title">Genetics-validated indications for ${lgene}
    <span class="grade-counts">
      <span class="pill" style="background:#e6f4ee;color:#1d7f50">A ${gc.A}</span>
      <span class="pill" style="background:#eaf1fb;color:#2563eb">B ${gc.B}</span>
      <span class="pill">C ${gc.C}</span></span></div>`;
  if (d.opportunities && d.opportunities.length){
    h += `<div class="card"><table><thead><tr>
      <th>Grade</th><th>Disease</th><th>Therapeutic area</th><th>Genetic tier</th><th>Score</th><th>Verify</th><th>Watch</th>
      </tr></thead><tbody>`;
    d.opportunities.forEach(o => {
      const oi = {id:'opp:'+esc(o.symbol)+':'+(o.disease_id||''), type:'opportunity', title:o.disease_name||'',
        tag:o.grade||'', subtitle:`${o.symbol} · ${o.genetic_tier||''} · score ${(o.genetic_score||0).toFixed(2)}`,
        gene:o.symbol||'', disease_id:o.disease_id||'', ot_evidence:o.ot_evidence||''};
      h += `<tr class="${o.weak?'weak-row':''}">
        <td>${grade(o.grade)}</td>
        <td><strong>${oppLink(o, o.disease_name||'')}</strong>${o.exploited_biology?`<div class="exploit-note">${esc(o.exploited_biology)}</div>`:''}</td>
        <td class="sub">${esc(o.therapeutic_area||'')}</td>
        <td>${esc(o.genetic_tier||'')}</td>
        <td><strong>${(o.genetic_score||0).toFixed(2)}</strong></td>
        <td class="ot-ev"><a href="${esc(o.ot_evidence||'')}" target="_blank">OT evidence ↗</a></td>
        <td>${watchStar(oi)}</td>
      </tr>`;
    });
    const nWeak = d.opportunities.filter(o => o.weak).length;
    h += `</tbody></table>${nWeak?`<div style="margin-top:8px"><a href="#" onclick="document.querySelectorAll('.weak-row').forEach(r=>r.classList.toggle('shown'));this.textContent=this.textContent.indexOf('Show')>=0?'Hide ${nWeak} weak (grade C) signal(s)':'Show ${nWeak} more weak (grade C) signal(s)';return false">Show ${nWeak} more weak (grade C) signal(s)</a></div>`:''}</div>`;
  } else {
    h += `<div class="card sub">No disease clears the genetics relevance bar for this gene.</div>`;
  }
  h += `<button class="btn btn-s" style="margin-top:10px" onclick="showRadar()">← Back to Radar</button>`;
  document.getElementById('content').innerHTML = h;
}

function triggerRefresh(){
  const btn = document.getElementById('refresh-btn');
  btn.disabled = true; btn.textContent = '↺ Running…';
  fetch('/api/refresh', {method: 'POST'}).then(r => r.json()).then(() => pollRefresh());
}
function pollRefresh(){
  fetch('/api/status').then(r => r.json()).then(d => {
    const btn = document.getElementById('refresh-btn');
    if (d.running) {
      setTimeout(pollRefresh, 4000);
    } else {
      btn.disabled = false; btn.textContent = '↺ Refresh data';
      if (d.error) alert('Refresh error:\n' + d.error);
      else { _radar = null; loadRadar(); }
    }
  });
}

document.getElementById('drug-input').addEventListener('keydown', e => {
  if (e.key === 'Enter') searchDrug();
});

// Load watchlist state first so stars render correctly, then the radar.
loadWatchState().then(loadRadar);
</script>
</body></html>"""


# ── HTTP handler ──────────────────────────────────────────────────────────────

class Handler(BaseHTTPRequestHandler):
    def log_message(self, fmt, *args):  # noqa: N802
        print(f"  [{self.address_string()}] {fmt % args}")

    def _send_json(self, data: dict, status: int = 200) -> None:
        body = json.dumps(data, ensure_ascii=False).encode()
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Access-Control-Allow-Origin", "*")
        self.end_headers()
        self.wfile.write(body)

    def _send_html(self, html: str) -> None:
        body = html.encode()
        self.send_response(200)
        self.send_header("Content-Type", "text/html; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        # Always serve the freshest dashboard — no stale cached SPA after edits.
        self.send_header("Cache-Control", "no-store, no-cache, must-revalidate, max-age=0")
        self.send_header("Pragma", "no-cache")
        self.end_headers()
        self.wfile.write(body)

    def _send_bytes(self, data: bytes, ctype: str) -> None:
        self.send_response(200)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def do_OPTIONS(self):  # noqa: N802
        self.send_response(200)
        self.send_header("Access-Control-Allow-Origin", "*")
        self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
        self.send_header("Access-Control-Allow-Headers", "Content-Type")
        self.end_headers()

    def do_GET(self):  # noqa: N802
        parsed = urllib.parse.urlparse(self.path)
        path   = parsed.path
        params = urllib.parse.parse_qs(parsed.query)

        if path == "/":
            self._send_html(DASHBOARD_HTML)

        elif path == "/api/latest":
            f = DATA / "latest.json"
            if f.exists():
                try:
                    payload = json.loads(f.read_text())
                except Exception:
                    self._send_json({"error": "latest.json is unreadable or partially written; "
                                              "click Refresh data to regenerate."}, 500)
                    return
                self._send_json(payload)
            else:
                self._send_json({"error": "No data yet — click 'Refresh data' to run radar.py first."}, 404)

        elif path == "/api/drug":
            q = (params.get("q") or [""])[0].strip()
            if not q:
                self._send_json({"error": "Missing ?q= parameter"}, 400)
                return
            try:
                self._send_json(drug_search(q))
            except Exception as exc:
                self._send_json({"error": str(exc)}, 500)

        elif path == "/api/status":
            self._send_json(_refresh_status)

        elif path == "/api/watchlist":
            self._send_json({"items": _watch_load()})

        elif path == "/api/gene":
            q = (params.get("q") or [""])[0].strip()
            if not q:
                self._send_json({"error": "Missing ?q= parameter"}, 400)
                return
            try:
                self._send_json(gene_search(q))
            except Exception as exc:
                self._send_json({"error": str(exc)}, 500)

        elif path == "/api/opportunity":
            g = (params.get("gene") or [""])[0].strip()
            efo = (params.get("efo") or [""])[0].strip()
            try:
                self._send_json(opportunity_detail(g, efo))
            except Exception as exc:
                self._send_json({"error": str(exc)}, 500)

        elif path == "/api/research":
            # LAYER 2 — companion research brief. DELIBERATELY separated from the deterministic
            # code path above: lazily imported, sandboxed in try/except, and it never feeds back
            # into any score. If the agent module is absent or errors, the core API is unaffected.
            g = (params.get("gene") or [""])[0].strip()
            d = (params.get("disease") or [""])[0].strip() or None
            if not g:
                self._send_json({"error": "Missing ?gene= parameter"}, 400)
                return
            try:
                import research_agent
                self._send_json(research_agent.research_brief(g, d))
            except Exception as exc:
                self._send_json({"error": f"research agent unavailable: {exc}"}, 503)

        elif path == "/api/landscape":
            g = (params.get("gene") or [""])[0].strip()
            if not g:
                self._send_json({"error": "Missing ?gene= parameter"}, 400)
                return
            try:
                self._send_json(target_landscape(g))
            except Exception as exc:
                self._send_json({"error": str(exc)}, 500)

        elif path == "/api/backtest":
            f = DATA / "backtest-latest.json"
            if f.exists():
                try:
                    self._send_json(json.loads(f.read_text()))
                except Exception:
                    self._send_json({"error": "backtest-latest.json unreadable"}, 500)
            else:
                self._send_json({"error": "No backtest yet — run python3 backtest.py."}, 404)

        elif path == "/report":
            f = DATA / "report-latest.html"
            if f.exists():
                self._send_bytes(f.read_bytes(), "text/html; charset=utf-8")
            else:
                self._send_json({"error": "No report yet — run radar.py first."}, 404)

        else:
            self.send_response(404)
            self.end_headers()

    def do_POST(self):  # noqa: N802
        if self.path == "/api/refresh":
            if _refresh_status["running"]:
                self._send_json({"status": "already_running"})
            else:
                threading.Thread(target=_run_refresh, daemon=True).start()
                self._send_json({"status": "started"})

        elif self.path == "/api/pipeline":
            try:
                length = int(self.headers.get("Content-Length", 0))
                body   = json.loads(self.rfile.read(length) or "{}")
                genes  = [g for g in (body.get("genes") or []) if isinstance(g, str)][:12]
                # de-dup preserving order
                seen, uniq = set(), []
                for g in genes:
                    k = g.strip().upper()
                    if k and k not in seen:
                        seen.add(k); uniq.append(g)
                results = {}
                for g in uniq:
                    r = target_pipeline(g)
                    results[r["gene"]] = r
                self._send_json({"pipeline": results})
            except Exception as exc:
                self._send_json({"error": str(exc)}, 500)

        elif self.path in ("/api/watchlist", "/api/watchlist/remove"):
            try:
                length = int(self.headers.get("Content-Length", 0))
                body   = json.loads(self.rfile.read(length) or "{}")
                if self.path.endswith("/remove"):
                    items = watchlist_remove(body.get("id", ""))
                else:
                    items = watchlist_add(body)
                self._send_json({"items": items})
            except Exception as exc:
                self._send_json({"error": str(exc)}, 500)

        elif self.path == "/api/add-disease":
            try:
                length = int(self.headers.get("Content-Length", 0))
                body   = json.loads(self.rfile.read(length) or "{}")
                self._send_json(add_disease(body.get("name", "")))
            except Exception as exc:
                self._send_json({"error": str(exc)}, 500)

        else:
            self.send_response(404)
            self.end_headers()


# ── Entry point ───────────────────────────────────────────────────────────────

def main() -> None:
    # ThreadingHTTPServer: a slow /api/drug no longer blocks other requests (B1).
    server = ThreadingHTTPServer(("127.0.0.1", PORT), Handler)
    server.daemon_threads = True
    print(f"\n  🧬 Genetic Validation Radar")
    print(f"  Dashboard  →  http://localhost:{PORT}/")
    print(f"  Drug search →  http://localhost:{PORT}/?  (use the search bar)")
    print(f"  Static report → http://localhost:{PORT}/report")
    print(f"  Ctrl+C to stop\n")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopped.")


if __name__ == "__main__":
    main()

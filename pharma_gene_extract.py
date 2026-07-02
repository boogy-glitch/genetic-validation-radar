#!/usr/bin/env python3
"""Trial-text gene extractor for the Genetic Radar (read-only).

Takes an NCT id, pulls the ClinicalTrials.gov trial text, extracts the target GENE from
the text (mutation notation, "X gene / mRNA / protein" patterns, then generic candidates),
validates each candidate against Open Targets (server._resolve_gene — strict exact match),
and grades it with the radar. Falls back to a curated monogenic disease->gene map.

Deterministic, stdlib-only. Never writes anything. Import server for gene resolution/grading.
"""
from __future__ import annotations

import json
import os
import re
import sys
import urllib.parse
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import server  # noqa: E402

CT = "https://clinicaltrials.gov/api/v2/studies/"
_FIELDS = (
    "protocolSection.identificationModule.briefTitle,"
    "protocolSection.identificationModule.officialTitle,"
    "protocolSection.descriptionModule.briefSummary,"
    "protocolSection.descriptionModule.detailedDescription,"
    "protocolSection.conditionsModule.conditions,"
    "protocolSection.armsInterventionsModule.interventions,"
    "protocolSection.eligibilityModule.eligibilityCriteria,"
    "protocolSection.outcomesModule,"
    "protocolSection.designModule.phases"
)

# Uppercase acronyms that look like gene symbols but are not (trial/clinical jargon).
_STOP = {
    "DNA", "RNA", "MRNA", "FDA", "NCT", "MRI", "CT", "IV", "PK", "PD", "AUC", "ORR", "PFS",
    "OS", "DOR", "DLT", "TEAE", "SAE", "AE", "QOL", "ULN", "MAD", "ASO", "AAV", "CAR", "ADA",
    "US", "UK", "EU", "ICI", "SOC", "LTE", "PGI", "CGI", "QMT", "STS", "MWRT", "HPT", "MDHI",
    "GLP", "II", "III", "IV", "I", "NSCLC", "DM1", "DS", "VNS", "ECG", "QTC", "PR", "FVC",
    "NYHA", "LVEF", "LVMI", "ECOG", "RECIST", "BID", "QD", "PO", "SC", "CNS", "CSF", "HR",
    "PGIS", "CGIS", "MTD", "RP2D", "AUCTLAST", "CMAX", "TMAX", "IL", "TNF", "PDL",
}
_CTX = r"gene|mutation|variant|protein|mRNA|expression|inhibitor|deficiency|receptor|kinase|channel|transgene|isoform|targeting|encoding|antisense|agonist|antagonist|modulator|degrader|editing"
# GENE right before a context word: "SCN1A gene", "LAMP2B transgene", "DMPK RNA"
_RE_BEFORE = re.compile(r"\b([A-Z][A-Z0-9]{1,7})[- ]?(?:" + _CTX + r")\b")
# context word then GENE: "variant of the LAMP2 gene" handled by BEFORE; "targeting SCN1A"
_RE_AFTER = re.compile(r"\b(?:" + _CTX + r")\s+(?:the\s+|of\s+the\s+)?([A-Z][A-Z0-9]{1,7})\b", re.I)
# somatic mutation notation: KRAS G12C, EGFR L858R, BRAF V600E, exon skips
_RE_MUT = re.compile(r"\b([A-Z][A-Z0-9]{1,7})\s*[- ]?\s*(G12[A-Z]|V600[A-Z]|L858R|T790M|[A-Z]\d{2,4}[A-Z]|exon\s?\d+)\b")

# Curated monogenic disease -> gene fallback (condition text match).
_DISEASE_GENE = {
    "dravet": "SCN1A", "danon": "LAMP2", "myotonic dystrophy type 1": "DMPK",
    "huntington": "HTT", "duchenne": "DMD", "cystic fibrosis": "CFTR",
    "spinal muscular atrophy": "SMN2", "epidermolysis bullosa": "COL7A1",
    "alagille": "JAG1", "transthyretin": "TTR", "amyotrophic lateral sclerosis": "SOD1",
    "sickle cell": "HBB", "beta-thalassemia": "HBB", "hereditary angioedema": "SERPING1",
    "wilson": "ATP7B", "fabry": "GLA", "pompe": "GAA", "gaucher": "GBA1",
    "phenylketonuria": "PAH", "hemophilia a": "F8", "hemophilia b": "F9",
    "familial hypercholesterolemia": "LDLR", "retinitis pigmentosa": "RPGR",
}
_CANCER = re.compile(r"cancer|carcinoma|tumor|tumour|neoplasm|leukemia|leukaemia|lymphoma|"
                     r"melanoma|sarcoma|myeloma|glioma|glioblastoma|malignan|metasta", re.I)


def fetch_trial(nct: str) -> dict | None:
    url = CT + nct + "?fields=" + _FIELDS
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "x", "Connection": "close"})
        with urllib.request.urlopen(req, timeout=30) as r:
            return json.loads(r.read())
    except Exception:
        return None


def _text_and_conditions(t: dict):
    ps = t.get("protocolSection", {})
    idm = ps.get("identificationModule", {})
    dm = ps.get("descriptionModule", {})
    conditions = ps.get("conditionsModule", {}).get("conditions", []) or []
    parts = [idm.get("briefTitle", ""), idm.get("officialTitle", ""),
             dm.get("briefSummary", ""), dm.get("detailedDescription", "") or ""]
    parts += conditions
    for iv in ps.get("armsInterventionsModule", {}).get("interventions", []) or []:
        parts.append(iv.get("name", ""))
    parts.append(ps.get("eligibilityModule", {}).get("eligibilityCriteria", "") or "")
    om = ps.get("outcomesModule", {})
    for k in ("primaryOutcomes", "secondaryOutcomes"):
        for o in om.get(k, []) or []:
            parts.append(o.get("measure", ""))
            parts.append(o.get("description", "") or "")
    title = (idm.get("briefTitle", "") + " " + idm.get("officialTitle", "")).upper()
    return " \n ".join(p for p in parts if p), conditions, title


_ALIAS = {"IBAT": "SLC10A2", "ASBT": "SLC10A2", "NAV1.1": "SCN1A"}
_WORDS = {"THERAPY", "LOWERING", "WITHIN", "AND", "THE", "OF", "IN", "TO", "FOR", "WITH",
          "STUDY", "DOSE", "SAFETY", "PHASE", "PATIENTS", "SUBJECTS", "OPEN", "LABEL", "ARM"}


def extract_genes(nct: str) -> dict:
    """Return {gene, source, somatic, candidates, conditions}. Resolution order (union of
    routes — each covers what the others miss): (1) mutation notation, (2) 'X gene/mRNA/protein'
    text, (3) drug_search on the intervention (named/approved drugs via ChEMBL),
    (4) monogenic disease->gene."""
    t = fetch_trial(nct)
    if not t:
        return {"gene": None, "source": "fetch_failed", "somatic": False, "conditions": []}
    text, conditions, title = _text_and_conditions(t)
    ps = t.get("protocolSection", {})
    interventions = [iv.get("name", "") for iv in
                     ps.get("armsInterventionsModule", {}).get("interventions", []) or []]
    cond_txt = " ".join(conditions).lower()
    somatic = bool(_CANCER.search(cond_txt))

    scores: dict = {}
    def add(sym, pts, mut=False):
        sym = sym.upper()
        if sym in _STOP or sym in _WORDS or len(sym) < 2 or sym.isdigit():
            return
        s = scores.setdefault(sym, {"pts": 0, "mut": False})
        s["pts"] += pts + (2 if sym in title else 0)
        s["mut"] = s["mut"] or mut

    for m in _RE_MUT.finditer(text):
        add(m.group(1), 6, mut=True)
    for m in _RE_BEFORE.finditer(text):
        add(m.group(1), 3)
    for m in _RE_AFTER.finditer(text):
        add(m.group(1), 2)
    ranked = sorted(scores.items(), key=lambda kv: -kv[1]["pts"])
    cands = [s for s, _ in ranked[:6]]

    # 1/2. trial-text candidates (+ aliases), validated against Open Targets
    for sym, meta in ranked:
        gene = _ALIAS.get(sym, sym)
        if server._resolve_gene(gene):
            return {"gene": gene, "source": "trial_text" + ("+mut" if meta["mut"] else ""),
                    "somatic": somatic or meta["mut"], "candidates": cands, "conditions": conditions}

    # 3. named-drug route via ChEMBL (maralixibat->SLC10A2, olezarsen->APOC3)
    for name in interventions:
        low = (name or "").lower()
        if not name or low in ("placebo", "sham comparator", "pembrolizumab", "standard of care"):
            continue
        try:
            d = server.drug_search(name)
            gene = (d.get("target_pipeline") or {}).get("gene", "") if "error" not in d else ""
        except Exception:
            gene = ""
        if gene:
            return {"gene": gene, "source": "drug_search", "somatic": somatic,
                    "candidates": cands, "conditions": conditions}

    # 4. monogenic disease -> gene
    for key, gene in _DISEASE_GENE.items():
        if key in cond_txt:
            return {"gene": gene, "source": "disease_map", "somatic": False,
                    "candidates": cands, "conditions": conditions}
    return {"gene": None, "source": "unresolved", "somatic": somatic,
            "candidates": cands, "conditions": conditions}


def grade_gene(gene: str) -> dict:
    """Radar grade for a gene: verdict tag, best genetic grade, druggability."""
    g = server.gene_search(gene)
    if "error" in g:
        return {"tag": "?", "best": "-", "drugs": 0}
    grades = [o["grade"] for o in g.get("opportunities", [])]
    best = "A" if "A" in grades else "B" if "B" in grades else "C" if "C" in grades else "-"
    return {"tag": g["verdict"]["tag"], "best": best,
            "drugs": g.get("target_pipeline", {}).get("drugs_count", 0)}


if __name__ == "__main__":
    # Calibration set: known asset -> gene ground truth.
    CALIB = [
        ("STOK/zorevunersen", "NCT06872125", "SCN1A"),
        ("RCKT/RP-A501", "NCT06092034", "LAMP2"),
        ("DYN/DYNE-101", "NCT05481879", "DMPK"),
        ("QURE/AMT-130", "NCT05243017", "HTT"),
        ("KRYS/KB803", "NCT07016750", "COL7A1"),
        ("IONS/olezarsen", "NCT05079919", "APOC3"),
        ("MIRM/maralixibat", "NCT06553768", "SLC10A2"),
        ("BBOT/BBO-8520", "NCT06343402", "KRAS"),
    ]
    ok = 0
    for label, nct, truth in CALIB:
        e = extract_genes(nct)
        hit = (e["gene"] or "").upper() == truth.upper()
        ok += hit
        print(f"  {'OK ' if hit else 'MISS'} {label:22s} {nct} -> {e['gene'] or '?':8s} "
              f"(truth {truth:8s}) [{e['source']}] cand={e.get('candidates', [])[:4]}")
    print(f"\n  extraction accuracy: {ok}/{len(CALIB)}")

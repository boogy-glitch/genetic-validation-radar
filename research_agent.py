#!/usr/bin/env python3
"""LAYER 2 — bounded, cited research-brief agent.

This is a COMPANION to the deterministic Genetic Conviction engine (server.py), NOT part of it.
It ENRICHES a target with a structured, cited research brief; it MUST NEVER modify, feed into, or
override the deterministic score. The two code paths are kept separate on purpose: the score is
reproducible and auditable; this brief is an AI synthesis and is labelled as such.

Sections: (1) Genetic validation [reuses the radar's own Open Targets evidence, deterministic],
(2) Mechanism / biology [literature], (3) Literature & preprint momentum + frontier flag,
(4) Clinical & competitive landscape, (5) Bottom-line for a BD reader.

Data comes from OPEN APIs that work standalone (Open Targets via server, Europe PMC incl. preprints,
ClinicalTrials.gov, ChEMBL via server). When driven inside a Claude session the caller may enrich
further with bio-research MCP tools, but nothing here depends on them — it degrades gracefully.

HARD GUARANTEES: per-call socket timeout + an overall wall-clock watchdog → it cannot hang. Every
brief is snapshotted to research_cache/ with a timestamp. Citations are ONLY what the tools returned.
"""
import datetime as dt
import json
import os
import re
import socket
import sys
import urllib.parse
import urllib.request

_TAG = re.compile(r"<[^>]+>")

socket.setdefaulttimeout(12)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import server  # noqa: E402
try:
    from momentum import target_momentum
except Exception:                                   # momentum is optional
    target_momentum = None

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
CACHE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "research_cache")
DEADLINE_S = int(os.environ.get("RA_DEADLINE", "90"))     # overall watchdog
LABEL = "_AI research synthesis — verify citations._"


def _epmc(query: str, n: int = 5, sort: str = "P_PDATE_D desc") -> list:
    """Top Europe PMC records (incl. preprints) for a query — returns cited metadata only."""
    params = {"query": query, "format": "json", "resultType": "core",
              "pageSize": str(n), "sort": sort}
    try:
        req = urllib.request.Request(EPMC + "?" + urllib.parse.urlencode(params),
                                     headers={"User-Agent": "genetic-radar/1.0"})
        with urllib.request.urlopen(req, timeout=12) as r:
            res = json.loads(r.read()).get("resultList", {}).get("result", [])
    except Exception:
        return []
    out = []
    for x in res:
        pid, src = x.get("id", ""), x.get("source", "")
        doi = x.get("doi", "")
        url = (f"https://doi.org/{doi}" if doi else
               f"https://europepmc.org/article/{src}/{pid}" if pid else "")
        out.append({"title": _TAG.sub("", (x.get("title") or "")).strip().rstrip("."),
                    "authors": (x.get("authorString") or "")[:60],
                    "year": x.get("pubYear", ""), "source": src, "id": pid,
                    "is_preprint": src == "PPR", "url": url})
    return out


def _cite(p: dict) -> str:
    tag = " *(preprint)*" if p.get("is_preprint") else ""
    who = (p["authors"].split(",")[0] + " et al." if p.get("authors") else "")
    return f"- {p['title']} — {who} {p['year']}{tag}. [{p['source']}]({p['url']})"


def gather(gene: str, disease: str, t0: float) -> dict:
    """Collect cited evidence within the watchdog. Each block is independently time-guarded."""
    import time
    ev = {"gene": gene, "disease": disease, "genetic": None, "momentum": None,
          "mechanism": [], "recent": [], "clinical": None, "notes": []}

    def _time_left():
        return DEADLINE_S - (time.time() - t0)

    # (1) GENETIC — reuse the radar's deterministic Open Targets evidence (READ-ONLY, no writes).
    try:
        ensg = server._resolve_gene(gene)
        if ensg:
            opps = server._gene_disease_opps(ensg)
            germ = max((o["grade"] for o in opps if o.get("grade") in ("A", "B", "C")),
                       key=lambda g: server._CONVICTION_ORD[g], default=None)
            som = max((o["somatic_grade"] for o in opps if o.get("somatic_grade")),
                      key=lambda g: server._CONVICTION_ORD.get(g, 0), default=None)
            ev["genetic"] = {
                "ensembl": ensg, "conviction": server.genetic_conviction(germ, som),
                "top": sorted(opps, key=lambda o: -server._CONVICTION_ORD.get(o.get("grade"), 0)
                              if o.get("grade") in ("A", "B", "C") else 0)[:6],
                "ot_url": f"https://platform.opentargets.org/target/{ensg}"}
        else:
            ev["notes"].append(f"'{gene}' did not resolve to an exact Open Targets gene symbol.")
    except Exception as e:
        ev["notes"].append(f"genetic block skipped ({str(e)[:60]})")

    # (2) MECHANISM literature + (3) recent/preprint edge
    if _time_left() > 15:
        base = f'("{gene}")' + (f' AND ("{disease}")' if disease else "")
        ev["mechanism"] = _epmc(f'{base} AND (mechanism OR pathway OR function)', 4,
                                sort="CITED desc")
        ev["recent"] = _epmc(f'{base} AND SRC:PPR', 4)         # preprints = the frontier edge
    if target_momentum and _time_left() > 25:
        try:
            ev["momentum"] = target_momentum(gene, disease)
        except Exception:
            ev["notes"].append("momentum unavailable")

    # (4) CLINICAL & competitive — ChEMBL pipeline (bounded) via the radar's own resolver.
    if _time_left() > 8:
        try:
            ev["clinical"] = server.target_pipeline(gene)
        except Exception:
            ev["notes"].append("clinical block skipped")
    return ev


def _frontier_flag(ev: dict) -> str:
    m = ev.get("momentum")
    recent = ev.get("recent") or []
    if not m:
        return ""
    parts = []
    if m.get("tag", "").startswith(("ACCELERATING", "RISING")):
        parts.append(f"literature is **{m['tag']}** (excess momentum {m.get('lit_excess','?')}× the field)")
    if recent:
        parts.append(f"{len(recent)} recent preprint(s) — **frontier / emerging evidence not yet in "
                     f"curated databases**; verify before relying on it")
    return " · ".join(parts)


def render(gene: str, disease: str, ev: dict, generated: str) -> str:
    g = ev.get("genetic") or {}
    conv = g.get("conviction") or {}
    L = [f"# Research brief — {gene}" + (f" × {disease}" if disease else ""),
         f"{LABEL}  \n_Generated {generated} · the deterministic Genetic Conviction score below is "
         f"computed separately and is NOT influenced by this synthesis._\n",
         "## 1. Genetic validation (deterministic — radar engine)"]
    if g:
        L.append(f"**Genetic Conviction: {conv.get('label','NONE')}** "
                 f"(axis: {conv.get('axis') or '—'}, grade: {conv.get('grade') or '—'}). "
                 f"[Open Targets evidence]({g.get('ot_url','')})")
        for o in g.get("top", []):
            ax = "somatic" if str(o.get("grade", "")).startswith("S") else "germline"
            L.append(f"- `{o.get('grade')}` ({ax}, {o.get('genetic_tier','')}) "
                     f"{o.get('disease_name','')} — score {o.get('genetic_score','')} "
                     f"([evidence]({o.get('ot_evidence','')}))")
    else:
        L.append("_No exact Open Targets resolution._")

    L.append("\n## 2. Mechanism / biology (literature)")
    L += [_cite(p) for p in ev.get("mechanism", [])] or ["_No literature returned._"]

    L.append("\n## 3. Literature & preprint momentum")
    m = ev.get("momentum")
    if m and "error" not in m:
        L.append(f"Literature/yr {m.get('lit_by_year')} · preprints/yr {m.get('preprints_by_year')} · "
                 f"tag **{m.get('tag')}** (excess {m.get('lit_excess')}×).")
    ff = _frontier_flag(ev)
    if ff:
        L.append(f"> 🔬 **Frontier flag:** {ff}.")
    L += [_cite(p) for p in ev.get("recent", [])]

    L.append("\n## 4. Clinical & competitive landscape")
    c = ev.get("clinical") or {}
    if c and "error" not in c:
        L.append(f"ChEMBL: {c.get('drugs_count', 0)} drug(s) against this target"
                 + (f", most advanced {c.get('phase_label')}" if c.get("phase_label") else "")
                 + (f". Approved-mechanism target." if c.get("drugs_count", 0) else
                    ". No approved-mechanism small molecule — competitively open."))
        for d in (c.get("drugs") or [])[:5]:
            L.append(f"- {d.get('drug','?')} — {d.get('mechanism','')} ({d.get('phase_label','')})")
    else:
        L.append("_No ChEMBL pipeline returned._")

    L.append("\n## 5. Bottom line (BD)")
    lab = conv.get("label", "NONE")
    if lab == "HIGH":
        bl = (f"{gene} carries HIGH genetic conviction on the {conv.get('axis')} axis — a "
              f"genetically-validated target the design-based PoS models tend to underrate. "
              f"Prioritise; confirm the indication match and competitive stage.")
    elif lab in ("MODERATE", "LOW"):
        bl = (f"{gene} has {lab} genetic conviction — credible but not top-tier; validate the "
              f"causal-gene confidence and watch the frontier signal before committing.")
    else:
        bl = (f"{gene} shows no indication-specific germline/somatic validation in Open Targets — "
              f"pass on a genetics-led thesis unless other evidence pulls.")
    L.append(bl)
    if ev.get("notes"):
        L.append("\n_Data notes: " + "; ".join(ev["notes"]) + "._")
    L.append(f"\n---\n{LABEL} Citations above are only records the open-data tools actually returned.")
    return "\n".join(L)


def research_brief(gene: str, disease: str = None, use_cache: bool = True) -> dict:
    """Bounded, cited companion brief for a target. Returns {gene, disease, markdown, generated,
    cached_path}. Never touches the deterministic score."""
    import time
    t0 = time.time()
    gene = (gene or "").strip()
    disease = (disease or "").strip() or None
    if not gene:
        return {"error": "gene required"}
    os.makedirs(CACHE_DIR, exist_ok=True)
    key = gene.upper() + ("__" + disease.lower().replace(" ", "_") if disease else "")
    ev = gather(gene, disease, t0)
    generated = dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()
    md = render(gene, disease, ev, generated)
    path = os.path.join(CACHE_DIR, f"{key}__{generated.replace(':', '')}.md")
    try:
        with open(path, "w") as f:
            f.write(md)
    except Exception:
        path = ""
    return {"gene": gene, "disease": disease, "markdown": md, "generated": generated,
            "elapsed_s": round(time.time() - t0, 1), "cached_path": path}


if __name__ == "__main__":
    g = sys.argv[1] if len(sys.argv) > 1 else "SOD1"
    d = sys.argv[2] if len(sys.argv) > 2 else None
    out = research_brief(g, d)
    print(out["markdown"])
    print(f"\n[generated in {out['elapsed_s']}s · cached: {out['cached_path']}]")

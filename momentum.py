#!/usr/bin/env python3
"""Scientific-momentum axis for the Genetic Radar (read-only, stdlib-only, free API).

Measures how fast the literature on a target (optionally target x disease) is MOVING — total
publication velocity AND the leading edge of preprints (bioRxiv/medRxiv, the earliest signal) —
via Europe PMC's REST API (keyword + year searchable, includes preprints as SRC:PPR).

Thesis under test: rising preprint/publication momentum on a genetically-validated target in a
high-unmet-need indication is a LEADING indicator of well-founded early (Phase 1) programs.
"""
import json
import socket
import urllib.parse
import urllib.request

socket.setdefaulttimeout(20)
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"


def _hitcount(query: str) -> int:
    url = EPMC + "?" + urllib.parse.urlencode(
        {"query": query, "format": "json", "resultType": "idlist", "pageSize": 1})
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "genetic-radar/1.0"})
        with urllib.request.urlopen(req, timeout=20) as r:
            return int(json.loads(r.read()).get("hitCount", 0))
    except Exception:
        return -1  # sentinel: query failed (distinct from a true zero)


def _slope_ratio(counts: list) -> float:
    """Recent-2yr mean / prior-2yr mean (of full years), guarded against tiny denominators."""
    if len(counts) < 4:
        return 1.0
    recent = sum(counts[-2:]) / 2.0
    prior = sum(counts[-4:-2]) / 2.0
    return recent / prior if prior >= 1 else (recent + 1) / 1.0


_BASELINE_CACHE = {}


def field_baseline(this_year: int, years: int = 6) -> tuple:
    """Corpus-wide momentum (all of Europe PMC) leading into `this_year` — the yardstick that
    de-confounds the universal growth of science/preprints. Returns (lit_baseline, ppr_baseline)."""
    if this_year in _BASELINE_CACHE:
        return _BASELINE_CACHE[this_year]
    full = list(range(this_year - years, this_year))
    lit = [_hitcount(f"PUB_YEAR:{y}") for y in full]
    ppr = [_hitcount(f"SRC:PPR AND PUB_YEAR:{y}") for y in full]
    base = (round(_slope_ratio([c for c in lit if c >= 0]), 3),
            round(_slope_ratio([c for c in ppr if c >= 0]), 3))
    _BASELINE_CACHE[this_year] = base
    return base


def target_momentum(gene: str, disease: str = None, this_year: int = 2026, years: int = 6) -> dict:
    """Literature + preprint velocity for `gene` (optionally AND `disease`) over the last full
    years. Returns yearly counts, a momentum ratio, a preprint-share, and a tag."""
    gene = (gene or "").strip()
    if not gene:
        return {"error": "no gene"}
    base = f'("{gene}")'
    if disease:
        base += f' AND ("{disease}")'
    # full years only: exclude the partial current year from momentum, report it separately
    full = list(range(this_year - years, this_year))          # e.g. 2020..2025
    lit, ppr = {}, {}
    for y in full:
        lit[y] = _hitcount(f'{base} AND PUB_YEAR:{y}')
        ppr[y] = _hitcount(f'{base} AND SRC:PPR AND PUB_YEAR:{y}')
    lit_partial = _hitcount(f'{base} AND PUB_YEAR:{this_year}')
    ppr_partial = _hitcount(f'{base} AND SRC:PPR AND PUB_YEAR:{this_year}')

    lit_series = [lit[y] for y in full if lit[y] >= 0]
    ppr_series = [ppr[y] for y in full if ppr[y] >= 0]
    total = sum(lit_series)
    mom = round(_slope_ratio(lit_series), 2)
    ppr_mom = round(_slope_ratio(ppr_series), 2)
    recent_ppr = sum(ppr_series[-2:]) if len(ppr_series) >= 2 else sum(ppr_series)
    recent_lit = sum(lit_series[-2:]) if len(lit_series) >= 2 else max(total, 1)
    ppr_share = round(recent_ppr / recent_lit, 3) if recent_lit else 0.0

    # EXCESS momentum: gene growth vs the corpus baseline for the SAME year (de-confounds the
    # universal growth of science + preprints — housekeeping genes track the field, they do not
    # exceed it). This is the only momentum signal that survives a control.
    base_lit, base_ppr = field_baseline(this_year, years)
    lit_excess = round(mom / base_lit, 2) if base_lit else 1.0
    ppr_excess = round(ppr_mom / base_ppr, 2) if base_ppr else 1.0

    if total < 15:
        tag = "COLD (little literature)"
    elif lit_excess >= 1.3 or ppr_excess >= 1.5:
        tag = "ACCELERATING (excess)"
    elif lit_excess >= 1.1:
        tag = "RISING (excess)"
    elif lit_excess >= 0.9:
        tag = "TRACKS-FIELD"
    else:
        tag = "LOSING-SHARE"
    return {
        "gene": gene, "disease": disease,
        "years": full, "lit_by_year": [lit[y] for y in full],
        "preprints_by_year": [ppr[y] for y in full],
        "partial_year": {"year": this_year, "lit": lit_partial, "preprints": ppr_partial},
        "total_lit": total, "momentum": mom, "preprint_momentum": ppr_mom,
        "field_lit_baseline": base_lit, "field_ppr_baseline": base_ppr,
        "lit_excess": lit_excess, "preprint_excess": ppr_excess,
        "preprint_share_recent": ppr_share, "tag": tag,
    }


if __name__ == "__main__":
    # Iteration-1 calibration: hot/rising vs steady vs cold targets.
    for g, d in [("KRAS", None), ("GLP1R", "obesity"), ("SCN1A", "epilepsy"),
                 ("LRRK2", "Parkinson"), ("PCSK9", None), ("GPR12", None)]:
        m = target_momentum(g, d)
        if "error" in m:
            print(m); continue
        print(f"{g:7s}{('/'+d) if d else '':16s} | {m['tag']:22s} "
              f"mom={m['momentum']:<4} pprMom={m['preprint_momentum']:<4} "
              f"ppShare={m['preprint_share_recent']:<5} lit/yr={m['lit_by_year']} "
              f"ppr/yr={m['preprints_by_year']}")

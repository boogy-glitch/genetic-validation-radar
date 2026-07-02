#!/usr/bin/env python3
"""Genetic Validation Radar — held-out backtest of the genetic-evidence edge.

Turns "we cite Minikel/Nelson 2024" into "we validated the signal on a held-out
basket with our own engine". On a curated set of target -> indication pairs with
KNOWN outcomes (drugs that reached approval = WIN, famous clinical graveyards =
LOSS), labelled independently of the model, we run the PRODUCT'S OWN genetic
tiering (server._gql + the radar tier map) and measure whether the genetic signal
separates winners from losers — and whether the Mendelian > GWAS > none ordering
the product relies on actually holds in data we can pull for free.

Deterministic, stdlib-only, free public sources (Open Targets). Run:  python3 backtest.py
Writes data/backtest-latest.json and prints a summary an analyst can read.

LIMITATIONS (stated honestly — this is a curated separation test, not the full
BIO/Informa Phase-1 cohort study): the basket is hand-labelled from well-known
outcomes, so it measures whether the genetic signal *separates* known winners from
known graveyards, not an unbiased phase-transition probability. Survivorship and
selection effects apply. Famous "genetics present but drug failed" cases (CETP,
PLA2G7) are included on purpose — the thesis is enrichment, not a guarantee.
"""
from __future__ import annotations

import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import radar
import server

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
SUPPORT_MIN = 0.10   # genetic_association at/above this = "genetically supported"

# Curated held-out basket: (target, indication, label, note). Labels are assigned
# from real-world clinical outcomes, INDEPENDENT of any model output.
BASKET = [
    # ---- WINS: target with an approved drug for that indication ----
    ("PCSK9", "hypercholesterolemia",            "win", "evolocumab; LOF protective Mendelian"),
    ("SOD1",  "amyotrophic lateral sclerosis",   "win", "tofersen; Mendelian ALS"),
    ("TTR",   "transthyretin amyloidosis",       "win", "patisiran/tafamidis; Mendelian"),
    ("CFTR",  "cystic fibrosis",                 "win", "ivacaftor; Mendelian"),
    ("ANGPTL3", "dyslipidemia",                  "win", "evinacumab; Mendelian"),
    ("APOC3", "hypertriglyceridemia",            "win", "volanesorsen; Mendelian"),
    ("IL23R", "Crohn disease",                   "win", "risankizumab/ustekinumab axis; GWAS"),
    ("IL6R",  "rheumatoid arthritis",            "win", "tocilizumab; GWAS"),
    ("TYK2",  "psoriasis",                       "win", "deucravacitinib; GWAS"),
    ("HMGCR", "hypercholesterolemia",            "win", "statins"),
    ("BTK",   "chronic lymphocytic leukemia",    "win", "ibrutinib"),
    ("BCL2",  "chronic lymphocytic leukemia",    "win", "venetoclax"),
    ("JAK2",  "myelofibrosis",                   "win", "ruxolitinib"),
    ("EGFR",  "lung carcinoma",                  "win", "osimertinib (somatic)"),
    ("ALK",   "lung carcinoma",                  "win", "crizotinib (somatic)"),
    ("NTRK1", "cancer",                          "win", "larotrectinib (somatic fusion)"),
    ("KIT",   "gastrointestinal stromal tumor",  "win", "imatinib/avapritinib"),
    ("S1PR1", "multiple sclerosis",              "win", "ozanimod/fingolimod axis"),

    # ---- LOSSES: target whose drug failed for that indication (graveyards) ----
    ("BACE1", "Alzheimer disease",               "loss", "verubecestat failed"),
    ("PSEN1", "Alzheimer disease",               "loss", "gamma-secretase semagacestat failed"),
    ("AGER",  "Alzheimer disease",               "loss", "azeliragon (RAGE) failed"),
    ("HTR6",  "Alzheimer disease",               "loss", "idalopirdine failed"),
    ("CETP",  "coronary artery disease",         "loss", "torcetrapib/evacetrapib failed (genetics present)"),
    ("PLA2G7","coronary artery disease",         "loss", "darapladib failed (Lp-PLA2; genetics present)"),
    ("PLA2G2A","coronary artery disease",        "loss", "varespladib (sPLA2) failed"),
    ("TACR1", "major depressive disorder",       "loss", "aprepitant (NK1) failed for depression"),
    ("CRHR1", "major depressive disorder",       "loss", "CRF1 antagonists failed"),
    ("CCR5",  "rheumatoid arthritis",            "loss", "maraviroc/CCR5 failed for RA"),
    ("FAAH",  "osteoarthritis",                  "loss", "FAAH inhibitors failed for pain"),
    ("MMP9",  "cancer",                          "loss", "broad MMP-inhibitor failures"),
    ("NOS2",  "asthma",                          "loss", "iNOS inhibitors failed"),
    ("TLR4",  "sepsis",                          "loss", "eritoran failed"),
    ("GRM5",  "Parkinson disease",               "loss", "mGluR5 (dyskinesia) failed"),
    ("P2RX7", "major depressive disorder",       "loss", "P2X7 antagonists failed"),
]


def pair_genetics(target: str, disease: str) -> dict:
    """Genetic_association score + tier for one target->disease pair (product engine)."""
    out = {"genetic_score": 0.0, "genetic_tier": "none", "resolved": False, "efo": ""}
    ensg = server._resolve_gene(target)
    res  = radar.resolve(disease)
    if not ensg or not res:
        return out
    efo = res[0]
    out["efo"] = efo
    data = server._gql(server._GENE_DISEASES_Q, {"id": ensg, "size": 1000})
    rows = (((data.get("data") or {}).get("target") or {})
            .get("associatedDiseases") or {}).get("rows") or []
    for r in rows:
        if (r.get("disease") or {}).get("id") == efo:
            gen = next((s["score"] for s in r.get("datatypeScores", [])
                        if s.get("id") == "genetic_association"), 0.0)
            out["genetic_score"] = round(gen, 3)
            out["genetic_tier"]  = radar._tier(r.get("datasourceScores"))
            out["resolved"] = True
            return out
    out["resolved"] = True  # target+disease resolved, just no genetic association row
    return out


def _auc(wins: list, losses: list) -> float:
    """Mann-Whitney AUC: P(random win scores higher than random loss); ties=0.5."""
    if not wins or not losses:
        return float("nan")
    c = 0.0
    for w in wins:
        for l in losses:
            c += 1.0 if w > l else 0.5 if w == l else 0.0
    return round(c / (len(wins) * len(losses)), 3)


def run() -> dict:
    def _eval(item):
        target, disease, label, note = item
        g = pair_genetics(target, disease)
        return {"target": target, "disease": disease, "label": label, "note": note,
                "supported": g["genetic_score"] >= SUPPORT_MIN, **g}

    with ThreadPoolExecutor(max_workers=8) as ex:
        results = list(ex.map(_eval, BASKET))

    wins  = [r for r in results if r["label"] == "win"]
    losses = [r for r in results if r["label"] == "loss"]
    w_scores = [r["genetic_score"] for r in wins]
    l_scores = [r["genetic_score"] for r in losses]

    def rate(rows, pred):
        return round(sum(1 for r in rows if pred(r)) / len(rows), 3) if rows else 0.0

    is_mend = lambda r: r["genetic_tier"] == "Mendelian"
    sup     = lambda r: r["supported"]

    # 2x2 odds ratio: genetic support -> WIN (Haldane continuity +0.5)
    a = sum(1 for r in wins if r["supported"]) + 0.5      # win & supported
    b = sum(1 for r in wins if not r["supported"]) + 0.5  # win & unsupported
    c = sum(1 for r in losses if r["supported"]) + 0.5    # loss & supported
    d = sum(1 for r in losses if not r["supported"]) + 0.5
    odds_ratio = round((a / b) / (c / d), 2)

    # Tier-stratified win-rate across the whole basket -> empirical relative success
    tiers = {"Mendelian": [], "GWAS": [], "burden": [], "none": [], "weak": []}
    for r in results:
        tiers.setdefault(r["genetic_tier"], []).append(r)
    def winrate(rows):
        return (sum(1 for r in rows if r["label"] == "win") / len(rows)) if rows else None
    base_rows = tiers.get("none", []) + tiers.get("weak", [])
    base_wr = winrate(base_rows) or 0.0001
    tier_table = {}
    for t in ("Mendelian", "burden", "GWAS"):
        rows = tiers.get(t, [])
        wr = winrate(rows)
        tier_table[t] = {"n": len(rows), "win_rate": round(wr, 3) if wr is not None else None,
                         "empirical_RS_vs_none": round(wr / base_wr, 2) if wr is not None else None}

    summary = {
        "n_pairs": len(results), "n_win": len(wins), "n_loss": len(losses),
        "support_min": SUPPORT_MIN,
        "support_rate_win":  rate(wins, sup),
        "support_rate_loss": rate(losses, sup),
        "mean_genetic_win":  round(sum(w_scores) / len(w_scores), 3) if w_scores else 0.0,
        "mean_genetic_loss": round(sum(l_scores) / len(l_scores), 3) if l_scores else 0.0,
        "mendelian_rate_win":  rate(wins, is_mend),
        "mendelian_rate_loss": rate(losses, is_mend),
        "odds_ratio_support_to_win": odds_ratio,
        "auc_genetic_separates_win": _auc(w_scores, l_scores),
        "base_win_rate_no_genetics": round(base_wr, 3),
        "tier_win_rates": tier_table,
        "literature_RS": {"Mendelian": 3.5, "burden": 3.3, "GWAS": 2.3,
                          "source": "Minikel/Nelson 2024 (relative success multipliers the product uses)"},
    }
    return {"generated_at": radar.dt.datetime.now(radar.dt.timezone.utc)
                              .replace(microsecond=0).isoformat(),
            "summary": summary, "pairs": results,
            "method": "Curated held-out basket of known WIN/LOSS target-indication pairs, "
                      "scored with the product's own Open Targets genetic tiering. Measures "
                      "separation/enrichment, not unbiased phase-transition probability."}


def main() -> int:
    DATA.mkdir(parents=True, exist_ok=True)
    out = run()
    (DATA / "backtest-latest.json").write_text(json.dumps(out, indent=2))
    s = out["summary"]
    print("\nGenetic Validation Radar — held-out backtest")
    print("=" * 60)
    print(f"basket: {s['n_pairs']} pairs ({s['n_win']} wins / {s['n_loss']} losses)")
    print(f"genetic support rate   WIN {s['support_rate_win']:.0%}   vs   LOSS {s['support_rate_loss']:.0%}")
    print(f"mean genetic score     WIN {s['mean_genetic_win']:.2f}   vs   LOSS {s['mean_genetic_loss']:.2f}")
    print(f"Mendelian-tier rate    WIN {s['mendelian_rate_win']:.0%}   vs   LOSS {s['mendelian_rate_loss']:.0%}")
    print(f"odds ratio (support->win): {s['odds_ratio_support_to_win']}x")
    print(f"AUC (genetics separates win vs loss): {s['auc_genetic_separates_win']}")
    print(f"base win-rate w/o genetics: {s['base_win_rate_no_genetics']:.0%}")
    print("tier win-rate / empirical RS vs none:")
    for t, v in s["tier_win_rates"].items():
        print(f"  {t:9s} n={v['n']:2d}  win_rate={v['win_rate']}  RS={v['empirical_RS_vs_none']}")
    print(f"\nwrote {DATA / 'backtest-latest.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

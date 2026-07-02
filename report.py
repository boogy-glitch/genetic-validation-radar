#!/usr/bin/env python3
"""Genetic Validation Radar — report renderer.

Turns data/latest.json into a self-contained, shareable HTML report — the artifact a
techbio VC / pharma BD analyst opens. No dependencies. Every claim is source-linked.
"""

from __future__ import annotations

import html
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
GRADE_COLOR = {"A": "#1d7f50", "B": "#a36500", "C": "#8a93a3"}


def h(x) -> str:
    return html.escape(str(x if x is not None else ""))


def badge(grade: str) -> str:
    return (f'<span style="background:{GRADE_COLOR.get(grade, "#8a93a3")};color:#fff;'
            f'border-radius:5px;padding:1px 7px;font-weight:600;font-size:12px">{h(grade)}</span>')


def src_links(s: dict) -> str:
    out = []
    for label, key in (("genetics", "opentargets_evidence"), ("target", "opentargets_target"),
                       ("trials", "clinicaltrials"), ("FAERS", "fda_faers")):
        u = s.get(key)
        if u:
            out.append(f'<a href="{h(u)}" target="_blank">{label}</a>')
    return " · ".join(out)


def opp_row(o: dict, show_disease: bool = False) -> str:
    dis = f"<td>{h(o.get('disease', ''))}</td>" if show_disease else ""
    return (
        f"<tr><td>{badge(o['grade'])}</td>"
        f"<td><strong>{h(o['symbol'])}</strong><div class='sub'>{h(o['name'])}</div></td>"
        f"{dis}"
        f"<td>{h(o['genetic_tier'])}</td>"
        f"<td>{o['genetic_score']:.2f}</td>"
        f"<td>{h(', '.join(o['unlock_modalities']))}</td>"
        f"<td class='src'>{src_links(o.get('sources', {}))}</td></tr>"
    )


def render(d: dict) -> str:
    src = d["data_sources"]
    src_note = " · ".join(f"{h(v)}" for v in src.values())

    exec_rows = "".join(opp_row(o, show_disease=True) for o in d["top_opportunities"])
    exec_tbl = (
        "<table><thead><tr><th>Grade</th><th>Target</th><th>Disease</th><th>Genetic tier</th>"
        "<th>Score</th><th>Unlock modality</th><th>Verify</th></tr></thead>"
        f"<tbody>{exec_rows}</tbody></table>"
    )

    sections = []
    for dis in d["diseases"]:
        if not dis["opportunities"]:
            continue
        dem = dis["demand"]
        gc = dis["grade_counts"]
        rows = "".join(opp_row(o) for o in dis["opportunities"][:12])
        sections.append(f"""
        <div class="card">
          <h3>{h(dis['name'])}
            <a class="otlink" href="{h(dis['opentargets_disease'])}" target="_blank">Open Targets ↗</a>
          </h3>
          <p class="muted">Unmet-need index <strong>{dis['need_index']:.2f}</strong> ·
             {dem['terminated']} failed/withdrawn trials vs {dem['completed']} completed
             (failure ratio {dem['failure_ratio']:.0%}) · {dem['ae_reports']:,} FAERS reports ·
             grades A:{gc['A']} B:{gc['B']} C:{gc['C']}</p>
          <table><thead><tr><th>Grade</th><th>Target</th><th>Genetic tier</th><th>Score</th>
             <th>Unlock modality</th><th>Verify</th></tr></thead><tbody>{rows}</tbody></table>
        </div>""")

    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Genetic Validation Radar — {h(d['run_date'])}</title>
<style>
  body {{ margin:0; background:#f6f8fb; color:#1b2430;
         font:14px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,sans-serif; }}
  .wrap {{ max-width:1080px; margin:0 auto; padding:28px 22px 60px; }}
  header h1 {{ margin:0 0 4px; font-size:24px; letter-spacing:-0.2px; }}
  .tagline {{ color:#48566b; margin:0 0 2px; }}
  .meta {{ color:#7a8699; font-size:12px; margin-top:6px; }}
  h2 {{ font-size:15px; text-transform:uppercase; letter-spacing:0.06em; color:#48566b;
        margin:30px 0 10px; }}
  h3 {{ font-size:17px; margin:0 0 4px; }}
  .otlink {{ font-size:12px; font-weight:400; margin-left:8px; }}
  .muted {{ color:#6b7688; font-size:12.5px; margin:2px 0 12px; }}
  .card {{ background:#fff; border:1px solid #e3e8f0; border-radius:10px; padding:16px 18px;
           margin:14px 0; box-shadow:0 1px 2px rgba(20,30,50,.03); }}
  table {{ width:100%; border-collapse:collapse; }}
  th {{ text-align:left; font-size:11px; text-transform:uppercase; letter-spacing:.04em;
        color:#8a93a3; border-bottom:1px solid #e3e8f0; padding:7px 8px; }}
  td {{ padding:8px; border-bottom:1px solid #eef1f6; vertical-align:top; }}
  .sub {{ color:#8a93a3; font-size:11.5px; }}
  .src a {{ color:#176b87; text-decoration:none; font-size:12px; }}
  .src a:hover {{ text-decoration:underline; }}
  a {{ color:#176b87; }}
  .hero {{ background:#fff; border:1px solid #e3e8f0; border-radius:12px; padding:20px 22px; }}
  .pill {{ display:inline-block; background:#eef3f8; border-radius:20px; padding:2px 10px;
           font-size:12px; color:#3a4a60; margin-right:6px; }}
  footer {{ color:#9aa4b5; font-size:11.5px; margin-top:34px; border-top:1px solid #e3e8f0; padding-top:14px; }}
</style></head><body><div class="wrap">
<header class="hero">
  <h1>🧬 Genetic Validation Radar</h1>
  <p class="tagline">Genetically-validated, <strong>undrugged</strong> targets in
     high-unmet-need diseases — the earliest, most underpriced signal of drug success.</p>
  <div class="meta">
    <span class="pill">{d['disease_count']} diseases</span>
    <span class="pill">{d['opportunity_count']} opportunities</span>
    <span class="pill">run {h(d['run_date'])}</span>
    <br>Ranked by genetic-evidence strength (Mendelian/pLoF &gt; GWAS) × unmet need.
    Genetic evidence ≈ 85% of the early edge in drug success (Minikel/Nelson 2024); momentum signals fail.
    <br>Sources: {src_note}. Every row is click-through verifiable.
  </div>
</header>

<h2>Top opportunities (all diseases)</h2>
<div class="card">{exec_tbl}</div>

<h2>By disease</h2>
{''.join(sections)}

<footer>
  Grades — A: {h(d['grade_legend']['A'])}; B: {h(d['grade_legend']['B'])}; C: {h(d['grade_legend']['C'])}.<br>
  Generated {h(d['generated_at'])}. Public-data, deterministic, source-linked. Not investment or medical advice.
</footer>
</div></body></html>"""


def main() -> int:
    d = json.loads((DATA / "latest.json").read_text())
    out = DATA / "report-latest.html"
    out.write_text(render(d), encoding="utf-8")
    print(f"Wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

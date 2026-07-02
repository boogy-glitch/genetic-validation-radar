# Genetic Validation Radar

**A genetics-first, fully transparent conviction score for drug targets — built entirely on open data.**

Most models that estimate a drug program's odds lean on *trial-design* features (phase, randomization,
endpoint, enrollment). The Genetic Validation Radar scores a different, older signal: **human genetic
evidence that the target actually causes the disease** — the axis shown by Nelson (2015) and Minikel &
Nelson (2024) to roughly *double* the probability of clinical success, and to strengthen with confidence
in the causal gene.

## The finding

**Genetic conviction is orthogonal to conventional trial-design probability-of-success models.**
Because it measures target biology rather than trial mechanics, the conviction score is statistically
independent of design-based PoS models (rank correlation ≈ 0 across our tests) — so it *surfaces
genetically-validated programs those models rate as unremarkable*, and adds signal rather than
duplicating it.

## Validation

**1. Held-out curated backtest** ([`backtest.py`](backtest.py)) — a basket of *known* target→indication
outcomes (approved drugs vs famous clinical graveyards), labelled independently of the model, scored by
the product's own genetic tiering:

| Metric | Winners | Failures |
|---|---|---|
| Genetic support rate | 61% | 25% |
| Mean genetic score | 0.50 | 0.12 |
| Mendelian-tier rate | 39% | 6% |

- **AUC 0.74**, odds ratio **4.3×** (genetic support → approval)
- Win-rate by tier: Mendelian **88%** · GWAS **67%** · no-genetics **29%** (ordering holds)
- Honest scope: an enrichment/separation test on a curated basket — *not* an unbiased phase-transition
  probability. "Genetics present but failed" cases (CETP, PLA2G7) are included on purpose.

**2. Public benchmark harness** ([`benchmark_validation.py`](benchmark_validation.py)) — evaluates the
conviction score against the **[TOP / HINT benchmark](https://github.com/futianfan/clinical-trial-outcome-prediction)**
(~16,000 outcome-labelled Phase II/III trials, Fu et al., *Cell Patterns* 2022). The evaluation is
**indication-specific** (a gene is graded for the *trial's* disease, not its best disease anywhere) and
**stratified by therapeutic area** — a deliberate de-confound, since oncology trials fail far more often
than non-oncology regardless of target genetics.

## The score: Genetic Conviction

Two parallel, clearly-separated axes — never blended into a single opaque number:

| Axis | Grades | Evidence (Open Targets) |
|---|---|---|
| **Germline** | `A` / `B` / `C` | Mendelian (ClinVar, ClinGen, Orphanet, Genomics England…), GWAS, rare-variant burden — the Minikel/Nelson approval-probability signal |
| **Somatic** | `S-A` / `S-B` / `S-C` | Oncology drivers (IntOGen, COSMIC Cancer Gene Census, ClinVar-somatic) — target *validity* in cancer, **not** a trial-success predictor |

Grading is **indication-specific**: a gene is graded for the disease under study, not by its strongest
association anywhere — a distinction that matters, because almost any gene has *some* Mendelian hit
somewhere, and ignoring it makes "conviction" meaningless.

## Open data only — no keys, no scraping

| Source | Use |
|---|---|
| [Open Targets](https://platform.opentargets.org) (GraphQL) | genetic + somatic evidence, target–disease grading |
| [ChEMBL](https://www.ebi.ac.uk/chembl/) (REST) | molecule → mechanism → target gene |
| [ClinicalTrials.gov v2](https://clinicaltrials.gov/data-api/api) | clinical-stage programs, trial text |
| [openFDA / Drugs@FDA](https://open.fda.gov) | approvals, developer attribution |

Optional: set `OPENFDA_API_KEY` to raise openFDA rate limits. No other keys required.

## Design principles

- **Deterministic & traceable** — every grade is reproducible and links back to the underlying Open
  Targets evidence page. No LLM in the scoring path.
- **Single-file engine, stdlib-only** — `server.py` is the whole engine *and* an embedded dashboard; no
  build step, no framework.
- **Honest about uncertainty** — the code separates program-level calls (drug's real target resolved)
  from disease-level proxies, and the somatic axis is explicitly *not* treated as a success predictor.

## Run it

```bash
# Interactive dashboard + JSON API at http://localhost:8788
bash start_server.sh                 # then open http://localhost:8788/

# One-off daily data refresh + shareable HTML report
bash run_radar.sh && open data/report-latest.html

# Score a gene or a drug from Python
python3 -c "import server, json; print(json.dumps(server.gene_search('SOD1')['genetic_conviction']))"
python3 -c "import server, json; print(json.dumps(server.gene_search('KRAS')['somatic_counts']))"

# Validation + regression tests
python3 backtest.py
python3 tests_golden.py               # 18 golden tests
```

Requires only Python 3.9+ and network access to the public APIs above.

### Public-benchmark evaluation (optional)

```bash
git clone https://github.com/futianfan/clinical-trial-outcome-prediction
python3 benchmark_validation.py --benchmark-dir clinical-trial-outcome-prediction/data --sample 3000
```

## HTTP API (`server.py`)

- `GET /api/gene?q=SYMBOL` — gene profile: genetics-validated indications (graded A/B/C), somatic-driver
  counts (S-A/S-B/S-C), unified `genetic_conviction`, druggability
- `GET /api/drug?q=NAME` — molecule → target → BD brief (developer, competitive pipeline, verdict)
- `GET /api/opportunity?gene=X&efo=EFO_ID` — one target × disease deep-dive (germline + somatic axis)
- `GET /api/landscape?gene=X` — competitor list vs a target (phase, est. time-to-launch, developer)
- `GET /api/latest` — daily radar feed · `GET /api/backtest` — held-out validation · `GET /report` — HTML report

## Repository

| File | Role |
|---|---|
| `server.py` | genetics engine + embedded dashboard + JSON API |
| `radar.py` | daily disease→target opportunity run |
| `pharma_gene_extract.py` | NCT trial-text → target-gene extractor |
| `backtest.py` | held-out genetics-vs-outcome backtest |
| `benchmark_validation.py` | TOP/HINT public-benchmark evaluation harness |
| `report.py` | HTML report renderer |
| `tests_golden.py` | 18 golden regression tests |
| `diseases.json` | disease universe the radar covers |

## Built with Claude — Life Sciences hackathon

Built for **Built with Claude: Life Sciences** (Anthropic × Gladstone Institutes). Claude was the
pair-engineer throughout: designing the germline/somatic grading, hardening the data layer against hangs,
writing the golden tests, and running the therapeutic-area de-confound analysis that shaped the honest
framing above.

## License

[MIT](LICENSE). Not investment or medical advice.

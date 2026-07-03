#!/usr/bin/env python3
"""Golden-output regression tests for the Genetic Validation Radar.

Stdlib-only (unittest), Python 3.9. Hits the live ChEMBL / Open Targets / openFDA
APIs through server.drug_search, so it needs network access; if the network is
unavailable the tests SKIP rather than fail.

Run:  python3 tests_golden.py        (verbose)
      python3 -m unittest tests_golden

What it locks down (so future API/logic drift is caught):
  * payload SHAPE — the keys a BD reader / the SPA depend on
  * canonical pharmacology:
      tofersen   -> SOD1, verdict HIGH-INTEREST, ALS surfaced & on-label
      imatinib   -> lead candidate gene KIT (GIST / cutaneous mastocytosis)
      venetoclax -> primary target BCL2, verdict WORTH A LOOK, opps non-empty
      gibberish  -> graceful {"error": ...}, no crash
"""
import json
import unittest
import urllib.error
import warnings
from pathlib import Path

import server

# unittest enables warnings that the runtime ignores by default. urllib+SSL on
# CPython 3.9 emits a benign ResourceWarning at GC time for sockets that are
# already closed (verified [closed] in the repr) — a GC-timing artifact, not a
# leak. Sending "Connection: close" minimises it; silence the residue in tests.
warnings.filterwarnings("ignore", category=ResourceWarning)


def _try_search(name):
    """drug_search(name) but turn a network failure into a SkipTest signal."""
    try:
        return server.drug_search(name)
    except (urllib.error.URLError, TimeoutError, ConnectionError) as e:  # offline
        raise unittest.SkipTest(f"network unavailable: {e}")


def _try_gene(name):
    """gene_search(name) but turn a network failure into a SkipTest signal."""
    try:
        return server.gene_search(name)
    except (urllib.error.URLError, TimeoutError, ConnectionError) as e:  # offline
        raise unittest.SkipTest(f"network unavailable: {e}")


def _lead(payload):
    """The lead expansion candidate: best off-label A, then B, then first."""
    nl = [o for o in payload.get("opportunities", []) if not o.get("on_label")]
    return (next((o for o in nl if o["grade"] == "A"),
            next((o for o in nl if o["grade"] == "B"),
            nl[0] if nl else None)))


# Keys every successful drug_search payload must carry (SPA + brief depend on them).
_REQUIRED_TOP_KEYS = {
    "drug", "as_of", "chembl_id", "chembl_url", "developer",
    "target_pipeline", "verdict", "grade_counts", "targets", "opportunities",
}
_REQUIRED_VERDICT_KEYS = {"tag", "color", "headline", "rationale",
                          "recommendation", "action"}
_REQUIRED_OPP_KEYS = {"symbol", "disease_id", "disease_name", "therapeutic_area",
                      "genetic_score", "genetic_tier", "grade", "weak",
                      "evidence_count", "ot_evidence"}


class PayloadShape(unittest.TestCase):
    def test_shape(self):
        d = _try_search("tofersen")
        self.assertNotIn("error", d)
        self.assertTrue(_REQUIRED_TOP_KEYS <= set(d), _REQUIRED_TOP_KEYS - set(d))
        self.assertTrue(_REQUIRED_VERDICT_KEYS <= set(d["verdict"]),
                        _REQUIRED_VERDICT_KEYS - set(d["verdict"]))
        self.assertEqual(set(d["grade_counts"]), {"A", "B", "C"})
        self.assertTrue(d["opportunities"], "expected non-empty opportunities")
        self.assertTrue(_REQUIRED_OPP_KEYS <= set(d["opportunities"][0]),
                        _REQUIRED_OPP_KEYS - set(d["opportunities"][0]))


class CanonicalPharmacology(unittest.TestCase):
    def test_tofersen_sod1_als(self):
        d = _try_search("tofersen")
        self.assertEqual(d["target_pipeline"]["gene"], "SOD1")
        self.assertEqual(d["verdict"]["tag"], "HIGH-INTEREST")
        als = next((o for o in d["opportunities"]
                    if o["disease_name"] == "amyotrophic lateral sclerosis"), None)
        self.assertIsNotNone(als, "ALS must be present for tofersen")
        self.assertTrue(als.get("on_label"), "ALS must be flagged on-label for tofersen")
        # GAP A: known GWAS pleiotropy noise must NOT leak as a visible opportunity.
        names = {o["disease_name"].lower() for o in d["opportunities"]}
        for junk in ("tonsillitis", "placental abruption", "skull disorder"):
            self.assertNotIn(junk, names, f"junk indication leaked: {junk}")

    def test_imatinib_lead_kit(self):
        d = _try_search("imatinib")
        self.assertEqual(d["verdict"]["tag"], "HIGH-INTEREST")
        lead = _lead(d)
        self.assertIsNotNone(lead)
        self.assertEqual(lead["symbol"], "KIT")
        self.assertIn(lead["disease_name"],
                      ("cutaneous mastocytosis", "gastrointestinal stromal tumor"))
        self.assertIn("Novartis", d["developer"].get("company", ""))

    def test_venetoclax_bcl2(self):
        d = _try_search("venetoclax")
        self.assertEqual(d["target_pipeline"]["gene"], "BCL2")
        self.assertEqual(d["verdict"]["tag"], "WORTH A LOOK")
        self.assertTrue(d["opportunities"], "venetoclax opportunities must be non-empty")

    def test_gibberish_graceful_error(self):
        d = _try_search("zzqxwgibberish123notadrug")
        self.assertIn("error", d)
        self.assertIsInstance(d["error"], str)


class DeveloperAttribution(unittest.TestCase):
    """Drugs@FDA-sourced originator must beat label repackagers/authorized-generics."""

    def test_atorvastatin_not_a_repackager(self):
        d = _try_search("atorvastatin")
        co = d["developer"].get("company", "").lower()
        for bad in ("prasco", "bryant ranch", "a-s medication", "remedyrepack",
                    "direct_rx", "nucare", "northwind", "pd-rx"):
            self.assertNotIn(bad, co, f"repackager surfaced as developer: {co}")

    def test_mavacamten_current_owner(self):
        # Drugs@FDA reflects the post-acquisition sponsor (Bristol, not MyoKardia).
        d = _try_search("mavacamten")
        self.assertIn("bristol", d["developer"].get("company", "").lower())

    def test_originator_high_confidence_for_innovators(self):
        for name in ("tirzepatide", "sotorasib", "dupilumab"):
            d = _try_search(name)
            self.assertEqual(d["developer"].get("confidence"), "high", name)


class Round1Defects(unittest.TestCase):
    """Locks the round-1 defect fixes so they can't silently regress."""

    def test_withdrawn_drug_surfaced(self):
        # ChEMBL withdrawn_flag must override status and cap the verdict tag.
        for name in ("cerivastatin", "thalidomide"):
            d = _try_search(name)
            self.assertNotIn("error", d, name)
            self.assertTrue(d["developer"].get("withdrawn"), f"{name} must be flagged withdrawn")
            self.assertIn("Withdrawn", d["developer"]["status"], name)
            self.assertNotEqual(d["verdict"]["tag"], "HIGH-INTEREST",
                                f"{name} must not be unqualified HIGH-INTEREST")

    def test_metformin_primary_not_mt_subunit(self):
        # MT-* / large-complex subunits must never be the primary target; the lead
        # must not be a mitochondrial-disease expansion for a diabetes biguanide.
        d = _try_search("metformin")
        g = d["target_pipeline"]["gene"]
        self.assertFalse(g.upper().startswith("MT-"), f"primary gene was MT-* subunit: {g}")
        names = {o["disease_name"].lower() for o in d["opportunities"]}
        for junk in ("melas syndrome", "leigh syndrome"):
            self.assertNotIn(junk, names, f"mito-disease leaked into metformin opps: {junk}")

    def test_own_indication_not_an_expansion(self):
        # apostrophe/qualifier on-label cases: the drug's OWN approved indication
        # must be flagged on_label and must NOT be the lead expansion candidate.
        d = _try_search("patisiran")
        lead = _lead(d)
        if lead:
            self.assertNotIn("amyloidosis", lead["disease_name"].lower(),
                             "patisiran's own TTR-amyloidosis must not lead as expansion")
        n = _try_search("nusinersen")
        on = [o for o in n["opportunities"] if o.get("on_label")]
        self.assertTrue(any("spinal muscular atrophy" in o["disease_name"].lower() for o in on),
                        "nusinersen SMA must be flagged on-label")

    def test_targeted_oncology_no_germline_syndrome_lead(self):
        # A targeted inhibitor must not lead with a germline developmental syndrome.
        for name in ("sotorasib", "vemurafenib"):
            d = _try_search(name)
            lead = _lead(d)
            self.assertIsNotNone(lead, name)
            dn = lead["disease_name"].lower()
            for stem in ("rasopathy", "noonan", "cardiofaciocutaneous"):
                self.assertNotIn(stem, dn, f"{name} led with germline syndrome: {dn}")


class GeneSearchHonesty(unittest.TestCase):
    """Gene-search biomarker-flood reframe + exact-match resolution."""

    def test_biomarker_flood_reframed(self):
        # Ubiquitous biomarker genes must be reframed, not presented as competitors.
        for g in ("MYC", "TP53", "APOE"):
            d = _try_gene(g)
            self.assertNotIn("error", d, g)
            self.assertIn("BIOMARKER MENTION", d["verdict"]["tag"], g)

    def test_narrow_gene_keeps_real_assets(self):
        # POLG (narrow Mendelian) must keep its real clinical assets incl. the
        # Elamipretide extension/expanded-access program.
        d = _try_gene("POLG")
        a = d["clinical_assets"]
        self.assertNotIn("BIOMARKER MENTION", d["verdict"]["tag"])
        self.assertGreaterEqual(a["count"], 4)
        ela = next((i for i in a["items"] if i["drug"].lower().startswith("elamipretide")), None)
        self.assertIsNotNone(ela, "Elamipretide must be present for POLG")
        self.assertTrue(ela.get("has_extension"), "Elamipretide extension must be present")

    def test_disease_gene_modality_consistent(self):
        # F8 (hemophilia A) and HTT (Huntington) are monogenic DISEASE genes with
        # real therapies that REPLACE/restore/lower the protein (factor VIII
        # replacement; HTT-lowering ASO/gene-therapy) — their drug names don't
        # carry the gene token, so the old token-share heuristic mislabelled F8 as
        # a biomarker while HTT (ALN-HTT02) slipped through. They must now be
        # CONSISTENT: both an honest non-small-molecule DISEASE-GENE state, and
        # NEITHER may be called a biomarker mention.
        f8, htt = _try_gene("F8"), _try_gene("HTT")
        for g, d in (("F8", f8), ("HTT", htt)):
            self.assertNotIn("error", d, g)
            tag = d["verdict"]["tag"]
            self.assertNotIn("BIOMARKER MENTION", tag,
                             f"{g} must not be called a biomarker — it is a real disease gene")
            self.assertIn("DISEASE GENE", tag,
                          f"{g} must be flagged as a non-small-molecule disease gene")
        self.assertEqual(f8["verdict"]["tag"], htt["verdict"]["tag"],
                         "F8 and HTT must classify identically (consistency lock)")

    def test_dictionary_word_not_a_gene(self):
        # Fuzzy resolution must not silently turn common words into genes.
        for w in ("CELL", "THE", "LET"):
            d = _try_gene(w)
            self.assertIn("error", d, f"{w} should not resolve to a gene")


class BacktestValidation(unittest.TestCase):
    """Locks the held-out backtest result: the genetic signal must separate
    known winners from known graveyards, and Mendelian must beat the no-genetics
    baseline. Reads the committed data/backtest-latest.json (skips if absent)."""

    @classmethod
    def setUpClass(cls):
        f = Path(server.DATA) / "backtest-latest.json"
        if not f.exists():
            raise unittest.SkipTest("data/backtest-latest.json absent — run backtest.py")
        cls.s = json.loads(f.read_text())["summary"]

    def test_genetics_separates_winners(self):
        self.assertGreaterEqual(self.s["auc_genetic_separates_win"], 0.65)
        self.assertGreater(self.s["odds_ratio_support_to_win"], 1.5)
        self.assertGreater(self.s["support_rate_win"], self.s["support_rate_loss"])
        self.assertGreater(self.s["mean_genetic_win"], self.s["mean_genetic_loss"])

    def test_tier_ordering_holds(self):
        mend = self.s["tier_win_rates"]["Mendelian"]["win_rate"]
        base = self.s["base_win_rate_no_genetics"]
        self.assertIsNotNone(mend)
        self.assertGreater(mend, base, "Mendelian win-rate must exceed no-genetics baseline")


class ResearchAgentLayer(unittest.TestCase):
    """Layer 2 (companion research brief): must be structured, cited, bounded, and MUST NOT
    touch the deterministic score."""

    def test_brief_is_structured_cited_and_bounded(self):
        import time
        import research_agent
        t0 = time.time()
        out = research_agent.research_brief("SOD1", "amyotrophic lateral sclerosis")
        elapsed = time.time() - t0
        md = out.get("markdown", "")
        # bounded (well under the watchdog)
        self.assertLess(elapsed, 120, "research brief exceeded the time cap")
        # structured — all five sections present
        for sec in ("## 1. Genetic validation", "## 2. Mechanism", "## 3. Literature",
                    "## 4. Clinical", "## 5. Bottom line"):
            self.assertIn(sec, md, f"missing section: {sec}")
        # labelled as AI synthesis
        self.assertIn("AI research synthesis", md)
        # cited — at least one real link the tools returned (OT evidence / DOI / europepmc)
        self.assertTrue(any(s in md for s in ("platform.opentargets.org", "doi.org", "europepmc.org")),
                        "brief has no citations")
        # snapshotted
        self.assertTrue(out.get("cached_path"), "brief was not snapshotted")

    def test_agent_does_not_mutate_the_deterministic_score(self):
        # The deterministic conviction for a gene must be identical before and after a brief runs.
        import research_agent
        ensg = server._resolve_gene("SOD1")
        before = server.genetic_conviction(
            max((o["grade"] for o in server._gene_disease_opps(ensg) if o.get("grade") in ("A", "B", "C")),
                key=lambda g: server._CONVICTION_ORD[g], default=None))
        research_agent.research_brief("SOD1")
        after = server.genetic_conviction(
            max((o["grade"] for o in server._gene_disease_opps(ensg) if o.get("grade") in ("A", "B", "C")),
                key=lambda g: server._CONVICTION_ORD[g], default=None))
        self.assertEqual(before, after, "research agent must not alter the deterministic score")


class L2GCausalGate(unittest.TestCase):
    """L2G causal-gene gate on the GWAS germline tier. TOP/HINT-validated (2026): a GWAS
    association with LOW locus-to-gene confidence predicts trial success WORSE than no genetic
    evidence, so it must not be credited as germline. Mendelian/burden grades are never gated."""

    @classmethod
    def setUpClass(cls):
        ensg = server._resolve_gene("SOD1")
        cls.opps = server._gene_disease_opps(ensg)
        cls.germline = [o for o in cls.opps if o.get("grade") in ("A", "B", "C")]

    def test_gate_invariant_no_weak_l2g_gwas_survives(self):
        # The gate's guarantee: every surviving GWAS-tier germline opportunity clears the L2G floor.
        for o in self.germline:
            if o.get("genetic_tier") == "GWAS":
                self.assertGreaterEqual(
                    o.get("l2g_score", 0), server._L2G_GATE,
                    f"weak-L2G GWAS association leaked through: {o.get('disease_name')} "
                    f"(L2G {o.get('l2g_score')})")

    def test_mendelian_als_survives_the_gate(self):
        names = " | ".join(o.get("disease_name", "").lower() for o in self.germline)
        self.assertIn("amyotrophic lateral sclerosis", names,
                      "SOD1's Mendelian ALS association must survive (Mendelian is never gated)")

    def test_sod1_gwas_pleiotropy_is_filtered(self):
        # The canonical low-L2G GWAS false positives must be gone from the germline opportunities.
        names = " | ".join(o.get("disease_name", "").lower() for o in self.germline)
        for junk in ("cervical", "diabetes mellitus"):
            self.assertNotIn(junk, names, f"low-L2G GWAS pleiotropy not filtered: {junk}")


if __name__ == "__main__":
    import sys
    # TextTestRunner (unlike unittest.main) does not reset warning filters, so the
    # selective ResourceWarning ignore above survives — only that benign GC artifact
    # is hidden; any real warning still surfaces.
    warnings.simplefilter("ignore", ResourceWarning)
    suite = unittest.TestLoader().loadTestsFromModule(sys.modules[__name__])
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    sys.exit(0 if result.wasSuccessful() else 1)

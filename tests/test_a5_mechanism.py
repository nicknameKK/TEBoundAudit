"""Mechanism reporting must not influence top-level calls or safety."""
import copy
import unittest

from teboundaudit.triage import decide, exonization_tag, TRUE
from test_isoforms import CFG, IndependentEvidence, event, run_model

LINEAGE = "lineage_specific_te_exonization"
CONSERVED = "conserved_host_or_ancient_te_exon"
OTHER = "supported_coding_exon"


class MechanismTest(unittest.TestCase):
    def test_coverage_intervals(self):
        for coverage, expected in ((0, LINEAGE), (.042, LINEAGE), (.1, LINEAGE),
                                   (.1000001, OTHER), (.4999999, OTHER),
                                   (.50, CONSERVED), (1.0, CONSERVED), (None, OTHER)):
            with self.subTest(coverage=coverage):
                self.assertEqual(exonization_tag(dict(best={"ref":"Q"}, suspect_cov=coverage),
                                                CFG["overlap"]), expected)

    def test_absent_host_is_not_zero_coverage(self):
        e,_ = event()
        e["te"] = [[300,363]]
        result,draft,_,_ = run_model(e,[],IndependentEvidence({"a","z"}))
        self.assertEqual((result["label"],result["protected"],result["mechanism_tag"],draft),
                         (TRUE,True,OTHER,None))

    def test_trust_filter_precedes_tag(self):
        e,hits = event()
        e["te"] = [[300,363]]
        for h in hits:
            h["identity"] = .59
        result,_,_,_ = run_model(e,hits,IndependentEvidence({"a","z"}))
        self.assertEqual((result["label"],result["mechanism_tag"]),(TRUE,OTHER))

    def test_isoforms_keep_protection_and_representative_tag(self):
        e,hits = event()
        e["te"] = [[300,363]]
        original,_,obj,_ = run_model(e,hits,IndependentEvidence({"a","z"}))
        self.assertEqual(original["mechanism_tag"],CONSERVED)
        rep = obj["member_tids"][0]
        next(m for m in obj["models"] if m["tid"] != rep)["suspect_cov"] = .042
        rows = []
        result,draft = decide(obj,CFG,rows)
        self.assertEqual({r["mechanism_tag"] for r in rows},{LINEAGE,CONSERVED})
        self.assertEqual(result,original)
        self.assertTrue(result["protected"])
        self.assertIsNone(draft)

    def test_only_report_changes_when_threshold_is_reused(self):
        c = copy.deepcopy(CFG["overlap"])
        c["max_host_coverage_of_suspect"] = .05
        self.assertEqual(exonization_tag(dict(best={"ref":"Q"},suspect_cov=.09),c), OTHER)

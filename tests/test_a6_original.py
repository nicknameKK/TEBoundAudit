"""Independent original junction protection at final export."""
import argparse
import tempfile
import tomllib
import unittest
from pathlib import Path
from unittest.mock import patch

from teboundaudit.common import DATA, Stage, digest, dump
from teboundaudit.support import Support, original_splice_checks
from teboundaudit.triage import (ABSTAIN, SPLIT, TRUNC, annotate_review, eligible_draft,
                                 independent_sj)
from test_a4_recovery import CFG, example, fragments


def replaced(label=SPLIT):
    obj,hit,res = example()
    obj["f"]["recovery_candidate"] = res["label"] = label
    obj["models"][0]["cds"] = [[0,20],[40,50]]
    return obj,hit,res


def data(original,novel):
    return fragments(novel)+[([(0,20),(40,50)],{(20,40)})]*original


class OriginalProtection(unittest.TestCase):
    def trial(self,counts,label=SPLIT):
        obj,hit,res = replaced(label)
        handles = [(str(i),None,"fr-firststrand") for i in range(len(counts))]
        checks = []
        with patch("teboundaudit.draft.read_features",side_effect=[data(*x) for x in counts]):
            writable,rows = annotate_review(obj,res,hit,handles,CFG,checks)
        self.assertEqual(len(rows),len(counts))
        self.assertEqual(eligible_draft(obj,res,hit,CFG),writable)
        return writable,res,checks

    def test_both_structural_types_and_review_flags(self):
        for label in (TRUNC,SPLIT):
            ok,res,checks = self.trial([(409,0)],label)
            self.assertFalse(ok)
            self.assertTrue(res["protected"])
            self.assertEqual(res["label"],ABSTAIN)
            self.assertEqual(res["reason_code"],"homology_transcript_conflict")
            self.assertIsNone(res["mechanism_tag"])
            self.assertIsNone(res["fix_id"])
            self.assertIn("competing_original_splice",res["evidence_flags"])
            self.assertIn("original_splice_veto",res["evidence_flags"])
            self.assertEqual(checks[0]["ratio"],1.0)

    def test_inclusive_threshold(self):
        ok,res,checks = self.trial([(3,27)])
        self.assertFalse(ok)
        self.assertEqual(checks[0]["ratio"],0.10)
        self.assertTrue(checks[0]["conflict"])

    def test_subthreshold_retains_trace_but_not_veto(self):
        for novel in (28,564):
            ok,res,checks = self.trial([(3,novel)])
            self.assertTrue(ok)
            self.assertFalse(checks[0]["conflict"])
            self.assertIn("competing_original_splice",res["evidence_flags"])
            self.assertNotIn("original_splice_veto",res["evidence_flags"])

    def test_reads_not_pooled(self):
        for counts in ([],[(2,0),(2,0)]):
            ok,res,checks = self.trial(counts)
            self.assertTrue(ok)
            self.assertFalse(checks)

    def test_one_library_can_block_despite_support_elsewhere(self):
        ok,res,checks = self.trial([(0,564),(3,0)])
        self.assertFalse(ok)
        self.assertEqual([r["sample"] for r in checks],["1"])
        self.assertEqual(res["draft_rna_samples"],["0"])

    def test_weakest_novel_junction_and_no_novel_fallback(self):
        for novel,expected in (([400,0],0),([27,564],27),([],0)):
            r = dict(event_id="e",sample="leaf",original_reads=[1,3,7],
                     replaced_junctions0=[(10,15),(30,60),(120,200)],novel_reads=novel)
            checks = list(original_splice_checks(r,CFG["transcript"]))
            self.assertEqual([x["start0"] for x in checks],[30,120])
            self.assertTrue(all(x["conflict"] and x["min_novel_reads"]==expected for x in checks))

    def test_unchanged_splice_excluded(self):
        obj,h,res = replaced()
        h.update(cds=[[0,20],[40,100],[200,250]],motifs=["GT-AG","GT-AG"])
        checks = []
        with patch("teboundaudit.draft.read_features",return_value=data(409,0)):
            self.assertTrue(annotate_review(obj,res,h,[("s",None,"unstranded")],CFG,checks)[0])
        self.assertEqual(checks,[])

    def test_star_competition_not_full_recovery(self):
        with tempfile.TemporaryDirectory() as folder:
            sj = Path(folder)/"SJ.out.tab"
            sj.write_text("c\t21\t40\t2\t2\t0\t3\t0\t17\n")
            with Support(CFG,sj=["s="+str(sj)]) as source:
                for strand in "+-":
                    obj,h,res = replaced()
                    obj["f"]["strand"] = strand
                    checks = []
                    ok,rows = annotate_review(obj,res,h,[],CFG,checks,source.samples)
                    self.assertEqual(ok,strand=="+")
                    self.assertEqual(len(checks),int(strand=="-"))
                    self.assertEqual(rows,[])
                    self.assertFalse(res["draft_rna_samples"])

    def test_no_duplicate_sj_and_bam_or_unpinned_sources(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder)/"sj"
            p.write_text("x")
            st = Stage(argparse.Namespace(out=Path(folder)/"out",config=DATA/"config/defaults.toml"))
            self.assertEqual(independent_sj(["s="+str(p)],{"s"},{},st),[])
            with self.assertRaises(ValueError):
                independent_sj([str(p)],set(),{str(p.resolve()):"changed"},st)

    def test_only_frozen_compatible_config_may_reuse_evidence(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            old = Path(__file__).resolve().parents[1]/"config/a4_defaults.toml"
            prior = dict(config_sha256=digest(old),config=tomllib.loads(old.read_text()))
            dump(root/"PARAMETERS.json",prior)
            dump(root/"evidence.json",[])
            (root/"SHA256SUMS.txt").write_text(digest(root/"evidence.json")+"  evidence.json\n")
            # Preserve the a6 compatibility check under its archived config.
            st = Stage(argparse.Namespace(out=root/"out",config=old.with_name("a6_defaults.toml")))
            self.assertEqual(st.previous(root,"evidence.json"),[])
            st.cfg["transcript"]["min_alt_junction_ratio"]=0.09
            with self.assertRaisesRegex(ValueError,"configuration"):
                st.previous(root,"evidence.json")

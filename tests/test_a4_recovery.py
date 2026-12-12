"""Draft-aware evidence, review-only promotion, and strand attribution."""
import tomllib
import unittest
from unittest.mock import patch

from teboundaudit.common import DATA
from teboundaudit.features import candidate_introns
from teboundaudit.draft import assess
from teboundaudit.triage import (SPLIT, TRUE, ABSTAIN, annotate_review, eligible_draft,
                                 recovery_candidate)


CFG = tomllib.loads((DATA/"config/defaults.toml").read_text())


def example():
    obj = dict(f=dict(event_id="e",gene_ids=["a","b"],seqid="c",strand="+",recovery_candidate=SPLIT),
               models=[dict(cds=[[0,50]]),dict(cds=[[200,250]])],
               member_ranges=[[0,50],[200,250]],te=[[50,150]],others=[],competing=False)
    hit = dict(cds=[[0,100],[200,250]],motifs=["GT-AG"],complete=True,fs=0,ptc=0)
    obj["structural_draft"] = hit
    res = dict(label=SPLIT,evidence_flags=[],protected=False)
    return obj,hit,res


def fragments(yes=3,third=0):
    return ([([(0,100),(200,245)],{(100,200)})]*yes+
            [([(0,100),(220,245)],{(100,220)})]*third)


class RecoveryReview(unittest.TestCase):
    def test_only_valid_hit_explains_new_junctions(self):
        obj,h,res = example()
        with patch("teboundaudit.triage.decide",return_value=(res,h)):
            self.assertEqual(recovery_candidate(obj,CFG),(SPLIT,h))
            h["fs"]=1
            self.assertEqual(recovery_candidate(obj,CFG),(None,None))
        h["fs"]=0
        self.assertFalse(eligible_draft(dict(obj,others=[[70,80,"neighbor"]]),res,h,CFG))
        self.assertFalse(eligible_draft(obj,dict(res,protected=True),h,CFG))

    def test_splice_union_does_not_manufacture_between_gene_introns(self):
        obj,h,_ = example()
        info = candidate_introns(obj,h)
        self.assertEqual(info["model_introns"],set())
        self.assertEqual(info["draft_novel_introns"],{(100,200)})
        self.assertEqual(info["draft_te_intervals"],[[50,100]])

    def test_positive_is_not_a_clash_and_real_competition_holds(self):
        obj,h,_ = example()
        for yes,third,expected in ((3,0,True),(564,3,True),(27,3,False),(26,3,False),(5,2,True)):
            row = assess(obj,h,"s",fragments(yes,third),CFG["transcript"])
            self.assertEqual(row["draft_support_reads"],[yes])
            self.assertEqual(row["supported"],expected)
            self.assertEqual(bool(row["third_conflict_count"]),not expected)

    def test_external_skip_cannot_veto_recovery(self):
        obj,h,_=example()
        data=fragments()+[([(-30,-10),(260,290)],{(-10,260)})]*4
        row=assess(obj,h,"s",data,CFG["transcript"])
        self.assertTrue(row["supported"])
        self.assertTrue(row["third_junctions"][0]["bypasses_locus"])
        self.assertEqual(row["third_conflict_count"],0)

    def test_same_library_and_only_unstranded(self):
        for support,flag in ((3,False),(2,True)):
            obj,h,res=example()
            with patch("teboundaudit.draft.read_features",side_effect=[fragments(),fragments(support)]):
                ok,rows=annotate_review(obj,res,h,[("u",None,"unstranded"),
                                                  ("s",None,"fr-firststrand")],CFG)
            self.assertTrue(ok)
            self.assertEqual(res["draft_review"],"RNA_SUPPORTED_RECOVERY")
            self.assertEqual("unstranded_only_support" in res["evidence_flags"],flag)
            self.assertEqual(res["support_samples"],["u"] if flag else ["s","u"])

    def test_no_pooling_no_protected_export(self):
        obj,h,res=example()
        res.update(label=ABSTAIN,protected=True)
        with patch("teboundaudit.draft.read_features",side_effect=[fragments(2),fragments(27,3)]):
            ok,rows=annotate_review(obj,res,None,[("u",None,"unstranded"),("s",None,"fr-firststrand")],CFG)
        self.assertFalse(ok)
        self.assertEqual(res["draft_review"],"HOLD_TE_OVERLAP")
        self.assertEqual(res["third_conflict_samples"],["s"])
        self.assertNotIn("unstranded_only_support",res["evidence_flags"])

    def test_genuine_supporting_libraries_only(self):
        for modes,flag in ((["unstranded"],True),(["unstranded","fr-firststrand"],False),
                           (["full_length"],False),(["sj"],False)):
            model=dict(transcript_state="supported",anchor=True,suspects=[[10,20]],
                       support_samples=[str(i) for i in range(len(modes))],support_modes=modes)
            res=dict(label=TRUE,evidence_flags=[],protected=True)
            ok,rows=annotate_review(dict(models=[model]),res,None,[],CFG)
            self.assertFalse(ok)
            self.assertEqual("unstranded_only_support" in res["evidence_flags"],flag)

"""Release guard tests with no locus-specific identifiers."""
import argparse
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import patch
from teboundaudit.common import DATA, Stage, digest, dump
from teboundaudit.loci import repeats
from teboundaudit.features import independent_split_refs
from teboundaudit.triage import (annotate_review, eligible_draft, CHIMERA, SPLIT, ABSTAIN,
                                  recovery_candidate)
from test_a4_recovery import CFG, example, fragments
from test_isoforms import alignment, event, run_model
import tomllib


def cluster(n=2):
    models = [dict(tid=str(i),gid="gene"+str(i),cds=[[500*i,500*i+300]]) for i in range(n)]
    hits = []
    for i,m in enumerate(models):
        seg = {t["tid"]:[] for t in models}
        seg[m["tid"]] = [[0,80]]
        h = alignment(str(i),"R"+str(i),50,[[500*i,500*i+240]],seg,80,100,False)
        h["identity"] = .60
        hits.append(h)
    return models,hits


def detect(models,hits):
    return independent_split_refs(models,hits,{"ref":"BRIDGE"},CFG)


class Guard(TestCase):
    def test_inclusive_boundaries_and_partial_ends(self):
        for n in (2,3,5):
            m,h = cluster(n)
            rows = detect(m,list(reversed(h)))
            self.assertEqual([r["ref"] for r in rows],[x["ref"] for x in h])
            self.assertTrue(all(not r["complete"] and r["model_cds_coverage"]==.8 and
                                r["qcov_on_member"]==.8 for r in rows))

    def test_no_witness_reuse_or_bridge(self):
        for ref in ("R0","BRIDGE"):
            m,h = cluster()
            h[1]["ref"] = ref
            self.assertEqual(detect(m,h),[])

    def test_all_members_must_be_supported(self):
        m,h = cluster(3)
        self.assertFalse(detect(m,h[:2]))
        for key,value in (("fs",1),("ptc",1),("identity",.5999),("L",101),("cds",[[0,239]])):
            trial = deepcopy(h)
            trial[0][key] = value
            self.assertFalse(detect(m,trial),key)

    def test_multi_member_anchor_and_nonexclusive_secondary(self):
        m,h = cluster()
        h[0]["segments"]["1"] = [[50,80]]
        self.assertFalse(detect(m,h))
        m,h = cluster()
        bad = dict(h[1],ref="R0",hit_id="extra")
        self.assertFalse(detect(m,[*h,bad]))
        alternative = dict(h[0],ref="independent",hit_id="new")
        self.assertEqual(detect(m,[*h,bad,alternative])[0]["ref"],"independent")

    def test_context_and_real_structural_pass(self):
        e,_ = event(cluster=True)
        e["genes"][0]["transcripts"].pop()
        a,b = [g["transcripts"][0]["cds"] for g in e["genes"]]
        bridge = alignment("main","span",300,a+b,{"a":[[0,50]],"b":[[50,100]]},100)
        left = alignment("l","left",100,a,{"a":[[0,50]],"b":[]},valid=False)
        right = alignment("r","right",90,b,{"a":[],"b":[[0,50]]},valid=False)
        for extra,blocked in (([],False),([left],False),([left,right],True)):
            res,draft,obj,tx = run_model(e,[bridge]+extra)
            self.assertEqual(res["label"],SPLIT)
            self.assertEqual(recovery_candidate(obj,CFG)[0],SPLIT)
            rows = []
            write,_ = annotate_review(obj,res,draft,[],CFG,ref_rows=rows)
            self.assertEqual(write,not blocked)
            self.assertEqual(eligible_draft(obj,res,draft,CFG),write)
            self.assertEqual(res["protected"],blocked)
            self.assertEqual(res["label"],ABSTAIN if blocked else SPLIT)
            self.assertEqual(len(rows),2 if blocked else 0)
            if blocked:
                self.assertIn("independent_split_refs:left,right",res["evidence_flags"])
                self.assertEqual(res["reason_code"],CHIMERA)
                self.assertTrue(all(r["blocked"] for r in rows))

    def fixture(self):
        obj,h,res = example()
        obj["independent_split_refs"] = detect(*cluster())
        return obj,h,res

    def test_strict_same_sample_bam_override(self):
        for reads in (2,3):
            obj,h,res = self.fixture()
            with patch("teboundaudit.draft.read_features",return_value=fragments(reads)):
                write,_ = annotate_review(obj,res,h,[("s",None,"fr-firststrand")],CFG)
            self.assertEqual(write,reads==3)
            if write:
                self.assertEqual(res["draft_review"],"RNA_SUPPORTED_RECOVERY")
                self.assertIn("independent_split_refs",res["evidence_flags"])

    def test_full_length_cannot_pool_or_shortcut(self):
        h0 = [[0,100],[200,250]]
        for chains,ok in (([[],h0],False),([h0,h0],True),
                          ([[[0,250]],[[0,250]]],False)):
            obj,h,res = self.fixture()
            sample = SimpleNamespace(full={("c","+"):{str(i):c for i,c in enumerate(chains)}})
            write,_ = annotate_review(obj,res,h,[],CFG,full_samples={"s":sample,"t":sample})
            self.assertEqual(write,ok)
            if ok:
                self.assertEqual(res["draft_review"],"RNA_SUPPORTED_RECOVERY")

    def test_isoform_veto_when_representative_has_no_witness(self):
        obj,h,res = self.fixture()
        obj["alternatives"] = [{"independent_split_refs":obj.pop("independent_split_refs")}]
        rows = []
        write,_ = annotate_review(obj,res,h,[],CFG,ref_rows=rows)
        self.assertFalse(write)
        self.assertEqual({r["context_index"] for r in rows},{1})

    def test_original_competition_is_not_overridden(self):
        obj,h,res = self.fixture()
        obj["models"][0]["cds"]=[[0,20],[40,50]]
        with patch("teboundaudit.draft.read_features",return_value=fragments()+[([(0,20),(40,50)],{(20,40)})]*3):
            write,_=annotate_review(obj,res,h,[("s",None,"fr-firststrand")],CFG)
        self.assertFalse(write)
        self.assertEqual(res["reason_code"],"homology_transcript_conflict")
        self.assertTrue(res["protected"])

    def test_all_edta_mite_types_and_uncertainty(self):
        classes=["MITE/"+s for s in ("DTA","DTC","DTH","DTM","DTT","DTM?")]+["MITEfoo","Unknown"]
        with TemporaryDirectory() as d:
            p=Path(d)/"test.gff3"
            p.write_text("".join(f"4\tEDTA\tMITE\t{i}\t{i+10}\t.\t+\t.\tID=t{i};Classification={c}\n"
                                 for i,c in enumerate(classes,1)))
            parsed=repeats(p,CFG["repeats"])["4"]
            self.assertEqual([r[4] for r in parsed],[True]*5+[False]*3)
            self.assertEqual([r[3] for r in parsed],classes)

    def test_legacy_evidence_not_silently_accepted(self):
        with TemporaryDirectory() as folder:
            root=Path(folder)
            old=Path(__file__).resolve().parents[1]/"config/a6_defaults.toml"
            prior=tomllib.loads(old.read_text())
            dump(root/"PARAMETERS.json",dict(config_sha256=digest(old),config=prior))
            dump(root/"evidence.json",[])
            (root/"SHA256SUMS.txt").write_text(digest(root/"evidence.json")+"  evidence.json\n")
            st=Stage(argparse.Namespace(out=root/"out",config=DATA/"config/defaults.toml"))
            with self.assertRaisesRegex(ValueError,"configuration"):
                st.previous(root,"evidence.json")
            prior["repeats"]["include_classes"].append("MITE")
            self.assertEqual(prior,st.cfg)

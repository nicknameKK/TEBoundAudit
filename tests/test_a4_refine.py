"""Targeted reprojection and denominator regressions. No live aligner in tests."""
from argparse import Namespace
import json
from pathlib import Path
import tempfile
import tomllib
import unittest
from unittest.mock import patch

from teboundaudit.common import DATA, Stage, checksums, digest, dump, event_id, load, readtsv, table
from teboundaudit.projection import search_event
from teboundaudit.refine import MOVED, child_event, child_scope, refine
from teboundaudit.reproject import eligible, effective


CFG = tomllib.loads((DATA/"config/defaults.toml").read_text())
REF = "a"*64


def cluster():
    genes = []
    for i,a in enumerate((5000,11000,17000)):
        tx = dict(id=f"t{i}",cds=[[a,a+90]],phases=[0],exons=[[a,a+90]],scope="exon",attrs="")
        genes.append(dict(id=f"g{i}",a=a,b=a+90,transcripts=[tx]))
    eid = event_id(REF,"chr","+",[[g["id"],g["a"],g["b"]] for g in genes])
    return dict(event_id=eid,window_id=eid,genes=genes,gene_ids=[g["id"] for g in genes],
                seqid="chr",strand="+",assembly_id="assembly",sample_id="sample",start0=5000,
                end0=17090,offset=0,dna="A"*24000,others=[],te=[[5500,5750],[14000,14200]],
                repeats=[[5500,5750,"r1","LTR",True],[11500,11600,"r2","Unknown",False],
                         [14000,14200,"r3","DNA",True]])


class A4RefineTests(unittest.TestCase):
    def test_window_endpoint_and_uncertain_repeat(self):
        p = cluster()
        last = p["genes"][-1:]
        for end,expected in ((15000,MOVED),(15001,"candidate")):
            p["repeats"] = [[14500,end,"u","Unknown",False]]
            child,_ = child_event(p,last,REF,CFG)
            self.assertEqual(child_scope(child),expected)

    def test_select_only_confirmed_neighborhood_without_local_hit(self):
        old = dict(status="complete",hits=[],off_locus=True)
        child = dict(te=[[1,6]])
        self.assertTrue(eligible(child,old))
        self.assertFalse(eligible(dict(te=[]),old))
        for change in (dict(status="capped"),dict(status="incomplete"),dict(off_locus=False),
                       dict(hits=[{"ref":"local"}])):
            self.assertFalse(eligible(child,dict(old,**change)))
        self.assertEqual(effective(old),"off_locus_competition")

    def test_core_overlap_and_incomplete_never_imply_absence(self):
        e = dict(event_id="e",start0=50,end0=140,dna="A"*300,offset=0,strand="+",
                 genes=[dict(transcripts=[dict(cds=[[50,140]])])])
        competitor = dict(strand="+",identity=.9,query=[[0,30]],cds=[[150,240]])
        local = dict(competitor,cds=[[50,140]])
        meta = dict(status="complete",queries_seen=1,capped=[])
        for core,status,result in (([],"complete","clear"),([local],"complete","host_overlap"),
                                   ([],"incomplete","unresolved"),([],"capped","unresolved")):
            with patch("teboundaudit.projection.run_window",
                       side_effect=[([competitor],dict(meta)),(core,dict(meta,status=status))]) as run:
                _,_,aligned,report = search_event(e,None,None,None,None,None,CFG["homology"],None,True)
            self.assertEqual(run.call_args_list[1].args[0]["offset"],50)
            self.assertEqual(len(run.call_args_list[1].args[0]["dna"]),90)
            self.assertEqual(report["core_result"],result)
            self.assertEqual(report["off_locus"],result!="clear")
            self.assertFalse(aligned)

    def fixture(self,folder,reproject):
        p = cluster()
        args = Namespace(scan=folder/"scan",project=folder/"project",config=DATA/"config/defaults.toml",
                         out=folder/"refined",reproject=reproject,threads=1,
                         miniprot="miniprot",proteins=folder/"lib.fa",provenance=folder/"provenance.json")
        args.scan.mkdir()
        args.project.mkdir()
        for name in ("kept_proteins.tsv","excluded_proteins.tsv","provenance.json"):
            (folder/name).touch()
        args.proteins.write_text(">Q\nMKK\n")
        gff = folder/"input.gff3"
        gff.write_text("chr\tx\tgene\t21001\t21100\t.\t-\t.\tID=outside\n")
        table(args.scan/"excluded.tsv",[dict(gene_id="outside",reason="outside_te_window")])
        table(args.scan/"INPUT_MANIFEST.tsv",[dict(path=str(gff.resolve()),sha256=digest(gff))])
        dump(args.scan/"scan.json",dict(events=[p],species="sample",genome_sha256=REF))
        old = dict(event_id=p["event_id"],status="complete",off_locus=True,hits=[],queries_seen=1)
        dump(args.project/"project.json",dict(events=[old],query_sha256=digest(args.proteins),
                                               scan_sha256=digest(args.scan/"scan.json")))
        for stage in (args.scan,args.project):
            dump(stage/"PARAMETERS.json",dict(config_sha256=digest(args.config),
                                              options=dict(genes=str(gff),seqid="chr")))
            checksums(stage)
        return args

    def test_scope_census_and_exact_reprojection_roster(self):
        for repro in (True,False):
            with self.subTest(reproject=repro),tempfile.TemporaryDirectory() as tmp:
                args = self.fixture(Path(tmp),repro)
                st = Stage(args)
                def emit(cmd,stdout,**kwargs):
                    stdout.write(b"##PAF\tQ\t3\t0\t0\t*\n")
                with (patch("teboundaudit.reproject.validate_library",return_value=(
                        {"Q"},dict(clean_sha256=digest(args.proteins)))),
                      patch("teboundaudit.reproject.shutil.which",return_value=str(args.config)),
                      patch("teboundaudit.reproject.subprocess.check_output",
                            return_value=CFG["miniprot"]["version"]),
                      patch("teboundaudit.projection.subprocess.run",side_effect=emit) as run):
                    refine(args,st)
                st.finish()
                self.assertEqual(run.call_count,int(repro))
                records = list(readtsv(args.out/"gene_ownership.tsv"))
                self.assertEqual(len(records),4)
                self.assertEqual(len({r["gene_id"] for r in records}),4)
                self.assertEqual(len({r["event_id"] for r in records}),4)
                self.assertEqual(records[-1]["event_id"],event_id(REF,"chr","-",[["outside",21000,21100]]))
                self.assertEqual({r["reason"] for r in readtsv(args.out/"excluded.tsv")},
                                 {MOVED,"outside_te_window"})
                events = load(args.out/"scan.json")["events"]
                self.assertEqual([e["gene_ids"] for e in events],[["g0"],["g1"]])
                project = load(args.out/"project.json")
                self.assertEqual(project["scan_sha256"],digest(args.out/"scan.json"))
                self.assertEqual([e["event_id"] for e in events],[r["event_id"] for r in project["events"]])
                self.assertEqual(len(list(readtsv(args.out/"lineage.tsv"))),3)
                report = list(readtsv(args.out/"reprojection.tsv"))
                self.assertEqual([r["eligible"] for r in report],["true","false","false"])
                self.assertEqual(report[0]["reprojected"],json.dumps(repro))
                self.assertEqual(report[0]["effective_status"],"complete" if repro else "off_locus_competition")
                self.assertEqual(report[1]["projection_scope"],"inherited_parent_window")

    def test_no_query_library_substitution(self):
        with tempfile.TemporaryDirectory() as tmp:
            args = self.fixture(Path(tmp),True)
            with (patch("teboundaudit.reproject.validate_library",return_value=(
                    {"Q"},dict(clean_sha256="other"))),
                  self.assertRaisesRegex(ValueError,"verified parent query library")):
                refine(args,Stage(args))

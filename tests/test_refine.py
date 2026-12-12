"""Edge evidence, ownership and parent-coordinate reuse, without truth labels."""
import argparse
from pathlib import Path
import tempfile
import tomllib
import unittest

from teboundaudit.common import DATA, Stage, checksums, digest, dump, event_id, load, readtsv
from teboundaudit.refine import child_event, inherit_projection, partition, refine


CFG = tomllib.loads((DATA/"config/defaults.toml").read_text())
REF = "d"*64


def parent(n=3,strand="+"):
    genes = []
    for i in range(n):
        a = 35000 + 6000*i
        tx = dict(id=f"t{i}",cds=[[a,a+180]],exons=[[a,a+180]],phases=[0],scope="exon",attrs="")
        genes.append(dict(id=f"g{i}",a=a,b=a+180,transcripts=[tx]))
    x,y = genes[0]["a"],genes[-1]["b"]
    if strand == "-":
        genes.reverse()
    eid = event_id(REF,"chr",strand,[[g["id"],g["a"],g["b"]] for g in genes])
    dna = list("A"*(y-x+60000))
    dna[30600:30610] = "N"*10
    te = [[35400+6000*i,36000+6000*i] for i in range(n-1)]
    return dict(event_id=eid,sample_id="test",assembly_id="mock",seqid="chr",start0=x,end0=y,
                strand=strand,gene_ids=[g["id"] for g in genes],window_id=eid,
                genes=genes,offset=x-30000,dna="".join(dna),others=[[6000,6100,"neighbor"]],
                te=te,uncertain=[],repeats=[[*t,str(i),"LTR",True] for i,t in enumerate(te)])


def hit(p,name,segments,ref="ref",**fields):
    q = {f"t{i}":segments.get(i,[]) for i in range(len(p["genes"]))}
    blocks = sorted(g["transcripts"][0]["cds"][0] for g in p["genes"]
                    if q[g["transcripts"][0]["id"]])
    h = dict(event_id=p["event_id"],hit_id=p["event_id"]+"."+name,ref=ref,L=100,query=[[0,100]],
             identity=.91,segments=q,strand=p["strand"],cds=blocks,complete=True,fs=0,
             ptc=0,motifs=[],score=300)
    return dict(h,**fields)


def projected(p,*hits):
    return dict(event_id=p["event_id"],status="complete",queries_seen=12,hits=list(hits))


class RefinementTests(unittest.TestCase):
    def test_shared_reference_requires_per_member_minimum(self):
        p = parent(2)
        first = hit(p,"a",{0:[[0,30]]})
        second = hit(p,"b",{1:[[0,30]]})
        for h,keep in ((second,True),(hit(p,"c",{1:[[0,29]]}),False),
                       (dict(second,identity=.59),False),(dict(second,query=[[0,29]]),False),
                       (dict(second,ref="other"),False),(dict(second,strand="-"),False)):
            groups,edges = partition(p,projected(p,first,h),CFG)
            self.assertEqual(edges[0]["keep"],keep)
            self.assertEqual(edges[0]["n_gap_bp"],10)
            self.assertEqual(len(groups),1 if keep else 2)

    def test_crossing_hit_needs_actual_residues_not_just_span(self):
        p = parent(2)
        h = hit(p,"a",{0:[[0,80]],1:[[80,100]]})
        groups,edges = partition(p,projected(p,h),CFG)
        self.assertEqual(edges[0]["reason"],"single_projection_bridge")
        child,runs = child_event(p,groups[0],REF,CFG)
        self.assertEqual(child["event_id"],p["event_id"])
        self.assertEqual(runs,[[35600,35610]])
        h["segments"]["t1"] = []
        self.assertEqual(len(partition(p,projected(p,h),CFG)[0]),2)

    def test_minus_strand_chain_and_sibling_veto(self):
        p = parent(strand="-")
        h = hit(p,"a",{2:[[0,55]],1:[[55,100]]})
        pr = projected(p,h)
        groups,edges = partition(p,pr,CFG)
        self.assertEqual([e["keep"] for e in edges],[True,False])
        c,_ = child_event(p,groups[0],REF,CFG)
        self.assertEqual(c["gene_ids"],["g2","g1"])
        self.assertEqual(c["offset"],11000)
        self.assertEqual(c["n_gap_bp"],0)
        self.assertEqual(c["te"],[[41400,42000]])
        self.assertEqual(c["others"],[[35000,35180,"g0"]])
        mapped,trace = inherit_projection(p,c,pr,CFG)
        self.assertEqual(set(mapped["hits"][0]["segments"]),{"t1","t2"})
        self.assertEqual(mapped["hits"][0]["cds"],h["cds"])
        self.assertEqual(trace[0]["parent_hit_id"],h["hit_id"])
        self.assertTrue(mapped["hits"][0]["hit_id"].startswith(c["event_id"]+"."))
        other,_ = child_event(p,groups[1],REF,CFG)
        sub,_ = inherit_projection(p,other,pr,CFG)
        self.assertTrue(sub["off_locus"])
        self.assertEqual(sub["hits"],[])

    def test_no_transitive_skip_and_no_projection_borrowing(self):
        p = parent()
        pr = projected(p,hit(p,"jump",{0:[[0,50]],2:[[50,100]]}))
        groups,_ = partition(p,pr,CFG)
        self.assertEqual(len(groups),3)
        child,_ = child_event(p,groups[0],REF,CFG)
        sub,trace = inherit_projection(p,child,pr,CFG)
        self.assertEqual(trace[0]["state"],"sibling_competition")
        self.assertFalse(sub["hits"])
        self.assertTrue(sub["off_locus"])
        capped = dict(projected(p),status="capped",off_locus=True)
        sub,_ = inherit_projection(p,child,capped,CFG)
        self.assertEqual(sub["status"],"capped")
        self.assertTrue(sub["off_locus"])

    def test_files_and_digest_linkage(self):
        p = parent()
        # Keep the third member eligible despite the cut. Empty flanks are tested separately.
        p["repeats"].append([47100,47200,"local","Unknown",False])
        pr = projected(p,hit(p,"a",{0:[[0,50]],1:[[50,100]]}))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = argparse.Namespace(scan=root/"scan",project=root/"project",out=root/"refined",
                                      config=DATA/"config/defaults.toml")
            args.scan.mkdir()
            args.project.mkdir()
            dump(args.scan/"scan.json",dict(events=[p],species="sample",genome_sha256=REF))
            dump(args.project/"project.json",dict(events=[pr],query_sha256="q",
                                                   scan_sha256=digest(args.scan/"scan.json")))
            for folder in (args.scan,args.project):
                dump(folder/"PARAMETERS.json",dict(config_sha256=digest(args.config)))
                checksums(folder)
            st = Stage(args)
            refine(args,st)
            st.finish()
            events = load(args.out/"scan.json")["events"]
            project = load(args.out/"project.json")
            self.assertEqual([gid for e in events for gid in e["gene_ids"]],p["gene_ids"])
            self.assertEqual([r["event_id"] for r in project["events"]],[e["event_id"] for e in events])
            self.assertEqual(project["scan_sha256"],digest(args.out/"scan.json"))
            self.assertEqual(project["query_sha256"],"q")
            self.assertEqual(len(list(readtsv(args.out/"lineage.tsv"))),2)
            self.assertEqual(len(list(readtsv(args.out/"models.tsv"))),3)
            self.assertEqual([r["keep"] for r in readtsv(args.out/"edges.tsv")],["true","false"])

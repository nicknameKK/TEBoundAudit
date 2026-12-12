"""Ordering, isoform consensus and partitioned project regressions."""
import json
from pathlib import Path
import tempfile
import tomllib
import unittest

from teboundaudit.common import DATA, dump, load
from teboundaudit.features import agree, analyze, hit_order, projection_rows
from teboundaudit.triage import ABSTAIN, CLEAN, PURE, SPLIT, TRUE, decide

CFG = tomllib.loads((DATA / "config/defaults.toml").read_text())


def alignment(name, ref, ascore, blocks, segments, n=50, size=None, valid=True):
    return dict(hit_id=name, ref=ref, score=ascore, identity=.91, strand="+",
                query=[[0,n]], L=size or n, segments=segments, cds=blocks, complete=valid,
                ptc=0, fs=0, motifs=["GT-AG"]*(len(blocks)-1))


class IndependentEvidence:
    """Isolate decision logic from transcript file parsing."""
    def __init__(self, protected=(), domains=()):
        self.protected, self.domains = protected, domains

    def evaluate(self, seqid, strand, tid, *args, **kwargs):
        positive = tid in self.protected
        return dict(junction_rows=[], domain_rows=[], conflict=False,
                    transcript_state="supported" if positive else "not_provided",
                    disallow_purge=positive, domain_aa=30 if tid in self.domains else 0,
                    domain_fraction=.60 if tid in self.domains else 0, domain_ids=[],
                    host_junction_reads=[], te_junction_reads=[], skip_junction_reads=[],
                    terminal_crossing_reads=[], full_length_molecules=[])


def event(cluster=False, second_score=55):
    # Each of two isoforms has a distinct 30-aa start exon and shares a 20-aa end.
    dna = list("C"*900)
    for i in [0,120,500]:
        dna[i:i+90] = "ATG"+"GCT"*29
        dna[i+90:i+92] = "GT"
    for i in [300,700]:
        dna[i-2:i] = "AG"
        dna[i:i+63] = "GCT"*20+"TAA"
    def tx(tid, start, last):
        blocks = [[start,start+90],[last,last+63]]
        return dict(id=tid,cds=blocks,exons=blocks,phases=[0,0],attrs="",scope="exon")
    a,z,b = tx("a",0,300),tx("z",120,300),tx("b",500,700)
    genes = [dict(id="g1",attrs="",transcripts=[a,z])]
    hits = [
        alignment("ha","Q",90,a["cds"],{"a":[[0,50]],"z":[[30,50]],"b":[]}),
        alignment("hz","Q",100,z["cds"],{"a":[[30,50]],"z":[[0,50]],"b":[]}),
    ]
    if cluster:
        genes.append(dict(id="g2",attrs="",transcripts=[b]))
        hits.append(alignment("hb","Q",second_score,b["cds"],{"a":[],"z":[],"b":[[0,50]]}))
    e = dict(event_id="e1",seqid="chr",assembly_id="assembly",sample_id="sample",
             window_id="e1",start0=0,end0=763 if cluster else 363,strand="+",genes=genes,
             dna="".join(dna),offset=0,others=[],te=[[400,500]] if cluster else [[230,290]],
             repeats=[],uncertain=[],gene_ids=[g["id"] for g in genes],n_gap_bp=0,
             intergene_gaps_bp=[137] if cluster else [],intervening_te_bp=[100] if cluster else [])
    return e,hits


def run_model(e,hits,support=None):
    obj = analyze(e,dict(hits=hits,status="complete"),support or IndependentEvidence(),CFG)[0]
    # Exercise the on-disk representation too.
    obj = json.loads(json.dumps(obj))
    rows = []
    decision,draft = decide(obj,CFG,rows)
    return decision,draft,obj,rows


class ConsensusTests(unittest.TestCase):
    def test_full_query_order_and_strict_splice(self):
        full = alignment("A","good",1400,[[0,600],[675,1251]],{},391,391)
        high = alignment("B","incomplete",2200,[[0,1107]],{},369,517,False)
        self.assertEqual(hit_order(full,CFG),(True,True,1400,1400,.91,"good"))
        self.assertGreater(hit_order(full,CFG),hit_order(high,CFG))
        high["complete"] = True
        self.assertGreater(hit_order(full,CFG),hit_order(high,CFG))
        high.update(query=[[0,80]],L=100,score=1500)
        self.assertGreater(hit_order(full,CFG),hit_order(high,CFG))
        # High base concordance cannot rescue the missing 75-bp intron.
        self.assertFalse(agree({"cds":[[0,1251]]},full,CFG["homology"]))

    def test_distinct_clean_isoforms_and_non_alphabetical_representative(self):
        e,hits = event()
        for _ in range(2):
            result,draft,obj,rows = run_model(e,hits)
            self.assertEqual(obj["member_tids"],["z"])
            self.assertEqual(result["label"],CLEAN)
            self.assertEqual({r["transcript_id"]:r["label"] for r in rows},{"a":CLEAN,"z":CLEAN})
            self.assertIsNone(draft)
            e["genes"][0]["transcripts"].reverse()
            hits.reverse()

    def test_exonization_or_domestication_in_nonrepresentative_vetoes_purge(self):
        for support, label, reason in (
            (IndependentEvidence(protected={"a"}),TRUE,None),
            (IndependentEvidence(domains={"a"}),ABSTAIN,"te_domestication_conflict"),
        ):
            e,hits = event()
            e["te"] = [[0,90]]
            result,draft,obj,rows = run_model(e,hits,support)
            self.assertEqual(obj["member_tids"],["z"])
            local = next(r for r in rows if r["transcript_id"] == "a")
            self.assertEqual((local["label"],local["reason_code"]),(label,reason))
            self.assertEqual(result["reason_code"],reason or "isoform_conflict")
            self.assertTrue(result["protected"])
            self.assertIsNone(draft)

    def test_insufficient_sibling_is_not_an_incompatible_boundary(self):
        e,hits = event()
        result,draft,_,_ = run_model(e,hits[1:])
        self.assertEqual(result["label"],ABSTAIN)
        self.assertEqual(result["reason_code"],"insufficient_evidence")
        self.assertIsNone(draft)

    def test_agreeing_protected_isoforms(self):
        e,hits = event()
        e["te"] = [[300,363]]
        result,draft,_,_ = run_model(e,hits,IndependentEvidence(protected={"a","z"}))
        self.assertEqual(result["label"],TRUE)
        self.assertTrue(result["protected"])
        self.assertIsNone(draft)

    def test_weak_positive_vetoes_an_otherwise_pure_gene(self):
        e,_ = event()
        e["te"] = [[0,363]]
        support = IndependentEvidence(domains={"a","z"})
        obj = analyze(e,dict(hits=[],status="complete"),support,CFG)[0]
        self.assertEqual(decide(obj,CFG)[0]["label"],PURE)
        obj["models"][0].update(transcript_state="weak_positive",disallow_purge=True)
        result,draft = decide(obj,CFG)
        self.assertEqual(result["reason_code"],"weak_positive")
        self.assertIn("weak_positive",result["evidence_flags"])
        self.assertTrue(result["protected"])
        self.assertIsNone(draft)

    def test_shard_off_locus_summary_prevents_negative_homology_call(self):
        e,_ = event()
        e["te"] = [[0,363]]
        support = IndependentEvidence(domains={"a","z"})
        obj = analyze(e,dict(hits=[],status="complete",off_locus=True),support,CFG)[0]
        self.assertEqual(decide(obj,CFG)[0]["reason_code"],"projection_unresolved")

    def test_tandem_55_to_69_percent_and_long_partial_decoys(self):
        for ratio in (55,60,65,69):
            with self.subTest(ratio=ratio):
                e,hits = event(cluster=True,second_score=ratio)
                for h in list(hits):
                    hits.insert(0,dict(h,ref="decoy",hit_id="d"+h["hit_id"],
                                       L=80,score=400,complete=False))
                result,draft,obj,rows = run_model(e,hits)
                self.assertEqual(obj["member_tids"],["z","b"])
                self.assertEqual(obj["f"]["projection_ids"],["hz","hb"])
                self.assertEqual(result["label"],CLEAN)
                self.assertEqual(result["mechanism_tag"],"tandem_intact")
                self.assertEqual(len(rows),4)
                self.assertEqual({r["label"] for r in rows},{CLEAN})
                self.assertIsNone(draft)

    def test_bridge_uses_alignment_only_order(self):
        e,old = event(cluster=True)
        e["genes"][0]["transcripts"].pop(0)
        bridge = alignment("full","short",900,old[1]["cds"]+old[2]["cds"],
                           {"z":[[0,50]],"b":[[50,100]]},100)
        partial = dict(bridge,hit_id="other",ref="long",L=145,score=1500,complete=False)
        result,draft,obj,_ = run_model(e,[partial,bridge])
        self.assertEqual(obj["bridge"]["hit_id"],"full")
        self.assertEqual(result["label"],SPLIT)
        self.assertEqual(draft["hit_id"],"full")


class ShardTests(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.root = Path(d.name)
        self.params = {}
        self.events = [dict(event_id=k) for k in "abc"]
        for name,ids in (("part000","ac"),("part001","b")):
            p = self.root/name
            p.mkdir()
            self.write(p,ids)
        dump(self.root/"shards.json",dict(shards=["part000","part001"]))

    def write(self,folder,ids,sha="scan"):
        dump(folder/"project.json",dict(scan_sha256=sha,events=[dict(event_id=k) for k in ids]))

    def record(self,path):
        self.assertEqual(path,self.root.resolve()/"shards.json")

    def previous(self,part,file):
        return load(part/file)

    def test_merge_preserves_scan_order(self):
        self.assertEqual(list(projection_rows(self,self.root,"scan",self.events)),self.events)
        self.assertEqual(self.params["project_shards"],["part000","part001"])
        self.assertEqual(list(projection_rows(self,self.root/"part000","scan",self.events[::2])),
                         self.events[::2])

    def test_reject_mixed_missing_duplicate_extra_or_disordered_shards(self):
        for ids,sha in (("ac","other"),("a","scan"),("ab","scan"),("ax","scan"),("ca","scan")):
            with self.subTest(ids=ids,sha=sha):
                self.write(self.root/"part000",ids,sha)
                with self.assertRaises(ValueError):
                    list(projection_rows(self,self.root,"scan",self.events))

import unittest
import tempfile
from pathlib import Path
import tomllib
from teboundaudit.common import digest, dump, union, length, intersect, minus, rc, orf, DATA
from teboundaudit.features import split_metrics
from teboundaudit.triage import split_pass, domain_pass, decide, ABSTAIN, TRUE, PURE
from teboundaudit.loci import Index, clusters, repeats, models
from teboundaudit.projection import codons, validate_library, options, parse

CFG = tomllib.loads((DATA/"config/defaults.toml").read_text())


class AuditTests(unittest.TestCase):
    def test_intervals_and_repeats(self):
        self.assertEqual(length([[4,8],[5,6],[7,9]]),5)
        self.assertEqual(intersect([[1,2]],[[2,3]]),[])
        self.assertEqual(minus([[2,7]],[[4,6]]),[[2,4],[6,7]])
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"x.out"
            p.write_text(" 70 0 0 0 chr 1 40 (0) C a Satellite\n 100 0 0 0 chr 2 101 (0) + el DNA/MULE\n")
            self.assertEqual(repeats(p,CFG["repeats"])["chr"][0][:2],[1,101])
            p=Path(tmp)/"x.gff"
            p.write_text('chr\tRepeatMasker\tdispersed_repeat\t1\t150\t.\t+\t.\tID=1;Target "Motif:rnd-1" 1 150\n')
            self.assertFalse(repeats(p,CFG["repeats"])["chr"][0][-1])

    def test_multiple_parents_and_proxy(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"x.gff"
            p.write_text("chr\tx\tgene\t1\t9\t.\t+\t.\tID=g\n"
                         "chr\tx\tmRNA\t1\t9\t.\t+\t.\tID=a;Parent=g\n"
                         "chr\tx\tmRNA\t1\t9\t.\t+\t.\tID=b;Parent=g\n"
                         "chr\tx\tCDS\t1\t9\t.\t+\t0\tParent=a,b\n")
            self.assertEqual([t["scope"] for t in models(p)[0]["transcripts"]],["CDS_proxy"]*2)

    def test_disjoint_clustering(self):
        gs=[dict(id=str(i),a=i*25100,b=i*25100+100) for i in range(3)]
        rep=Index([[4000,4100,"a","LTR",True],[30000,30100,"b","LTR",True]])
        self.assertEqual([len(c) for c in clusters(gs,rep,CFG["scan"])],[3])
        gs[2]["a"]+=1
        self.assertEqual([len(c) for c in clusters(gs,rep,CFG["scan"])],[2,1])

    def test_minus_phase_and_stop(self):
        dna="ATGAGTCCAGCCTAA"
        for strand,seq,cds,ph in [("+",dna,[[0,4],[10,15]],[0,2]),("-",rc(dna),[[0,5],[11,15]],[2,0])]:
            x=orf(dict(offset=0,dna=seq,strand=strand),cds,ph)
            self.assertTrue(x["complete"])
            self.assertEqual(x["motifs"],["GT-AG"])

    def test_cigar(self):
        self.assertEqual(list(codons("1M6U1I1M",0,0,"+")),[(0,[0,1,2]),(1,[3,7,8]),(3,[9,10,11])])
        self.assertEqual(list(codons("6V1D1M",0,11,"-")),[(0,[11,10,6]),(1,[2,1,0])])
        self.assertEqual(list(codons("1F2G1M",0,0,"+")),[(1,[3,4,5])])

    def test_projection_coordinates(self):
        lines=["##PAF\tQ\t2\t0\t2\t-\tw\t9\t3\t9\t6\t6\t0\tAS:i:9\tfs:i:0\tst:i:0\tcg:Z:2M\n",
               "w\tminiprot\tmRNA\t1\t9\t9\t-\t.\tID=m;Target=Q 1 2\n",
               "w\tminiprot\tCDS\t1\t9\t9\t-\t0\tParent=m;Target=Q 1 2\n"]
        h=parse(lines,dict(offset=30,event_id="w",dna=rc("ATGAAATAA"),strand="-",
                 genes=[dict(transcripts=[dict(id="t",cds=[[30,39]])])]))[0][0]
        self.assertTrue(h["complete"])
        self.assertEqual(h["segments"]["t"],[[0,2]])

    def test_split(self):
        for n,ok in [(150,True),(149,False)]:
            f=split_metrics([[[0,n]],[[n,1000]]],1000)
            f.update(single_projection_bridge=True)
            self.assertEqual(split_pass(f,CFG),ok)
            f.update(single_projection_bridge=False)
            self.assertFalse(split_pass(f,CFG))
        self.assertEqual(split_metrics([[[0,200]],[[170,500]]],500)["max_shorter_overlap"],0.15)
        f=split_metrics([[[0,500]],[[0,500]]],500)
        f.update(single_projection_bridge=True)
        self.assertFalse(split_pass(f,CFG))

    def test_domain_or(self):
        for n,x,res in [(100,.10,True),(99,.25,True),(99,.249,False)]:
            self.assertEqual(domain_pass(dict(domain_aa=n,domain_fraction=x),CFG["overlap"]),res)

    def test_weak_domestication_and_genuine(self):
        m=dict(strong=True,frac=.80,domain_aa=100,transcript_state="supported",suspects=[[0,100]],
               anchor=True,orf=dict(complete=True),canonical=True,disallow_purge=True,any_N=False,conflict=False)
        obj=dict(f=dict(n_gap_bp=0,gene_ids=["g"]),models=[m],competing=False)
        d=decide(obj,CFG)[0]
        self.assertTrue(d["protected"])
        self.assertEqual(d["reason_code"],"te_domestication_conflict")
        m.update(strong=False,transcript_state="weak_positive")
        self.assertEqual(decide(obj,CFG)[0]["label"],ABSTAIN)
        m.update(transcript_state="supported",anchor=False)
        self.assertEqual(decide(obj,CFG)[0]["label"],ABSTAIN)
        m.update(anchor=True)
        self.assertEqual(decide(obj,CFG)[0]["label"],TRUE)

    def test_self_and_unscreened_library(self):
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/"host.fa"
            p=Path(tmp)/"prov.json"
            f.write_text(">a\nMSSS\n")
            for species,passed in [("Raphanus sativus",True),("Arabidopsis thaliana",False)]:
                dump(p,dict(te_screened=passed,source_sha256="x",clean_sha256=digest(f),species=species))
                with self.assertRaises(ValueError):
                    validate_library(f,p,dict(species="Raphanus sativus",events=[]))

    def test_options(self):
        args=options(CFG["miniprot"],1)
        for item in ["--gff","--outs=0.5","20000","50000","-u"]:
            self.assertIn(item,args)

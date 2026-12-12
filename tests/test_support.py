"""LSF unit fixtures for sample isolation, full molecules and positioned domains."""
import tempfile
import tomllib
import unittest
from pathlib import Path

from teboundaudit.support import Support


CFG = tomllib.loads((Path(__file__).resolve().parents[1] / "config/defaults.toml").read_text())
CDS = [(100, 190), (290, 350), (450, 540)]
EXON = [CDS[1]]


def bed(name, exons=CDS, strand="+"):
    start, end = exons[0][0], exons[-1][1]
    sizes = ",".join(str(b-a) for a, b in exons)
    offsets = ",".join(str(a-start) for a, b in exons)
    return f"chr\t{start}\t{end}\t{name}\t0\t{strand}\t{start}\t{end}\t0\t{len(exons)}\t{sizes},\t{offsets},\n"


def sj(left, right, n, strand=1, motif=1, overhang=10):
    return f"chr\t{left+1}\t{right}\t{strand}\t{motif}\t0\t{n}\t12\t{overhang}\n"


class EvidenceTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def file(self, name, data):
        path = Path(self.tmp.name) / name
        path.write_text(data)
        return str(path)

    def evidence(self, suspect=EXON, strand="+", cds=CDS, **inputs):
        return Support(CFG, **inputs).evaluate("chr", strand, "tx", cds, suspect, 250)

    def test_full_positive_requires_independent_molecules(self):
        f = self.file("x.bed", bed("m1") + bed("m1"))
        result = self.evidence(full=[f, self.file("dup.bed", Path(f).read_text())])
        self.assertEqual(result["transcript_state"], "weak_positive")
        self.assertTrue(result["disallow_purge"])
        self.assertEqual(result["full_length_molecules"], [1])
        self.assertEqual(self.evidence(full=[f, self.file("y.bed", bed("m2"))])[
            "transcript_state"], "supported")

    def test_single_exon_full_length_veto(self):
        exon = [CDS[0]]
        result = self.evidence(exon, cds=exon, full=[self.file("m.bed", bed("tx1", exon))])
        self.assertTrue(result["disallow_purge"])
        self.assertEqual(result["transcript_state"], "weak_positive")

    def test_full_gff_exon_rows_are_one_molecule(self):
        f = self.file("x.gff3", "".join(
            f"chr\tISO\texon\t{a+1}\t{b}\t.\t-\t.\tParent=M\n" for a, b in reversed(CDS)))
        self.assertEqual(self.evidence(full=[f], strand="-")["transcript_state"], "weak_positive")

    def test_rna_chain_threshold_and_sample_isolation(self):
        f1 = self.file("first", sj(190, 290, 3))
        f2 = self.file("second", sj(350, 450, 3))
        self.assertEqual(self.evidence(sj=[f1, f2])["transcript_state"], "supported")
        self.assertEqual(self.evidence(sj=["a="+f1, "b="+f2])["transcript_state"], "weak_positive")
        f3 = self.file("weak", sj(350, 450, 2))
        self.assertEqual(self.evidence(sj=[f1, f3, f3])["transcript_state"], "weak_positive")
        rev = self.file("rev", sj(190, 290, 3, 2, 2)+sj(350, 450, 3, 2, 2))
        self.assertEqual(self.evidence(strand="-", sj=[rev])["transcript_state"], "supported")
        self.assertEqual(self.evidence(sj=[rev])["transcript_state"], "low_expression")

    def test_no_expression_not_negative(self):
        self.assertEqual(self.evidence()["transcript_state"], "not_provided")
        self.assertEqual(self.evidence(sj=[self.file("empty", "")])["transcript_state"], "low_expression")
        self.assertEqual(self.evidence(sj=[self.file("low", sj(190, 450, 4))])[
            "transcript_state"], "low_expression")

    def test_internal_skip_and_weak_veto(self):
        skip = self.file("skip", sj(190, 450, 5))
        self.assertEqual(self.evidence(sj=[skip])["transcript_state"], "observable_zero")
        weak = self.file("signal", sj(190, 290, 1))
        self.assertEqual(self.evidence(sj=["x="+skip, "y="+weak])["transcript_state"], "weak_positive")
        lowq = self.file("q", sj(350, 450, 7, overhang=9)+sj(190, 290, 10, motif=3))
        self.assertEqual(self.evidence(sj=[skip, lowq])["transcript_state"], "weak_positive")
        chain = [CDS[0], CDS[2]]
        full = self.file("skip.bed", bed("a", chain)+bed("b", chain))
        observed = self.evidence(full=[full])
        self.assertEqual(observed["transcript_state"], "observable_zero")
        self.assertFalse(observed["disallow_purge"])

    def test_competing_boundary(self):
        f = self.file("alt", sj(190, 302, 5))
        result = self.evidence(sj=[f])
        self.assertTrue(result["conflict"])
        self.assertTrue(result["disallow_purge"])
        self.assertEqual(result["transcript_state"], "conflict")

    def test_terminal_observable_and_one_full_plus_rna(self):
        ext = [(480, 540)]
        host = self.file("j", sj(350, 450, 5))
        self.assertEqual(self.evidence(ext, sj=[host])["transcript_state"], "unobservable")
        full = self.file("full.bed", bed("m1"))
        self.assertEqual(self.evidence(ext, sj=[host], full=[full])["transcript_state"], "supported")
        self.assertEqual(self.evidence(ext, sj=["s="+host], full=["t="+full])[
            "transcript_state"], "weak_positive")
        cut = CDS[:2]+[(450, 480)]
        f = self.file("cut.bed", bed("n1", cut)+bed("n2", cut))
        self.assertEqual(self.evidence(ext, full=[f])["transcript_state"], "observable_zero")
        cut = [(160, 190)] + CDS[1:]
        rev = self.file("rev.bed", bed("a", cut, "-")+bed("b", cut, "-"))
        self.assertEqual(self.evidence([(100, 160)], full=[rev], strand="-")[
            "transcript_state"], "observable_zero")

    def test_full_utr_negative_both_genomic_ends_and_strands(self):
        # Independent FLNCs retain the entire host chain. Their other end
        # includes a UTR-only exon and extra bases in the first/last exon.
        for strand in ("+", "-"):
            for side, ext in (("right", [(480, 540)]), ("left", [(100, 160)])):
                with self.subTest(strand=strand, side=side):
                    def molecule(delta):
                        if side == "right":
                            return [(15, 45), (80, 190), (290, 350), (450, 480+delta)]
                        return [(160-delta, 190), (290, 350), (450, 565), (610, 670)]

                    neg = self.file("utr.bed", bed("n1", molecule(4), strand)
                                    + bed("n2", molecule(9), strand))
                    result = self.evidence(ext, strand=strand, full=[neg])
                    self.assertEqual(result["transcript_state"], "observable_zero")
                    self.assertEqual(result["junction_rows"][0]["full_negative_ids"], ["n1", "n2"])
                    hit = self.file("anchor.bed", bed("p", molecule(10), strand))
                    mixed = self.evidence(ext, strand=strand, full=[neg, hit])
                    self.assertEqual(mixed["transcript_state"], "weak_positive")
                    self.assertTrue(mixed["disallow_purge"])
                    short = self.file("short.bed", bed("u", molecule(-1), strand)
                                      + bed("v", molecule(-4), strand))
                    unresolved = self.evidence(ext, strand=strand, full=[short])
                    self.assertFalse(unresolved["junction_rows"][0]["full_negative_ids"])
                    self.assertNotEqual(unresolved["transcript_state"], "observable_zero")

    def test_terminal_negative_rejects_other_te_coding_overlap(self):
        chain = [(40, 190), (290, 350), (450, 482)]
        full = self.file("utr.bed", bed("a", chain)+bed("b", chain))
        result = self.evidence([(120, 145), (480, 540)], full=[full])
        self.assertFalse(result["junction_rows"][0]["full_negative_ids"])
        self.assertTrue(result["disallow_purge"])

    def test_domain_union_and_evalue(self):
        dom = self.file("domains.tsv", "transcript_id\tdomain\tstart_aa\tend_aa\ti_evalue\n"
                        "tx\tRT\t1\t60\t1e-5\ntx\tINT\t55\t100\t1e-9\n"
                        "tx\tPol\t101\t150\t1.01e-5\ntx\tGag\t102\t270\t1e-9\n")
        r = self.evidence(domains=[dom])
        self.assertEqual(r["domain_aa"], 100)
        self.assertEqual(r["domain_fraction"], 0.4)
        self.assertEqual(r["domain_ids"], ["INT", "RT"])
        self.assertEqual(len(r["domain_rows"]), 4)

    def test_hmmsearch_and_tesorter_protein(self):
        hmm = self.file("hits.domtblout",
                        "tx - 250 REX-Gypsy-RT - 50 1e-10 50 0 1 1 1e-11 1e-9 52 0 1 50 10 59 8 61 0.99 -\n")
        gff = self.file("te.dom.gff3", "chr\tTEsorter\tCDS\t1\t9\t0\t+\t0\tgene=GAG;evalue=1e-10\n"
                        "tx\tTEsorter\tCDS\t60\t80\t0\t+\t.\tgene=INT;evalue=1e-12\n")
        result = Support(CFG, domains=[hmm, gff]).evaluate("chr", "+", "tx", CDS, EXON, 250,
                                                         "Note=Transposase")
        self.assertEqual(result["domain_aa"], 71)
        self.assertEqual(len(result["domain_rows"]), 3)

    def test_directional_domain_location(self):
        f = self.file("domains.tsv", "transcript_id\tdomain\tstart_aa\tend_aa\ti_evalue\n"
                      "tx\tGag\t1\t12\t1e-8\n")
        self.assertTrue(self.evidence([CDS[0]], domains=[f])["domain_in_suspect"])
        self.assertFalse(self.evidence([CDS[0]], strand="-", domains=[f])["domain_in_suspect"])
        self.assertTrue(self.evidence([CDS[-1]], strand="-", domains=[f])["domain_in_suspect"])

    def test_bam_unique_fragments_and_splice_anchor(self):
        import pysam
        fn = str(Path(self.tmp.name) / "test.bam")
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr", "LN": 1000}]}
        with pysam.AlignmentFile(fn, "wb", header=header) as bam:
            for start in [180, 340]:
                for i, flag, nh in [(0, 0, 1), (0, 0, 1), (1, 0, 1), (2, 0x400, 1), (3, 0, 2)]:
                    read = pysam.AlignedSegment()
                    read.query_name = f"f{i}"
                    read.flag = flag
                    read.reference_id = 0
                    read.reference_start = start
                    read.mapping_quality = 30
                    read.query_sequence = "A"*20
                    read.cigarstring = "10M100N10M"
                    read.set_tag("NH", nh)
                    bam.write(read)
        pysam.index(fn)
        result = self.evidence(bam=[fn])
        self.assertEqual(result["te_junction_reads"], [2, 2])
        self.assertEqual(result["transcript_state"], "weak_positive")

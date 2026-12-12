"""LSF fixtures for library orientation, fragment evidence and domain roles."""
import hashlib
from pathlib import Path
import tempfile
import tomllib
import unittest
from unittest.mock import patch

import pysam

from teboundaudit.support import Support, domain_kind, read_strand


CFG = tomllib.loads((Path(__file__).resolve().parents[1] / "config/defaults.toml").read_text())
CDS = [(100, 160), (260, 360), (460, 560)]
MODEL = {(160, 260), (360, 460)}
SKIP = (160, 460)
FIRST, SECOND = "fr-firststrand", "fr-secondstrand"


def alignment(flag, xs=None):
    r = pysam.AlignedSegment()
    r.flag = flag
    if xs is not None:
        r.set_tag("XS", xs, "A")
    return r


def reads(prefix, start, cigar, count=3, flag=0, xs=None):
    return [(prefix + str(i), start, cigar, flag, xs) for i in range(count)]


def junctions():
    return reads("left", 150, "10M100N10M") + reads("right", 350, "10M100N10M")


class LibraryTests(unittest.TestCase):
    def test_pair_and_single_sense(self):
        # Both mates agree despite their opposite alignment orientations.
        for flags, first, second in [((83, 163), "+", "-"), ((99, 147), "-", "+"),
                                     ((16,), "+", "-"), ((0,), "-", "+")]:
            for flag in flags:
                with self.subTest(flag=flag):
                    r = alignment(flag)
                    self.assertEqual(read_strand(r, FIRST), first)
                    self.assertEqual(read_strand(r, SECOND), second)
                    self.assertEqual(read_strand(r, "unstranded"), ".")

    def test_xs_precedence_and_conflicts(self):
        for flag in (83, 163):
            self.assertEqual(read_strand(alignment(flag, "+"), FIRST), "+")
            self.assertEqual(read_strand(alignment(flag, "-"), "unstranded"), "-")
            self.assertIsNone(read_strand(alignment(flag, "-"), FIRST))
            self.assertIsNone(read_strand(alignment(flag, "+"), SECOND))
            self.assertIsNone(read_strand(alignment(flag, "?"), "unstranded"))
        for flag in (1, 193, 64, 128, 4):
            self.assertIsNone(read_strand(alignment(flag, "+"), FIRST))
        with self.assertRaises(ValueError):
            Support(CFG, library_strand={"foo": "unknown"})


class BamTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def bam(self, records, name="reads.bam"):
        path = self.root / name
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr", "LN": 1000}]}
        with pysam.AlignmentFile(str(path), "wb", header=header) as out:
            for ident, start, cigar, flag, xs in sorted(records, key=lambda r: r[1]):
                r = alignment(flag, xs)
                r.query_name = ident
                r.reference_id = 0
                r.reference_start = start
                r.mapping_quality = 60
                r.cigarstring = cigar
                r.query_sequence = "A"*r.infer_query_length()
                r.set_tag("NH", 1)
                out.write(r)
        pysam.index(str(path))
        return path

    def result(self, records, suspects=(CDS[1],), motifs=MODEL, **kwargs):
        with Support(CFG, bam=[self.bam(records)], **kwargs) as sup:
            return sup.evaluate("chr", "+", "tx", CDS, suspects, 86, canonical_junctions=motifs)

    def test_mates_clipping_sample_modes_and_handle_reuse(self):
        records = (reads("pair", 490, "20M", 1, 83) + reads("pair", 490, "20M", 1, 163)
                   + reads("intron", 210, "20M", 1, 83) + reads("te", 520, "20M", 1, 83)
                   + reads("host", 100, "20M10D10M", 1, 83))
        first = self.bam(records, "first.bam")
        second = self.bam(reads("other", 490, "20M", 2, 83), "second.bam")
        digests = {p.resolve(): hashlib.sha256(p.read_bytes()).hexdigest() for p in (first, second)}
        cfg = dict(CFG, transcript=dict(CFG["transcript"], library_strand=SECOND))
        with patch("teboundaudit.support.hashlib.file_digest", side_effect=AssertionError("rehash")):
            sup = Support(cfg, bam=[f"a={first}", f"b={second}"], library_strand={"a": FIRST},
                          input_digests=digests)
        with sup:
            def sample_rows(strand):
                return sup.evaluate("chr", strand, "tx", CDS, [(500, 560)], 86)["sample_rows"]

            a, b = sample_rows("+")
            self.assertEqual((a["library_strand"], b["library_strand"]), (FIRST, SECOND))
            self.assertEqual((a["overlapping_fragments"], a["host_fragments"]), (3, 2))
            self.assertEqual((a["host_bp"], a["host_covered_bp"]), (200, 40))
            self.assertEqual(a["host_coverage_fraction"], 0.2)
            self.assertEqual(a["terminal_crossing_reads"], [1])
            self.assertEqual(a["terminal_reach_reads"], [1])
            self.assertEqual(b["overlapping_fragments"], 0)
            handle = sup.samples["a"].handles[str(first)]
            a, b = sample_rows("-")
            self.assertIs(handle, sup.samples["a"].handles[str(first)])
            self.assertEqual(a["overlapping_fragments"], 0)
            self.assertEqual(b["terminal_crossing_reads"], [2])
        self.assertTrue(handle.closed)

    def test_unstranded_untagged_mate_does_not_override_xs(self):
        records = (reads("pair", 490, "20M", 2, 83, "-") + reads("pair", 490, "20M", 2, 163)
                   + reads("unknown", 490, "20M", 1, 16))
        with Support(CFG, bam=self.bam(records), library_strand="unstranded") as sup:
            for strand, expected in [("+", 1), ("-", 3)]:
                row = sup.evaluate("chr", strand, "t", CDS, [(500, 560)], 86)
                self.assertEqual(row["terminal_crossing_reads"], [expected])
        row = self.result(records, [(500, 560)], library_strand=FIRST)["sample_rows"][0]
        self.assertEqual(row["invalid_strand_fragments"], 2)
        self.assertEqual(row["terminal_crossing_reads"], [1])

    def test_matched_sample_sj_cannot_override_bam(self):
        path = self.root / "SJ.out.tab"
        path.write_text("chr\t161\t261\t1\t1\t0\t10\t0\t10\nchr\t361\t461\t1\t1\t0\t10\t0\t10\n")
        row = self.result(reads("r", 150, "10M100N10M", 1), sj=path)
        self.assertEqual(row["te_junction_reads"], [1, 0])
        self.assertEqual(row["transcript_state"], "weak_positive")

    def test_motif_filter_preserves_conflicts_and_weak_veto(self):
        supported = self.result(junctions())
        self.assertEqual(supported["transcript_state"], "supported")
        self.assertEqual(supported["sample_rows"][0]["supported_junctions"], 2)
        weak = self.result(junctions(), motifs=set())
        self.assertEqual(weak["transcript_state"], "weak_positive")
        self.assertEqual(weak["te_junction_reads"], [0, 0])
        self.assertTrue(weak["disallow_purge"])
        self.assertEqual([r["filtered_reads"] for r in weak["junction_rows"] if r["kind"] == "te"], [3, 3])
        self.assertTrue(self.result(junctions()+reads("alt", 150, "10M110N10M"))["conflict"])
        skip = reads("skip", 150, "10M300N10M", 5)
        self.assertNotEqual(self.result(skip)["transcript_state"], "observable_zero")
        self.assertEqual(self.result(skip, motifs=MODEL | {SKIP})["transcript_state"], "observable_zero")

    def test_disjoint_te_pieces_need_direct_evidence_for_each_boundary(self):
        suspects = [(280, 300), (320, 340)]
        one = junctions()+reads("first", 270, "40M")
        insufficient = self.result(one, suspects)
        self.assertEqual(insufficient["sample_rows"][0]["internal_crossing_reads"], [3, 3, 0, 0])
        self.assertEqual(insufficient["transcript_state"], "weak_positive")
        self.assertEqual(self.result(one+reads("second", 310, "40M"), suspects)["transcript_state"],
                         "supported")
        all_te = self.result(junctions(), CDS)
        self.assertEqual(all_te["transcript_state"], "weak_positive")
        self.assertIsNone(all_te["sample_rows"][0]["host_coverage_fraction"])

    def test_terminal_requires_contiguous_crossing(self):
        suspects = [(500, 560)]
        links = reads("host", 350, "10M100N10M", 5)
        stopped = self.result(links+reads("stop", 490, "10M", 5), suspects)
        self.assertEqual(stopped["transcript_state"], "observable_zero")
        insertion = self.result(links+reads("split", 490, "10M1I10M"), suspects)
        self.assertEqual(insertion["terminal_crossing_reads"], [0])
        crossed = self.result(links+reads("direct", 490, "5=5X10M"), suspects)
        self.assertEqual(crossed["terminal_crossing_reads"], [3])
        self.assertEqual(crossed["transcript_state"], "supported")


class DomainTests(unittest.TestCase):
    def test_rexdb_roles(self):
        for name in ("CHD", "Ty3-CHD", "Class_I/LTR/Ty3_gypsy/CRM:Ty3-CHDCR",
                     "Class_II/Helitron:Helitron-HEL1", "HEL2"):
            self.assertEqual(domain_kind(name), "auxiliary")
        for name in ("Class_I/LINE:LINE-ENDO", "LINE-ENDO", "Ty3-aRH", "MuDR-TPase"):
            self.assertEqual(domain_kind(name), "core")
        for name in ("ENDO", "Class_I/LTR/Ty3_gypsy/CRM:unknown", "host-endonuclease"):
            self.assertEqual(domain_kind(name), "unclassified")

    def test_auxiliary_never_counts_towards_coding_domain_gate(self):
        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / "domains.tsv"
            path.write_text("transcript_id\tdomain\tstart_aa\tend_aa\ti_evalue\n"
                            "tx\tClass_I/LTR/Ty3_gypsy/CRM:Ty3-CHD\t1\t50\t1e-30\n"
                            "tx\tHelitron-HEL2\t30\t50\t1e-9\n"
                            "tx\tClass_I/LINE:LINE-ENDO\t61\t80\t1e-5\n"
                            "other\tTy3-CHD\t1\t86\t1e-40\n")
            sup = Support(CFG, domains=path)
            tx = sup.evaluate("chr", "+", "tx", CDS, [CDS[0]], 86)
            self.assertEqual([r["status"] for r in tx["domain_rows"]], ["auxiliary", "auxiliary", "accepted"])
            self.assertEqual(tx["domain_ids"], ["Class_I/LINE:LINE-ENDO"])
            self.assertEqual(tx["domain_aa"], 20)
            self.assertFalse(tx["domain_in_suspect"])
            other = sup.evaluate("chr", "+", "other", CDS, CDS, 86)
            self.assertEqual(other["domain_aa"], 0)
            self.assertEqual(other["domain_fraction"], 0)
            self.assertFalse(other["domain_in_suspect"])

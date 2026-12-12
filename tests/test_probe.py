"""Paired-end orientation, panel and fragment counting tests. No cluster inputs."""
from collections import Counter
from types import SimpleNamespace
import unittest

from cluster import strand_probe as probe


def mate(name, first, rev, start, other, xs=None, nh=1, flag=0, cigar=None):
    tags = {"NH":nh}
    if xs is not None:
        tags["XS"] = xs
    return SimpleNamespace(query_name=name, is_read1=first, is_read2=not first, is_reverse=rev,
                           reference_start=start, next_reference_start=other, reference_end=start+40,
                           reference_id=0, next_reference_id=0, has_tag=tags.__contains__, get_tag=tags.get,
                           cigartuples=cigar or [(0,40)], cigarstring="40M", is_proper_pair=True,
                           is_paired=True, flag=flag, mapping_quality=255)


def tally(sense, pairs=200, xs=0, wrong=0):
    return Counter(pairs=pairs, read1_sense=sense, read1_antisense=pairs-sense,
                   read2_sense=pairs-sense, read2_antisense=sense, xs_sense=xs, xs_antisense=wrong,
                   xs_missing=pairs-xs-wrong)


class ProbeTests(unittest.TestCase):
    def test_direction_thresholds(self):
        for sense, expected in [(0, probe.FIRST), (20, probe.FIRST), (21, "."), (79, "."),
                                (80, "unstranded"), (120, "unstranded"), (121, "."), (179, "."),
                                (180, probe.SECOND), (200, probe.SECOND)]:
            self.assertEqual(probe.classify(tally(sense), 5)[0], expected)
        self.assertEqual(probe.classify(tally(0), 4)[0], ".")
        self.assertEqual(probe.classify(tally(0, 199), 10)[0], ".")
        self.assertEqual(probe.classify(tally(0, xs=44, wrong=6), 5)[0], ".")
        self.assertEqual(probe.classify(tally(100, xs=100), 5)[0], "unstranded")
        self.assertEqual(probe.classify(tally(0, xs=45, wrong=5), 5)[0], probe.FIRST)

    def test_pair_dedup_and_opposite_strands(self):
        exons = [[100,200],[300,400]]
        reads = []
        for name in ["r1", "r2"]:
            reads.extend([mate(name, False, False, 100, 305, "+"),
                          mate(name, True, True, 305, 100, "+")])
        reads.extend([reads[0], mate("ambiguous", True, True, 310, 120, nh=2),
                      mate("dup", False, False, 310, 120, flag=0x400)])
        counts = probe.counts(reads, {"strand":"+", "exons":exons})
        self.assertEqual(counts["pairs"], 1)
        self.assertEqual(counts["xs_sense"], 1)
        self.assertEqual(counts["read1_antisense"], 1)
        self.assertEqual(counts["coordinate_duplicates"], 1)
        self.assertEqual(counts["repeated_names"], 1)
        self.assertEqual(counts["excluded_alignments"], 2)
        reverse = probe.counts(reads, {"strand":"-", "exons":exons})
        self.assertEqual(reverse["read1_sense"], 1)
        self.assertEqual(reverse["read2_antisense"], 1)
        self.assertEqual(reverse["xs_antisense"], 1)

    def test_exact_splice_and_overlap_exclusion(self):
        valid = mate("x", True, False, 180, 320, cigar=[(0,20),(3,100),(0,20)])
        exons = [[100,200],[300,400]]
        self.assertTrue(probe.admissible(valid, exons, {(200,300)}))
        self.assertFalse(probe.admissible(valid, exons, {(200,301)}))
        self.assertFalse(probe.admissible(mate("x", True, False, 185, 301), exons, {(200,300)}))
        genes = {"a":(10,300,"+"), "b":(20,32,"-"), "c":(35,40,"+"), "d":(300,380,"-")}
        self.assertEqual(probe.isolated(genes), {"d"})

    def test_frozen_spatial_subset(self):
        panel = [dict(start0=i, gene_id=str(i)) for i in range(20)]
        self.assertEqual(probe.spaced(panel, 4), probe.spaced(panel[::-1], 4))
        self.assertEqual([r["start0"] for r in probe.spaced(panel, 4)], [2,7,12,17])
        self.assertEqual(probe.spaced([], 4), [])

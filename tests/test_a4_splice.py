"""a4 sample-local splice competition and exact draft support."""
from pathlib import Path
import tempfile
import tomllib
import unittest
from unittest.mock import patch

import pysam

from teboundaudit.common import DATA
from teboundaudit.support import Support, splice_competition


CFG = tomllib.loads((DATA/"config/defaults.toml").read_text())
CDS = [(100, 160), (260, 320), (420, 480), (580, 640), (740, 800)]
MODEL = {(160, 260), (320, 420), (480, 580), (640, 740)}
LOCAL = {(160, 260), (320, 420)}
SUSPECTS = [CDS[1]]


class SpliceTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def sj(self, name, counts, strand=1):
        path = self.root / name
        path.write_text("".join(f"chr\t{x+1}\t{y}\t{strand}\t{strand}\t0\t{n}\t0\t15\n"
                                for (x, y), n in counts.items()))
        return f"{name}={path}"

    def bam(self, name, counts):
        path = self.root / f"{name}.bam"
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr", "LN": 2000}]}
        with pysam.AlignmentFile(str(path), "wb", header=header) as writer:
            for (x, y), n in sorted(counts.items()):
                for i in range(n):
                    r = pysam.AlignedSegment()
                    r.query_name = f"{name}.{x}.{y}.{i}"
                    r.flag = 0
                    r.reference_id = 0
                    r.reference_start = x-10
                    r.mapping_quality = 50
                    r.cigarstring = f"10M{y-x}N10M"
                    r.query_sequence = "A"*20
                    r.set_tag("NH", 1)
                    writer.write(r)
        pysam.index(str(path))
        return f"{name}={path}"

    def evaluate(self, *sj, suspects=SUSPECTS, strand="+", **kwargs):
        with Support(CFG, sj=sj) as support:
            return support.evaluate("chr", strand, "tx", CDS, suspects, 100, **kwargs)

    def test_absolute_and_relative_limits_per_endpoint(self):
        for n_alt, n_canonical, expected in [(3, 564, False), (3, 28, False), (3, 27, True),
                                             (3, 0, True), (2, 0, False)]:
            with self.subTest(alt=n_alt, canonical=n_canonical):
                counts = {(160, 270): n_alt, (160, 260): n_canonical, (320, 420): 200}
                detail, = splice_competition(counts, MODEL, local_introns=LOCAL)
                self.assertEqual(detail["canonical_reads"], n_canonical)
                self.assertEqual(detail["alt_ratio"], n_alt/(n_alt+n_canonical))
                self.assertEqual(detail["conflict"], expected)
        # No pooling between donor and acceptor. One end can be decisive.
        detail, = splice_competition({(160, 420): 3, (160, 260): 564, (320, 420): 27},
                                     MODEL, local_introns=LOCAL)
        self.assertEqual(len(detail["endpoint_counts"]), 2)
        self.assertTrue(detail["conflict"])
        self.assertEqual(detail["alt_ratio"], .10)

    def test_remote_does_not_override_local_support(self):
        counts = {(160, 260): 564, (160, 270): 3, (320, 420): 3, (640, 755): 23}
        row = self.evaluate(self.sj("sample", counts))
        self.assertEqual(row["transcript_state"], "supported")
        self.assertEqual(row["support_samples"], ["sample"])
        self.assertEqual(row["support_modes"], ["sj"])
        self.assertFalse(row["unstranded_only_support"])
        self.assertEqual(row["remote_alternative_count"], 1)
        self.assertEqual(row["minor_alternative_count"], 1)
        alternative, = [r for r in row["junction_rows"] if r["kind"] == "alternative"]
        self.assertEqual(alternative["scope"], "te_local")
        self.assertEqual(alternative["canonical_reads"], 564)
        self.assertEqual(alternative["alt_ratio"], 3/567)
        self.assertEqual(len({frozenset(r) for r in row["junction_rows"]}), 1)

    def test_terminal_adjacent_and_negative_strand(self):
        row = self.evaluate(self.sj("reverse", {(640, 752): 3, (160, 270): 20}, 2),
                            strand="-", suspects=[(770, 800)])
        self.assertTrue(row["conflict"])
        self.assertEqual(row["local_conflict_count"], 1)
        self.assertEqual(row["remote_alternative_count"], 1)

    def test_scenario_11_and_nonshared_junction_crossing_suspect(self):
        # A shifted acceptor with no original reads must still guard the locus.
        for j in ((160, 270), (215, 365), (250, 280)):
            with self.subTest(junction=j):
                row = self.evaluate(self.sj("te", {j: 3}))
                self.assertTrue(row["conflict"])
                self.assertEqual(row["local_conflict_count"], 1)
                self.assertTrue(row["disallow_purge"])
        skip = self.evaluate(self.sj("skip", {(160, 420): 6}))
        self.assertEqual(skip["transcript_state"], "observable_zero")
        self.assertFalse(skip["conflict"])
        distant = self.evaluate(self.sj("no-te", {(160, 270): 9}), suspects=[])
        self.assertFalse(distant["conflict"])
        self.assertEqual(distant["remote_alternative_count"], 1)

    def test_skipping_whole_gene_has_no_locus_anchor(self):
        counts={(60,840):25,(100,800):11,(160,260):27,(320,420):29}
        for kind in ("sj","bam"):
            with self.subTest(channel=kind), Support(CFG,**{kind:[getattr(self,kind)(kind,counts)]}) as sup:
                r=sup.evaluate("chr","+","tx",CDS,SUSPECTS,100)
                self.assertEqual(r["transcript_state"],"supported")
                bypass=[j for j in r["junction_rows"] if j["bypasses_locus"]]
                self.assertEqual(len(bypass),2)
                self.assertTrue(all(j["kind"]=="remote_alternative" and not j["conflict"] for j in bypass))
        # A splice anchored on either side inside the gene still counts.
        for j in ((60,300),(297,840),(201,464)):
            row=self.evaluate(self.sj("local",{j:3}))
            self.assertTrue(row["conflict"])

    def test_libraries_do_not_pool_counts_or_dilute_another_library(self):
        left = self.sj("a", {(160, 270): 1})
        right = self.sj("b", {(160, 270): 2})
        self.assertFalse(self.evaluate(left, right)["conflict"])
        strong = self.sj("strong", {(160, 260): 1000})
        competitor = self.sj("competitor", {(160, 270): 3})
        self.assertTrue(self.evaluate(strong, competitor)["conflict"])

    def test_exact_recovery_cannot_veto_itself_but_third_path_can(self):
        draft = {(160, 270), (320, 420), (480, 580), (640, 740)}
        row = self.evaluate(self.sj("match", {(160, 270): 27}), suspects=[], draft_introns=draft)
        self.assertFalse(row["conflict"])
        self.assertEqual(row["draft_novel_introns0"], [(160, 270)])
        self.assertEqual(row["draft_support_reads"], [[27]])
        detail, = [r for r in row["junction_rows"] if r["kind"] == "draft_support"]
        self.assertEqual(detail["unique_reads"], 27)
        for j in ((160, 280), (230, 270), (245, 295)):
            with self.subTest(junction=j):
                row = self.evaluate(self.sj("third", {(160, 270): 27, j: 3}), suspects=[],
                                    draft_introns=draft, draft_te_intervals=[(275, 290)])
                self.assertTrue(row["conflict"])
                self.assertEqual(row["third_conflict_count"], 1)
                self.assertEqual(row["third_conflict_samples"], ["third"])
                self.assertEqual(row["sample_rows"][0]["draft_support_reads"], [27])

    def test_split_uses_joint_model_and_one_bam_fetch(self):
        left = [(100, 160), (260, 320)]
        right = [(580, 640), (740, 800)]
        original = {(160, 260), (640, 740)}
        projected = {(160, 260), (420, 580), (640, 740)}
        opts = dict(draft_introns=projected, draft_novel_introns={(420, 580)},
                    model_introns=original, draft_span=(100, 800))
        with Support(CFG, bam=self.bam("split", {(420, 580): 4, (640, 740): 8})) as sup:
            sample = sup.samples["split"]
            with patch.object(sample, "_fragments", wraps=sample._fragments) as fetch:
                a = sup.evaluate("chr", "+", "left", left, [], 40, **opts)
                b = sup.evaluate("chr", "+", "right", right, [], 40, **opts)
                self.assertEqual(fetch.call_count, 1)
            for row in (a, b):
                self.assertEqual(row["draft_support_reads"], [[4]])
                self.assertFalse(row["conflict"])
            self.assertEqual(a["sample_rows"][0]["overlapping_fragments"], 0)
            self.assertEqual(b["sample_rows"][0]["overlapping_fragments"], 12)

    def test_unstranded_flag_only_uses_confirming_samples(self):
        full = {(160, 260): 3, (320, 420): 3}
        unstranded = self.bam("a", full)
        modes = {"a": "unstranded", "b": "fr-secondstrand"}
        for other, only in [({(160, 260): 2}, True), (full, False)]:
            with Support(CFG, bam=[unstranded, self.bam("b", other)], library_strand=modes) as sup:
                row = sup.evaluate("chr", "+", "tx", CDS, SUSPECTS, 100)
                self.assertEqual(row["transcript_state"], "supported")
                self.assertEqual(row["unstranded_only_support"], only)
                self.assertEqual(row["support_samples"], ["a"] if only else ["a", "b"])
                self.assertEqual(row["support_modes"], ["unstranded"] if only else list(modes.values()))

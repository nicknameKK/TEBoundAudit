"""Generation checks, independent of mapping and inferred labels."""
from collections import Counter
import importlib.util
import json
from pathlib import Path
import tempfile
import tomllib
import unittest

from teboundaudit.common import digest, event_id, fasta, orient, readtsv


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("simulate", ROOT/"benchmarks/tier1/simulate.py")
sim = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(sim)


def fixture(identifier, phase):
    coding = "ATG" + "GCC"*159 + "TAA"
    intron = "GT" + "A"*56 + "AG"
    ends = [0, 120, 240+phase, 360, len(coding)]
    dna = ""
    blocks = []
    for start, stop in zip(ends, ends[1:]):
        if dna:
            dna += intron
        blocks.append([len(dna), len(dna)+stop-start])
        dna += coding[start:stop]
    return dict(id=identifier, gene_id="g"+identifier, seqid="test", start0=0, end0=len(dna),
                strand="+", dna=dna, cds=blocks, protein="M"+"A"*159,
                host_id="query", host_protein="M"+"A"*158+"G", split_after=1, recovery_exon=3)


class SimulateTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cfg = tomllib.loads((ROOT/"config/defaults.toml").read_text())["benchmark"]

    def test_phase_and_pair_isolation(self):
        for phase in range(3):
            t = fixture("a", phase)
            for strand in "+-":
                pos = sim.build(t, 6, strand, self.cfg)
                neg = sim.build(t, 9, strand, self.cfg)
                self.assertEqual(pos["dna"], neg["dna"])
                self.assertEqual(pos["models"], neg["models"])
                self.assertTrue(pos["complete"][0])
                self.assertGreaterEqual(len(pos["full"]), 2)
                self.assertEqual(neg["full"], [])
                conflict = sim.build(t, 11, strand, self.cfg)
                l, r = conflict["sj"]
                intron = orient(conflict["dna"][l:r], strand)
                self.assertTrue(intron.startswith("GT") and intron.endswith("AG"))
                self.assertEqual(conflict["full"], [])
                exon = conflict["models"][0][2]
                self.assertEqual(r-exon[0] if strand == "+" else exon[1]-l, 10)

    def test_edits_recover_template(self):
        t = fixture("a", 2)
        with self.assertRaises(ValueError):
            sim.build(dict(t, protein="invalid"), 4, "+", self.cfg)
        for removed in (0, 2, 3):
            r = sim.build(dict(t, recovery_exon=removed), 4, "-", self.cfg)
            self.assertEqual(len(r["host"]), len(r["models"][0])+1)
            self.assertNotIn(r["host"][removed], r["models"][0])
        one = sim.build(t, 1, "+", self.cfg)
        self.assertEqual(one["complete"], [False])
        self.assertEqual(one["full"][0][-1][1], one["te"][0])
        two = sim.build(t, 2, "-", self.cfg)
        self.assertEqual(len(two["full"]), 5)
        self.assertEqual(two["full"][0], sorted(two["host"]))

    def test_event_keys_and_raw_evidence(self):
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder)
            sim.write_dataset(out, [fixture("a", 1), fixture("b", 2)],
                              dict(self.cfg, events_per_scenario=2))
            ref = digest(out/"events.fa")
            seqs = dict(fasta(out/"events.fa"))
            truth = {r["event_id"]: r for r in readtsv(out/"truth.tsv")}
            self.assertEqual(len(truth), 24)
            self.assertEqual(Counter(t["scenario"] for t in truth.values()),
                             Counter({f"{i:02d}": 2 for i in range(1, 13)}))
            for r in readtsv(out/"transformations.tsv"):
                members = json.loads(r["members"])
                computed = event_id(ref, r["seqid"], r["strand"], members)
                self.assertEqual(truth[computed]["seqid"], r["seqid"])
                self.assertEqual(len(members), 2 if r["scenario"] in ("03", "08", "10") else 1)
                self.assertEqual("N" in seqs[r["seqid"]], r["scenario"] == "10")
            self.assertEqual(len(list(readtsv(out/"domains.tsv"))), 4)
            self.assertEqual(len((out/"full.bed12").read_text().splitlines()), 32)
            sj = [x.split("\t") for x in (out/"sj.tab").read_text().splitlines()]
            self.assertEqual(sorted((x[3], x[4]) for x in sj), [("1", "1"), ("2", "2")])

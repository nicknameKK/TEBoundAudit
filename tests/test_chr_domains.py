from pathlib import Path
import tempfile
import unittest

from cluster import chr_domains as domains
from teboundaudit.common import rc


def fixture(strand="+"):
    # Four coding bases, one intron, five coding bases. The CAA codon spans the splice.
    seq = "ATGCGTTTAGAATAA"
    tx = dict(id="t1", strand=strand, seqid="Chr1",
              cds=[[100,104],[110,115]] if strand == "+" else [[100,105],[111,115]],
              phases=[0,2] if strand == "+" else [2,0])
    event = dict(event_id="e1", strand=strand, seqid="Chr1", dna=seq if strand == "+" else rc(seq),
                 offset=100, genes=[dict(id="g", transcripts=[tx])])
    return event, tx


class DomainTests(unittest.TestCase):
    def test_both_strands_and_phase(self):
        for strand in "+-":
            event, tx = fixture(strand)
            self.assertEqual(domains.translate(event, tx), ("MQ", []))
            tx["phases"] = [0,0]
            self.assertTrue(any("phase_mismatch" in s for s in domains.translate(event, tx)[1]))
            tx["cds"][0][0] = 99
            with self.assertRaises(ValueError):
                domains.translate(event, tx)

    def test_quarantine(self):
        event, tx = fixture()
        bad, tx2 = fixture()
        tx2["id"] = "t2"
        bad["dna"] = "ATGTGTTTAGAATAA"
        self.assertEqual(domains.translate(bad, tx2), ("MX", ["internal_stop"]))
        with tempfile.TemporaryDirectory() as t:
            root = Path(t)
            passed, counts = domains.targets(dict(events=[event, bad]), root)
            self.assertEqual(passed, {"t1": 2})
            self.assertEqual(counts["EXCLUDED"], 1)
            self.assertEqual((root/"hmm_targets.faa").read_text().splitlines(), [">t1", "MQ"])
            self.assertIn("MX", (root/"quarantined.faa").read_text())

    def test_profile_coverage_and_domtbl(self):
        with tempfile.TemporaryDirectory() as t:
            root = Path(t)
            name = "Class_II/Subclass_1/TIR/hAT:hAT-TPase"
            hmms, output = root/"tir.hmm", root/"tir.domtblout"
            hmms.write_text(f"NAME  {name}\n")
            catalog = domains.annotations("tir", hmms)
            self.assertTrue(catalog[name]["recognized"])
            output.write_text(f"t1 - 300 {name} - 414 1e-15 40 0 1 1 1e-12 1e-9 38 0 1 170 30 200 27 205 0.98 -\n"
                              "# [ok]\n")
            self.assertEqual(domains.verify(output, {"t1": 300}, catalog, 1e-5)[0]["hits_at_i_evalue"], 1)
            with self.assertRaises(ValueError):
                domains.verify(output, {"t1": 100}, catalog, 1e-5)

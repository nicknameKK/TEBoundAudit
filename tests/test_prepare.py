"""Unit tests for read-only Tier 1 source preparation."""
from pathlib import Path
import tempfile
import unittest

from benchmarks.tier1 import prepare as prep


class PreparationTests(unittest.TestCase):
    def setUp(self):
        holder = tempfile.TemporaryDirectory()
        self.addCleanup(holder.cleanup)
        self.root = Path(holder.name)

    def test_all_repeat_classes_excluded_and_endpoints(self):
        path = self.root / "tiny.out"
        path.write_text(" SW perc\n score div.\n\n"
                        "100 2 3 4 Chr1 11 20 (50) + a Unknown 1 2 (3) 1\n"
                        "110 2 3 4 Chr1 15 17 (10) C b Satellite (1) 2 3 2\n"
                        "125 1 1 1 Chr1 25 25 (0) + c Simple_repeat 1 1 (0) 3\n")
        index = prep.repeat_index(path)["Chr1"]
        self.assertFalse(prep.overlaps(index, 0, 10))
        self.assertTrue(prep.overlaps(index, 19, 20))
        self.assertFalse(prep.overlaps(index, 20, 24))
        self.assertTrue(prep.overlaps(index, 20, 25))
        self.assertFalse(prep.overlaps(index, 25, 26))

    def test_minus_strand_split_codon_and_complete_translation(self):
        # ATGA | GTAG | AATAA encodes ATG AAA TAA.
        dna, parts = prep.orient("G" "TTATT" "CTAC" "TCAT", 1, 14, "-", [(1, 6, 2), (10, 14, 0)])
        self.assertEqual(dna, "ATGAGTAGAATAA")
        self.assertEqual(prep.check_translation(dna, parts, "MK*"), "MK")
        with self.assertRaisesRegex(ValueError, "phase"):
            prep.check_translation(dna, [(0, 4, 0), (8, 13, 0)], "MK*")
        with self.assertRaisesRegex(ValueError, "mismatch"):
            prep.check_translation(dna, parts, "MF*")
        with self.assertRaisesRegex(ValueError, "noncanonical"):
            prep.check_translation("ATGAGCAGAATAA", parts, "MK*")
        with self.assertRaisesRegex(ValueError, "stop_failure"):
            prep.check_translation("ATGTAATAA", [(0, 9, 0)], "M**")

    def test_domain_independent_evalue_and_incomplete_job(self):
        raw = self.root / "rex.domtblout"
        # HMMER i-Evalue in column 13, c-Evalue in column 12.
        line = "P - 4 HMM - 5 1e-20 11 0 1 1 1e-11 {} 12 0 1 3 2 4 2 4 0.9\n"
        raw.write_text(line.format("1e-5") + line.format("1.001e-5") + "# [ok]\n")
        hits = prep.read_domains(raw, {"P": "MATT"}, 1e-5)
        self.assertEqual(hits["P"], ["rex:HMM:2-4:1e-5"])
        raw.write_text(line.format("1e-9"))
        with self.assertRaisesRegex(ValueError, "incomplete"):
            prep.read_domains(raw, {"P": "MATT"}, 1e-5)

    def test_annotated_host_trace_and_sibling_domain_quarantine(self):
        gff = self.root / "host.gff3"
        gff.write_text("1\t.\tgene\t1\t60\t.\t+\t.\tID=gene:A;description=reverse%20transcriptase\n"
                       "1\t.\tmRNA\t1\t60\t.\t+\t.\tID=transcript:A.1;Parent=gene:A\n")
        genes, tx = prep.annotations(gff)
        genes.update(B="FHY3", C="host")
        tx.update({"B.1": ("B", ""), "B.2": ("B", ""),
                   "C.1": ("C", ""), "C.2": ("C", "")})
        proteins = {"A.1": "MAD", "B.1": "MR", "B.2": "MP", "C.1": "MA",
                    "C.2": "MAL", "missing": "MF"}
        _, review, reasons = prep.classify(proteins, {p: p for p in proteins},
                                          genes, tx, {"B.1": ["TE"]})
        self.assertEqual(review, {"B"})
        self.assertIn("annotation_keyword", reasons["A.1"])
        self.assertIn("rexdb_domain", reasons["B.1"])
        self.assertIn("gene_requires_review", reasons["B.2"])
        self.assertIn("alternative_isoform", reasons["C.1"])
        self.assertFalse(reasons["C.2"])
        self.assertIn("unverified_source_link", reasons["missing"])

    def test_divergence_panel_reproducibility(self):
        rows = [dict(id=str(i), host_id=str(i), gene_id=str(i), host_gene_id=str(i),
                     aa_identity=identity) for i, identity in enumerate([.82,.89,.80,.85,.84,.88,.90])]
        x = prep.divergence_panel(rows,2,7,[])
        self.assertEqual(len(x),2)
        self.assertTrue(all(t["id"] not in {"0","1","6"} for t in x))
        self.assertEqual(x,prep.divergence_panel(rows[:2]+rows[2:][::-1],2,7,[]))

    def test_sites_and_distinct_hosts(self):
        parts = [(0, 150, 0), (200, 350, 0), (400, 550, 0), (600, 753, 0)]
        config = {"homology": {"min_anchor_aa": 30},
                  "split": {"min_segment_query_fraction": .15},
                  "recovery": {"min_added_aa": 20, "min_gain_fraction": .1}}
        self.assertEqual(prep.choose_sites(parts, 200, config), (1, 3))
        seq = "MACDEFGHIK" * 20
        model = dict(id="x", gene_id="g", protein=seq, cds=[p[:2] for p in parts],
                     phases=[0] * 4, split_after=1, recovery_exon=3)
        rejected = []
        identical = prep.match_templates([model], {"p": seq}, {"p": "A"}, rejected, 2)
        self.assertEqual(identical, [])
        self.assertEqual(len(rejected), 1)
        matches = prep.match_templates([model, dict(model, id="y", gene_id="h")],
                                       {"p": seq[:-1] + "L"}, {"p": "A"}, rejected, 2)
        self.assertEqual(len(matches), 1)
        self.assertEqual(matches[0]["aa_matches"], 199)
        self.assertEqual(rejected[-1][-1], "duplicate_pair_member")

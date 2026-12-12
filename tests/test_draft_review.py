import unittest
import tempfile
from pathlib import Path
import tomllib

from teboundaudit.common import DATA
from teboundaudit.draft import assess, geometry, review
from teboundaudit.features import canonical_edges, libraries

C=tomllib.loads((DATA/"config/defaults.toml").read_text())


def fixture():
    obj=dict(f=dict(event_id="e",gene_ids=["g1","g2"],seqid="chr",strand="-"),
             models=[dict(cds=[[0,50]]),dict(cds=[[200,250]])],
             member_ranges=[[200,250],[0,50]],te=[[50,150]])
    hit=dict(cds=[[0,100],[200,250]],motifs=["GT-AG"])
    return obj,hit


class DraftReview(unittest.TestCase):
    def test_subtypes_distinguish_projected_coding_bases(self):
        obj,hit=fixture()
        row=geometry(obj,hit)
        self.assertEqual((row["draft_added_te_bp"],row["draft_te_in_intron_bp"]),(50,50))
        self.assertEqual(row["split_subtype"],"repeat_masked_exon_split")
        self.assertEqual(review(obj,hit,[],C["transcript"])[0]["draft_review"],"HOLD_TE_OVERLAP")
        hit["cds"][0][1]=50
        self.assertEqual(geometry(obj,hit)["split_subtype"],"intronic_te_split")
        self.assertEqual(geometry(obj,hit)["draft_added_te_bp"],0)

    def test_per_fragment_and_coverage_gate(self):
        obj,hit=fixture()
        fragments=[([(0,100),(12,99),(200,245)],{(100,200)})]*3
        r=assess(obj,hit,"test",fragments,C["transcript"])
        self.assertEqual(r["crossing_reads"],[3])
        self.assertTrue(r["supported"])
        self.assertFalse(assess(obj,hit,"test",fragments[:2],C["transcript"])["supported"])
        self.assertFalse(assess(obj,hit,"test",[([(0,50),(50,100)],{(100,200)})]*3,
                                C["transcript"])["supported"])
        hit["motifs"]=["GC-AG"]
        self.assertFalse(assess(obj,hit,"test",fragments,C["transcript"])["supported"])

    def test_terminal_coverage_does_not_certify_translation_start(self):
        obj,hit=fixture()
        obj["models"][0]["cds"]=[[10,50]]
        r=assess(obj,hit,"test",[([(0,100),(200,245)],{(100,200)})]*4,C["transcript"])
        self.assertIn("terminal_cds_not_resolved_by_rna",r["limitations"])
        self.assertFalse(r["supported"])

    def test_canonical_junction_direction(self):
        e=dict(strand="-",offset=0,dna="AAAACTCCACAAAA")
        self.assertEqual(canonical_edges(e,[[0,4],[10,14]],C),{(4,10)})
        e["strand"]="+"
        self.assertEqual(canonical_edges(e,[[0,4],[10,14]],C),set())

    def test_duplicate_input_library(self):
        with tempfile.TemporaryDirectory() as tmp:
            bam=Path(tmp)/"x.bam"
            bam.touch()
            t=Path(tmp)/"libraries.tsv"
            t.write_text(f"sample\tbam\tlibrary_strand\nA\t{bam}\tunstranded\nB\t{bam}\tfr-firststrand\n")
            with self.assertRaises(ValueError):
                libraries(t)
